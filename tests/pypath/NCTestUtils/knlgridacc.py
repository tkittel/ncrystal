
################################################################################
##                                                                            ##
##  This file is part of NCrystal (see https://mctools.github.io/ncrystal/)   ##
##                                                                            ##
##  Copyright 2015-2026 NCrystal developers                                   ##
##                                                                            ##
##  Licensed under the Apache License, Version 2.0 (the "License");           ##
##  you may not use this file except in compliance with the License.          ##
##  You may obtain a copy of the License at                                   ##
##                                                                            ##
##      http://www.apache.org/licenses/LICENSE-2.0                            ##
##                                                                            ##
##  Unless required by applicable law or agreed to in writing, software       ##
##  distributed under the License is distributed on an "AS IS" BASIS,         ##
##  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.  ##
##  See the License for the specific language governing permissions and       ##
##  limitations under the License.                                            ##
##                                                                            ##
################################################################################

"""Accuracy of the alpha-beta grids of kernels from VDOS expansions.

The kernels at a given vdoslux are compared with kernels on much finer grids
(nalpha=nbeta=2500), by exact integration of NCrystal's interpolation model
(loglin in alpha, linear in beta) over the kinematically accessible region at
fixed neutron energies. Per energy this gives: the integral (proportional to
the cross section), the probabilities in bins of beta (equal probability in
the reference) and of mu (uniform), and the probabilities of the tails beyond
the reference's 1e-2, 1e-3 and 1e-4 quantiles of beta on both sides. Also
monitored is the sampling efficiency (mean number of tries per sampled
scattering).

Each error, maximised over the energies of an energy group, must stay below a
limit, which is the error at the time of the last --update times a small
margin. This protects the grid accuracy in all regions (incl. E->0, tails, mu
distributions) against changes made with other aims, e.g. optimisation.

Run the test script with --update to recalculate the reference (slow) and the
limits, or with --update-limits to only recalculate the limits.
"""

import NCrystalDev as NC
from NCrystalDev._numpy import _np as np

ENERGIES = ( 1e-9, 1e-7, 1e-5, 1e-4, 1e-3, 5e-3, 0.025, 0.1, 0.5, 2.0 )
GROUPS = ( ( 'E<1e-5eV', 0.0, 1e-5 ), ( 'cold', 1e-5, 5e-3 ),
           ( 'thermal', 5e-3, 0.5 ), ( 'epithermal', 0.5, 3.0 ) )
NBBINS, NMUBINS = 20, 10
TAILQ = ( 1e-2, 1e-3, 1e-4 )
REF_NBINS = 2500
LIMIT_MARGIN = 1.2
METRICS = { 'xs' : 1e-4,#absolute floors of the limits
            'beta' : 1e-4,
            'mu' : 1e-4,
            'tail' : 0.02,
            'tail1e-4' : 0.02 }
TRIES_MARGIN = 1.1

_GX, _GW = np.polynomial.legendre.leggauss(8)

def _debye_ncmat( elem, tdebye ):
    return '\n'.join(['NCMAT v7', '@STATEOFMATTER', '  solid', '@DENSITY',
                      '  1.0 g_per_cm3', '@DYNINFO', f'  element {elem}',
                      '  fraction 1', '  type vdosdebye',
                      f'  debye_temp {tdebye}'])

class Case:
    def __init__( self, cfgstr, elem, ncmatdata = None ):
        self.cfgstr, self.elem, self.ncmatdata = cfgstr, elem, ncmatdata
    def key( self, lux ):
        return f'{self.cfgstr}|{self.elem}|vdoslux={lux}'
    def register( self ):
        if self.ncmatdata:
            fn = self.cfgstr.split(';')[0]
            NC.registerInMemoryFileData( fn, self.ncmatdata )
    def kernel( self, lux ):
        info = NC.createInfo( self.cfgstr )
        dis = [ di for di in info.dyninfos
                if di.atomData.displayLabel() == self.elem ]
        assert len(dis) == 1
        return dis[0].loadKernel( vdoslux = lux ), dis[0].temperature

def debye_case( elem, tdebye, temp ):
    return Case( f'knlgridacc_{elem}_{tdebye}K.ncmat;temp={temp}K',
                 elem, _debye_ncmat( elem, tdebye ) )

def stdlib_case( fn, elem, temp ):
    return Case( f'stdlib::{fn};temp={temp}K', elem )

class _Row:
    #Cumulative integral over alpha of the loglin (or lin, if a value is not
    #positive) interpolant of one kernel row.
    def __init__( self, a, s ):
        self.a, self.s = a, s
        s1, s2 = s[:-1], s[1:]
        self.h = a[1:] - a[:-1]
        self.pos = ( s1 > 0 ) & ( s2 > 0 )
        with np.errstate( divide='ignore', invalid='ignore' ):
            r = np.where( self.pos, s2 / np.where( s1 > 0, s1, 1 ), 1 )
            self.k = np.where( self.pos, np.log( r ) / self.h, 0.0 )
        full = self._part( np.arange( len(a) - 1 ), a[1:] )
        self.cum = np.concatenate( [ [0.0], np.cumsum( full ) ] )

    def _part( self, i, x ):
        a1, s1, s2 = self.a[i], self.s[i], self.s[i+1]
        d = x - a1
        k = self.k[i]
        kd = k * d
        with np.errstate( over='ignore', invalid='ignore' ):
            loglin = np.where( np.abs( kd ) < 1e-8, s1 * d * ( 1 + 0.5 * kd ),
                               s1 * np.expm1( kd ) / np.where( k != 0, k, 1 ) )
        lin = d * ( s1 + 0.5 * ( s2 - s1 ) * d / self.h[i] )
        return np.where( self.pos[i], loglin, lin )

    def C( self, x ):
        x = np.clip( np.atleast_1d( x ), self.a[0], self.a[-1] )
        i = np.clip( np.searchsorted( self.a, x, side='right' ) - 1,
                     0, len( self.a ) - 2 )
        return self.cum[i] + self._part( i, x )

def _score_at_energy( a, b, rows, e, ref ):
    #Integrate over the beta cells of the kernel (cut at -e and at the
    #reference beta bin edges) with Gauss-Legendre, each node integrated
    #exactly over alpha.
    nodes, wts, cells = [], [], []
    be = ref['bedges'] if ref else None
    for j in range( len(b) - 1 ):
        lo, hi = max( b[j], -e ), b[j+1]
        if hi <= lo:
            continue
        cuts = [ lo, hi ]
        if be:
            cuts = sorted( set( cuts + [ x for x in be if lo < x < hi ] ) )
        for c0, c1 in zip( cuts[:-1], cuts[1:] ):
            nodes.append( 0.5 * ( c1 - c0 ) * _GX + 0.5 * ( c1 + c0 ) )
            wts.append( 0.5 * ( c1 - c0 ) * _GW )
            cells.append( np.full( len(_GX), j ) )
    nodes = np.concatenate( nodes )
    wts = np.concatenate( wts )
    cells = np.concatenate( cells )
    ep = e + nodes
    sq = np.sqrt( e * ep )
    am, ap = e + ep - 2 * sq, e + ep + 2 * sq
    mu_edges = np.linspace( -1, 1, NMUBINS + 1 )
    amu = ( e + ep )[:, None] - 2 * sq[:, None] * mu_edges[None, :]
    R = np.zeros( len(nodes) )
    M = np.zeros( ( len(nodes), NMUBINS ) )
    for j in np.unique( cells ):
        sel = np.nonzero( cells == j )[0]
        t = ( nodes[sel] - b[j] ) / ( b[j+1] - b[j] )
        n = len(sel)
        pts = np.concatenate( [ am[sel], ap[sel], amu[sel].ravel() ] )
        c1, c2 = rows[j].C( pts ), rows[j+1].C( pts )
        R[sel] = ( ( 1 - t ) * ( c1[n:2*n] - c1[:n] )
                   + t * ( c2[n:2*n] - c2[:n] ) )
        cmu = ( ( 1 - t )[:, None] * c1[2*n:].reshape( n, -1 )
                + t[:, None] * c2[2*n:].reshape( n, -1 ) )
        M[sel] = cmu[:, :-1] - cmu[:, 1:]#alpha decreases with mu
    w = wts * R
    integral = float( np.sum( w ) )
    pm = ( wts[:, None] * M ).sum( 0 ) / integral
    order = np.argsort( nodes )
    xs_, cs_ = nodes[order], np.cumsum( w[order] ) / integral
    if ref:
        tth = ref['tth']
    else:
        be = [ float(x) for x in
               np.interp( np.linspace( 0, 1, NBBINS + 1 )[1:-1], cs_, xs_ ) ]
        tth = ( [ float( np.interp( q, cs_, xs_ ) ) for q in TAILQ ]
                + [ float( np.interp( 1 - q, cs_, xs_ ) ) for q in TAILQ ] )
    pb = np.bincount( np.searchsorted( be, nodes ), weights = w,
                      minlength = NBBINS ) / integral
    ntq = len(TAILQ)
    ptl = ( [ float( np.interp( t, xs_, cs_ ) ) for t in tth[:ntq] ]
            + [ float( 1 - np.interp( t, xs_, cs_ ) ) for t in tth[ntq:] ] )
    return { 'I' : integral, 'pb' : [ float(x) for x in pb ],
             'pm' : [ float(x) for x in pm ], 'bedges' : be, 'tth' : tth,
             'ptl' : ptl }

def score_kernel( knl, temp, ref = None ):
    a = np.asarray( knl['alpha'] )
    b = np.asarray( knl['beta'] )
    S = np.asarray( knl['sab'] ).reshape( len(b), len(a) )
    rows = [ _Row( a, S[j] ) for j in range( len(b) ) ]
    kT = NC.constants.constant_boltzmann * temp
    return [ _score_at_energy( a, b, rows, E / kT, ref[i] if ref else None )
             for i, E in enumerate( ENERGIES ) ]

def mean_tries( case, lux ):
    from NCrystalDev.misc import evaluate_query
    d = evaluate_query( [ 'sab', 'proctries', f'{case.cfgstr};vdoslux={lux}',
                          case.elem, '2000', '1234' ] )
    t = d['mean_tries']
    return float( sum( t ) / len( t ) )

def errors( score, ref ):
    #Max errors per group and metric.
    res = {}
    ntq = len(TAILQ)
    for g, elo, ehi in GROUPS:
        e = { m : 0.0 for m in METRICS }
        for E, s, r in zip( ENERGIES, score, ref ):
            if not ( elo <= E < ehi ):
                continue
            tv = lambda p, q : 0.5 * float( np.abs( np.subtract(p,q) ).sum() )
            rt = [ abs( x / y - 1 ) for x, y in zip( s['ptl'], r['ptl'] ) ]
            nt = len(TAILQ) - 1
            for m, v in ( ( 'xs', abs( s['I'] / r['I'] - 1 ) ),
                          ( 'beta', tv( s['pb'], r['pb'] ) ),
                          ( 'mu', tv( s['pm'], r['pm'] ) ),
                          ( 'tail', max( rt[:nt] + rt[ntq:ntq+nt] ) ),
                          ( 'tail1e-4', max( rt[nt], rt[ntq+nt] ) ) ):
                e[m] = max( e[m], v )
        res[g] = e
    return res

def _rnd( x ):
    if isinstance( x, float ):
        return float( f'{x:.9g}' )
    if isinstance( x, list ):
        return [ _rnd(e) for e in x ]
    if isinstance( x, dict ):
        return { k : _rnd(v) for k, v in x.items() }
    return x

def run( testname, cases, luxes ):
    import json
    import sys

    from .dirs import get_named_test_data_dir
    args = sys.argv[1:]
    assert all( a in ( '--update', '--update-limits' ) for a in args )
    upd_ref = '--update' in args
    upd_lim = upd_ref or '--update-limits' in args
    datadir = get_named_test_data_dir( 'knlgridacc', for_updates = upd_lim )
    reffile = datadir.joinpath( f'{testname}.json' )
    data = {} if upd_ref else json.loads( reffile.read_text() )
    for c in cases:
        c.register()
    if upd_ref:
        from NCrystalDev._common import ncsetenv
        #Kernels are cached without regard to HACK_NBINS:
        NC.clearCaches()
        ncsetenv( 'HACK_NBINS', str(REF_NBINS) )
        for c in cases:
            for lux in luxes:
                knl, temp = c.kernel( lux )
                data[c.key(lux)] = { 'ref' : score_kernel( knl, temp ) }
        ncsetenv( 'HACK_NBINS', None )
        NC.clearCaches()
    nfail = 0
    for c in cases:
        for lux in luxes:
            d = data[c.key(lux)]
            knl, temp = c.kernel( lux )
            err = errors( score_kernel( knl, temp, d['ref'] ), d['ref'] )
            tries = mean_tries( c, lux )
            if upd_lim:
                d['limits'] = { g : { m : LIMIT_MARGIN * v + METRICS[m]
                                      for m, v in e.items() }
                                for g, e in err.items() }
                d['tries_limit'] = TRIES_MARGIN * tries
            bad = [ f'{g} {m} error {err[g][m]:.3g} > {lim:.3g}'
                    for g, lims in d['limits'].items()
                    for m, lim in lims.items() if not err[g][m] <= lim ]
            if not tries <= d['tries_limit']:
                bad.append( f'mean tries {tries:.4g} > {d["tries_limit"]:.4g}' )
            print( f'{c.cfgstr} {c.elem} vdoslux={lux}:',
                   'ok' if not bad else 'FAILED' )
            for b in bad:
                print( f'   {b}' )
            nfail += len(bad)
    if upd_lim:
        reffile.write_text( json.dumps( _rnd(data), separators=(',',':') ) )
        print( f'Wrote {reffile}' )
    if nfail:
        raise SystemExit( f'{nfail} accuracy limits exceeded' )
