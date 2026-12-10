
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

"""

Experimental feature for more object-oriented and less efficient access to hkl
lists.

See also https://github.com/mctools/ncrystal/issues/164.

"""

class HKLEntry:

    """A group or family of HKL planes, all sharing the same value of d-spacing
    and structure factor (fsquared). If .is_symequiv evaluates to True, these
    exactly represent a group of symmetry-equivalent planes.
    """
    def __str__( self ):
        hkl=self.hkl_label
        return ( f'HKL( hkl_label=({hkl[0]},{hkl[1]},{hkl[2]}), '
                 f'd={self.d:g}Aa, F2={self.fsquared:g}barn, '
                 f'N={self.mult} )' )

    def __init__(self,hh,kk,ll,mult,dsp,fsq,hklinfotype,issymeqv):
        """For internal usage only, do not create these objects manually."""
        self.__h = hh
        self.__k = kk
        self.__l = ll
        self.__mult = mult
        self.__dsp = dsp
        self.__fsq = fsq
        self.__hklinfotype = hklinfotype
        self.__issymeqv = issymeqv

    @property
    def hkl_type( self ):
        """The type of HKL group represented by this entry. Returns
        HKLInfoType.SymEqvGroup if this is a group of symmetry-equivalent
        planes.
        """
        return self.__hklinfotype

    @property
    def is_symequiv(self):
        """Returns True if .hkl_type equals HKLInfoType.SymEqvGroup."""
        return self.__issymeqv

    @property
    def hkl_label( self ):
        """Returns a hkl label for the entry, i.e. one of the hkl points in the
        group as a tuple of three integers: (h,k,l)."""
        return (int(self.__h[0]),int(self.__k[0]),int(self.__l[0]))

    @property
    def h( self ):
        """
        An array of h values. Note that this has half the length of
        .multiplicity, since we exclude entries that can be generated from each
        other by a mere sign flip.
        """
        return self.__h

    @property
    def k( self ):
        """
        An array of k values. Note that this has half the length of
        .multiplicity, since we exclude entries that can be generated from each
        other by a mere sign flip.
        """
        return self.__k

    @property
    def l( self ): # noqa: E743 (h,k,l are standard names)
        """
        An array of l values. Note that this has half the length of
        .multiplicity, since we exclude entries that can be generated from each
        other by a mere sign flip.
        """
        return self.__l

    @property
    def dspacing( self ):
        """The d-spacing value in units of angstrom."""
        return self.__dsp

    @property
    def d( self ):
        """The d-spacing value in units of angstrom."""
        return self.__dsp

    @property
    def fsquared( self ):
        """The squared structure factor (F^2) in units of barn."""
        return self.__fsq

    @property
    def f2( self ):
        """The squared structure factor (F^2) in units of barn."""
        return self.__fsq

    @property
    def multiplicity( self ):
        """The number of hkl points in the group."""
        return self.__mult

    @property
    def mult( self ):
        """The number of hkl points in the group."""
        return self.__mult

def _iter_hklobjects( info, start, stop ):
    #The calls below raise errors for multiphase or non-crystalline
    #materials. This function is not a generator (only _gen is), so they do so
    #when it is called rather than at the first iteration:
    hklinfotype = info.hklInfoType()
    issymeqv = info.hklIsSymEqvGroup()
    hkllist = info.hklList( all_indices = True, start = start, stop = stop )
    def _gen():
        for hh,kk,ll,mult,dsp,fsq in hkllist:
            yield HKLEntry(hh,kk,ll,mult,dsp,fsq,
                           hklinfotype,issymeqv)
    return _gen()

#Number of HKL groups and planes fetched per Info query in _iter_hkllist,
#limiting peak memory usage:
_hkl_chunk_groups = 10000
_hkl_chunk_planes = 100000

def _iter_hkllist( info, all_indices, start, stop ):
    #Implementation of Info.hklList. Not a generator (only _gen is), so errors
    #are raised when it is called:
    from ._miscimpl import evalquery
    from .core import HKLInfoType
    from .exceptions import NCBadInput
    first, end, step = slice( start, stop ).indices( info.nHKL() )
    assert step == 1
    if ( all_indices and first < end
         and info.hklInfoType() not in ( HKLInfoType.SymEqvGroup,
                                         HKLInfoType.ExplicitHKLs ) ):
        raise NCBadInput('hklList(all_indices=True) requires HKL info type'
                         ' SymEqvGroup or ExplicitHKLs')
    def q( *query ):
        #The reference to info also keeps the Info object (and its handle)
        #alive while iterating:
        return evalquery( [ 'infohandle', info._queryhandle_id(), *query ],
                          unpack = True, readonly = False, huge_arrays = True )
    def _gen():
        if all_indices:
            from ._numpy import _ensure_numpy, _np
            _ensure_numpy()
        for c0 in range( first, end, _hkl_chunk_groups ):
            g = q( 'hkl', str(c0), str(min(_hkl_chunk_groups,end-c0)) )
            g = g['groups']
            groups = [ ( int(g[i]), int(g[i+1]), int(g[i+2]), int(g[i+3]),
                         float(g[i+4]), float(g[i+5]) )
                       for i in range( 0, len(g), 6 ) ]
            del g
            if not all_indices:
                yield from groups
                continue
            i = 0
            while i < len(groups):
                #Groups [i,j) with at most _hkl_chunk_planes planes (but at
                #least one group):
                j, nplanes = i + 1, groups[i][3] // 2
                while ( j < len(groups)
                        and nplanes + groups[j][3]//2 <= _hkl_chunk_planes ):
                    nplanes += groups[j][3] // 2
                    j += 1
                v = q( 'hklindices', str(c0+i), str(j-i) )
                offset = 0
                for e in groups[i:j]:
                    w = v[3*offset:3*(offset+e[3]//2)]
                    offset += e[3]//2
                    yield ( _np.array( w[0::3], dtype = _np.intc ),
                            _np.array( w[1::3], dtype = _np.intc ),
                            _np.array( w[2::3], dtype = _np.intc ), *e[3:] )
                i = j
    return _gen()

