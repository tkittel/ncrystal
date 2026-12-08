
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

from ._cliimpl import (
    cli_entry_point,
    create_ArgumentParser,
    infomsg,
    print,
    quiet_ctx,
)


def climod_metadata():
    return {
        'displaygroup': 'conv',
        'displayorder': 10,
        'descr': "Create NCMAT data based on CIF input."
    }

def parseArgs( progname, arglist, return_parser=False ):
    import textwrap
    helpw = 60
    descrw = helpw + 22
    descr=( textwrap.fill(
        """Script which can be used to generate NCMAT files from crystal
structures in local or remote CIF files. The script can optionally also compare
existing NCMAT files with online structures indicated in their comments.

It is essentially a command-line front-end for the functionality provided by the
NCrystal.cifutils Python module. Behind the scenes, CIF data is processed with
the spglib module (unless --refiner=none), which must be available on the
system. It can be either installed via PyPi ("python3 -mpip install spglib")
or conda ("conda install -c conda-forge spglib").""",descrw)+'\n\n'
            + textwrap.fill(
                """IMPORTANT NOTE: It is important to realise that while most
CIF files contain crystal structure information, most of them lack appropriate
information about atomic dynamics (i.e. atomic displacements, Uiso, Biso, mean
squared displacements, Debye temperature, phonon DOS, ...). Uiso (or Biso)
values in the CIF data are used, with the temperature at which they are valid
taken from the _diffrn_ambient_temperature (or else
_cell_measurement_temperature) field or their mmCIF names (averaging the values
of several experiments), or otherwise assumed to be 293K (likely wrong). The --uisotemp parameter can be used to specify this temperature
explicitly (it might of course require the user to perform a bit of detective
work to figure out the correct value). Atoms without Uiso (or Biso) values are
assigned a Debye temperature of 300K (the --fallbackdt flag can be used to
modify this value if desired). For more detailed options, one can either
manually edit the generated NCMAT data, or use the Python API (specifically
the CIFLoader class from the NCrystal.cifutils module) which offers more
options and flexibility than the present script.  """,descrw)+f"""\n\nExample invocations:

          $> {progname} myfile.cif
          $> {progname} myfile.cif --output=myfile.ncmat
          $> {progname} myfile.cif --output=stdout
          $> {progname} myfile.cif --uisotemp=25
          $> {progname} myfile.cif --fallbackdt=500
          $> {progname} mpid::127
          $> {progname} codid::9008460 --fallbackdt=412

""")

    import argparse
    from argparse import RawTextHelpFormatter

    parser = create_ArgumentParser( prog = progname,
                                    description=descr.strip()+'\n',
                                    usage=(f'{progname} CIFSRC [-o OUTPUT] [--fallbackdt VAL] [--uisotemp VAL]\n'
                                           +' '*(len(progname)+8)+'[<<other advanced options described below>>]'),
                                    formatter_class=RawTextHelpFormatter )
    def wrap(t):
        return textwrap.fill(t,width=helpw)

    #CIFSRC arg use nargs='?' if --valplots or --list-spacegroups detected, to
    #avoid spurious error:
    parser.add_argument('CIFSRC', type=str,nargs=('?' if any( a.startswith(('--val','--list-sp')) for a in arglist ) else 1 ),
                        help=wrap('CIF file to use as source. This can either be a path '
                                  'to a physical file, or an online database ID, specified '
                                  'using a syntax like "codid::1000055" or "mpid::127". Do not specify with --valplot.'))
    parser.add_argument('--output','-o',default=None,
                        help=wrap('Name of output NCMAT file (specify "stdout" to print to stdout). If not'
                                  ' supplied, a name will be automatically generated. Alternatively, this'
                                  ' can be used with --valplot to force output to a pdf file'))
    parser.add_argument("--fallbackdt",default=None,type=str,metavar='VALUE',
                        help=wrap( 'Debye temperature (kelvin, or with a unit like'
                                   ' "20C") of atoms without Uiso/Biso values'
                                   ' (default: 300K).' ))
    parser.add_argument("--debyetemp",default=None,type=str,
                        help=argparse.SUPPRESS)
    parser.add_argument("--uisotemp",default=None, type=str,metavar='VALUE',
                        help=wrap( 'Temperature (kelvin, or with a unit like "20C") associated with any atomic displacement (Uiso/Biso) values'
                                   ' in the input. Without this parameter, it is taken from the _diffrn_ambient_temperature'
                                   ' (or else _cell_measurement_temperature) CIF field or their mmCIF names, or otherwise'
                                   ' assumed to be 293K.' ))
    parser.add_argument('--quiet','-q',default=False,action='store_true',
                        help=wrap('Silence non-error output (automatic if --output=stdout).'))
    parser.add_argument('--noval',default=False,action='store_true',
                        help=wrap('Do not validate generated NCMAT data by trying to load it.'))
    parser.add_argument("--remap",metavar='COMP',default=[],type=str,action='append',
                        help=wrap('Redefine the composition of elements in the input CIF data, using'
                                  ' a syntax like the one in @ATOMDB sections of NCMAT files.'
                                  ' Examples: "H is D" and "B is 0.9 B10 0.1 B11". Colons can'
                                  ' be used in place of spaces if desired ("H:is:D").'))
    parser.add_argument("--atomdata",default=[],type=str,action='append',
                        help=wrap('Provide or override atom data of particular elements and isotopes, using'
                                  ' a syntax like the one in @ATOMDB sections of NCMAT files. '
                                  'Example: "Si 28.09u 4.1491fm 0.004b 0.171b". Colons can'
                                  ' be used in place of spaces if desired.'))
    parser.add_argument('--dynamics','-d',default=None,
                        help=argparse.SUPPRESS)
    parser.add_argument("--refiner",default='spglib',type=str,
                        help=wrap('Structure refiner verifying and refining the'
                                  ' structure: "spglib" (default) or "none"'
                                  ' (also "0", not recommended). Note that'
                                  ' CIF data in cfg-strings is not refined'
                                  ' by default (cf. cif.refiner).'))

    parser.add_argument('--nomerge',default=False,action='store_true',
                        help=wrap('Do not use same label for different non-equivalent positions of the same atom species.'))
    #(keep defaults in sync with NCCIFFactVars.cc):
    parser.add_argument("--tol-symprec",default=None,type=float,metavar='VALUE',
                        help=wrap('Tolerance for positions (in Aa, default'
                                  ' 0.01) when detecting symmetries and'
                                  ' merging sites.'))
    parser.add_argument("--tol-uij",default=None,type=float,metavar='VALUE',
                        help=wrap('Relative tolerance for Uiso values and'
                                  ' eigenvalues of anisotropic displacements'
                                  ' (default 0.001).'))
    parser.add_argument("--tol-occu",default=None,type=float,metavar='VALUE',
                        help=wrap('Relative tolerance for site occupancies'
                                  ' (default 0.001).'))
    parser.add_argument('--permissive',default=False,action='store_true',
                        help=wrap('Load some CIF data with inconsistent'
                                  ' information anyway (with warnings), e.g.'
                                  ' by discarding anisotropic displacements.'
                                  ' Use with care.'))
    parser.add_argument('--showcif',default=False,action='store_true',
                        help=wrap('Simply show the input CIF data (mostly useful with mpid:: or codid:: sources).'))
    parser.add_argument("--valplot",nargs='*',metavar="FILE",
                        help=wrap('List of existing NCMAT files which should be compared'
                                  ' to crystal structures directly taken from online DBs (thus hopefully verifying'
                                  ' that online DB references mentioned in comments in those files are'
                                  ' actually compatible). This will launch interactive matplotlib plots, unless'
                                  ' the --output option is used to request pdf output (either as -opdf or '
                                  '-osomename.pdf, where the former will autogenerate a suitable name for the output PDF file'))

    parser.add_argument("--block",default=None,type=str,metavar='NAME',
                        help=wrap('Name of the data block with the crystal structure (without "data_", e.g. "si" for data_si), needed if the file has several.'))
    parser.add_argument("--spacegroup",default=None,type=str,
                        help=wrap('Override the space group (setting like "70:1", H-M symbol like "F d d d:1", or Hall symbol like "-F 2 2 2", optionally prefixed with "HM:" or "Hall:", and with the origin shift of a tabulated Hall symbol after "@", like "P 62 2 @ 0 0 4" for "P 62 2 (0 0 4)"), disregarding the symmetry information in the file.'))
    parser.add_argument('--via-ase',default=False,action='store_true',
                        help=wrap('Load input file via ASE (this can be useful to support non-CIF input files).'))
    parser.add_argument('--list-spacegroups',default=False,action='store_true',
                        help=wrap('List the space group settings with their H-M and Hall symbols and exit. Settings (e.g. "146:r") can be provided to --spacegroup.'))


    if return_parser:
        return parser

    args = parser.parse_args(arglist)
    args.remap = [ c.replace(':',' ') for c in args.remap ]
    args.atomdata = [ c.replace(':',' ') for c in args.atomdata ]
    if args.dynamics:
        parser.error('The --dynamics option is no longer supported (use the'
                     ' transfer_dyninfo_objects method of the NCMATComposer'
                     ' class from the NCrystal.ncmat Python module instead)')
    if args.debyetemp is not None:
        if args.fallbackdt is not None:
            parser.error('Conflicting options --debyetemp and --fallbackdt')
        from ._common import warn
        warn( 'The --debyetemp option is deprecated (use --fallbackdt'
              ' instead)' )
        args.fallbackdt = args.debyetemp

    if (args.via_ase or args.showcif) and args.valplot:
        parser.error('Conflicting options')
    return args

def create_argparser_for_sphinx( progname ):
    return parseArgs(progname,[],return_parser=True)


@cli_entry_point
def main( progname, arglist ):
    args = parseArgs( progname, arglist )
    if args.list_spacegroups:
        from .cifutils import spacegroup_settings
        rows = spacegroup_settings()
        w1, w2 = ( max( len( r[i] ) for r in rows ) for i in ( 0, 1 ) )
        print( f'{"Setting".ljust(w1)}  {"H-M symbol".ljust(w2)}  Hall symbol' )
        for s, hm, hall in rows:
            print( f'{s.ljust(w1)}  {hm.ljust(w2)}  {hall}' )
        print()
        print( 'NOTE: Settings (e.g. "146:r") can be provided to --spacegroup.' )
        return
    do_quiet = ( args.quiet or args.output == 'stdout' or args.showcif )
    with quiet_ctx( do_quiet ):
        out = _main_impl( args, do_quiet )
    if out is not None:
        print( out, end = '' )

def _main_impl( args, do_quiet ):
    #Returns the data to print on stdout (or None):

    import pathlib

    from . import _common as nc_common
    from . import _ncmatimpl as nc_ncmatimpl
    from . import _spglibrefine as nc_spglibrefine
    from . import cifutils as nc_cifutils
    from ._cifloadimpl import cifsrc_via_ase

    #Trigger spglib import error already here (and with nicer SystemExit):
    if not args.showcif:
        nc_spglibrefine._import_for_refiner( args.refiner, sysexit = True )

    if args.via_ase:
        nc_ncmatimpl._import_ase( sysexit = True )

    if args.valplot:
        _unit_test = nc_common.ncgetenv_bool('CIF2NCMAT_UNITTEST_NOPLOT')
        pdf_target = None
        if args.output and args.output.lower().endswith('pdf'):
            if args.output.lower() in ('pdf','.pdf'):
                #auto-detect name:
                if len(args.valplot)==1:
                    pdf_target = pathlib.Path(args.valplot[0]).name + '.pdf'
            elif args.output.endswith('.pdf'):
                pdf_target = args.output
            if not pdf_target:
                pdf_target = 'ncrystal_onlinedb_validate.pdf'
            assert len(pdf_target)>4 and pdf_target.endswith('.pdf')
        if _unit_test:
            print( 'UNITTEST: Would invoke nc_cifutils.produce_validation_plots with pdf_target=',pdf_target )
            return
        nc_cifutils.produce_validation_plots( args.valplot,
                                              verbose_lbls = False,
                                              pdf_target = pdf_target )
        return
    assert len(args.CIFSRC)==1
    cifsrc = nc_cifutils.CIFSource( args.CIFSRC[0], allow_fail = True )
    if cifsrc.invalid:
        raise SystemExit('Failed to load input')
    if args.showcif:
        if args.via_ase:
            cifsrc = cifsrc_via_ase( cifsrc, quiet = do_quiet )
        return cifsrc.load_data( quiet = do_quiet )

    with nc_cifutils.CIFLoader( cifsrc, quiet = do_quiet,
                                via_ase = args.via_ase,
                                permissive = args.permissive,
                                refiner = args.refiner,
                                nomerge = args.nomerge,
                                tol_symprec = args.tol_symprec,
                                tol_uij = args.tol_uij,
                                tol_occu = args.tol_occu,
                                spacegroup = args.spacegroup,
                                block = args.block,
                                remap = args.remap,
                                uisotemp = args.uisotemp,
                                fallbackdt = args.fallbackdt,
                                atomdata = args.atomdata ) as loader:
        r = loader._ncmatfile()
    out = r['text']
    fn = args.output or r['filename']

    if not args.noval:
        infomsg("Verifying that resulting ncmat data can be loaded")
        from .core import directMultiCreate
        directMultiCreate(out,'vdoslux=0;dcutoff=0.2')

    if fn=='stdout':
        return out
    infomsg(f"Writing {fn}")
    nc_common.write_text(fn,out)
