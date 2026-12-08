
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

"""Utilities for converting local or online CIF data to NCMAT data.

Two utility classes (CIFSource and CIFLoader) are included, and along with the
NCMATComposer they are used to implement the related cmd-line scripts (in
particular ncrystal_cif2ncmat), but they can of course also be used directly via
the Python API below by expert users.

"""

__all__ = [
    'CIFLoader',
    'CIFSource',
    'produce_validation_plot',
    'produce_validation_plots',
    'spacegroup_settings',
]

from . import _common as _nc_common
from . import core as _nc_core
from ._cifloadimpl import (
    cifsrc_via_ase,
    composer_state,
    load_crystal,
    load_options,
    loader_fields,
)
from ._cifsrcimpl import _cod_get_cifdata, _mp_get_cifdata


class CIFSource:

    """
    Generalised CIF source, either in the form of text data, a file path, a
    database ID (in the form of a string like "codid::9008460" or "mpid::87)",
    for either the Crystallography Open Database
    (https://www.crystallography.net/cod/) or the Materials Project
    (https://www.materialsproject.org/), an existing CIFSource object, or any
    object like CIFLoader which has a cifsrc property which is a CIFSource
    object.
    """

    def __init__( self, data, *, allow_fail = False, name = None ):
        """Initialise from data in various formats (see class
        description). Unless allow_fail=True, an unrecognised input format will
        result in an NCBadInput exception being thrown. If allow_fail=True the
        .invalid property can be used to check if the loading failed.

        The name argument can be used to assign a name to otherwise anonymous
        text data. It can also be used to override the name.

        """
        self.__codid = None
        self.__mpid = None
        self.__fp = None
        self.__textdata = None
        self.__name_override = name

        def check_status():
            if ( not allow_fail ) and self.invalid:
                raise _nc_core.NCBadInput('Could not detect CIF source type')

        #Check if data is CIFSource object or has one as a .cifsrc property (e.g. CIFLoader)
        o = getattr( data, 'cifsrc', None ) or data
        if isinstance(o,CIFSource):
            self.__codid = o.__codid
            self.__mpid = o.__mpid
            self.__fp = o.__fp
            self.__textdata = o.__textdata
            self.__name_override = o.__name_override
            return
        def _setfp( pth ):
            pth = pth.decode() if hasattr(pth,'decode') else pth
            self.__fp = _nc_common._lookup_existing_file( pth )
            if self.__fp is None:
                #Try to look up via NCrystal's TextData infrastructure:
                from .core import NCFileNotFound, createTextData
                try:
                    td = createTextData(pth)
                    tdname = td.dataSourceName
                except NCFileNotFound:
                    td = None
                    tdname = None
                if td is not None:
                    self.__textdata = td.rawData
                    if tdname and not self.__name_override:
                        self.__name_override = tdname
                    self.__fp = None
            if not allow_fail and self.__fp is None:
                raise _nc_core.NCBadInput('Could not detect CIF source type'
                                          ' (tried to load from path, but'
                                          f' could not locate "{pth}")')

        if hasattr(data,'__fspath__'):
            _setfp(data)
            check_status()
            return
        if hasattr( data, 'startswith' ):
            str_to_sb = ( lambda s : s ) if not hasattr(data,'decode') else ( lambda s : s.encode() )

            if data.startswith(str_to_sb('codid::')) and data[7:].isdigit():
                self.__codid = int(data[7:])
                if not self.__codid:
                    raise _nc_core.NCBadInput('Invalid COD ID: 0')
                check_status()
                return
            if data.startswith(str_to_sb('mpid::')) and data[6:].isdigit():
                self.__mpid = int(data[6:])
                if not self.__mpid:
                    raise _nc_core.NCBadInput('Invalid Materials Project ID: 0')
                check_status()
                return
        if isinstance( data, str ):
            if '\n' in data.strip():
                self.__textdata = data
            else:
                _setfp(data)
            check_status()
            return
        if isinstance( data, bytes ):
            if b'\n' in data.strip():
                self.__textdata = data.decode()
            else:
                _setfp(data)
            check_status()
            return
        check_status()

    @property
    def invalid( self ):
        """Check if instance is invalid (only possible if constructed with
        allow_fail=True). """
        return all(e is None for e in (self.__codid,self.__mpid,
                                       self.__fp,self.__textdata))

    @property
    def codid( self ):
        """
        None or a database ID (integer) for the Crystallography Open Database
        (https://www.crystallography.net/cod/).
        """
        return self.__codid

    @property
    def mpid( self ):
        """
        None or a database ID (integer) for the Materials Project
        (https://www.materialsproject.org/).
        """
        return self.__mpid

    @property
    def textdata( self ):
        """
        None or a string containing raw CIF data.
        """
        return self.__textdata

    @property
    def name( self ):
        """A short string describing the data. This might be a file name
        (without directory part), or a special string like 'mpid::xyz'
        'codid::xyz'. Returns None if no name is available.
        """
        if self.__name_override:
            return self.__name_override
        if self.__mpid:
            return f'mpid::{self.__mpid}'
        if self.__codid:
            return f'codid::{self.__codid}'
        if self.__fp:
            return self.__fp.name

    @property
    def filepath( self ):
        """
        None or a pathlib.Path to an on-disk CIF file.
        """
        return self.__fp

    @property
    def is_remote( self):
        """True if either .codid or .mpid is not None"""
        return any( ( e is not None ) for e in (self.__codid,self.__mpid) )

    def load_data( self, quiet = False, mp_apikey = None ):
        """Try to load the data and return it as a string. Depending on the
        source, this might result in reading a file or querying an online
        database. In case the data is defined via a materials project ID (mpid),
        a materials project API key must be provided either via the mp_apikey
        parameter, or in the MATERIALSPROJECT_USER_API_KEY environment variable.
        """
        if self.invalid:
            raise _nc_core.NCBadInput( 'Can not load_data'
                                       ' from invalid CIF source' )
        if self.__textdata is not None:
            return self.__textdata
        if self.__fp is not None:
            if not quiet:
                _nc_common.infomsg(f"Loading data from file {self.__fp.name}")
            return self.__fp.read_text()
        if self.__mpid is not None:
            return _mp_get_cifdata( self.__mpid, quiet = quiet, apikey = mp_apikey )
        assert self.__codid
        return _cod_get_cifdata( self.__codid, quiet = quiet )

class CIFLoader:

    """Class which is used to load and analyse CIF data, primarily so it can be
    used to transfer the crystal structure into an NCMATComposer object, with
    the intention of producing NCMAT data and new materials for usage with
    NCrystal.

    Behind the scenes the class uses the third-party project spglib to
    process the symmetries within the CIF data (unless refiner="none").

    The perhaps biggest issue to understand when basing NCrystal materials on
    CIF data, is that usually CIF data does not contain any or only incomplete
    information about the dynamics of the atoms. Thus, for a complete
    description of a high-quality material, one might want to pair up the usage
    of a CIFLoader, with a PhononDOSAnalyser from the NCrystal.vdos
    module.

    However, some CIF data contain information about atomic displacements
    (either "Uiso" or the anisotropic equivalent), which NCrystal is able to
    convert into a Debye temperature in order to provide a temperature-dependent
    model of dynamics and atomic displacement. However, such "Uiso" information
    is only useful if one knows at which temperature it was obtained. By default
    this is taken from the _diffrn_ambient_temperature (or else
    _cell_measurement_temperature) field of the CIF data, or their mmCIF names
    _diffrn.ambient_temp and _cell_measurement.temp, whose values for several
    experiments are averaged (with a warning if they differ by more than 5%,
    and an error beyond 30% unless permissive=True). It is otherwise assumed to
    be 293K (with a warning). The uisotemp parameter of the
    CIFLoader can be used to specify the temperature explicitly instead.

    A CIFLoader can be used in a with-block, at the end of which it releases
    its resources and can no longer be used.

    TODO: Add link here to online tutorial once it is ready.

    """

    def __init__( self, cifsrc, quiet = False, *args, permissive = False,
                  spacegroup = None, refiner = 'spglib', tol_symprec = None,
                  tol_uij = None, tol_occu = None, nomerge = False,
                  remap = None, uisotemp = None, fallbackdt = None,
                  atomdata = None, via_ase = False, block = None,
                  **kwargs ):
        """Load the crystal from cifsrc, which can either be a CIFSource
        object, or any sort of data which can be used to initialise a
        CIFSource object (cf. the CIFSource class documentation). If
        via_ase=True, the data is first converted to CIF data with the ASE
        module (this can be useful to support non-CIF input).

        If quiet=True, no informative messages will be emitted.

        CIF data with several crystal structures (each in its own data block,
        e.g. the phases of a powder diffraction report) needs the block
        parameter: the name of the data block to use (without "data_", e.g.
        "si" for data_si, case-insensitive).

        Macromolecular (mmCIF) data, with sites given in Cartesian
        coordinates, is supported if no atoms are missing: no atoms with
        occupancy 0, all waters with two H or D, and the standard amino acids
        with at least their H or D bound to carbon and one on the backbone
        nitrogen (other residue types are not checked, with a warning). Sites are labelled like
        "A:DOD57:D1" (chain, residue, atom and any alternative location). The
        disordered (bulk) solvent of the crystal is always missing, and
        anisotropic displacements are ignored (both with a warning).

        The structure is verified and refined with the structure refiner
        given by refiner: "spglib" (the default, using the third-party spglib
        module), or "none" (also "0") for no refinement. It is strongly
        recommended to not disable this refinement, as it is needed to ensure
        correctness and consistency of the resulting material.

        The spacegroup parameter replaces the symmetry information of the CIF
        data (listed operations and symbols) with a setting like "70:1", a
        Hermann-Mauguin symbol (e.g. "F d d d:1" or "Fddd") or a Hall symbol
        (e.g. "-F 2 2 2", with the origin shift of a tabulated Hall symbol
        after "@", like "P 62 2 @ 0 0 4" for "P 62 2 (0 0 4)"). Symbols which mean different settings as
        Hermann-Mauguin and as Hall symbols (e.g. "P 2") are an error unless
        prefixed with "HM:" or "Hall:". This can for instance select a
        particular setting when the CIF data does not list its symmetry
        operations, and its space group symbol fits several settings (e.g.
        "F d d d" for origin choices "F d d d:1" and "F d d d:2", which is an
        error otherwise, unless _space_group.IT_coordinate_system_code in the
        CIF data fits only one of them, which is then used with a warning). It
        might require some investigation of course to
        determine which one is right. The settings and their symbols are
        listed by the spacegroup_settings function of this module (and by
        ncrystal_cif2ncmat --list-spacegroups).

        Setting nomerge=True will prevent usage of the same NCMAT label for
        multiple lists of equivalent atomic positions. However, note that this
        might affect the symmetry and space group of the structure, and is in
        general not recommended.

        Tolerances: CIF data might give symmetry equivalent sites separately
        (e.g. with space group P1), in which case the symmetry is detected by
        the refiner. Sites are then only considered equivalent if their
        positions (within tol_symprec, in Aa) as well as their compositions,
        occupancies (within the relative tolerance tol_occu), Uiso values and
        the eigenvalues of their anisotropic displacement tensors (both within
        the relative tolerance tol_uij) agree. Additionally, sites of the same
        composition, with occupancies and Uiso values agreeing within the
        tolerances, are given the same NCMAT label (unless nomerge=True). The
        defaults are tol_symprec=0.01 (Aa) and tol_uij=tol_occu=0.001.
        Occupancies (also totals at shared positions) above 1 by at most
        tol_occu, or by at most tol_occu plus 4 times their uncertainty
        (including rounding) while at most 1.1, are taken as 1. In permissive
        mode, larger ones up to 1.5 are taken as 1 with a warning. Sites with
        a tensor use its Ueq, and a Uiso given as well is only checked: their
        relative difference may be up to 5% plus 4 times their combined
        uncertainty (including rounding), and up to 15% (30% in permissive
        mode) plus 4 times the uncertainty with a warning. The maximum of
        tol_uij and tol_occu is 0.05.

        CIF data with inconsistent information (e.g. symmetry operations not
        matching the space group symbol, a setting code in
        _space_group.IT_coordinate_system_code not matching the setting found
        from the symmetry operations or symbols, anisotropic displacements of
        equivalent sites which are not each other's symmetry images, or split
        sites, i.e. copies of an atom closer than 0.5Aa) is rejected. With
        permissive=True, some such data is loaded anyway, with warnings, if
        the information needed can be recovered (e.g. by discarding
        anisotropic displacements, or by expanding the sites with listed
        symmetry operations of a non-standard setting into space group P 1).
        Use this with care.

        The remap parameter can be used to remap elements and isotopes found
        in the CIF data to any desired composition, with items like "H is 0.95
        D 0.05 H" (in a list, or separated by "@" in a single string).

        Any Uiso/biso values of the CIF data are associated with the
        temperature uisotemp if given (kelvin, or a string with a unit like
        "20C"), and otherwise with the temperature fields of the CIF data, or
        with 293K (with a warning). Inconsistent or invalid temperature fields
        in the CIF data are errors, unless permissive=True. Atoms without
        Uiso/biso values are given the Debye temperature fallbackdt (300K by
        default).

        The atomdata parameter provides atom data lines (in a list, or
        separated by "@" in a single string) like "Si 28.09u 4.1491fm 0.004b
        0.171b", which are placed at the start of the @ATOMDB section of the
        NCMAT data.

        Data from the materialsproject.org requires an API key, provided in
        the environment variable MATERIALSPROJECT_USER_API_KEY.

        The parameters override_spacegroup, uiso_temperature, merge_equiv,
        refine_with_spglib and fallback_debye_temp are deprecated aliases of
        spacegroup, uisotemp, nomerge (negated), refiner and fallbackdt (an
        error if combined with them).
        """
        if args:
            #Deprecated positional parameters after quiet:
            oldnames = ( 'mp_apikey', 'refine_with_spglib', 'merge_equiv',
                         'override_spacegroup' )
            if len( args ) > len( oldnames ):
                raise TypeError( 'CIFLoader got too many positional'
                                 ' arguments' )
            kwargs = dict( kwargs )
            for k, v in zip( oldnames, args ):
                if k in kwargs:
                    raise TypeError( 'CIFLoader got multiple values for'
                                     f' argument \'{k}\'' )
                kwargs[k] = v
        o = _decode_loader_kwargs( kwargs, {
            'permissive': permissive, 'spacegroup': spacegroup,
            'refiner': refiner, 'tol_symprec': tol_symprec,
            'tol_uij': tol_uij, 'tol_occu': tol_occu, 'nomerge': nomerge,
            'remap': remap, 'uisotemp': uisotemp, 'fallbackdt': fallbackdt,
            'atomdata': atomdata, 'block': block } )
        from ._spglibrefine import _import_for_refiner
        _import_for_refiner( o['refiner'] )
        warnings, warnfct = _nc_common._recording_warnfct( quiet )
        if not isinstance( cifsrc, CIFSource ):
            cifsrc = CIFSource( cifsrc )
        if via_ase:
            from ._ncmatimpl import _import_ase
            _import_ase()
            cifsrc = cifsrc_via_ase( cifsrc, quiet = quiet )
        cifdata = cifsrc.load_data( quiet = quiet )
        handle, loadwarnings = load_crystal( cifsrc, cifdata,
                                             options = load_options( **o ),
                                             quiet = quiet )
        for w in loadwarnings:
            warnfct( w )
        self.__s = _LoaderState( cifsrc, handle, tuple( warnings ) )

    def __enter__( self ):
        _nc_common.check_not_exited( self.__s )
        return self

    def __exit__( self, *exc ):
        s, self.__s = self.__s, _nc_common.ExitedState( 'CIFLoader' )
        _nc_common.check_not_exited( s )
        s.handle.release()

    def __query( self, key ):
        from .misc import evaluate_query
        return evaluate_query( [ 'cif', key, self.__s.handle.hid() ] )

    def _ncmatfile( self ):
        #Result of the ["cif","ncmatfile",ID] query (NCMAT text and suggested
        #file name):
        return self.__query( 'ncmatfile' )

    def _crystal( self ):
        #Result of the ["cif","crystal",ID] query (cached, also for tests):
        s = self.__s
        if s.crystal is None:
            s.crystal = self.__query( 'crystal' )
        return s.crystal

    def __field( self, key ):
        s = self.__s
        if s.fields is None:
            s.fields = loader_fields( self._crystal() )
        return s.fields[key]

    @property
    def cifsrc( self ):
        """The CIFSource object on which everything is based."""
        return self.__s.cifsrc

    @property
    def actual_codid( self ):
        """None or the database ID of the Crystallography Open Database. This
        might be present even if .cifsrc.codid is None, since the CIF data might
        have been downloaded manually, but provide the ID in its metadata."""
        return self.__field( 'actual_codid' )

    @property
    def actual_mpid( self ):
        """None or the database ID of the Material Project. This might be
        present even if .cifsrc.mpid is None, since the CIF data might have
        been downloaded manually, but provide the ID in its metadata.
        """
        return self.__field( 'actual_mpid' )

    @property
    def raw_cif_chemformula( self ):
        """The chemical formula encoded in the CIF data (usually in the
        _chemical_formula_sum field) as a string."""
        return self.__field( 'cif_chemformula' )

    @property
    def sites( self ):
        """A tuple of the crystallographic sites of the structure, one per
        orbit of the space group (in the setting of the final unit cell). The
        format of each site is a dictionary similar to:
               {'cif_labels': ('Al',),
                'composition': ((1.0, 'Al'),),
                'occupancy': 1.0,
                'position': (0.0, 0.0, 0.0),
                'multiplicity': 4,
                'uiso': 0.0123,
                'aniso': {'u11': 0.0123, 'u22': 0.0123, 'u33': 0.0123,
                          'u12': 0.0, 'u13': 0.0, 'u23': 0.0}}

        Here 'aniso' is either None or the anisotropic displacement tensor in
        the CIF convention (relative to the normalised reciprocal axes) of the
        final unit cell, 'uiso' its Ueq or else the Uiso value of the CIF
        data (equal for all sites given the same NCMAT label), and the
        'cif_labels' those of the CIF sites corresponding to the site.
        """
        return self.__field( 'sites' )

    @property
    def cellsg( self ):
        """
        Get information about unit cell parameters and space group, as a
        dictionary with a format like:

           {'a': 4.0496, 'b': 4.0496,'c': 4.0496,
            'alpha': 90,'beta': 90,'gamma': 90,
            'spacegroup': {'hm': 'Fm-3m', 'number': 225} }

        """
        return self.__field( 'cellsg' )

    @property
    def extracted_description( self ):
        """
        Description of the material based on the meta-data found in the CIF
        data. Returned as a list of strings.
        """
        return self.__field( 'cifdescr' )

    @property
    def warnings( self ):
        """
        List of warnings emitted during processing of the CIF data, as a
        sequence of tuples of two strings: (warning_message, warning_category).
        """
        return self.__s.warnlist

    def create_ncmat( self, **kwargs ):
        """Return NCMAT data of the crystal. The NCMAT data is the same as
        produced by ncrystal_cif2ncmat and by cfg-strings with CIF data (with
        the same options, noting that cfg-strings have cif.refiner=none as
        default, while the refiner parameter of CIFLoader and the --refiner
        option of ncrystal_cif2ncmat have "spglib")."""
        _check_composer_kwargs( kwargs, 'create_ncmat' )
        return self._ncmatfile()['text']

    def create_ncmat_composer( self, **kwargs ):
        """Setup and return an NCMATComposer object of the crystal, for
        instance to modify the material further. Its create_ncmat() method
        gives the same NCMAT data as the create_ncmat() method of the
        CIFLoader (until the NCMATComposer is modified)."""
        _check_composer_kwargs( kwargs, 'create_ncmat_composer' )
        from .ncmat import NCMATComposer
        return NCMATComposer( composer_state( self.__query( 'composerstate' ) ),
                              fmt = '__internal_state__' )

class _LoaderState:
    #State of a CIFLoader (replaced at the end of its with-block):
    __slots__ = ( 'cifsrc', 'crystal', 'fields', 'handle', 'warnlist' )

    def __init__( self, cifsrc, handle, warnlist ):
        self.cifsrc = cifsrc
        self.handle = handle
        self.warnlist = warnlist
        self.crystal = None
        self.fields = None

_deprecated_loader_names = { 'override_spacegroup': 'spacegroup',
                             'uiso_temperature': 'uisotemp',
                             'merge_equiv': 'nomerge',
                             'refine_with_spglib': 'refiner',
                             'fallback_debye_temp': 'fallbackdt' }

_loader_defaults = { 'spacegroup': None, 'uisotemp': None, 'nomerge': False,
                     'refiner': 'spglib', 'fallbackdt': None }

def _decode_loader_kwargs( kwargs, values ):
    #The values (dict) of the CIFLoader parameters, with the deprecated ones
    #in kwargs applied:
    res = dict( values )
    for k, v in kwargs.items():
        if k == 'mp_apikey' and v is None:
            continue
        if k == 'mp_apikey':
            raise _nc_core.NCBadInput( 'The mp_apikey parameter of CIFLoader'
                                       ' is no longer supported (provide the'
                                       ' key in the environment variable'
                                       ' MATERIALSPROJECT_USER_API_KEY'
                                       ' instead)' )
        n = _deprecated_loader_names.get( k )
        if n is None:
            raise TypeError( 'CIFLoader got an unexpected keyword argument'
                             f' \'{k}\'' )
        if res[n] != _loader_defaults[n]:
            raise _nc_core.NCBadInput( f'Do not specify both {k} and {n}' )
        _nc_common.warn_deprecated( f'The {k} parameter of CIFLoader is'
                                    f' deprecated (use {n} instead)',
                                    stacklevel = 4 )
        if k == 'merge_equiv':
            v = not v
        elif k == 'refine_with_spglib':
            v = 'spglib' if v else 'none'
        res[n] = v
    return res

_moved_composer_kwargs = { 'remap': 'remap',
                           'fallback_debye_temp': 'fallbackdt',
                           'uiso_temperature': 'uisotemp' }

def _check_composer_kwargs( kwargs, fctname ):
    #Errors for unsupported parameters of create_ncmat and
    #create_ncmat_composer (quiet is ignored):
    for k in kwargs:
        if k == 'quiet':
            _nc_common.warn_deprecated( f'The quiet parameter of {fctname}'
                                        ' is deprecated (it has no effect)',
                                        stacklevel = 4 )
        elif k in _moved_composer_kwargs:
            n = _moved_composer_kwargs[k]
            raise _nc_core.NCBadInput( f'The {k} parameter of {fctname} is no'
                                       ' longer supported (provide it as the'
                                       f' {n} parameter of CIFLoader instead)' )
        elif k in ( 'skip_dyninfo', 'top_comments', 'no_formula_check' ):
            raise _nc_core.NCBadInput( f'The {k} parameter of {fctname} is no'
                                       ' longer supported' )
        else:
            raise TypeError( f'{fctname} got an unexpected keyword argument'
                             f' \'{k}\'' )

def spacegroup_settings():
    """All tabulated space group settings, in table order, as tuples (setting,
    hm, hall) of the setting name (e.g. "227:2"), its Hermann-Mauguin symbol
    (e.g. "F d -3 m:2") and its Hall symbol (e.g. "-F 4vw 2vw 3"). Each of
    them selects the setting as the spacegroup parameter of CIFLoader, as do
    other forms of the Hermann-Mauguin symbols (e.g. "Fd-3m:2", or "P21/c" for
    "P 1 21/c 1"), except that symbols which mean different settings as
    Hermann-Mauguin and as Hall symbols (e.g. the Hall symbol "P 2") must then
    be prefixed with "HM:" or "Hall:"."""
    from .misc import evaluate_query as q
    res = []
    for n in range( 1, 231 ):
        for s in q( [ 'sgsym', 'fromnumber', str( n ) ] ):
            i = q( [ 'sgsym', 'info', 'strict', s ] )
            res.append( ( s, i['hm'], i['hall'] ) )
    return res

def produce_validation_plots( files, verbose_lbls = True, pdf_target = None,
                              **plot_kwargs ):
    """Function which can produce several of the validation plots resulting
    from usage of the produce_validation_plot(..) function, and possibly even
    embed them in a PDF file. Any plot_kwargs will be passed along to the
    produce_validation_plot(..) function.
    """
    from .plot import _import_matplotlib_pdfpages, _import_matplotlib_plt

    if pdf_target:
        pdfpages = _import_matplotlib_pdfpages()
        the_real_pdfpages = ( pdfpages.the_real_inspected_object
                              if hasattr(pdfpages,'the_real_inspected_object')
                              else None )
        already_pdfpages = isinstance(pdf_target,the_real_pdfpages) if the_real_pdfpages else False
        pdf = pdf_target if already_pdfpages else pdfpages(pdf_target)
        assert pdf
    else:
        pdf, already_pdfpages = None, False

    if pdf:
        plt = _import_matplotlib_plt()
    for f in files:
        produce_validation_plot( f, verbose_lbls = verbose_lbls, do_show = not pdf,
                                 line_width_scale = 0.5, **plot_kwargs )
        if pdf:
            pdf.savefig()
            plt.close()

    if pdf and not already_pdfpages:
        pdf.close()
        _nc_common.infomsg(f"Created {pdf_target}")

def produce_validation_plot( data_or_file, verbose_lbls = True, line_width_scale = 1,
                             quiet = False, xlabel = None, legend_args = None, do_newfig = True,
                             do_show = True, do_legend = True, do_grid=True, do_tight_layout=True ):

    """Function which can produce validation plots for NCMAT data defining
    crystalline materials like the ones on
    https://github.com/mctools/ncrystal/wiki/Data-library. The plot will compare
    the powder Bragg diffraction cross section curve of the NCMAT file, with
    those obtained by replacing the crystal structure with a crystal structure
    loaded directly from online database entries that might be mentioned in the
    comments of the NCMAT data. This makes it easy to verify that the crystal
    structure is still compatible (or not) with those crystal structures
    mentioned in the comments.

    Currently two online databases are supported, with recognised URLs in a
    format like either of the following:

       https://www.crystallography.net/cod/9008460.html
       https://www.materialsproject.org/materials/mp-87

    """

    def lookupAndProduce( cifsrc, *,dynamics, remap):
        cifloader = CIFLoader( cifsrc, quiet = quiet, remap = remap )
        #(dynamics of all atoms replaced here):
        ncmat = cifloader.create_ncmat_composer()
        ncmat.transfer_dyninfo_objects( dynamics, strict = True )
        return ncmat.create_ncmat()

    from .plot import _import_matplotlib_plt
    plt = _import_matplotlib_plt()
    if do_newfig:
        plt.subplots()

    def multcreate( data ):
        return _nc_core.directMultiCreate(data,cfg_params='comp=bragg')
    _file = None
    fn = None
    if hasattr( data_or_file, '__fspath__' ):
        pass
    elif isinstance( data_or_file, _nc_core.TextData ):
        mc = multcreate( data_or_file )
        contentiterable = data_or_file
        fn = data_or_file.dataSourceName
    elif isinstance(data_or_file, (bytes, str)):
        _ = data_or_file.decode() if isinstance( data_or_file, bytes ) else data_or_file
        if '\n' in _ or _.startswith('NCMAT'):
            contentiterable = _.splitlines()
            mc = multcreate(_)
            fn = 'Anonymous NCMAT data'
    if not fn:
        fn = data_or_file
        contentiterable = _nc_core.createTextData(data_or_file)
        mc = multcreate(contentiterable)

    if hasattr(fn,'__fspath__'):
        import pathlib
        fn = pathlib.Path(fn).name
    elif '/' in fn:
        fn = fn.split('/')[-1]
    if not quiet:
        _nc_common.infomsg(f'Attempting to validate {fn}')

    if not mc.info.isCrystalline():
        if not quiet:
            _nc_common.infomsg(f"Ignoring non-crystalline material {fn}")
        return

    def _extractID(s,pattern):
        if pattern not in s:
            return None
        ll=s.split(pattern)[1:]
        while ll:
            e,ll = ll[0],ll[1:]
            d=''
            while e and e[0].isdigit():
                d+=e[0]
                e=e[1:]
            if d and int(d)>0:
                yield int(d)

    import re as _re
    _re_atomdbspecs = _re.compile(r"\[ *with ([a-zA-Z ]+)->([ a-zA-Z0-9+-\.]+) *\]")
    def _extractAtomDBSpec(s):
        #Look for remapping specs like "[with H->D]" and return in @ATOMDB format
        #(i.e. "H is D").
        if '->' not in s:
            return
        m = _re_atomdbspecs.search(s)
        return ' '.join('{} is {}'.format(*m.groups()).split()) if m else None

    ids = []
    for ll in contentiterable:
        atomdb = _extractAtomDBSpec(ll)
        for e in _extractID(ll,'materialsproject.org/materials/mp-'):
            ids.append( {'dbtype': 'mp','entryid': e,'atomdb': atomdb})
        for e in _extractID(ll,'crystallography.net/cod/'):
            ids.append( {'dbtype': 'cod','entryid': e,'atomdb': atomdb})

    #order-preserving remove duplicates:
    _seen = set()
    newids=[]
    for d in ids:
        key = tuple(sorted((k,v) for k,v in d.items()))
        if key in _seen:
            continue
        newids.append(d)
        _seen.add(key)
    ids = newids

    def _atomdb_to_remap( atomdb):
        _atomdb = [ ' '.join(e.strip().split())
                    for e in (atomdb or '').replace(':',' ').split('@') ]
        _atomdb = [ e for e in _atomdb if e ]
        ll = []
        for c in _atomdb:
            p=c.replace(':',' ').split()
            if not len(p)>=3 or p[1]!='is':
                raise _nc_core.NCBadInput(f'invalid atomdb remap syntax in "{c}"')
            ll.append( (p[0],' '.join(p[2:]) ) )
        return ll

    dynamics = mc.info
    cmps = [ (fn, mc ) ]
    for _ in ids:
        dbname = _['dbtype']
        entryid = _['entryid']
        atomdb = _['atomdb']
        lpargs={'remap': _atomdb_to_remap(atomdb),'dynamics': dynamics}
        if dbname=='mp':
            lpargs['cifsrc']=f'mpid::{int(entryid)}'
        else:
            assert dbname=='cod'
            lpargs['cifsrc']=f'codid::{int(entryid)}'
        out = lookupAndProduce( **lpargs )
        lbl=f'{dbname}-{entryid}'
        if atomdb:
            lbl = f'{lbl} with replacement "{atomdb}"'
        cmps.append( ( lbl, multcreate(out) ) )
    from .constants import ekin2wl
    wlmax = max(1.05*ekin2wl(mc.scatter.domain()[0]) for _,mc in cmps)
    from ._numpy import _np_linspace
    wls = _np_linspace(0.001,wlmax,10000)
    if len(cmps)<=1:
        _nc_common.warn(f"No online DB IDs found in {fn}")
        return

    sgno_all = set()
    natoms_all = set()

    col_ordered = [_nc_common._palette_Few.get(k,k) for k in
                   ('black',
                    'blue',
                    'orange',
                    'green',
                    'red',
                    'brown',
                    'purple',
                    'yellow',
                    'pink',
                    'gray')]

    def fix_lbl_for_plt(lbl):
        return lbl.replace('_',"$"+'\\'+"mathrm{\\_}$")

    for i,(lbl,mc) in enumerate(cmps):
        lbl = str(lbl)
        if '/' in lbl:
            lbl=lbl.split('/')[-1]
        elif lbl.startswith('mp-'):
            lbl = 'Materials Project entry '+lbl[3:]
        elif lbl.startswith('cod-'):
            lbl = 'Crystallography Open Database entry '+lbl[4:]
        lw=4 if i>0 else 2
        lw *= line_width_scale

        si = mc.info.structure_info if mc.info.hasStructureInfo() else None
        if not quiet:
            _nc_common.infomsg(f'Structure[{lbl}]: {si}')
        if si and verbose_lbls:
            sgno=si.get('spacegroup',None)
            lbl += ( f' (SG-{sgno or "unspecified"},'
                     f' {si["n_atoms_average"]:g} atoms/cell,'
                     f' Vcell={si["volume"]:g})' )
            sgno_all.add(sgno)
            natoms_all.add(si['n_atoms_average'])

        plt.plot(wls,mc.scatter.xsect(wl=wls),
                 label=fix_lbl_for_plt(lbl),
                 linewidth=lw,
                 alpha=0.5,#was: 0.5 if i==0 else 0.5,
                 color = col_ordered[i] if i<len(col_ordered) else None,
                 dashes = [] if i==0 else [4 if len(cmps)>2 else 2,2]+[2,2]*i)
    if len(natoms_all)>1:
        _nc_common.warn('WARNING validation detected different number of atoms/cell in tested curves')
    if len(sgno_all)>1:
        _nc_common.warn('WARNING validation detected different space group numbers in tested curves')

    plt.xlim(0.0)
    plt.ylim(0.0)
    plt.title('NB: This compares the crystal structure (space group, lattice, atom positions). Phonons/dynamics always taken from .ncmat file',fontsize=6)
    plt.xlabel(xlabel or 'Neutron wavelength ({})'.format(b'\xc3\x85'.decode()))
    plt.ylabel('Coherent elastic cross section (barn)')
    if do_legend:
        plt.legend(loc='best',handlelength=5,**(legend_args or {}))
    if do_grid:
        plt.grid()
    if do_tight_layout:
        plt.tight_layout()
    if do_show:
        plt.show()
