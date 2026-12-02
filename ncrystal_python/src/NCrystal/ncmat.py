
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

Utilities for NCMAT creation, most notably the NCMATComposer helper class which
provides a pythonic and flexible object oriented interface for creating NCMAT
data representing a given material, and for verifying, writing, registering, or
loading said data.

"""

class NCMATComposer:
    """Helper class for composing an NCrystal material.

    One can either start with an empty instance, or bootstrap the process by
    starting the material from an existing NCMAT file, an NCrystal cfg-string,
    an NCrystal.Info object, a CIF file, or from a variety of files (anything
    that can be loaded with ASE and contains a suitable crystal
    structure). Depending on the specifics of the problem, one will then use
    various methods on the object to add or modify material information as
    desired, before ultimately the create_ncmat() method can be used to create
    the resulting NCMAT data. As a convenience the .write() and .register_as()
    methods can be used to write this data as a physical or virtual file
    respectively, or the .load() method can be used to directly load the
    data. Finally, the .plot_xsect() and .inspect() methods can also be used to
    quickly load and investigate the material. It might also be useful to print
    the output of .create_ncmat(), to understand what material has been created.

    For a more in-depth discussion and usage examples, please refer to the
    example Jupyter-Lab notebooks in the
    https://github.com/mctools/ncrystal-notebooks repository.

    Note that the "labels" used in the various methods, to identify different
    atoms in the materials are custom user labels. They are simply a way to
    provide a handle associated with a particular atom role or species in the
    material. For many simple materials, all labels will simply have the name of
    the element or isotope ("Al", "Li6", "D", ...), and each type of element and
    isotope will only appear once in the material. That is certainly OK, for
    such simple materials, and in these cases there is no need to concern
    one-self with the atomic composition of each label, since it can be inferred
    from the label itself. However, sometimes different atoms of the same type
    will appear in more than one role in the material (i.e. there might be one
    group of loosely bound aluminium atoms, while a different group of aluminium
    atoms are more tightly bound). Or, it might be that a given label is
    actually associated with an actual mix of elements of isotopes (i.e. a label
    might be associated with a particular isotopic enrichment, or a
    multi-element mixture). In these cases, each label should have it's precise
    composition defined with a call to the .set_composition(..) method.

    In other words: Unless the label happens to coincide with the name of an
    element or isotope ("Al", "Li6", "D", ...), its atomic composition MUST be
    defined by a call to the .set_composition(..) method. And if a given element
    has more than one role in the material, it must of course also have more
    than one label - one for each role (e.g. "tightAl" and "looseAl").

    To ensure high data quality and reliability, all crystalline materials will
    by default have their crystal structure verified for consistency with the
    indicated spacegroup, before it is converted to NCMAT data. Positions near
    special positions are then written exactly on them (as when the data is
    loaded). The .refine_crystal_structure() method can also be invoked before
    the material is used, to detect the spacegroup if it was not provided, which
    requires the third-party module "spglib" (available both on PyPI and in the
    conda-forge conda channel).

    """

    def __init__(self, data = None, fmt = None, quiet = False, plotlabel = None ):
        """Initialise. Either an empty instance, or if data (and possibly fmt)
        is provided, from a variety of data. Typically, the fmt parameter can be
        left out, but occasionally it might be needed to specify it
        explicitly. Supported fmt's are "cif", "cfgstr", "ncmat", (for NCMAT
        data), "info" (for NCrystal.Info or LoadedMaterial objects), ase (for
        ASE structures). Finally, the format "via_ase" is special, since it will
        always process the input with ASE, even if another more obvious format
        exists (i.e. CIF files will be processed via ASE first, not passed along
        directly to the NCrystal.CIFLoader). As an alternative to the "fmt"
        parameter, one can also invoke the various .from_xxx(..)  static
        methods. This has the potential advantage of allowing the specification
        of parameters dedicated only to that input data type.

        If quiet=True, no informative messages will be emitted, and the plotlabel
        will be passed along to .set_plotlabel().

        """
        from ._ncmatimpl import NCMATComposerImpl as Impl
        self.__impl = ( data if isinstance( data, Impl )
                        else ( data.__impl if isinstance( data, NCMATComposer )
                               else Impl( data = data, fmt = fmt, quiet = quiet ) ) )
        if plotlabel:
            self.set_plotlabel(plotlabel)

    @staticmethod
    def from_cif( cifsrc, quiet=False, mp_apikey = None,
                  uiso_temperature = None,
                  override_spacegroup = None, **kwargs ):
        """Initialise from CIF data (anything suitable for the
        NCrystal.cifutils.CIFSource class). Internally, the loading is carried
        out by instantiating a CIFLoader instance (from the NCrystal.cifutils
        module), and calling it's .create_ncmat_composer() method. Any provided
        arguments will be passsed along to the call to .create_ncmat_composer(),
        except for the override_spacegroup and uiso_temperature arguments which
        are used when the CIFLoader is instantiated.

        For advanced work, it might be better to use the CIFLoader class
        directly.
        """
        from ._ncmatimpl import NCMATComposerImpl as Impl
        return NCMATComposer( Impl.from_cif( cifsrc=cifsrc, quiet=quiet,
                                             uiso_temperature = uiso_temperature,
                                             override_spacegroup = override_spacegroup,
                                             mp_apikey = mp_apikey, **kwargs ) )

    @staticmethod
    def from_cfgstr( cfgstr ):
        """Loads an Info object from the given cfg-string, and pass it on to
        .from_info(..)."""
        from ._ncmatimpl import NCMATComposerImpl as Impl
        return NCMATComposer( Impl.from_cfgstr( cfgstr = cfgstr ) )

    @staticmethod
    def from_ase( ase_obj, ase_format = None, *, quiet = False, **kwargs ):
        """Initialise from an ASE object. This is actually done internally by
        first converting the ASE object to CIF data, and then subsequently
        passing it on to the .from_cif(..) method (any **kwargs will be
        passed along to the .from_cif call). If the provided ase_obj is not
        actually already an ASE object, an attempt is done to load it into one
        via the ase.io.read module (mimicking the fmt="via_ase" behaviour of the
        __init__ method). In that case, any value in the ase_format parameter
        will be passed along to ase.io.read's format parameter.
        """
        from ._ncmatimpl import NCMATComposerImpl as Impl
        return NCMATComposer( Impl.from_ase( ase_obj = ase_obj, quiet = quiet,
                                             ase_format = ase_format, **kwargs ) )

    @staticmethod
    def from_info( info_obj ):
        """Initialise from provided Info (or LoadedMaterial) object.

        In case the material is a gas, the temperature of the resulting
        NCMATComposer will for safety be locked (due to the strong temperature
        dependency of densities for gasses).
        """
        from ._ncmatimpl import NCMATComposerImpl as Impl
        return NCMATComposer( Impl.from_info( info_obj = info_obj ) )

    @staticmethod
    def from_ncmat( data ):
        """Loads an Info object from the given NCMAT data, and passes it on to
        .from_info(..). If the NCMAT data has no newlines and doesn't start with
        'NCMAT', it will actually be passed directly on to .from_cfgstr(..)
        instead.
        """
        from ._ncmatimpl import NCMATComposerImpl as Impl
        return NCMATComposer( Impl.from_ncmat( data ) )

    @staticmethod
    def from_hfg( spec,
                  formula, *,
                  density,
                  title,
                  debyetemp = 400.0,
                  verbose = True,
                  notrim = False ):
        """Constructs an amorphous hydrogen-rich material via the hfg2ncmat
        function from the NCrystal.hfg2ncmat module. Refer to that function for
        usage instructions.
        """
        from ._ncmatimpl import NCMATComposerImpl as Impl
        from .hfg2ncmat import _default_debye_temp, hfg2ncmat
        assert _default_debye_temp()==400.0, "from_hfg default must be updated"
        ncmat = hfg2ncmat( spec = spec,
                           formula = formula,
                           density = density,
                           title = title,
                           debyetemp = debyetemp,
                           verbose = verbose,
                           notrim = notrim )
        c = NCMATComposer( Impl.from_ncmat( ncmat,
                                            keep_header=True ) )
        c.set_plotlabel(title)
        return c

    def __call__( self, cfg_params = None, **kwargs ):
        """Convenience short-cut for the .create_ncmat() method"""
        return self.create_ncmat( cfg_params = cfg_params, **kwargs )

    def update_atomdb( self, element_or_isotope, data = None, *,  mass = None, coh_scat_len=None, incoh_xs=None, abs_xs=None ):
        """Specify atom data for particular element or isotope. Either specify
        the data parameter as a string (in @ATOMDB format like "28.97649466525u
        4.7fm 0.001b 0.101b") or AtomData object, or put all four physics values
        (mass, coh_scat_len, incoh_xs, and abs_xs) directly as floating point
        numbers. More specifically these numbers are mass value (amu), coherent
        scattering length (fm), incoherent cross section (barn), and absorption
        cross section @v_n=2200m/s (barn).
        """
        return self.__impl.update_atomdb( element_or_isotope,data=data,mass=mass,
                                          coh_scat_len=coh_scat_len,incoh_xs=incoh_xs,abs_xs=abs_xs )

    def find_label( self, element, allow_multi=False ):
        """Attempt to locate label which has a composition containing provided
        element (which can be a string name or Z value like Al, 13, B10,
        ...). If exactly one such label exists, it will be returned, otherwise
        None is returned. If allow_multi==True, the result(s) will instead be
        returned as a list, and all matching labels will be returned.
        """
        return self.__impl.find_label( element = element, allow_multi = allow_multi )

    def set_composition( self, label, *composition ):
        """Use like .set_composition('H','D') or .set_composition('H is D'). Mixtures
        can also be defined, for instance like .set_composition('H','0.2 H1 0.8
        H2'). For a more in-depth discussion of the syntax, consult the @ATOMDB
        section on https://github.com/mctools/ncrystal/wiki/NCMAT-format

        Set atomic composition associated with a given label. Usage examples:

        .set_composition('mylbl','Al') #mylbl now has a composition of only (natural) Al atoms.
        .set_composition('Al','Al') #Al atoms (notice this call is not needed
                                    #since the label is already an element name).
        .set_composition('Al','Cr') #Well if you want to use confusing labels you can
        .set_composition('mylbl','Li6') #specific isotope
        .set_composition('mylbl','D') #deuterium is supported by either 'D' or 'H2'

        More complicated mixtures are supported as well:

        .set_composition('mylbl',0.95,'B10',0.05,'B11')#enriched boron
        .set_composition('mylbl',[0.95,'B10',0.05,'B11'])#same but defined via sequence
        .set_composition('mylbl',[(0.95,'B10'),(0.05,'B11')])#same but defined via sequence of pairs
        .set_composition('mylbl','0.95 B10 0.05 B11')#same but via a string in @ATOMDB-like form.
        .set_composition('mylbl is 0.95 B10 0.05 B11')#same but even more @ATOMDB like.
        .set_composition('Al is 0.99 Al 0.005 Cr 0.005 B10')#mix and match elements and isotopes
        """
        return self.__impl.set_composition( label, *composition )

    def remap_atom( self,  element_or_isotope, *composition ):
        """Calling this method updates all usage of the denoted
        element_or_isotope marker ('C', 'Al', 'D', 'B10', ...) and replaces it
        with the particular composition. For instance, .remap_atom('H','D') can
        be used to fully deuterate a material. For a description of the allowed
        compositon syntax, refer to the .set_composition method.

        The remapping will only affect labels and compositions that have already
        been added to the NCMATComposer object.
        """
        return self.__impl.remap_atom( element_or_isotope, *composition )

    def clear_comments( self ):
        """Clear comments added with the add_comments method."""
        return self.__impl.clear_comments()

    def add_comments( self, comments, add_empty_line_divider=False ):
        """Add comments (string or list of strings) to the top of NCMAT data."""
        return self.__impl.add_comments( comments = comments,
                                         add_empty_line_divider = add_empty_line_divider )

    def clone(self):
        """Return a new independent NCMATComposer object which is a clone of the
        current one."""
        return NCMATComposer( self.__impl.clone() )

    def get_cache_key( self ):
        """
        Returns tuple of integers which will be unchanged if generated NCMAT
        content is unchanged. Note that this is partially based on memory
        addresses of python objects, so the keys are NOT reproducible outside
        the current process.
        """
        return self.__impl.get_cache_key()

    def to_dict(self):
        return self.__impl.to_dict()

    def set_cellsg( self, *, a,b,c, alpha,beta,gamma, spacegroup=None ):
        """Assumes alpha,beta,gamma in degrees, a,b,c in Aangstrom. The
        spacegroup is a space group setting: a number in range 1..230, or a
        number and choice code as in NCMAT v8 files (e.g. "227:2" or
        "166:r")."""
        return self.__impl.set_cellsg( a=a,b=b,c=c,
                                       alpha=alpha,beta=beta,gamma=gamma,
                                       spacegroup=spacegroup )

    def set_cellsg_cubic( self, a, *, spacegroup=None ):
        """Like .set_cellsg but will set b=c=a and alpha=beta=gamma=90."""
        return self.__impl.set_cellsg_cubic( a = a, spacegroup = spacegroup )

    def set_atompos( self, atompos ):
        """The atompos parameter must be list of entries
        (label,x,y,z) or (label,x,y,z,site_occupancy).

        If provided, the site_occupancy value (a number in (0,1]) must be the
        same for all identical labels. Values below 1 are written to the
        @ATOMOCCUPANCIES section of the generated NCMAT data.
        """
        return self.__impl.set_atompos( atompos = atompos )

    def set_atomsites( self, atomsites ):
        """The atomsites parameter must be a list of entries (label,x,y,z),
        (label,x,y,z,site_occupancy), (label,x,y,z,uij) or
        (label,x,y,z,site_occupancy,uij), with one entry per crystallographic
        site (i.e. per orbit of the space group). The full list of atom
        positions is generated by the symmetry operations of the space group
        (set_cellsg must therefore be called with a space group setting).

        If provided, the site_occupancy value (a number in (0,1]) must be the
        same for all identical labels.

        If provided, uij are the anisotropic displacements of the site, as six
        values (U11,U22,U33,U12,U13,U23) in the CIF convention. They must be
        provided for all or none of the sites of a label, and only define the
        shape of the displacements (see the description of the @ATOMSITES
        section in the NCMAT format documentation for details).

        This is an alternative to set_atompos, and the generated NCMAT data
        will list exactly these sites.
        """
        return self.__impl.set_atomsites( atomsites = atomsites )

    def refine_crystal_structure( self, *, quiet = False, tol = None,
                                  tol_symprec = None, tol_uij = None,
                                  symprec = None ):
        """Attempt to refine the crystal structure (does nothing if not a
        crystalline material). This ignores the spacegroup number (if any), and
        uses spglib to refine and standardise the crystal structure based on the
        provided unit cell parameters and atomic positions. The unit cell
        parameters, spacegroup number, and atomic positions, are all updated
        accordingly.

        Sites with anisotropic displacements (set_atomsites) are kept as sites,
        with tensors transformed to the refined cell. Sites are only
        considered equivalent if their tensors have the same eigenvalues.
        Tensors are dropped (with a warning) if those of equivalent sites are
        not each other's symmetry images, or if they can not be transformed
        to the refined cell.

        The tolerances are tol_symprec (positions, in Aa) and tol_uij
        (relative, for tensors). Unless given, both follow from the overall
        tolerance tol: tol_uij equals tol, and tol_symprec scales with tol,
        being 0.01Aa for the default tol. The symprec parameter is an obsolete
        alias of tol_symprec.
        """
        return self.__impl.refine_crystal_structure(
            quiet = quiet, tol = tol,
            tol_symprec = _symprec_alias( symprec, tol_symprec ),
            tol_uij = tol_uij )

    def verify_crystal_structure( self, *, quiet = False, tol = None,
                                  tol_symprec = None, symprec = None ):
        """Verify the crystal structure as create_ncmat() does (does nothing
        if not a crystalline material), raising an exception if it is not
        consistent with its space group, and warning about a higher symmetry
        (cf. .allow_lower_symmetry()).

        The quiet, tol, tol_symprec and symprec parameters are obsolete and
        ignored.
        """
        _symprec_alias( symprec, tol_symprec )#(still rejects both)
        return self.__impl.verify_crystal_structure()

    def set_density( self, value, unit = 'g/cm3' ):
        """
        Specify material density for non-crystalline materials. If provided,
        the unit must be a string which is one of "g/cm3" (default) , "kg/m3",
        or "atoms/Aa3". Note that any material can have its density modified
        with the cfg-string parameter "density", while the present method is
        instead used to provide the basic density embedded in NCMAT format for
        non-crystalline materials.
        """
        return self.__impl.set_density( value = value, unit = unit )

    def set_fraction( self, label, value ):
        """
        Specify fraction of component associated with a given label. This is
        not needed for crystalline materials, where the fractions can be
        inferred from the unit cell contents. Note that the various
        set_dyninfo_xxx methods have an optional fraction parameter, which can
        also be used to set the fraction directly.

        """
        return self.__impl.set_fraction( label = label, value = value )

    def allow_lower_symmetry( self ):
        """Do not warn if the crystal structure also has a higher symmetry (in
        the same coordinates) than its declared space group, for instance
        when deliberately composing materials in P1.
        """
        return self.__impl.allow_lower_symmetry()

    def allow_fallback_dyninfo( self, debye_temp = 300.0 ):
        """For crystalline materials only, allow a fall-back modelling of any
        components with absent dynamic information via a VDOS-Debye model using
        the specified Debye temperature.
        """
        return self.__impl.allow_fallback_dyninfo( debye_temp = debye_temp )

    def set_dyninfo_vdos( self, label, vdos_egrid, vdos,
                          *, fraction = None, comment = None ):
        """Set dynamics of component to be modelled by a 1D phonon density of
        state (DOS) curve (VDOS="Vibrational DOS"). This is the preferred way to
        provide dynamics for components of solid materials, as it not only
        gives enough information to estimate the Debye-Waller factors needed for
        elastic scattering in all such materials, but also allows realistic
        inelastic scattering via expansion into full 2D scattering kernels.
        This model is not appropriate for gaseous or liquid materials.
        """
        return self.__impl.set_dyninfo_vdos( label = label,
                                             vdos_egrid = vdos_egrid,
                                             vdos = vdos,
                                             comment = comment,
                                             fraction = fraction )

    def set_dyninfo_vdosdebye( self, label, debye_temp, *, fraction = None, comment = None ):
        """Set dynamics of component to be modelled by a Debye temperature. This
        allows temperature-dependent atomic displacements and Debye-Waller
        factors to be estimated, and inelastic scattering will be modelled based
        on an idealised VDOS curve (a parabola up to a cutoff frequency
        corresponding to E=k*T_debye). This model is only appropriate for solid
        materials.
        """
        return self.__impl.set_dyninfo_vdosdebye( label = label,
                                                  debye_temp = debye_temp,
                                                  comment = comment,
                                                  fraction = fraction )

    def set_dyninfo_debyetemp( self, label, debye_temp, *, fraction = None, comment = None ):
        """Alias for set_dyninfo_vdosdebye."""
        return self.set_dyninfo_vdosdebye( label=label, debye_temp=debye_temp,
                                           fraction=fraction, comment=comment )

    def set_dyninfo_msd( self, label, msd, *, temperature, fraction = None, comment = None,  ):
        """Set dynamics via a mean-squared-displacement (msd) value (in
        Aa^2). This value is exactly the same as the standard crystallographic
        parameter "uiso", and is related to "biso" as msd=biso/(8pi^2). Note
        that the temperature parameter is the temperature at which the msd value
        in question is valid, not the temperature at which the material must be
        used. This is because NCrystal simply use the single (msd,temperature)
        point to derive an equivalent Debye temperature, from which msd values
        at any temperature can be later estimated. The physics modelling
        resulting from using .set_dyninfo_msd, .set_dyninfo_vdosdebye, and
        .set_dyninfo_debyetemp are therefore essentially equivalent.

        """
        return self.__impl.set_dyninfo_msd( label = label,
                                            msd = msd,
                                            temperature = temperature,
                                            comment = comment,
                                            fraction = fraction )

    def set_dyninfo_uiso( self, label, uiso, temperature, *, fraction = None, comment = None ):
        """Alias for set_dyninfo_msd. The uiso value is just another name for
        "msd" and both have a unit of Aa^2."""
        return self.set_dyninfo_msd( label=label, msd=uiso, temperature=temperature,
                                     fraction=fraction, comment=comment )

    def set_dyninfo_scatknl( self, label, *, alphagrid, betagrid, temperature,
                             sab = None, sab_scaled = None, egrid = None,
                             fraction = None, comment = None,
                             trim_edges = False,
                             effective_temperature = None, msd = None,
                             msd_at_temperature = None, debye_temp = None ):
        """Set dynamics of component to be modelled by the provided 2D
        S(alpha,beta) ("sab") scattering kernel. Such kernels are
        temperature-dependent, so one must also specify the temperature for
        which the kernel is valid, which of necessity will lock the temperature
        of the entire material at that temperature. If trim_edges is True, any
        rows or columns at the edge of the S(alpha,beta) table consisting
        strictly of zeroes will be trimmed off (with the exception that the
        lower alpha-edge is almost left alone).

        The effective_temperature (kelvin) and the msd (mean-squared
        displacement in Aa^2, with msd_at_temperature the temperature in kelvin
        at which it applies, when not the kernel temperature) or debye_temp
        (kelvin) parameters provide what solid materials need for their elastic
        physics. When absent, NCrystal estimates them from the kernel where
        needed.

        """

        return self.__impl.set_dyninfo_scatknl( label = label,
                                                alphagrid = alphagrid,
                                                betagrid = betagrid,
                                                temperature =  temperature,
                                                sab = sab,
                                                sab_scaled = sab_scaled,
                                                egrid = egrid,
                                                comment = comment,
                                                fraction = fraction,
                                                trim_edges = trim_edges,
                                                effective_temperature = effective_temperature,
                                                msd = msd,
                                                msd_at_temperature = msd_at_temperature,
                                                debye_temp = debye_temp )

    def set_dyninfo_freegas( self, label, *, fraction = None, comment = None ):
        """Set dynamics of component to be modelled by a free gas description (a gas
        of non-interacting atoms). This model is not suitable for solid
        materials, except as a crude approximation. It is specifically
        disallowed for crystalline materials, since it does not provide atomic
        displacements (Debye-Waller factors). See .set_dyninfo_debyetemp(..),
        .set_dyninfo_msd(..) and .allow_fallback_dyninfo() for easy
        (low-realism) alternatives for crystalline materials.
        """
        return self.__impl.set_dyninfo_freegas( label = label,
                                                comment = comment,
                                                fraction = fraction )

    def set_dyninfo_sterile( self, label, *, fraction = None, comment = None ):
        """Set dynamics of component to be modelled as being without any scattering
        cross section. This model is obviously unrealistic and exists for
        debugging purposes only. It can not be used for crystalline materials
        (for these one could use .update_atomdb instead to introduce atoms with
        no scattering cross section into the crystal).
        """
        return self.__impl.set_dyninfo_sterile( label = label,
                                                comment = comment,
                                                fraction = fraction )

    def set_dyninfo_from_object( self, label, source_dyninfo, comment = None, fraction=None ):
        """Set dyninfo of given label based on existing NCrystal.DynamicInfo
        object.

        Note that in principle the flow NCMAT-data -> Info -> NCMATComposer ->
        NCMAT-data is not guaranteed to be 100% lossless, but in practice the
        resulting physics is unlikely to be unaffected by this. For a guaranteed
        loss-less operation, one must manually edit the NCMAT data and copy the
        exact lines of the relevant @DYNINFO section into the new NCMAT data
        (this is beyond the scope of the NCMATComposer).
        """
        return self.__impl.set_dyninfo_from_object( label = label,
                                                    source_dyninfo = source_dyninfo,
                                                    comment = comment,
                                                    fraction = fraction )

    def transfer_dyninfo_objects( self, source, mapping = None,
                                  allow_none = False, strict = False ):
        """Set dyninfo from source. Source can be a list of
        NCrystal.DynamicInfo, a single NCrystal.DynamicInfo info object, or any
        sort of material source like an Info object, a cfg-str, NCMAT data, etc.

        If a mapping dict is provided, it must be a mapping between labels used
        on the NCMATComposer object and display labels in the source DynamicInfo
        objects (example: {"H":"H","mylbl":"Al","O16":"O"}). If a mapping is NOT
        provided, an automatic mapping will be attempted based on element Z
        values between source entries and labels already registered in the
        composer. Labels which are not a single element, or whose element has
        no or several entries in the source, are not mapped, and several labels
        can get the same source entry. Each such case gives a warning, or with
        strict=True an NCBadInput error, as do unused source entries (strict
        requires a one-to-one match by element).

        An NCBadInput error will be raised if no dynamic information is actually
        transferred, unless allow_none=True is provided.

        """
        return self.__impl.transfer_dyninfo_objects( source = source,
                                                     mapping = mapping,
                                                     allow_none = allow_none,
                                                     strict = strict )

    def set_state_of_matter( self, state_of_matter ):
        """Explicitly specify the state of matter, which must be a string with
        value of "solid", "liquid", or "gas". Call it with an empty string or
        None to clear the information.

        Note that NCrystal will automatically classify materials as "solid" if
        they are crystalline materials and/or have dynamic information of the
        types vdos, vdosdebye, or msd. Trying to change the state of matter
        value for such materials will result in an error at a later stage.
        """
        return self.__impl.set_state_of_matter( state_of_matter )

    def set_number_format( self, *, scalar_rtol = None, vector_rtol = None ):
        """Precision of numbers in the NCMAT data. Each number is rounded to
        the significant digits for the given relative tolerance (the fewest n
        with 10^(1-n) <= rtol, or exact if more than 15 would be needed), so it
        stays within half of it, and writing the data again gives the same
        text. The vector_rtol applies to vectors with at least 20 values (e.g.
        VDOS or scattering kernel data), and the scalar_rtol to other numbers.
        Atom positions use scalar_rtol as an absolute tolerance instead (their
        rounding noise is absolute). The scalar_rtol can not be larger than
        vector_rtol, and both must be at most 1e-3. Only values not None are
        changed. Defaults are 1e-13 (14 digits, keeping rounding noise from
        calculations out of the data) and 1e-6 (7 digits), so use for instance
        vector_rtol=1e-4 to get smaller files.
        """
        return self.__impl.set_number_format( scalar_rtol = scalar_rtol,
                                              vector_rtol = vector_rtol )


    def add_secondary_phase(self, fraction, cfgstr, normalise = True ):
        """Add a secondary phase to the material, by specifying the phase volume
        fraction and a cfg-strings defining the content of the secondary
        phase. For instance a material with air bubbles inside, might be
        emulated by calling .add_secondary_phase(0.05,"gasmix::air"), which
        would add a secondary phase to the material, occupying 5% of the volume
        and containing air. For details, please see the discussion under the
        heading "The @OTHERPHASES section" in the document at
        https://github.com/mctools/ncrystal/wiki/NCMAT-format.

        Unless normalise=False, the cfg-string will be normalised with a call to
        normaliseCfg(..) from the NCrystal.cfgstr module.
        """
        return self.__impl.add_secondary_phase( fraction = fraction,
                                                cfgstr = cfgstr,
                                                normalise = normalise )

    def add_hard_sphere_sans_model( self, sphere_radius ):
        """As a technology preview of future more complete SANS support, one can
        for now use this method to add hard-sphere SANS scattering between the
        primary phase, and the first phase added with .add_secondary_phase(..)
        Note that as this results in a @CUSTOM_HARDSPHERESANS section in the
        resulting NCMAT data (because it is a tech-preview), warnings will be
        emitted when the data is subsequently loaded by NCrystal.

        The implemented hard-sphere model only has a single free parameter, the
        sphere_radius in angstrom.
        """
        return self.__impl.add_hard_sphere_sans_model(sphere_radius=sphere_radius)

    def add_raw_content( self,  content ):
        """This is an experts-only method for adding raw text data to be
        appended to the generated NCMAT data. Note that multiple calls to this
        method will simply append more content, if you wish to remove content
        again you must call clear_raw_content.

        Note that this method does not necessarily add a newline to your content
        if it is missing.

        """
        return self.__impl.add_raw_content( content )

    def clear_raw_content( self ):
        """Remove any content added by calls to .add_raw_content(..)"""
        return self.__impl.clear_raw_content()

    def get_raw_content( self ):
        """Return any content added by calls to .add_raw_content(..). Returns an
        empty string if no such content was added."""
        return self.__impl.get_raw_content()

    def set_custom_section_data( self, section_name, content ):
        """Add a @CUSTOM_<sectionname> section with the provided content to the
        generated NCMAT data. Note that multiple calls to this method with the
        same section_name will simply override the content of that custom
        section. To completely remove a previously added custom section, use the
        .clear_custom_section_data(..) method.
        """
        return self.__impl.set_custom_section_data( section_name, content )

    def get_custom_section_data( self, section_name = None ):
        """Access any @CUSTOM_<sectionname> contents which was previously added
        with the .set_custom_section_data(..) method. Returns None if data for
        that section was not added. If called without parameters, a dictionary
        of all such data in the form { section_name : content, ... } is
        returned instead.
        """
        return self.__impl.get_custom_section_data( section_name )

    def clear_custom_section_data( self, section_name = None ):
        """Remove any @CUSTOM_<sectionname> section previously added by calling
        set_custom_section_data. Does nothing if no such section was previously
        added. Calling with no arguments clears all custom section data.
        """
        return self.__impl.clear_custom_section_data( section_name )

    def lock_temperature( self, value ):
        """
        Lock the temperature of the material to the given value. This not
        only changes the default temperature of the material, but also "locks"
        it in the sense that any attempts at using the cfg-level variable "temp"
        to modify the temperature will result in an error. See also the
        .set_default_temperature() method. Call with value=None to clear any
        previous effects of .lock_temperature() or .set_default_temperature().
        """
        return self.__impl.lock_temperature( value )

    def set_default_temperature( self, value ):
        """
        Modify the default temperature of the material from the usual
        293.15K. The temperature value can still be modified subsequently using
        the cfg parameter "temp" as usual. To prevent this, use the
        .lock_temperature() method instead. Call with value=None to clear any
        previous effects of .lock_temperature() or .set_default_temperature().
        """
        return self.__impl.set_default_temperature( value )

    def get_temperature_setting( self ):
        """Returns the temperature setting resulting from calls to
        .lock_temperature() or .set_default_temperature(). Returns a tuple of
        two values: the temperature value in kelvin, and a boolean indicating
        whether the value has been locked or is merely a changed
        default. Returns (None,None) in the absence of such a setting.
        """
        return self.__impl.get_temperature_setting()

    @property
    def state_of_matter( self ):
        """
        Access the state of matter which will be one of "solid", "liquid",
        or "gas". However, this is only available if explicitly set, otherwise
        None is returned.
        """
        return self.__impl.get_state_of_matter()

    def get_labels( self ):
        """List of all labels registered so far."""
        return self.__impl.get_labels()

    def write( self, path, cfg_params = None ):
        """Produce NCMAT data and write it to the provided file path. If any
        cfg_params are provided, they will be embedded in the NCMAT data using
        the NCRYSTALMATCFG[..] syntax.
        """
        return self.__impl.write( path = path,
                                  cfg_params = cfg_params )

    def register_as( self, virtual_filename, cfg_params = None ):
        """Produce NCMAT data and register it in memory with the provided
        virtual file-name, using the registerInMemoryFileData(..) function from
        the NCrystal.datasrc module. If any cfg_params are provided, they will
        be embedded in the NCMAT data using the NCRYSTALMATCFG[..] syntax.
        """
        return self.__impl.register_as( virtual_filename = virtual_filename,
                                        cfg_params = cfg_params )

    def load( self, cfg_params = None, *, force = False,
              doInfo = True, doScatter = True, doAbsorption = True ):
        """Will create NCMAT and load it with the directLoad(..) function of the
        NCrystal.core module. The cfg_params parameter can be used to apply cfg
        parameters (e.g. cfg_params="temp=200K;dcutoff=0.1")., while force=True
        will prevent the NCMATComposer from simply returning a previously loaded
        material (usually one should just leave the default force=False value
        untouched). The doInfo / doScatter / doAbsorption flags can be used to
        only load selected objects for a potential speedup.
        """
        return self.__impl.load( cfg_params = cfg_params,
                                 force = force,
                                 doInfo = doInfo,
                                 doScatter = doScatter,
                                 doAbsorption = doAbsorption )

    def loadInfo( self, cfg_params = None, *, force = False ):
        """Convenience alias which calls .load with doScatter=doAbsorption=False
        and returns the Info object.

        Note that if you need more than just the Info object, calling .load(..)
        is more efficient.
        """
        return self.load(cfg_params=cfg_params, force=force,
                         doScatter=False,doAbsorption=False).info

    def loadScatter( self, cfg_params = None, *, force = False ):
        """Convenience alias which calls .load with doInfo=doAbsorption=False
        and returns the Scatter object.

        Note that if you need more than just the Scatter object, calling
        .load(..)  is more efficient.
        """
        return self.load(cfg_params=cfg_params, force=force,
                         doInfo=False,doAbsorption=False).scatter

    def loadAbsorption( self, cfg_params = None, *, force = False ):
        """Convenience alias which calls .load with doScatter=doAbsorption=False
        and returns the Absorption object.

        Note that if you need more than just the Absorption object, calling
        .load(..)  is more efficient.
        """
        return self.load(cfg_params=cfg_params, force=force,
                         doInfo=False,doAbsorption=False).absorption

    def plot_xsect( self, cfg_params = None, **kwargs_plot_xsect ):
        """
        Quick plot (with matplotlib) showing the cross sections produced by
        current material, possibly after appending certain cfg_params. This is
        using the plot_xsect function from the NCrystal.plot module, so refer to
        that function for available arguments.
        """
        return self.__impl.plot_xsect( self, cfg_params, kwargs_plot_xsect )

    def inspect( self, cfg_params = None, **kwargs_plot_xsect ):
        """Similar to the plot_xsect(..) function, but will also print out
        information (e.g. .dump()) about the Info, Scatter, and Absorption
        objects.
        """
        return self.__impl.inspect( self, cfg_params, kwargs_plot_xsect )

    def get_chemical_composition( self, as_str = False ):
        """Chemical composition as list of [(elemiso,count),...] where elemiso
        is a marker like "Al", "D", "B10", .... For crystals, the counts will
        represent the number of elements/isotopes per unit cell. Returns None in
        case of incomplete information.

        If as_str = True, the result will instead be returned encoded in a
        string (e.g. "H2O").
        """
        return self.__impl.get_chemical_composition( as_str=as_str )

    def create_ncmat( self, cfg_params = None, *,
                      meta_data = False,
                      verify_crystal_structure = None ):
        """Creates and returns NCMAT data based on the material settings
        provided so far. Any cfg_params provided here will be embedded into the
        NCMAT data itself, using the NCRYSTALMATCFG[..] syntax.

        If meta_data=True, the return value will be a tuple whose first element
        is the created NCMAT data, and whose second element is a dictionary with
        a high-level meta-data concerning the material (like chemical
        composition, spacegroup, etc.).

        The structure of any crystalline material is verified (without
        spglib): it must have a space group, and the cell parameters and
        positions must have its symmetry, otherwise an exception is raised. Calling
        .refine_crystal_structure() might fix this (but be vigilant and
        double-check that the refinement did not simply hide some fundamental
        flaw of the input data). If the structure also has a higher symmetry in
        the same coordinates, a warning is emitted, unless
        .allow_lower_symmetry() was called. A higher symmetry which needs
        another cell (e.g. a supercell) is only detected by
        .refine_crystal_structure() (which uses spglib).

        The verify_crystal_structure parameter is obsolete and ignored.
        """
        if verify_crystal_structure is not None:
            from ._common import warn_deprecated
            warn_deprecated( 'The verify_crystal_structure parameter of'
                             ' NCMATComposer.create_ncmat is obsolete and'
                             ' ignored (crystal structures are always'
                             ' verified).' )
        return self.__impl.create_ncmat( cfg_params = cfg_params,
                                         meta_data = meta_data )


    def set_plotlabel( self, lbl ):
        """Sets the plotlabel (cf. .plotlabel)."""
        return self.__impl.set_plotlabel(lbl)

    @property
    def plotlabel( self ):
        """An optional label for the material, which can be used for plotting
        purposes in legends, etc.
        """
        return self.__impl.plotlabel

    def as_spglib_cell( self ):
        """For a crystalline material, return the unit cell definition in a
        format suitable for usage in spglib calls."""
        return self.__impl.as_spglib_cell()

    def _unofficial_vdos2sab_ignore( self, *, order_low, order_high = None, mode = None ):
        """This expert-only method can be used to exclude certain phonon orders
        from the scattering kernel during vdos2sab expansion. It is primarily
        intended as a debugging aid for visualisation purposes, or for
        developers intending to develop coherent single-phonon physics.

        Be aware that, for now, trying to use the Info.DI_VDOS[Debye].loadKernel
        or .plot_knl(), will NOT reflect this hack!
        """
        return self.__impl._unofficial_vdos2sab_ignore( order_low = order_low,
                                                        order_high = order_high,
                                                        mode = mode )

    def _get_impl_obj( self ):
        return self.__impl

def formatVectorForNCMAT( name, values, indent = '  ', *, scalar_rtol = None,
                          vector_rtol = None, is_grid = False ):
    """Utility function for help in python scripts composing .ncmat files,
       transforming an array of of values into a properly formatted text string,
       with word-wrapping, usage of <val>r<n> syntax, etc. Values are written
       with the precision of NCMATComposer.set_number_format (by default that
       of a new NCMATComposer), and is_grid should be set for grids (e.g.
       vdos_egrid or alphagrid).
    """
    from ._ncmatimpl import _default_number_format as d
    from ._ncmatimpl import formatVectorForNCMAT as _
    return _( name, values, indent,
              scalar_rtol = d[0] if scalar_rtol is None else scalar_rtol,
              vector_rtol = d[1] if vector_rtol is None else vector_rtol,
              is_grid = is_grid )

def _rawParseNCMAT(text_data_name,*,asJSONStr=False):
    """Parses NCMAT content and returns as Python data structure (a dictionary). The
       format of this data structure should be mostly self-evident by
       inspection, and is not guaranteed to stay the same across NCrystal
       versions. If asJSONStr=true, the data structure will be returned as a
       JSON-encoded string, instead of a Python dictionary.

       WARNING: This function is considered experimental and is currently NOT
       feature complete. It only returns data from a few select NCMAT sections."""
    from ._chooks import _get_raw_cfcts
    _js = _get_raw_cfcts()['nc_ncmat2json'](text_data_name if not hasattr(text_data_name,'rawData') else text_data_name.rawData )
    if asJSONStr:
        return _js
    import json
    return json.loads(_js)

def _symprec_alias( symprec, tol_symprec ):
    #symprec is the obsolete name of tol_symprec:
    if symprec is None:
        return tol_symprec
    from ._common import warn_deprecated
    warn_deprecated( 'The symprec parameter of'
                     ' NCMATComposer.refine_crystal_structure and'
                     ' .verify_crystal_structure is obsolete. Please use'
                     ' tol_symprec instead.', stacklevel = 4 )
    if tol_symprec is not None:
        from .exceptions import NCBadInput
        raise NCBadInput( 'Do not specify both symprec and tol_symprec' )
    return symprec
