#ifndef NCrystal_InfoTypes_hh
#define NCrystal_InfoTypes_hh

////////////////////////////////////////////////////////////////////////////////
//                                                                            //
//  This file is part of NCrystal (see https://mctools.github.io/ncrystal/)   //
//                                                                            //
//  Copyright 2015-2026 NCrystal developers                                   //
//                                                                            //
//  Licensed under the Apache License, Version 2.0 (the "License");           //
//  you may not use this file except in compliance with the License.          //
//  You may obtain a copy of the License at                                   //
//                                                                            //
//      http://www.apache.org/licenses/LICENSE-2.0                            //
//                                                                            //
//  Unless required by applicable law or agreed to in writing, software       //
//  distributed under the License is distributed on an "AS IS" BASIS,         //
//  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.  //
//  See the License for the specific language governing permissions and       //
//  limitations under the License.                                            //
//                                                                            //
////////////////////////////////////////////////////////////////////////////////

#include "NCrystal/interfaces/NCSABData.hh"
#include "NCrystal/interfaces/NCAtomData.hh"
#include "NCrystal/core/NCSmallVector.hh"

/////////////////////////////////////////////////////////
// Data structures used on Info objects (in NCInfo.hh) //
/////////////////////////////////////////////////////////

namespace NCRYSTAL_NAMESPACE {

  class Info;
  class DynamicInfo;
  namespace detail {
    struct AtomInfoExtra;
    struct DynamicInfoExtra;
  }

  struct NCRYSTAL_API StructureInfo final {
    unsigned spacegroup = 0;//From 1-230 if provided, 0 if not available
    Optional<SpaceGroupSettingIdx> spacegroup_setting;
    double lattice_a = 0.0;//angstrom
    double lattice_b = 0.0;//angstrom
    double lattice_c = 0.0;//angstrom
    double alpha = 0.0;//degree
    double beta = 0.0;//degree
    double gamma = 0.0;//degree
    double volume = 0.0;//Aa^3
    unsigned n_positions = 0;//Number of atom positions per unit cell
    double n_atoms_average = 0.0;//Average number of atoms per unit cell (can be
                                 //lower than n_positions in case of partial
                                 //occupancies)
  };

  enum class NCRYSTAL_API HKLInfoType : unsigned { SymEqvGroup = 0,
                                                   ExplicitHKLs = 1,
                                                   ExplicitNormals = 2,
                                                   Minimal = 3 };
  NCRYSTAL_API std::ostream& operator<< ( std::ostream&, const HKLInfoType&);

  struct NCRYSTAL_API HKLInfo final {
    //A family of HKL planes with the same dspacing and fsquared values. The
    //(h,k,l) and (-h,-k,-l) points are always in the same family, so the
    //multiplicity is even. The hkl field is a representative member:
    HKL hkl;
    unsigned multiplicity = 0;
    double dspacing = 0.0;//angstrom
    double fsquared = 0.0;//barn

    class NCRYSTAL_API Normal final : public StronglyTypedFixedVector<Normal,double,3> {
    public:
      using StronglyTypedFixedVector::StronglyTypedFixedVector;
    };
  };

  class NCRYSTAL_API HKLList final : private MoveOnly {
    //Elements in fixed-size blocks, so that growing never moves or copies
    //existing elements. The memory used while growing is thus at most the
    //final size plus one block:
    template<class T>
    class Blocks final : private MoveOnly {
    public:
      Blocks() = default;
      Blocks( Blocks&& ) noexcept;
      Blocks& operator=( Blocks&& ) noexcept;
      std::size_t size() const noexcept { return m_n; }
      const T& operator[]( std::size_t i ) const { return m_b[i>>nbits][i&mask]; }
      T& operator[]( std::size_t i ) { return m_b[i>>nbits][i&mask]; }
      void push_back( const T& );
      void truncate( std::size_t n );//keeps the first n elements
      void shrink_to_fit();//trims the last block
      void clear() noexcept;
    private:
      static constexpr unsigned nbits = 13;
      static constexpr std::size_t mask = ( std::size_t(1) << nbits ) - 1;
      SmallVector<std::unique_ptr<T[]>,1> m_b;
      std::size_t m_n = 0;
      bool m_trimmed = false;//last block trimmed by shrink_to_fit
    };
  public:

    //List of HKL families. Concerning the full list of (h,k,l) members of each
    //family and the associated plane normals, there are several options,
    //indicated by the type of the list. In the most ideal case
    //("SymEqvGroup") the families are groups of symmetry-equivalent planes,
    //and the Info object contains StructureInfo including spacegroup. Thus,
    //nothing more than the hkl values of the HKLInfo objects are needed. This
    //is because the full list of members can be provided via the symmetry
    //(cf. NCEqRefl.hh), and the normals can then be constructed through
    //knowledge of the unit cell transformations contained in the
    //StructureInfo (cf. NCLatticeUtils.hh).
    //
    //Alternatively, when the families are not by symmetry-equivalency, the
    //list can hold the members of each family ("ExplicitHKLs"). Again,
    //structure info (but not necessarily the spacegroup) is needed to have
    //access to normals. As another alternative, the list can hold the plane
    //normals ("ExplicitNormals"). In that case, normals are always available,
    //whereas construction of (h,k,l) points would rely on StructureInfo.
    //Finally, all information about (h,k,l) points and normals might be
    //missing ("Minimal"), in which case the HKL lists would likely only be
    //useful to describe powder diffraction.
    //
    //Explicit members are stored for only one of (h,k,l) and (-h,-k,-l), so
    //there are multiplicity/2 of them in each family.
    //
    //The header NCPlaneProvider.hh contains helper classes for accessing HKL
    //values or normals in a manner independent of the exact manner of
    //specification, so client C++ code should rarely have to check the
    //HKLInfoType directly.

    explicit HKLList( HKLInfoType = HKLInfoType::SymEqvGroup );
    HKLList( HKLList&& ) noexcept;
    HKLList& operator=( HKLList&& ) noexcept;
    ~HKLList();
    HKLInfoType type() const noexcept { return m_type; }

    //Families:
    std::size_t size() const noexcept { return m_fam.size(); }
    bool empty() const noexcept { return m_fam.size() == 0; }
    const HKLInfo& operator[]( std::size_t i ) const { return m_fam[i]; }
    HKLInfo& operator[]( std::size_t i ) { return m_fam[i]; }
    const HKLInfo& front() const { return m_fam[0]; }
    const HKLInfo& back() const { return m_fam[m_fam.size()-1]; }
    class const_iterator;//random access
    const_iterator begin() const noexcept;
    const_iterator end() const noexcept;

    //Explicit members j=0..multiplicity/2-1 of family i, in lists of type
    //ExplicitHKLs or ExplicitNormals respectively:
    const HKL& explicitHKL( std::size_t i, unsigned j ) const;
    const HKLInfo::Normal& explicitNormal( std::size_t i, unsigned j ) const;

    //Add a family, with multiplicity/2 members exactly for lists of type
    //ExplicitHKLs or ExplicitNormals:
    void push_back( const HKLInfo& );
    void push_back( const HKLInfo&, const HKL* members );
    void push_back( const HKLInfo&, const HKLInfo::Normal* members );
    void shrink_to_fit();
    void clear() noexcept;

    //Sort the families (keeping their members). So the result does not depend
    //on the sorting algorithm, cmp must be a strict weak ordering in which
    //equivalent families are identical:
    template<class TCmp>
    void sortFamilies( TCmp cmp );

    //Remove the families for which pred(family) is true, keeping the order of
    //the others and their members:
    template<class TPred>
    void eraseFamiliesIf( TPred pred );

  private:
    Blocks<HKLInfo> m_fam;
    Blocks<HKL> m_hkls;//members (ExplicitHKLs only)
    Blocks<HKLInfo::Normal> m_normals;//members (ExplicitNormals only)
    Blocks<std::uint32_t> m_mstart;//index of the first member of each
                                   //family (explicit types only)
    HKLInfoType m_type;
    void addMemberStart( std::size_t nmembers_before );
    void permuteFamilies( std::vector<std::uint32_t>& order );
    void eraseFamilies( const std::vector<bool>& remove );
  };

  class HKLList::const_iterator final {
    //Random access iterator over the families of a list:
  public:
    using iterator_category = std::random_access_iterator_tag;
    using value_type = HKLInfo;
    using difference_type = std::ptrdiff_t;
    using pointer = const HKLInfo*;
    using reference = const HKLInfo&;
    const_iterator() = default;
    const_iterator( const HKLList* l, std::size_t i ) noexcept : m_l(l), m_i(i) {}
    reference operator*() const { return (*m_l)[m_i]; }
    pointer operator->() const { return &(*m_l)[m_i]; }
    reference operator[]( difference_type n ) const { return (*m_l)[m_i + n]; }
    const_iterator& operator++() noexcept { ++m_i; return *this; }
    const_iterator& operator--() noexcept { --m_i; return *this; }
    const_iterator operator++(int) noexcept { auto r = *this; ++m_i; return r; }
    const_iterator operator--(int) noexcept { auto r = *this; --m_i; return r; }
    const_iterator& operator+=( difference_type n ) noexcept { m_i += n; return *this; }
    const_iterator& operator-=( difference_type n ) noexcept { m_i -= n; return *this; }
    const_iterator operator+( difference_type n ) const noexcept { return { m_l, m_i + n }; }
    const_iterator operator-( difference_type n ) const noexcept { return { m_l, m_i - n }; }
    difference_type operator-( const const_iterator& o ) const noexcept
    {
      return static_cast<difference_type>( m_i ) - static_cast<difference_type>( o.m_i );
    }
    bool operator==( const const_iterator& o ) const noexcept { return m_i == o.m_i; }
    bool operator!=( const const_iterator& o ) const noexcept { return m_i != o.m_i; }
    bool operator<( const const_iterator& o ) const noexcept { return m_i < o.m_i; }
    bool operator>( const const_iterator& o ) const noexcept { return m_i > o.m_i; }
    bool operator<=( const const_iterator& o ) const noexcept { return m_i <= o.m_i; }
    bool operator>=( const const_iterator& o ) const noexcept { return m_i >= o.m_i; }
  private:
    const HKLList* m_l = nullptr;
    std::size_t m_i = 0;
  };

  class NCRYSTAL_API AtomIndex final : public EncapsulatedValue<AtomIndex,unsigned> {
  public:
    using EncapsulatedValue::EncapsulatedValue;
    static constexpr const char * unit() noexcept { return ""; }
    static AtomIndex createInvalidObject();
    constexpr bool isInvalid() const noexcept;
    constexpr void validate() const noexcept {}
    //NB: Since unsigned is only guaranteed to be at least 16bit, the underlying
    //value representing invalid indices might be as low as 65535 (of course, in
    //practice it is usually 4294967295).
  };

  struct NCRYSTAL_API IndexedAtomData {
    //AtomData and associated index. The index is *only* valid in association
    //with a particular Info object. It exists since it is in principle possible
    //to have the same fundamental atom playing more than one role in a given
    //material (for instance, the same atom could have different displacements
    //on different positions in the unit cell).
    AtomDataSP atomDataSP;
    AtomIndex index;

    const AtomData& data() const ncnoexceptndebug;

    //Sort by index (comparison should only be performed with objects associated
    //with the same single-phase Info object). For multi-phase objects,
    //comparison will be done using the atom data UID:
    bool operator<(const IndexedAtomData& o) const ncnoexceptndebug;
    bool operator==(const IndexedAtomData& o) const ncnoexceptndebug;
  };
  NCRYSTAL_API std::ostream& operator<< ( std::ostream&, const IndexedAtomData&);

  class NCRYSTAL_API AtomInfo final : private MoveOnly {
  public:

    //////////////////////////////////////////////////////////////////////////////
    // Information about one kind of atom in a crystal unit cell, sharing both  //
    // atomic composition and dynamic behaviour (reflected in e.g. mean squared //
    // displacement values and associated DynamicInfo object).                  //
    //////////////////////////////////////////////////////////////////////////////

    //Always contains info about atomic compositions:
    constexpr const IndexedAtomData& indexedAtomData() const noexcept { return m_iad; }
    constexpr const IndexedAtomData& atom() const noexcept { return m_iad; }
    AtomDataSP atomDataSP() const noexcept { return m_iad.atomDataSP; }
    const AtomData& atomData() const ncnoexceptndebug { return m_iad.data(); }

    //Always contains non-empty list of associated unit cell positions:
    class NCRYSTAL_API Pos final : public StronglyTypedFixedVector<Pos,double,3> {
    public:
      using StronglyTypedFixedVector::StronglyTypedFixedVector;
    };
    using AtomPositions = std::vector<Pos>;
    const AtomPositions& unitCellPositions() const noexcept { return m_pos; }
    unsigned numberOfPositions() const noexcept { return static_cast<unsigned>( m_pos.size() ); }

    //Occupancy (in (0,1], default 1) shared by all positions, so the average
    //number of atoms per unit cell is numberOfPositions()*occupancy(). The
    //rest (missing atoms) are randomly placed vacancies:
    double occupancy() const noexcept { return m_occupancy; }
    double averageNumberOfAtoms() const noexcept { return numberOfPositions() * m_occupancy; }

    //The crystallographic sites: one per orbit of the space group setting, so
    //the unit cell positions are the symmetry images of the site positions
    //(the multiplicities add up to numberOfPositions()). Empty if unknown.
    //When available, the unit cell positions are stored site by site: the
    //first multiplicity positions are the (lexicographically sorted) orbit of
    //the first site, starting with its representative position, and so on.
    struct NCRYSTAL_API Site {
      Pos position;              //orbit representative (fractional coordinates)
      unsigned multiplicity = 0; //number of positions in the orbit
      //Optional anisotropic displacements (U11,U22,U33,U12,U13,U23) at the
      //position, in CIF convention (relative to the normalised reciprocal
      //axes). Given for all or none of the sites of a given AtomInfo. They have
      //the symmetry of the site, and their equivalent isotropic displacement is
      //msd():
      Optional<std::array<double,6>> uij;
      //Eigenvalues (ascending, in angstrom^2) of the Cartesian displacement
      //tensor of the site, given exactly when uij is. Their mean is msd():
      Optional<UijEigenvalues> uijEigenvalues;
    };
    using AtomSites = std::vector<Site>;
    const AtomSites& sites() const noexcept { return m_sites; }

    //Mean-square-displacements (a.k.a. "U_iso") in angstrom^2 is optional. Note
    //that this is the displacement projected onto a linear axis, for direct
    //usage in isotropic Debye-Waller factors:
    constexpr const Optional<double>& msd() const noexcept { return m_msd; }

    //Debye temperature is optional::
    constexpr const Optional<DebyeTemperature>& debyeTemp() const noexcept { return m_dt; }

    //Corresponding DynamicInfo object on the same Info (returns nullptr if not available):
    const DynamicInfo* correspondingDynamicInfo() const { return m_dyninfo; }

    //Constructor:
    AtomInfo( IndexedAtomData, AtomPositions&&,
              Optional<DebyeTemperature>, Optional<double> msd,
              double occupancy = 1.0 );
    AtomInfo( IndexedAtomData, AtomSites&&,
              Optional<DebyeTemperature>, Optional<double> msd,
              double occupancy = 1.0 );
  private:
    IndexedAtomData m_iad;
    Optional<DebyeTemperature> m_dt;
    Optional<double> m_msd;
    double m_occupancy = 1.0;
    std::vector<Pos> m_pos;
    std::vector<Site> m_sites;
    const DynamicInfo* m_dyninfo = nullptr;
    std::shared_ptr<const detail::AtomInfoExtra> m_extra;//reserved
  public:
    //Implementation details for builder infrastructure (todo: avoid with proper
    //builder-pattern for AtomInfo objects):
    void detail_setupLink(DynamicInfo*);
    std::vector<Pos>& detail_accessPos() { return m_pos; }
    std::vector<Site>& detail_accessSites() { return m_sites; }
  };

  //NB: VSCode std::vectors does not support move-only objects apparently, so we
  //are using our own SmallVector for AtomInfoList:
  using AtomInfoList = SmallVector<AtomInfo,4>;
  using AtomList = AtomInfoList;//obsolete alias

  class NCRYSTAL_API DynamicInfo : public UniqueID {
  public:
    DynamicInfo(double fraction, IndexedAtomData, Temperature);
    virtual ~DynamicInfo() = 0;//Make abstract
    double fraction() const;
    void changeFraction(double f) { m_fraction = f; }
    Temperature temperature() const;//same as on associated Info object

    //T_eff (mean kinetic energy of the atom is (3k/2)*T_eff):
    Temperature effectiveTemperature() const;

    const IndexedAtomData& atom() const { return m_atom; }
    AtomDataSP atomDataSP() const { return m_atom.atomDataSP; }
    const AtomData& atomData() const { return m_atom.data(); }

    //Corresponding AtomInfo object on the same Info (nullptr if not available):
    const AtomInfo* correspondingAtomInfo() const { return m_atomInfo; }

    void detail_setEffectiveTemperature( Temperature );//for InfoBuilder

  private:
    double m_fraction;
    IndexedAtomData m_atom;
    Temperature m_temperature;
    Temperature m_teff;
    AtomInfo* m_atomInfo = nullptr;
    std::shared_ptr<const detail::DynamicInfoExtra> m_extra;//reserved
    friend class AtomInfo;
  };

  //NB: VSCode std::vectors does not support move-only objects apparently, so we
  //are using our own SmallVector for DynamicInfoList:
  typedef SmallVector<std::unique_ptr<DynamicInfo>,4> DynamicInfoList;

  class NCRYSTAL_API DI_Sterile final : public DynamicInfo {
    //Class indicating elements for which inelastic neutron scattering is absent
    //or disabled.
  public:
    using DynamicInfo::DynamicInfo;
    virtual ~DI_Sterile();
  };

  class NCRYSTAL_API DI_FreeGas final : public DynamicInfo {
    //Class indicating elements for which inelastic neutron scattering should be
    //modelled as scattering on a free gas.
  public:
    using DynamicInfo::DynamicInfo;
    virtual ~DI_FreeGas();
  };

  class NCRYSTAL_API DI_ScatKnl : public DynamicInfo {
  public:
    //Base class for dynamic information which can, directly or indirectly,
    //result in a SABData scattering kernel. The class is mostly semantic, as no
    //SABData access interface is provided on this class, as some derived
    //classes (e.g. VDOS) need dedicated algorithms in order to create the
    //SABData object. This class does, however, provide a unified interface for
    //associated data which is needed in order to use the SABData for
    //scattering. Currently this is just the grid of energy points for which SAB
    //integration will perform analysis and caching.
    virtual ~DI_ScatKnl();

    //If source dictated what energy grid to use for caching cross-sections,
    //etc., it can be returned here. It is ok to return a null ptr, leaving the
    //decision entirely to the consuming code. Grids must have at least 3
    //entries, and grids of size 3 actually indicates [emin,emax,npts], where
    //any value can be 0 to leave the choice for the consuming code. Grids of
    //size >=4 must be proper grids.
    typedef std::shared_ptr<const VectD> EGridShPtr;
    virtual EGridShPtr energyGrid() const = 0;
  protected:
    using DynamicInfo::DynamicInfo;
  };

  class NCRYSTAL_API DI_ScatKnlDirect : public DI_ScatKnl {
  public:
    //Pre-calculated scattering kernel which at most needs a conversion to
    //SABData format before it is available. For reasons of efficiency, this
    //conversion is actually not required to be carried out before calling code
    //calls the MT-safe ensureBuildThenReturnSAB().
    //
    //It can optionally provide the effective temperature and the mean squared
    //displacement (msd, in Aa^2). If not provided, NCrystal may try to estimate
    //them from the kernel when needed:
    struct TeffMSD {
      Optional<Temperature> effectiveTemperature;
      double msd = -1.0;//>0: the msd value, 0: unavailable, -1: may be estimated
    };
    using DI_ScatKnl::DI_ScatKnl;
    DI_ScatKnlDirect( double fraction, IndexedAtomData, Temperature, TeffMSD );
    virtual ~DI_ScatKnlDirect();

    //The provided values (see above):
    const TeffMSD& providedTeffMSD() const noexcept { return m_teffmsd; }

    //Use ensureBuildThenReturnSAB to access the scattering kernel:
    std::shared_ptr<const SABData> ensureBuildThenReturnSAB() const;

    //check if SAB is already built:
    bool hasBuiltSAB() const;

  protected:
    //Implement in derived classes to build the completed SABData object (will
    //only be called once and in an MT-safe context, protected by per-object
    //mutex):
    virtual std::shared_ptr<const SABData> buildSAB() const = 0;
  private:
    mutable std::shared_ptr<const SABData> m_sabdata;
    mutable std::mutex m_mutex;
    TeffMSD m_teffmsd;
  };

  class NCRYSTAL_API DI_VDOS : public DI_ScatKnl {
  public:
    //For a solid material, a phonon spectrum in the form of a Vibrational
    //Density Of State (VDOS) parameterisation, can be expanded into a full
    //scattering kernel. The calling code is responsible for doing this,
    //including performing choices as to grid layout, expansion order, etc.
    using DI_ScatKnl::DI_ScatKnl;
    virtual ~DI_VDOS();
    virtual const VDOSData& vdosData() const = 0;

    //The above vdosData() function returns regularised VDOS. The following
    //functions provide optional access to the original curves (returns empty
    //vectors if not available):
    virtual const VectD& vdosOrigEgrid() const = 0;
    virtual const VectD& vdosOrigDensity() const = 0;
  };

  class NCRYSTAL_API DI_VDOSDebye final : public DI_ScatKnl {
  public:
    //An idealised VDOS spectrum, based on the Debye Model in which the spectrum
    //rises quadratically with phonon energy below a cutoff value, kT, where T
    //is the Debye temperature (which must be available on the associated Info
    //object).
    DI_VDOSDebye( double fraction,
                  IndexedAtomData,
                  Temperature temperature,
                  DebyeTemperature debyeTemperature );
    virtual ~DI_VDOSDebye();
    DebyeTemperature debyeTemperature() const;
    EGridShPtr energyGrid() const override { return nullptr; }
  private:
    DebyeTemperature m_dt;
  };

}


////////////////////////////
// Inline implementations //
////////////////////////////

namespace NCRYSTAL_NAMESPACE {
  inline double DynamicInfo::fraction() const { return m_fraction; }
  inline Temperature DynamicInfo::temperature() const { return m_temperature; }
  inline Temperature DynamicInfo::effectiveTemperature() const { return m_teff; }
  inline DI_VDOSDebye::DI_VDOSDebye( double fr, IndexedAtomData aaa, Temperature tt, DebyeTemperature dt )
    : DI_ScatKnl(fr,std::move(aaa),tt),m_dt(dt) { nc_assert(m_dt.get()>0.0); }
  inline DebyeTemperature DI_VDOSDebye::debyeTemperature() const { return m_dt; }
  inline const AtomData& IndexedAtomData::data() const ncnoexceptndebug { return atomDataSP; }
  inline bool IndexedAtomData::operator<(const IndexedAtomData& o) const ncnoexceptndebug {
    //Sanity check (same index means same AtomData instance on a single-phase
    //info object, multi-phase objects have invalid indices):
    nc_assert( atomDataSP == o.atomDataSP || index != o.index || ( index.isInvalid() && o.index.isInvalid() ) );
    nc_assert( atomDataSP!=nullptr );
    nc_assert( o.atomDataSP!=nullptr );
    return ( index.isInvalid()
             ? ( *atomDataSP == *o.atomDataSP
                 ? atomDataSP->getUniqueID() < o.atomDataSP->getUniqueID()
                 : *atomDataSP < *o.atomDataSP )
             : index < o.index );
  }
  inline bool IndexedAtomData::operator==(const IndexedAtomData& o) const ncnoexceptndebug {
    nc_assert( atomDataSP == o.atomDataSP || index != o.index || ( index.isInvalid() && o.index.isInvalid() ) );
    nc_assert( atomDataSP!=nullptr );
    nc_assert( o.atomDataSP!=nullptr );
    return index.isInvalid()
      ? atomDataSP->getUniqueID() == o.atomDataSP->getUniqueID()
      : index == o.index;
  }
  inline AtomIndex AtomIndex::createInvalidObject() { return AtomIndex{std::numeric_limits<unsigned>::max()}; }
  inline constexpr bool AtomIndex::isInvalid() const noexcept { return get() == std::numeric_limits<unsigned>::max(); }
  inline std::ostream& operator<< ( std::ostream& os, const IndexedAtomData& ai) {
    os<<"Atom(descr=\""<<ai.data().description(false)<<"\",index="<<ai.index<<")";
    return os;
  }
  inline HKLList::const_iterator HKLList::begin() const noexcept
  {
    return { this, 0 };
  }

  inline HKLList::const_iterator HKLList::end() const noexcept
  {
    return { this, m_fam.size() };
  }

  inline const HKL& HKLList::explicitHKL( std::size_t i, unsigned j ) const
  {
    nc_assert( m_type == HKLInfoType::ExplicitHKLs && i < m_fam.size() );
    nc_assert( j < m_fam[i].multiplicity / 2 );
    return m_hkls[ m_mstart[i] + j ];
  }

  inline const HKLInfo::Normal& HKLList::explicitNormal( std::size_t i,
                                                         unsigned j ) const
  {
    nc_assert( m_type == HKLInfoType::ExplicitNormals && i < m_fam.size() );
    nc_assert( j < m_fam[i].multiplicity / 2 );
    return m_normals[ m_mstart[i] + j ];
  }

  template<class TCmp>
  inline void HKLList::sortFamilies( TCmp cmp )
  {
    //Indices are sorted, and the families and their members are then
    //permuted accordingly:
    std::vector<std::uint32_t> order;
    order.reserve( size() );
    for ( std::size_t i = 0; i < size(); ++i )
      order.push_back( static_cast<std::uint32_t>( i ) );
    std::sort( order.begin(), order.end(),
               [this,&cmp]( std::uint32_t a, std::uint32_t b )
               { return cmp( (*this)[a], (*this)[b] ); } );
    permuteFamilies( order );
  }

  template<class TPred>
  inline void HKLList::eraseFamiliesIf( TPred pred )
  {
    std::vector<bool> remove;
    remove.reserve( size() );
    bool any = false;
    for ( std::size_t i = 0; i < size(); ++i ) {
      remove.push_back( pred( (*this)[i] ) );
      any = any || remove.back();
    }
    if ( any )
      eraseFamilies( remove );
  }

  inline std::ostream& operator<< ( std::ostream& os, const HKLInfoType& ht )
  {
    switch( ht ) {
    case HKLInfoType::SymEqvGroup: return os << "SymEqvGroup";
    case HKLInfoType::ExplicitHKLs: return os << "ExplicitHKLs";
    case HKLInfoType::ExplicitNormals: return os << "ExplicitNormals";
    case HKLInfoType::Minimal: return os << "Minimal";
    };
    nc_assert_always(false);
    return os;
  }


}

#endif
