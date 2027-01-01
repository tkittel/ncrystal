# Atomic data: scattering lengths, cross sections, masses, mixtures

## Summary

Every element or isotope in a material is represented by an `AtomData`
object carrying its average mass, coherent scattering length $b_{coh}$,
bound incoherent cross section $\sigma_{inc}$ and thermal capture cross
section $\sigma_{abs}$, from which the coherent, total and free cross
sections follow. The built-in database has 381 entries (natural elements and
isotopes, Sears-based scattering data and AME2016 masses); files and
cfg-strings can override values, define unknown isotopes, and build mixtures
of elements and isotopes (enrichment, doping, substitutional disorder) whose
effective constants, including the disorder contribution to the incoherent
cross section, are computed exactly. In addition, `AtomData` objects provide
curves of how scattering lengths and cross sections depend on the neutron
energy, including resonances (not used by the scattering and absorption
processes). The data can be browsed from the command line and Python.

Code: `ncrystal_core/include/NCrystal/interfaces/NCAtomData.hh`,
`ncrystal_core/src/atomdb/`.

## Physics

For a mixture of components with fractions $f_i$ (by count):

- mass $\bar m = \sum_i f_i m_i$ and coherent scattering length
  $\bar b = \sum_i f_i b_i$ (averages, with complex $b_i$);
- coherent cross section $\sigma_{coh} = 4\pi|\bar b|^2$;
- incoherent cross section
  $\sigma_{inc} = \sum_i f_i\sigma_{inc,i} + 4\pi\big(\sum_i f_i |b_i|^2 - |\bar b|^2\big)$,
  i.e. the average of the components' spin/isotope incoherence plus the
  variance of the scattering length over the mixture, which is exactly the
  Laue diffuse scattering of random substitution (CPC 2020 eqs. 13-16);
- total bound scattering $\sigma_b = \sigma_{coh} + \sigma_{inc}$, and free
  cross sections $\sigma_{free} = \sigma_b (A/(1+A))^2$ with $A = \bar m/m_n$
  (used by the free-gas model, chapter 34);
- capture $\sigma_{abs}$ at 2200 m/s, averaged (chapter 40).

The database has the real part of scattering lengths. The imaginary part
follows from the absorption cross section with the optical theorem,
$\mathrm{Im}\,b = -k\sigma_{abs}/4\pi$, which is $-2.78\cdot10^{-4}$ fm per barn
of absorption at 2200 m/s. It is included in all cross sections, but not in
structure factors. It only matters for strong absorbers: it adds 5e-10 b to
$\sigma_{coh}$ of Al, 0.06 b for Cd, and 24 b for Gd. Internally lengths are
stored in $\sqrt{\mathrm{barn}} = 10$ fm so that $\sigma = 4\pi|b|^2$ without
conversion factors.

### Energy dependency

`AtomData::createEnergyDependencyData` provides four curves for a given
temperature: the real and imaginary part of the coherent scattering length, the
incoherent cross section, and the absorption cross section times
$\sqrt{E}$ (which is constant for 1/v absorption). The curves have the
same values as the constants above at 2200 m/s, and are based on
ENDF/B-VIII.1:

- Individual resonances up to 1 keV (100 eV for U235), with the exact
  average over the thermal motion of a free atom.
- Smooth curves above that, and for the summed effect of all other resonances.
- At low energy, scattering lengths are constant and absorption follows 1/v,
  unless there is a resonance nearby. For several elements, however, the cross
  section tables in ENDF/B-VIII.1, which supplement the resonances, also vary at
  low energy where no resonance can explain it, and these variations appear to
  be artefacts. NCrystal therefore takes the resonances from ENDF, and otherwise
  assumes constant scattering lengths and 1/v absorption below 20 eV. The
  exceptions are He3, Li6 and B10, where the tables are used. One term in the
  resonance parameters of Sr88 is left out, since measurements of Sr do not
  agree with it.
- Ta180 is the long-lived excited state, which is the one in natural Ta.
- Curves of natural elements are averages over the isotopes, and those of
  mixtures are averages over the components at each energy, with the same
  formulas as above.
- H3 and U233 have no resonance data, and are constant.

In total, the curves of isotopes agree with ENDF/B-VIII.1 (apart from the tables
mentioned above) within 0.01% below 5 eV, 0.1% from 5 to 20 eV and 1% above, up
to where the smooth curves take over. Errors are larger for a few isotopes,
mostly where resonances almost cancel all scattering.

## The database

- 381 entries keyed by $(Z, A)$ with $A = 0$ for the natural element:
  mass, $b_{coh}$, $\sigma_{inc}$, $\sigma_{abs}$, and the natural abundance of
  isotopes.
- Scattering data from the ATI Vienna "Table of coherent scattering lengths
  and cross sections" (the recommended values of Landolt-Bornstein I/16A
  and Rauch/Waschkowski, following Sears 1992), parsed from its HTML table;
  isotope masses from AME2016 (Huang et al., Chinese Physics C 41 (2017)
  030002).
- Natural abundances from "Isotopic compositions of the elements 2024" of the
  CIAAW. For He, and for elements which only have ranges there (H, Li, B, C, N,
  O, Mg, Si, S, Cl, Ar, Br, Tl, Pb), those of the 2009 edition (Berglund and
  Wieser 2011) are used. They give the masses of natural elements, the
  absorption of natural He, Li and B, and the share of each isotope in the
  curves of natural elements.
- Manual fixes documented at the end of the generated table: four legacy
  element entries kept from before 2.1.0; 33 isotopes which the table lacks; Xe
  $\sigma_{inc}$ set to 1.30 b (was 0 in the source) from a measurement of the
  total scattering (doi:10.1103/PhysRevC.100.064002).
- Nothing is published for the scattering lengths of many isotopes of Kr, Ru, Xe
  and Hg. They are from ENDF/B-VIII.1, multiplied by one factor per element
  which gives the published value of the natural element.
- Isotopic compositions other than natural are specified explicitly as
  mixtures.
- Labels: element symbols, `El<A>` for isotopes (`B10`, `Si29`), `D` and
  `T` as aliases of `H2` and `H3`, and the generic labels `X`, `X1`..`X99`
  (`X9999` in NCMAT v8) which may only denote mixtures (never carry constants
  directly).

## Inputs and configuration

- NCMAT `@ATOMDB` (v3 and later; `docs/ncmat_doc.md`): lines
  `Sym mass u b_coh fm sigma_inc b sigma_abs b` to define or override an
  element or isotope, `X is f1 A f2 B ...` to define mixtures (fractions
  summing to 1; `X is Al` as an alias; isotope labels cannot be redefined
  as mixtures), evaluated in order so that later lines can build on earlier
  ones (`B is 0.9 B10 0.1 B11` followed by `B is 0.999 B 0.001 C`). Atoms with
  values provided like this have the same energy dependency as those of the
  database, adjusted to the values provided at 2200 m/s. In v8 and later,
  `constant` turns off all energy dependency except for 1/v absorption, and
  `Ag constant` does so for a single label. In v3 to v7, `nodefaults` on the first line disables the built-in
  database (for validation). Examples: enriched boron, chromium doping of
  aluminium positions, a hydrogen-oxygen pseudo-atom `X`.
- The `atomdb=` cfg parameter with the same syntax, `:` for spaces and `@`
  between lines (`atomdb=B:is:0.95:B10:0.05:B11`, or `atomdb=constant` for a
  material without energy dependency), appended after the file's
  own `@ATOMDB`; and the `_`-separated form in the quick factories
  (`solid::B4C/2.5gcm3/B_is_0.95_B10_0.05_B11`).

## Implementation

`AtomData` objects are immutable and classified as a single isotope, a
natural element, or a composite with components; identical definitions in
different files are shared. The data behind the curves is adjusted to the values
at 2200 m/s when an `AtomData` object is created, and the most recently used
curves are cached. The data files (`NCAtomCurvesData*.hh`) are created by the
scripts in `atomdata_edep` in the ncrystal-dataprep repository, which also has a
note with all details. Python: `NCrystal.atomdata` (`atomDB(Z, A)`,
`iterateAtomDB`), `AtomData` objects from `Info.getComposition()` and
`AtomInfo.atomData` (`.coherentScatLen`, `.incoherentXS`, `.captureXS`,
`.averageMassAMU`, `.isNaturalElement`, ...), `ncrystal atomdb`
with physics selections such as `-w "absxs > 1000 and natural"`, and
`NCMATComposer.update_atomdb` / `remap_atom`.

## Validation

- `tests/scripts/atomdbpy.py` (the Python database access) and
  `ncmatparser.py` (syntax and semantics of `@ATOMDB`), the `nctool` dumps
  showing per-atom constants, and the composition tests of multiphase
  materials; `tests/data/Al_multirole.ncmat` exercises several roles of one
  element.
- The sources of the constants are reference tables; NCrystal adds no
  evaluation of its own beyond what is described above.

## Approximations and limitations

- Scattering and absorption processes use the values at 2200 m/s at all
  energies (with 1/v for absorption), and structure factors only use the real
  part of scattering lengths; no magnetic form factors, no nuclear polarisation.
- At 2200 m/s, natural elements have their own published values of $b$ and
  $\sigma$, which can differ from the average over their isotopes. Larger
  differences are found for the absorption of Ru (25%) and Os (7%).

## New or changed in 5.0.0

The database and mixture machinery date from 2.1.0 (user-modifiable atom
data). New in 5.0.0: the database is browsable (`ncrystal atomdb`,
`NCrystal.atomdata.AtomDBBrowser`), has 33 more isotopes, `AtomData` objects
provide energy dependent curves, the keyword `constant` replaces `nodefaults`,
and cross sections include the imaginary part of scattering lengths.
Partial site occupancy, currently emulated with sterile pseudo-isotope
mixtures by the composer, is to become a proper per-site property (chapter
10).

## References

- V. F. Sears, Neutron News 3 (1992) 26; Landolt-Bornstein New Series
  I/16A (2000), chapter 6; the ATI Vienna scattering-length table.
- W. J. Huang et al., "The AME2016 atomic mass evaluation (I)", Chinese
  Physics C 41 (2017) 030002 (as cited in the database generator; the mass
  table `mass16.txt`).
- CIAAW, "Isotopic compositions of the elements 2024",
  https://www.ciaaw.org/isotopic-abundances.htm
- M. Berglund and M. E. Wieser, "Isotopic compositions of the elements 2009",
  Pure Appl. Chem. 83 (2011) 397, doi:10.1351/PAC-REP-10-06-02.
- G. P. A. Nobre et al., "ENDF/B-VIII.1: Updated Nuclear Reaction Data Library
  for Science and Applications" (resonances).
- X.-X. Cai, T. Kittelmann, CPC 246 (2020) 106851, section 2.1.
