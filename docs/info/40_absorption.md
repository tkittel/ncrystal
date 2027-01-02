# Absorption

## Summary

NCrystal is a scattering library, but applications such as McStas or the
virtual-API users need the full interaction, so an absorption process is
provided. It adds up the absorption of the atoms in the material, including
resonances (chapter 43). Away from resonances this is the usual $1/v$ law.
Absorption factories are pluggable, so a plugin can replace the model.

Code: `ncrystal_core/src/absorb/`, `ncrystal_core/src/absfact/`.

## Physics

For a neutron of speed $v$ and a $1/v$ absorber,
$\sigma_{abs}(v) = \sigma_{2200}\,(2200\ \mathrm{m/s})/v$, i.e.
$\sigma_{abs}(E) = c/\sqrt{E}$ with $c = \sigma_{2200}\sqrt{E_{2200}}$,
$E_{2200} = 0.0253$ eV. This is exact for pure $s$-wave capture far from
resonances, and a good approximation for most materials at thermal energies.
It is wrong near resonances: at 1 meV, the absorption of Cd is 0.77 times what
$1/v$ from the value at 2200 m/s would give, at 1 eV it is 0.04 times, and for
Ag it is 1.3 times at 1 eV.

For a material, $\sigma_{abs}(E) = \sum_i f_i c_i(E)/\sqrt{E}$, where $f_i$ is
the fraction of atoms, and $c_i(E)$ the curve of the atom from chapter 43. The
curves include the thermal motion of the atom, as that of a free atom at the
effective temperature $T_{eff}$ (chapter 35), since this has the same mean
kinetic energy as the atom in the material. Materials with several phases are
the sum over the phases, weighted with the fraction of atoms in each.

The value at 2200 m/s on the `Info` object is the average of the constants
in the atom database, and does not depend on temperature. Near resonances, the
absorption process can differ slightly from it at 2200 m/s, since it depends on
temperature (e.g. for Cd by -0.4% at 20 K and 0.5% at 600 K).

## Inputs and configuration

- The atom database, overridable per file (`@ATOMDB`) or per cfg-string
  (`atomdb=`, chapter 43), e.g. `atomdb=B:is:0.95:B10:0.05:B11` for enriched
  boron. The keyword `constant` gives pure $1/v$.
- `absnfactory` selects another registered absorption factory (plugins). Like
  for scattering, factories only need to consider single-phase materials.
- `comp`/`elas`/`inelas` do not affect absorption; it is a separate
  `Absorption` process, created by `createAbsorption(cfg)` and combined with
  scattering by the application (MiniMC applies it as weight attenuation
  with its `absorption=0|1` engine option).

## Implementation

The curves are cubic polynomials between energies chosen for each atom, and the
format of tabulated cross sections (chapter 61) can represent
$c_i(E)/\sqrt{E}$ exactly. All atoms of a material therefore end up in one
table (`AbsTabulated`), which is the exact sum, and so do the phases of a
material. A single evaluation thus takes the same time no matter how many atoms
or phases there are. If all curves are constant, the process `AbsOOV` is used
instead, which just returns $c/\sqrt{E}$.

## Validation

- CPC 2020 paper section 5: Geant4 plugin absorption identical to Geant4's
  own; EXFOR total cross sections (Mo, Ni, Zn, UO$_2$, Sn) with absorption
  included.
- Repository: `tests/src/app_absorb` compares with the sum over the curves of
  the atoms; the `nctool` cross-section dumps and `.log` tests for all
  stdlib materials include the absorption column; `tests/scripts/atomdbpy.py`
  and the `@ATOMDB` cases of `ncmatparser.py` cover the composition
  averaging.

## Approximations and limitations

- No $(n,\alpha)$ or $(n,p)$ versus $(n,\gamma)$ distinction. Capture and
  fission are both absorption.
- The thermal motion in resonances is that of a free atom at $T_{eff}$.
- Atoms without resonance data follow $1/v$ (chapter 43).
- McStas components for powders and single crystals, and McStas Union, only
  take a value at 2200 m/s and assume $1/v$. Files and instrument code created
  for these give a warning for materials where this is not a good
  approximation.

## New or changed in 5.0.0

Absorption was pure $1/v$ before 5.0.0 (section 2.6 of the CPC 2020 paper).
New in 5.0.0: energy dependent absorption including resonances, a separate
factory for multi-phase materials, the capture cross sections of the atom
database are browsable (`ncrystal atomdb`), and absorption appears in the
filter tables.

## References

- X.-X. Cai, T. Kittelmann, CPC 246 (2020) 106851, section 2.6 and section
  5 (Geant4 comparison, EXFOR).
- V. F. Sears, "Neutron scattering lengths and cross sections", Neutron
  News 3 (1992) 26 (the source of the thermal capture cross sections via
  the ATI Vienna table).
