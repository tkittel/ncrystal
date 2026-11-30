# Changelog input: cfg-string variables provided by factories

To be curated into the CHANGELOG at release time.

## Cfg-string variables from factories

* Factories, including those of plugins, can provide their own cfg-string
  variables, written as `<prefix>.<name>` (e.g.
  `"somefile.ncmat;dummyplugin.cutoffshape=smooth"`). Values are normalised
  like those of the built-in variables, and the variables are listed with the
  built-in ones in the parameter documentation and in the `"pars"` and
  `"allpars"` JSON entries of MatCfg objects. Floating point values must be
  finite.
* An Info variable which was not used by the factory loading the material (or,
  for a variable set on a single phase, that phase) is an error.
* The example plugin (`examples/plugin`) shows how to provide such a variable.

## Changed output

* Normalised cfg-strings write temperatures in kelvin (`temp=20C` becomes
  `temp=293.15`).
* Numbers are written more compactly, in C++ and in the Python module: 16
  digits when enough to give back the same value, compact exponents (`1e-5`,
  `1e6`), and the exponent form for very large or small values or when it is
  at least 2 characters shorter (`1e5`, but `1000` and `0.00012`).

## Fixes

* Values in units like `meV`, `neV` and `kgm3` are now exact (`7meV` is exactly
  `7e-3 eV`). The same for meV energies, thicknesses and km output in minimc.

## Units

* New pressure units (Pa, hPa, mbar, kPa, bar, atm) for cfg-string variables,
  with a `FactCfg::VarPressure` helper for factory variables (values must be
  greater than 0 and less than 1e15 Pa).
* Gas mixtures (`gasmix::`) parse pressures, temperatures and densities with the
  same code as cfg-strings. This fixes `hPa` and `kPa` (which did not work) and
  makes `kgm3` exact. Re-encoded gas mixtures use bar, kPa, hPa or Pa (the
  largest unit in which the value is at least 1) or atm if shorter, so
  `CO2/10bar` stays `CO2/10bar`, and densities in gcm3 if at least 1, otherwise
  in kgm3.
* The `density` cfg-string parameter accepts whitespace before the unit, like
  other parameters (e.g. `density=2 gcm3`).
* MiniMC energies accept the same units as cfg-strings (now also `neV`).

## Infinite values

* Infinite values in cfg-strings (e.g. `dcutoffup=inf`) must be written as
  `inf`, `+inf` or `-inf`, without a unit. Other spellings like `INF`,
  `Infinity` or `inf Aa` are rejected, with a hint.

## Plugins

* The use of the `ncrystal-pluginmanager` command can now also be disabled at
  run time, by setting the `NCRYSTAL_DISABLE_CMDLINEPLUGINMGR` environment
  variable (in addition to the existing build-time define of the same name).

## C++ API (plugin developers)

* New virtual methods `cfgVarPrefix()` and `cfgVarDefs()` in the factory base
  classes (`NCFactImpl.hh`), and helper classes for defining variables in
  `NCrystal/internal/cfgutils/NCFactCfg.hh` (`FactCfg::VarDbl`,
  `FactCfg::VarLength`, `FactCfg::VarChoice`, ...). Plugins must be rebuilt.
* New `FactCfg::VarDef` class in `NCTypes.hh`, and new overloads of
  `createInfo`, `createScatter` and `createAbsorption` taking `NoUnusedCheck`,
  which skip the check for unused variables.
* Numeric variables (`FactCfg::VarDbl`, `VarLength`, `VarTemp`) can exclude
  either end of their range (`FactCfg::Bounds`), and the new `directParse`
  method of variables checks and converts a value given outside a cfg-string
  (e.g. from a command-line option).
