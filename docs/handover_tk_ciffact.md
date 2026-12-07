# Handover notes for the tk_ciffact branch

TEMPORARY file. Remove it before the branch is merged anywhere.

## State

- Base: `tk_volatile` at 64bed52d7.
- 29 commits plus the commit holding this file, all with the review marker
  prefix in their subject.
- The 28 commits up to "changelog input for the CIF loader and related
  changes" were each built and tested on their own (`ncdevtool sb -t` and
  `ncdevtool check` without the marker word check).
- The last code commit ("temperatures rounded to 15 digits, encoded in
  kelvin") was tested at the tip only.
- The long tests (`ncdevtool sb --long -t`) were not rerun after the last
  code commit. Rerun them before merging.

## What the branch contains

In commit order.

Small fixes of existing code:

1. `ncconstexpr_gcd` as a loop, `ncconstexpr_lcm` without overflow.
2. Include guard check also covers private headers under `src/`.
3. Comment of `streamWrappedText`.
4. "orthorhombic" in the NCMATComposer header.
5. `NCMATComposer.get_cache_key` removed (it always raised TypeError).
6. `RCBase` releases its C++ object with `weakref.finalize`.
7. `SGSymmetry::get` cache held by `unique_ptr`, so it is freed at exit.
8. sgsym `fmtcoords` query rejects non-finite values.
9. Cell metric cofactors independent of floating point contraction.
10. Explicit FMA in the uij utilities, Jacobi rotations for the Ucart
    eigenvalues.

Speed of symmetry checks:

11. Periodic grid for `checkStructureSymmetry` and
    `groupPositionsIntoOrbits` (`NCSGPeriodicGrid.hh`).
12. Benchmark app `sb_ncdev_benchsgcheck`.

Infrastructure for the CIF work:

13. `RAWMODE` keyword for query arguments.
14. Query handles: C++ objects kept between queries, Python `QueryHandle`.
15. `format_chemform` via a `util chemform` query.
16. `FactCfg`: `directParse` and open range bounds.
17. NCMAT v8 from the quick factories, generic labels up to X9999.
18. Structure refiners registered by name, spglib registered from Python.
19. `ncmat` query for compositions, labels and element fractions.
20. NCMATComposer always verifies, and sorts sites by label.

CIF loading in C++:

21. C++ CIF loader and NCMAT writer with the `cif.*` options. The Python
    `CIFLoader`, `NCMATComposer.from_cif` and `cif2ncmat` use it.
22. `CIFLoader` and `NCMATComposer` as context managers.
23. Faster and more robust spglib refinement.
24. CIF files in cfg-strings (the `stdcif` factory).
25. `long_cifsynth` tests and more synthetic CIF files.

Docs and changelog input:

26. Docs for NCMAT v8 generic labels.
27. Docs for the C++ CIF loader and CIF files in cfg-strings.
28. Changelog input (`docs/changes_for_changelog_ciffact.txt`).

Temperatures:

29. Temperatures rounded to 15 digits and always encoded in kelvin.

## Behaviour changes

The changelog input file lists those of commits 1 to 28. Commit 29 is not in
any changelog input (by decision, as the changelog is to be rewritten):

- All temperatures of cfg variables and gas mixture requests are rounded to
  15 significant digits.
- They are always encoded in strings as the number in kelvin. `temp=100F` is
  normalised to `temp=310.927777777778`.
- Gas mixture requests are re-encoded in kelvin (`25C` becomes `298.15K`).
- Conversions from Celsius or Fahrenheit leave no rounding error behind
  (`-223.15C` is 50K).

## Commits to fold into tk_volatile commits

These correct code introduced by `tk_volatile` commits which are still under
review. The targets were found from the commits which last wrote the changed
lines, so the two split cases deserve a second look.

| Commit here | Target on tk_volatile |
|---|---|
| 8, sgsym `fmtcoords` query rejects non-finite values | 50b99b4f4, sgsym fractional coordinates for data files |
| 9, cell metric cofactors | 9098ce605, NCMAT uij on @ATOMSITES lines |
| 10, explicit FMA in uij utilities | mostly 1f30a27c8, incoherent elastic scattering with anisotropic displacements, the rest 9098ce605 |
| 29, temperatures | mostly b3e2709ac, cfg-string variables provided by factories, the gas mixture part cfd02cd93, pressure and density units in cfgutils |

Notes:

- Commit 29 is at the tip. Moving it earlier needs a split, since it also
  changes reference log lines which only exist after commits 21 and 24 (the
  CIF notice in `cif2ncmat.log`, and the `cif.*` lines of `app_factcfgvars`).
- In commit 2 only the guard of `NCGaussOnSphere_FMA.hh` touches a commit
  under review (71cda4fd1). The rest is older code, so it is best kept whole.
- Commits 1, 3 to 7, 11 and 12 concern older code or are new work, and stay
  as commits of their own.

## Decisions taken, so they are not reopened by accident

- Objects are released at interpreter exit as before.
- The refiner defaults are kept, with a note in the docs.
- `cif2ncmat --tol` stays removed, with no special handling of old usage.
- The `long_cifsynth` reference logs are kept as they are.
- `NCMATComposer` stays a context manager (it is meant to own a C++ query
  handle later).
- `cif2ncmat --debyetemp` warns with a plain warning, since a deprecation
  warning prints a source path in command-line output.
- Temperatures are never encoded with a Celsius or Fahrenheit unit.

## Open topics

- Whether to drop `cif2ncmat --valplot`.
- A design note for mmCIF and CIF 2.0 support.
- The marker comment at `units_temperature::rounded` (`NCCfgTypes.hh`):
  consider the same rounding for the other variables with units, and then
  whether `ValDbl` still needs to store a string next to the value. Today a
  value of those variables can still have two string encodings (`mos=2deg`
  and the same number in radians).
- One body line of a commit message is 77 columns wide (in commit 16).

## How the per-commit testing was done

For each commit in order: check it out, run `ncdevtool check` without the
marker word check and `ncdevtool sb -t`, and if a reference log differs only
because of an earlier commit, take the new output as the log of that commit.
The resulting trees are chained into a new history with the same messages.
One pass over the 28 commits takes about two hours.
