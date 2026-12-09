# Handover notes for the tk_morecif branch

TEMPORARY file. Remove it before the branch is merged anywhere.

## State

- Base: `tk_volatile` at 2378584d6.
- 73 commits: commit 0, fixing a test on `tk_volatile` which Clang rejects
  (`app_vdosdebyesglph`), then the work of the former `tk_ciffact` (1-29)
  and `tk_mmcif` (30-63) branches, eight new commits (64-71) and the commit
  adding this file (72). All but the last have the review marker prefix in
  their subject. Fixes from the review of `tk_ciffact` and `tk_mmcif` are
  folded into the commits they concern.
- Built at every commit with GCC (`ncdevtool sb` and `ncdevtool check`),
  running the tests whose sources, logs or data each commit touches. Code
  and data commits split from their tests build, but tests whose logs only
  change in the following tests commit fail in between.

## What the branch contains

In commit order.

Small fixes of existing code:

1. `ncconstexpr_gcd` as a loop, `ncconstexpr_lcm` without overflow.
2. Include guard check also covers private headers under `src/`.
3. Comment of `streamWrappedText`.
4. "orthorhombic" in the NCMATComposer header and an NCLatticeUtils comment.
5. `NCMATComposer.get_cache_key` removed (it always raised TypeError).
6. `RCBase` releases its C++ object with `weakref.finalize`.
7. `SGSymmetry::get` cache held by `unique_ptr`, so it is freed at exit.
8. sgsym `fmtcoords` query rejects non-finite values.
9. Cell metric cofactors independent of floating point contraction.
10. Explicit FMA in the uij utilities (also in the Jacobi rotations for
    the Ucart eigenvalues), and a table of cos^2 values in `directionalMSDs`.

Speed of symmetry checks:

11. Periodic grid for `checkStructureSymmetry` and
    `groupPositionsIntoOrbits` (`NCSGPeriodicGrid.hh`).
12. Benchmark app `sb_ncdev_benchsgcheck`.

Infrastructure for the CIF work:

13. `RAWMODE` keyword for query arguments.
14. Query handles: C++ objects kept between queries, Python `QueryHandle`.
15. `format_chemform` via a `util chemform` query.
16. `FactCfg`: `directParse` and open range bounds.
17. Generic labels up to X9999 from NCMAT v8.
18. Structure refiners registered by name, spglib registered from Python.
19. `ncmat` query for compositions, labels and element fractions.
20. NCMATComposer always verifies, and sorts sites by label.

CIF loading in C++:

21. C++ CIF loader and NCMAT writer with the `cif.*` options. The Python
    `CIFLoader`, `NCMATComposer.from_cif` and `cif2ncmat` use it. Sites
    are grouped by linked values (`NCLinkedGroups`) without quadratic
    scaling: 100000 sites take well under a second in the cases tried.
22. `CIFLoader` and `NCMATComposer` as context managers.
23. Faster and more robust spglib refinement.
24. CIF files in cfg-strings (the `stdcif` factory).
25. `long_cifsynth` tests and more synthetic CIF files.

Docs and changelog input:

26. Docs for NCMAT v8 generic labels.
27. Docs for the C++ CIF loader and CIF files in cfg-strings.
28. Changelog input (`docs/changes_for_changelog_ciffact.txt`).

Temperatures:

29. Temperatures rounded to 15 digits and always encoded in kelvin, and
    the exact decimal value for Celsius.

From `tk_mmcif`, in groups of code, data, tests, docs and changelog input:

30-37. CIF items under their dotted names, `isSimpleUTF8`, CIF 2.0 syntax.
38-42. The `cif.block` option.
43-47. CIF setting codes (`_space_group.IT_coordinate_system_code`).
48-49. CIF temperature tags named as written in messages.
50-54. Macromolecular (mmCIF) data without missing atoms. Missing H or D
       atoms of amino acids are counted for each alternative position.
55-58. mmCIF temperatures, averaging several experiments.
59-61. mmCIF matrices accepted within 0.5% of the cell lengths.
62-63. `StrView`: char arrays always use `strlen`.

New:

64-65. Errors about ambiguous space group symbols suggest two different
       settings (for "R 3" both were "146:h"), and its test log.
66-67. "orthorhombic" in five data files, and the test logs.
68.    AGENTS.md: numbers are never formatted or parsed with printf,
       strtod or streams directly in library code.
69.    Iterator loop in `resolveUisoTemperature`, as cppcheck 2.22 wrongly
       reports `objectIndex` for the index loop.
70.    New workflow `onlinedb.yml` (push, pull request and schedule) for
       the tests fetching from COD.
71.    `basictest_win` converts a fake COD entry from a local file cache,
       so no other workflow uses the network.

72. This file.

## Behaviour changes

The changelog input files list those of commits 1 to 28 and 30 to 61.
Commit 29 is not in any changelog input (by decision, as the changelog is to
be rewritten):

- All temperatures of cfg variables and gas mixture requests are rounded to
  15 significant digits.
- They are always encoded in strings as the number in kelvin. `temp=100F` is
  normalised to `temp=310.927777777778`.
- Gas mixture requests are re-encoded in kelvin (`25C` becomes `298.15K`).
- Celsius values give the exact decimal value in kelvin (`-223.15C` is
  50K, `-273.14C` is 0.01K).

## Commits to fold into tk_volatile commits

These correct code introduced by `tk_volatile` commits which are still under
review. The targets were found from the commits which last wrote the changed
lines, so the two split cases deserve a second look.

| Commit here | Target on tk_volatile |
|---|---|
| 0, no lambda capture in `app_vdosdebyesglph` | f03d8e7df, VDOSDebyeSglPhSampler |
| 8, sgsym `fmtcoords` query rejects non-finite values | 758f4e68f, sgsym fractional coordinates for data files |
| 9, cell metric cofactors | 9098ce605, NCMAT uij on @ATOMSITES lines |
| 10, explicit FMA in uij utilities | mostly 74b3013da, incoherent elastic scattering with anisotropic displacements, the rest 9098ce605 |
| 29, temperatures | mostly 98e9e754e, cfg-string variables provided by factories, the gas mixture part 1646ce908, pressure and density units in cfgutils |
| 64 and 65, two different settings suggested for ambiguous space group symbols | c769dceb3, CIF space group override also accepts Hall symbols |
| 69, iterator loop in `resolveUisoTemperature` | 6f4ea805c, CIF Uiso temperature decided in C++ |
| 21, only the wording of the warning when a higher symmetry is adopted (". Setting X will be used instead." in `NCCIFSites.cc`, and its log lines) | 55531dbf6, CIF higher symmetry in the same coordinates adopted |

Notes:

- Commit 29 changes reference log lines which only exist after commits 21
  and 24 (the CIF notice in `cif2ncmat.log`, and the `cif.*` lines of
  `app_factcfgvars`), so moving it earlier needs a split.
- In commit 2 only the guard of `NCGaussOnSphere_FMA.hh` touches a commit
  under review (6ef3bc7a9). The rest is older code, so it is best kept whole.
- Commits 62 and 63 (`StrView`) are general infrastructure, only placed here
  for convenience. They belong on `tk_volatile` as commits of their own,
  as do commits 68 (AGENTS.md), 70 and 71 (workflows).
- Commits 1, 3 to 7, 11, 12, 66 and 67 concern older code or are new
  work, and stay as commits of their own.
- Commit 21 also changes code of base commits under review: the Uiso/Ueq
  check and `calcUeqWithRoundingError` (now `calcUeqWithUncertainty`).

## Decisions taken, so they are not reopened by accident

- Objects are released at interpreter exit as before.
- The refiner defaults are kept, with a note in the docs.
- `cif2ncmat --tol` stays removed, with no special handling of old usage.
- The `long_cifsynth` reference logs are kept as they are. Commits 21 to
  24 do not update them, so the long tests fail there until commit 25.
- `NCMATComposer` stays a context manager (it is meant to own a C++ query
  handle later).
- The old `CIFLoader` parameter names (`override_spacegroup`,
  `uiso_temperature`, `merge_equiv`, `refine_with_spglib`,
  `fallback_debye_temp`) and `cif2ncmat --debyetemp` are errors naming the
  new ones. The old parameters default to None, which means not given.
- Temperatures are never encoded with a Celsius or Fahrenheit unit.

## Open topics

- `onlinedb.yml` covers COD only: Materials Project entries (`mpid::`)
  need an API key.
- The `notebooks` workflow fails: the CIF notebook ("Import crystal
  structure from CIF or databases") still uses `uiso_temperature`, which
  is now an error.
- A macOS job of the `install` workflow timed out after 46 minutes on this
  branch, for unknown reasons.

- Whether to drop `cif2ncmat --valplot`.
- A design note for mmCIF and CIF 2.0 support.
- The marker comment at `units_temperature::rounded` (`NCCfgTypes.hh`):
  consider the same rounding for the other variables with units, and then
  whether `ValDbl` still needs to store a string next to the value. Today a
  value of those variables can still have two string encodings (`mos=2deg`
  and the same number in radians).
- Ideas for the mmCIF support, not yet approved:
  - Read older EasyDiffraction tag names. Wait for real files using them.
  - How to treat missing hydrogen atoms in mmCIF data with a bulk solvent
    model. Today such data is rejected like any other.
  - Statistics of the anisotropic displacements in mmCIF data, if the work
    on anisotropic inelastic models asks for them.

## How the per-commit testing was done

For each commit in order: check it out, run `ncdevtool check` without the
marker word check and `ncdevtool sb -t`, and if a reference log differs only
because of an earlier commit, take the new output as the log of that commit.
The resulting trees are chained into a new history with the same messages.
Commits splitting code from its tests are only built, and tested together
with the tests commit which follows.
