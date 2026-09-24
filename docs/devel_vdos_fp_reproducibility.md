# Floating-point reproducibility of the VDOS/SAB pipeline

Notes on the cross-platform floating-point differences found in the VDOS
expansion and kernel processing during the 5.0.0 development, how they
were fixed, and how to hunt for new ones. The goal is results that are
bit-identical, or at least identical to well below the `sabxs` test
tolerances, on all CI platforms and compilers.

## Floating-point contraction

A compiler may fuse a plain `a*b+c` into one fused multiply-add (FMA)
instruction, which rounds once and is therefore not bit-identical to a
separate multiply and add. Baseline x86-64 has no FMA and never contracts,
AArch64 has it in the baseline ISA and contracts by default, and x86 does
so with `-mfma` or runtime dispatch.

Policy (see also `docs/devel_fma_attribute.md`): never hide this with
`-ffp-contract=off` or `-DNCRYSTAL_DISABLE_FPCONTRACTION=ON`, not even in
CI. Find the expression and write it with an explicit `std::fma` (or
`ncfma`), which gives the same result whether or not the compiler would
contract.

Building locally with `CXXFLAGS=-mfma CFLAGS=-mfma` (or
`ncdevtool sb -X fma`) makes x86 contract like AArch64, so most
ARM-only differences can be reproduced without ARM hardware.

Expressions fixed this way include `FastConvolve`, the VDOS density
interpolation (`nclerp`), the SAB $\alpha$/$\beta$ accumulation loop, the
`safe_x{cothx,3cothx,divsinhx}` Taylor series, the Horner polynomials in
`NCSABUtils.hh`, the bin-edge and regularised grids of `NCVDOSEval.cc`,
`stirlingsSeriesSum9thOrder` in `NCVDOSToScatKnl.cc` (used for $n!$ at high
phonon orders) and the Poisson factor in `setupE0ABGrid`. The Stirling
series mattered most: a last-digit change there can flip a discrete
decision (how many orders or how much of the $\beta$ range to include) for
heavy elements at high luxury levels, which showed up as different
$\beta$ ranges for ThO2 in `tests/scripts/n2endf_bad.py`.

`tests/src/app_vdos2knldiag` calls the same functions as
`NCrystal.vdos.extractKnl` and `ncmat2endf` (`VDOS::createScatteringKernel`
followed by `SAB::transformKernelToStdFormat`) for ThO2 and prints a
summary of the resulting grids and kernels, so that such differences show
up directly in its log.

## Differences not caused by contraction

Some differences remain with contraction ruled out. Two sources were
identified:

- The libm functions themselves. Since glibc 2.34, `exp`/`log`/`pow`
  pick an FMA-optimised implementation at run time based on the CPU,
  independently of how NCrystal is compiled; this can be toggled with
  `GLIBC_TUNABLES=glibc.cpu.hwcaps=-FMA,-FMA4`. macOS uses its own libm.
  These differences are last-few-ULP noise, around 1e-7 relative in the
  final cross sections, far below the failures seen in CI, but they feed
  into the discrete decisions below.
- Discrete decisions taken on noisy values, which turn last-ULP noise into
  a different grid point, a different truncation edge, or a different
  energy range. Such differences are typically 1e-5 to 1e-3 relative and
  are the ones that fail tests.

The remedy for the second kind is always to move the decision away from
the noise floor, never to add a tolerance after the decision has been
taken (two builds with different grids cannot be reconciled downstream).
Cases fixed so far:

- The truncation edge of the $G_n$ spectra (`NCVDOSGn.cc`) is located by a
  smooth fit rather than a hard threshold crossing.
- The FFT round-off cleanup of the $G_n$ spectra uses the larger of the
  fixed relative cutoff and the estimated FFT noise floor
  (`estimateFFTConvolutionNoiseFloor`, peak times machine epsilon times
  the square root of the length, with a safety factor). With only the
  fixed cutoff, high-order spectra kept tail values that were pure FFT
  round-off and differed by 1e-4 to 1e-3 relative between platforms.
- The energy range of the kernel processing
  (`determineEMinDivKTminRange`) is anchored to $E_{max}$, and the
  integral threshold in `sIntegralAtE` is tapered.
- The equidistribution point reduction used for the $(\alpha,\beta)$ grids
  (`reducePtsByEquidistribution` in `NCMath.cc`) picks the lower of two
  neighbours unless the upper one is closer by more than a relative 1e-9
  of the total measure. Widening that tolerance further makes things worse,
  as it biases every genuine near-tie.

## Robust equidistribution

The point reduction remained fragile: relative noise of 1e-8 on the input
values could move a selected point by a whole index (a 37.5% jump in the
resulting $\beta$ value was observed for Li in Li2O at `vdoslux=4`). The
cause is the curvature estimate $|y''|$ from immediate neighbours, which
amplifies noise. Using a wider stencil (points `hw` apart, `hw=1` being
the original 3-point formula) keeps the signal of real features while the
noise stays the same.

Sweeps over real inputs (23 datasets from seven materials, 120 to 42000
points, relative noise 1e-16 to 1e-6, 50 trials each) showed:

- the original method changes its selection in 1 of 50 trials at 1e-8 for
  Li in Li2O and in 49 of 50 at 1e-7, and several other datasets are
  similarly fragile;
- quantising the density before accumulation only moves the discontinuity
  and makes other datasets worse;
- a wider stencil improves stability steadily from `hw=1` to `hw=5`, with
  interpolation quality mostly unchanged or better (Pb, already stable,
  loses a little).

`reducePtsByEquidistributionRobust` (`hw=3`, same tie-break) is used for
both grids in `NCVDOSKnlGrid.cc`. `tests/src/app_ptreduceequi` runs all its
tests on both functions, plus tests on seven of the real datasets
(`tests/data/ptreduce/`): one reproducing the original failure and one
checking noise robustness and quality.

## Method

1. Reproduce: compare a plain build against a `-mfma` build (look for
   `vfmadd*` in the disassembly of supposedly audited functions), against
   the glibc hwcaps toggle, or against the CI logs of diagnostic output.
2. Fix the expression or the decision.
3. Check that plain and `-mfma` builds, with GCC and Clang, are
   bit-identical (use the Release and Debug caches to get separate object
   files).
4. Only then update reference logs, after checking that the new values
   are not a regression.

For quick iteration on a single algorithm, compile a small driver directly
against the few `.cc` files it needs (e.g. `NCMath.cc`) with the repository
headers and the `ncapi.h` from an existing build cache. This takes seconds
for any compiler and flags, instead of a simplebuild cycle.
