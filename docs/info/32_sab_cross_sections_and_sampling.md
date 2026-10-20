# Cross sections and sampling from a tabulated $S(\alpha,\beta)$

## Summary

Given a kernel $S(\alpha,\beta)$ on an $(\alpha,\beta)$ grid (from a VDOS
expansion or from direct input), NCrystal provides the inelastic cross section
$\sigma(E)$ at any neutron energy and samples scattering outcomes $(E',\mu)$
with the correct joint distribution, directly from the table, at any energy,
without interpolating between pre-sampled distributions. Both rely on the fact
that the kinematically accessible region $D(E)$ grows monotonically with $E$:
the integral of $S$ over $D(E)$ gives $\sigma(E)$, and samples drawn from an
overlay distribution covering $D(E)$ and rejected outside it are exactly
distributed at $E$ (Cai et al. 2019). The 5.0.0 processing integrates $S$
exactly cell by cell with the standard log-linear interpolation in $\alpha$
and linear in $\beta$, tabulates the integral on an automatically determined
energy grid with monotone cubic interpolation in between, and samples by
picking a grid cell by its integral and a point within it, followed by the
kinematic rejection (at very low energies, where that is inefficient, from
narrow $\beta$ strips fitted to the kinematic region instead). Above the
last energy of the table the extension models of chapter 33 take over.

Code: `ncrystal_core/src/sab/` (`NCSABProcessor`, `NCSABSurveyor`,
`NCSABCellSample`, `NCSABBetaStripSampler`, `NCSABExtended`),
`ncrystal_core/src/sabscatter/`,
kinematics in
`ncrystal_core/include/NCrystal/internal/phys_utils/NCKinUtils.hh`.

## Physics

### Cross section as a phase-space integral

With the conventions of chapter 30,

$$\sigma(E) = \frac{C}{E}\, I(E), \qquad I(E) = \iint_{D(E)} S(\alpha,\beta)\,d\alpha\,d\beta, \qquad C = \frac{\sigma_b\,kT}{4},$$

where $D(E) = \{\beta \ge -E/kT,\ \alpha_-(\beta) \le \alpha \le \alpha_+(\beta)\}$
and

$$\alpha_\pm(\beta) = \frac{2E}{kT} + \beta \pm 2\sqrt{\frac{E}{kT}\Big(\frac{E}{kT}+\beta\Big)}$$

(sampling paper eqs. 3-4). Equivalently, a point $(\alpha,\beta)$ is
accessible at $E$ iff $(\alpha-\beta)^2 \le 4\alpha E/kT$, which is the
single test the samplers apply.

The joint density of outcomes at energy $E$ is
$p(\alpha,\beta|E) = C\,S(\alpha,\beta)\,\Theta_E(\alpha,\beta)/(\sigma(E)E)$
with $\Theta_E$ the indicator of $D(E)$. Energy transfer and scattering angle
follow from $E' = E + \beta kT$ and $\mu = (E + E' - \alpha kT)/(2\sqrt{EE'})$;
at the kinematic end point, where the accessible $\alpha$ interval
vanishes, the angle is isotropic.

### The rejection principle (derivation)

For $E_l < E_h$, $D(E_l) \subset D(E_h)$, hence

$$p(\alpha,\beta|E_l) = \frac{\sigma(E_h)E_h}{\sigma(E_l)E_l}\, p(\alpha,\beta|E_h)\,\Theta_{E_l}(\alpha,\beta).$$

A sample from the distribution at $E_h$ which happens to fall inside
$D(E_l)$ is therefore an exact sample at $E_l$; the acceptance rate is
$\sigma(E_l)E_l/(\sigma(E_h)E_h) = I(E_l)/I(E_h)$, which in the $1/v$ region
is $\sqrt{E_l/E_h}$ (sampling paper eqs. 9-11). Any overlay distribution
that is proportional to $S$ on $D(E_l)$ and known on a superset of it works
the same way; the 5.0.0 processing uses overlays built from the grid cells
or from $\beta$ strips rather than a full distribution at $E_h$.

### Interpolation of $S$ within a grid cell

Inside a cell $[\alpha_1,\alpha_2]\times[\beta_1,\beta_2]$ the table is
interpolated as ENDF prescribes: log-linear in $\alpha$ (linear in
$\ln S$), falling back to linear when either end value is zero, and linear
in $\beta$. The $\alpha$ integral of a log-linear segment is analytic,

$$\int_{\alpha_1}^{\alpha_2} S\,d\alpha = \frac{(\alpha_2-\alpha_1)(S_2-S_1)}{\ln(S_2/S_1)}$$

(sampling paper eq. 14), and so is its inverse CDF, which the $\alpha$
samplers use. The $\beta$ direction is integrated by Romberg quadrature.

## Inputs and configuration

- The kernel: grids, values, temperature, $\sigma_b$, mass, and the energy
  up to which it is complete (`suggestedEmax`, set by the VDOS expansion;
  absent for direct kernels without `egrid`).
- `egrid` in the NCMAT @DYNINFO section: a complete list of energies (at
  least 10, used as given), or `Elow Eupper N` with 0 meaning automatic, or
  a single upper value (which for VDOS dynamics also sets the target
  $E_{max}$ of the expansion). Most data files leave it unset and get the
  automatic grid.
- `knllux` 0..6 (default 3): the luxury level of the processing. It sets
  the quadrature of the crossed cells (Romberg with 5, 9 or 17 points,
  switching to adaptive Romberg where needed, at levels 0-2, 3 and 4-5;
  always adaptive with 33 points at level 6; target precisions 2e-4, 2e-5,
  2e-7 and 2e-9), the target precision of the energy grid (3e-2, 1e-2,
  1e-3, 1e-4, 1e-5, 1e-6, 1e-8; see below), the accuracy of $E_{min}$, and
  the size of the SCT lookup table (40 to 1000 points; chapter 33). For comparisons, the `["sab","xs",...]` query can use the
  free-gas instead of the SCT extender.

## Implementation

### Surveying the grid

Every grid cell is classified by the two energies at which the growing
region $D(E)$ first touches it and first covers it completely, and cells are
sorted by these energies. At a given energy the touched cells form a prefix
of the list; cells touched but not covered are crossed by the kinematic
curves, and for those the cell is split into $\alpha$ regions in each of
which the integrand is smooth, so that the quadrature converges quickly.
Grids are limited to 65534 points per axis.

### Cell integrals and the energy grid

- The integrals of $S$ over whole cells (analytic in $\alpha$, linear in
  $\beta$) are computed once. $I(E)$ at a grid energy is the sum over the
  covered cells plus the quadrature over the crossed parts of the
  touched-but-not-covered cells; walking the grid upwards, the covered sum
  is carried over, and cells whose maximal possible contribution is
  negligible are skipped (through a smooth taper rather than a hard
  threshold, so that FFT noise in a VDOS-derived kernel cannot flip the
  decision).
- $E_{max}$ is the energy up to which the kernel is complete when known
  (from the VDOS expansion or `egrid`); otherwise it is taken, with a small
  safety margin, where the full integrals of the cells, accumulated in the
  order in which $D(E)$ touches them, have essentially reached their total,
  i.e. where the table has run out of content (capped at $10^4\,kT$ and
  1 keV).
- $E_{min}$ is the energy below which $I(E)/\sqrt{E}$ is constant to within a
  small fraction of its overall variation, i.e. where the $1/v$ law has set
  in, found by a root search to a level-dependent accuracy.
- The grid spans $10^{-4} E_{min}$ to $E_{max}$ and is adaptive: it starts
  from 30 to 2000 geometrically spaced points (by level) and refines, in
  passes, every interval where the interpolation misses a check point (the
  geometric midpoint, or two points at level 6) or disagrees with a local
  cubic in $\log E$ by more than a third of the level's target precision,
  and every interval where $I$ grows by more than a factor 1/0.8 (so that
  the sampling acceptance rate between neighbouring points stays above
  0.8). A grid needing more points than a level-dependent limit (700 to
  72000) is an error. An explicit `N` in `egrid` instead gives a fixed grid
  of $N$ points (at least 80): 43 geometrically spaced over the four
  decades below $E_{min}$ (a ratio of about 1.24, for an acceptance rate
  near 0.9), and the rest geometrically spaced from $E_{min}$ to
  $E_{max}$.
- Below the first point $I(E) \propto \sqrt{E}$, so
  $\sigma \propto 1/\sqrt{E}$; above the last point the extension of
  chapter 33 applies; in between $I(E)/\sqrt{E}$, which is nearly constant
  at low $E$, is interpolated with a monotone cubic (Hyman's fourth-order
  slopes, without overshoot where the data are monotone). The slope at the
  low end is checked against the $\sqrt{E}$ form (a kernel failing this
  check is rejected), while values above $E_{max}$ never use the
  interpolation.

### Sampling

Each energy grid point $E_h$ carries a sampling recipe, and a neutron at $E$
uses the recipe of the first grid point $E_h \ge E$ (above $E_{max}$ the
extension of chapter 33 takes over). Every recipe draws from an overlay
covering $D(E_h)$ and ends with the kinematic rejection: the candidate is
accepted iff $(\alpha-\beta)^2 \le 4\alpha E/kT$, which makes the result
exact at $E$ whatever the overlay. There are two recipes:

- *Full-cell sampling*: a cell is picked among the cells touched at $E_h$
  in proportion to its full integral, and a point is drawn from the
  interpolated $S$ within the whole cell exactly: one of the two $\beta$
  edges is picked in proportion to its $\alpha$ integral, $\alpha$ is
  drawn from the log-linear profile along that edge, and $\beta$ from a
  linear density that is maximal at the picked edge and zero at the other
  (the bilinear-in-$\beta$ interpolation is the sum of these two terms). A
  rejected candidate means picking a cell anew. The acceptance rate is
  $I(E)$ divided by the summed full integrals of the touched cells.
  Covered cells dominate, so this is efficient over almost the whole grid.
  How far down it stays efficient depends on the size of the kernel's grid
  cells near $\alpha=\beta=0$, and so on the material, the temperature
  and, for VDOS-derived kernels, `vdoslux`: at $E = 10^{-3}\,kT$ the
  acceptance rate is about 0.2-0.3 at vdoslux 1, 0.4-0.6 at vdoslux 3 and
  0.65-0.85 at vdoslux 5 for hydrogen in polyethylene and for aluminium.
- *$\beta$-strip sampling*, at very low energies, where $D(E)$ is a thin
  sliver along $\alpha \approx \beta$ and crosses cells much larger than
  the part of them inside it. A strip sampler is built for an energy $E_s$:
  each $\beta$ cell of the kernel is split into four strips, each strip is
  cut along $\alpha$ to the smallest rectangle containing its part of
  $D(E_s)$, and $S$ is bounded within that rectangle. A strip is picked by a
  weight combining that bound and the $\alpha$ width of $D(E_s)$ across
  it, $\beta$ is drawn uniformly in the strip and $\alpha$ uniformly within
  $D(E)$, and the point is accepted with probability $S$ over the bound,
  times a factor correcting for the varying $\alpha$ width of $D(E)$ across
  the strip. The result is exact at all $E \le E_s$, but the expected
  number of tries grows as $E$ falls below $E_s$. Walking up from the
  lowest grid point, each strip sampler is built at the highest grid point
  for which its expected tries at the lowest point it serves are at most
  1.2 times those of a sampler built there, and is used at the grid points
  where it needs fewer expected tries than full-cell sampling. The walk
  stops at the first grid point where full-cell sampling is better.

Below the lowest grid point, a strip sampler built at that point is used
directly at $E$ (there, its expected tries do not depend on $E$). Below
$E/kT = 10^{-16}$, $\beta$ is drawn at $E/kT = 10^{-16}$ (and redrawn in the
rare case $\beta < -E/kT$) and $\alpha$ uniformly within $D(E)$, so the
scattering angle is isotropic; both are exact to about $10^{-8}$, whereas
the angle computed from $\alpha$ would lose precision as
$\epsilon/\sqrt{E/kT}$.

Slow reference samplers exist for tests and are exposed through the JSON
query `["sab","refsample",...]`.

### Process wrapping

The processed kernel (processor plus extender, chapter 33) is wrapped as an
isotropic scattering process scaled by $\sigma_b$ and the element fraction;
processes with the same kernel merge by adding their scales, and processed
kernels are cached on the kernel identity, energy grid, level and effective
temperature, so a kernel shared between materials or phases is processed
once.

## Validation

- The processor against independent references (cell integrals in mpmath,
  reference samplers) at every grid energy and in between, including sampled
  distributions
  (`tests/scripts/sabcelleval.py`, `sabcellsample.py`, `sabsample.py`), and
  the strips of the $\beta$-strip sampler against independently computed
  bounds (`tests/src/app_sabbetastripsampler`).
- The `sabxs` reference cross sections over all levels for the stdlib and
  synthetic materials.
- The published validation of the original (pre-5.0.0) processing: total
  cross sections within 0.05% (0.1 eV) and 0.2% (1 eV) of the analytic free
  gas, statistically identical energy-transfer distributions, water-sphere
  spectra within a fraction of a percent of MCNP6 (sampling paper).

## Approximations and limitations

- Results are exact for the *interpolated* table; the physics is as good as
  the table and the interpolation scheme, which is why the grid
  construction of chapter 31 matters.
- The interpolation of $I(E)$ between energy grid points is the only
  approximation in the cross section; it is monitored by the `sabxs` tests
  at the 1e-4 to 1e-6 level depending on the level.
- At very low energies ($E \ll kT$) sampling relies on the $\beta$-strip
  samplers, whose cost at each grid point is at most 1.2 times that of a
  strip sampler built for that point, and does not grow below the energy
  grid.
- Direct kernels that end where $S$ is still large should carry an
  `egrid`, since the automatic $E_{max}$ then has to guess.

## New or changed in 5.0.0

Release 4.4.6 already provided exact-at-energy rejection sampling from
kernels (Algorithm 1 since 2.0.0, the low-energy refinements and UCN
production since 3.1.0, reference evaluators since 4.4.0). The 5.0.0
processing replaces the row-based Algorithm 1 with exact cell-wise
phase-space integrals, automatic energy grids with monotone cubic
interpolation, and cell-based sampling, removing the interpolation and
mismatch artefacts of the old scheme; it is faster in the hot paths and
bit-reproducible across platforms (chapter 70). The old processing (and with
it the `knllux=-1` setting) and the UCN production process (`ucnmode`) were
removed.

## References

- X.-X. Cai, T. Kittelmann, E. Klinkby, J. I. Marquez Damian, J. Comput.
  Phys. 380 (2019) 400, doi:10.1016/j.jcp.2018.11.043.
- ENDF-6 Formats Manual (ENDF-102), File 7 interpolation rules for
  $S(\alpha,\beta)$.
- NCrystal 3.1.0 release announcement (first-bin treatment).
- J. M. Hyman, "Accurate monotonicity preserving cubic interpolation",
  SIAM J. Sci. Stat. Comput. 4 (1983) 645, doi:10.1137/0904045.
