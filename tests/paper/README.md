# HYDROS paper regression

Run this optional benchmark from the checkout with NumPy, SciPy and pytest:

```sh
python3 -m pytest -q tests/paper/benchmark.py
```

The explicit filename keeps the longer scans out of the default test run.
No PDF, network access, plotting package or external solver is needed.

The benchmark follows 17 branches in both normalizations. It tests the HYDROS
curves in [Told et al. (2016), §4.2](https://doi.org/10.1088/1367-2630/18/7/075001),
not DSHARK or the analytical approximations. It uses isothermal electrons
(`gam=1`) and zero resistivity. Each calculation starts from a branch seed,
not the published frequency at each point.

## Reproduction choices

- **Figures 1–4:** use 0.0001° for parallel propagation. In Fig. 2, start
  at the high-wavenumber end to follow the ion-cyclotron branch into the
  nearly degenerate pair at `k d_i = 0.01`.
- **Figure 5, ion sound:** use 0.01°. The paper specifies near-parallel
  propagation but does not give a separate angle here. At 0.01° the maximum
  absolute difference from the plotted damping rates is below 5 × 10⁻¹³ Ωci,
  compared with about 6 × 10⁻⁹ Ωci at 0.0001°.
- **Figure 6, ion Bernstein modes:** use 89.999°. This reproduces the small
  offsets from the cyclotron harmonics. Both this angle and the Fig. 5 angle
  are inferred, not recovered input files. Continue from large k using the
  previous complex frequency in cyclotron units to avoid changing harmonics.
  The paper treats damping as numerical zero and does not plot it. At finite
  angle the lowest-k point of branch 5 has weak, resolved damping:
  γ/Ωci ≈ −1.95 × 10⁻⁵ at 89.999°, falling in magnitude to 3.60 × 10⁻⁸ at
  89.9999°. The regression uses a reference rate obtained separately by
  integrating the parallel velocity response and counting roots on a
  complex contour. It does not rerun that calculation.
- **Figure 7a, oblique firehose:** the text and caption give βᵢ⊥ = 26/3.
  At βᵢ∥ = 10, βₑ = 1 and 45°, that value does not reproduce the plotted
  nonpropagating instability. The test uses **βᵢ⊥ = 25/3** (`Tpar_Tperp=1.2`,
  `tau=10`), which reproduces all 25 rates within 5.1 × 10⁻¹⁰ Ωci. An
  independent integration of the ion velocity moments gives βᵢ⊥ between
  8.333333329 and 8.333333340 when solving for it at each plotted rate.
  This suggests a typo; it does not establish the original run inputs.
  Figure 7b uses the printed mirror parameters without changes.

## Reference data and tolerances

[`markers.csv`](markers.csv) records the centers of the black HYDROS markers
in the [arXiv v1 PDF, pp. 10–16](https://arxiv.org/pdf/1605.07225v1)
(SHA-256 `7f3de63ef43a063a9fcc667ac39571983bd6f87183fe993a0cc115a13cafb74a`).
The coordinates come from the PDF's vector marker translations, converted
using the linear or logarithmic axis ticks. They are rounded plot data,
not unrounded solver outputs. The file contains 350 real frequencies
and 271 signed rates. It excludes 11 out-of-frame centers, retains the
first Bernstein branch in both panels of Fig. 6 and preserves the different
frequency and damping grids in Fig. 3.

`kdi` is k dᵢ. The `value` column gives `omega` (real frequency) or `gamma`
(signed growth rate) in units of Ωci. Damping is negative, so the positive
damping magnitudes in Figs. 5a, 8b and 10b have been negated. The tests
evaluate each marker at its own k without interpolating the results.
They compare each component separately with a relative tolerance of
3 × 10⁻⁷ and an absolute floor of 10⁻¹⁰ Ωci to accommodate rounding and
near-zero rates. These are regression tolerances, not physics error bounds.
After converting the second run back to cyclotron units, the tests also
compare the complex frequencies along the entire path, including intervening
points, with relative tolerance 10⁻¹⁰ and absolute tolerance 10⁻¹² Ωci.
