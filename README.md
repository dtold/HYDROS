# HYDROS
A dispersion relation solver for the hybrid-kinetic model of plasma physics.

===== HYDROS === HYbrid Dispersion RelatiOn Solver =====

The HYDROS code is intended to enable an easy-to-use interface for obtaining solutions of the hybrid-kinetic
dispersion relation. The derivation of the model is described in Told et al. (New J. Phys. 18 (2016) 075001), 
and is closely related to many space plasma physics simulation codes. The model includes a fully kinetic ion 
description, and a massless fluid electron species using a simple isothermal or adiabatic equation of state. 
The Ohm's law that determines the electric field can include a resistive term to model the wave physics seen 
in a turbulence simulation with finite resistivity.

HYDROS requires Python 3, NumPy and SciPy. The optional plotting script also needs Matplotlib.
You are welcome to use this code, and to adapt it to your own purposes. If you produce enhancements which may be
useful to other members of the community, you are welcome to submit your changes to the Github repository at
https://github.com/dtold/HYDROS. Also, if you publish results based on this code, please cite the original paper
by Told et al. (New J. Phys., 2016). 

## Run a scan

From the checkout, preview the example and then run it in a new directory:

```sh
python3 hydros.py 1dscan --check
python3 hydros.py 1dscan --output-dir runs/alfven --plot scan.png
```

Omit `--plot` if Matplotlib is unavailable. Use `--help` for all options.
`--check` validates the generated points and reports the active inputs, overrides,
converted seed and filenames without running a solve or creating files. The driver
refuses to overwrite existing files unless you specify `--overwrite`. The default
directory is `output/`, which already contains historical logs for the example.
Result, log, diagnostics and plot paths must be distinct and inside the output
directory. With `--overwrite`, HYDROS opens and checks all destinations before
truncating any of them. A numerical setup failure stops a scan and preserves
the completed points; it does not restore files from a previous run.

Run the default tests with `python3 -m pytest -q`. To check all 20 panels
of the [original paper](https://doi.org/10.1088/1367-2630/18/7/075001) in both
normalizations, run `python3 -m pytest -q tests/paper/benchmark.py` separately.
The [offline benchmark notes](tests/paper/README.md) explain the likely Fig. 7a
parameter typo and the limiting angles used in Figs. 5 and 6.

The input format is one `key = value` per line with `#` comments. Use finite numbers,
numeric pairs or lists, and quoted or bare names. The electron closure also accepts
`gam = 5/3`. Input files are not Python programs: other expressions are rejected.
Only the active wavevector and scan coordinates are required. For example, this
is a complete input file for an Alfvén branch scan at fixed angle:

```text
beta = 0.25
theta = 60
normalization = 1
scanvar = k
scan_list1 = [.1, .11, .12]
start = [.05, 0]
method = predict-bt
```

The defaults are polar wavevectors, normalization 2, a 1D scan, linear spacing,
`predict`, radius 1, amplitude limit 0.5 decades and cross-phase limit 0.3 turns.
Plasma defaults are unit beta, equal temperatures, isotropic ions, isothermal
electrons, zero resistivity and a harmonic cap of 2000.

## Units

Let vₜᵢ∥ = √(2 Tᵢ∥ / mᵢ), ρᵢ∥ = vₜᵢ∥ / Ωᵢ and β = βᵢ∥. The two input/output
conventions below use the **parallel** temperature even for anisotropic ions.

| `normalization` | All wavenumbers | Complex seed, frequency and map axes |
|---|---|---|
| 1 | k dᵢ | ω / Ωᵢ |
| 2 (internal) | k ρᵢ∥ | ω / (k∥ vₜᵢ∥) |

For a singly charged ion, ρᵢ∥ / dᵢ = √β. Multiply a mode-1 wavenumber by √β
to get internal units. Divide the complex input seed by the **first** k∥ρᵢ∥.
Multiply both output frequency components by the **local** k∥ρᵢ∥ to return to
mode 1. This applies to every completed point, including partial scans and
grids varying beta or angle. With the example above, k dᵢ = 0.1 means
k ρᵢ∥ = 0.05, k∥ρᵢ∥ = 0.025 and the internal seed is 2. At fixed k dᵢ,
a beta scan changes k ρᵢ∥. Holding the same numeric k in mode 2 is a
different physical scan.

Neither setting means ω / (k∥ v_A) in general. To obtain that frequency,
multiply the internal value by √β. Field ratios are dimensionless.
`eta` always uses magnetic diffusivity divided by ρᵢ∥² Ωᵢ, even in mode 1;
divide a diffusivity in dᵢ² Ωᵢ units by β before supplying it.

## Interpret the results

The scan file retains eight numeric columns: the two scan variables (zero in the
unused second column), Re ω, Im ω, and the real and imaginary parts of dBy/dBz and
dn/dBz. The fourth column is **signed growth**, negative for damping. Older files
labelled this column `-gamma` even though their values had the same sign convention.
The verbose log labels internal solver candidates separately from output frequencies.

The companion `<resultfile>.json` records the inputs, units, first state, Git HEAD
when available, library versions, full-precision values and per-point checks.
Complex quantities are [real, imaginary] pairs. Undefined ratios are null there and
NaN in the text file. Inspect `complete`, `failure` and `failed_point` before using a
partial scan. Exit statuses are 0 for completion, 1 for an unresolved point or masked
map sample, and 2 for input or I/O errors. Scan plots mark recoveries and show signed
growth, polarization overlap and the scaled residual alongside the real frequency.

HYDROS follows one root, so the initial guess matters. The example starts near the
long-wavelength Alfvén frequency, `1/sqrt(beta)` in normalization 2. An older example
started at 1.4, which can select a different, more strongly damped root with the
current solver. The bundled logs are historical examples, not exact reference values.

The root finder scales the frequency by the larger of one and the magnitude of the
starting guess. It divides each row of the dispersion matrix by its Euclidean norm.
For finite, nonzero rows this preserves the roots and the field ratios while making
the determinant independent of row magnitudes. `DR_Solve` requires SciPy convergence,
a row-normalized determinant magnitude at most 1e-10, and a smallest singular value
at most 1e-10. It obtains the polarization from the corresponding right singular vector.
For density-dominated modes it also solves the transverse equations at unit density and
checks the result against all rows. A vanishing magnetic denominator gives undefined
ratios (NaN), not a failed frequency. The sixth return value is the complex
**row-normalized determinant**. Direct `DR` calls and default maps use the
raw determinant. A local check probes the determinant in four directions with fixed row scales.
It rejects unresolved slopes or a large estimated frequency correction, including flat, nearly
singular regions. When only the curvature is too large, a nearby second root may be the cause.
HYDROS can quarter the probe radius up to six times. The derivative must remain
consistent, the change must exceed a roundoff estimate, and the allowed frequency
correction shrinks with the radius.
This checks for a resolved simple zero, not the identity of the physical branch.

## Python API

From the checkout (or with its root on the Python path), imports and calls do not
open files. Supply either `k` and `theta` in degrees or `kperp` and `kpar`.
Use real scalars for physical inputs and integers for `nb` and `normalization`.
`Plasma` copies scalar NumPy inputs, including zero-dimensional arrays. Near
90° use double precision for the angle itself or specify the two components:
an angle already rounded to 90° cannot be recovered.

```python
import numpy as np
from hydros import Plasma, solve, scan, matrix, dispersion_map

plasma = Plasma(k=.02, theta=60., beta=1., normalization=2)
root = solve(plasma, 1-1e-5j)
if root.success:
    print(root.frequency, root.residual, root.ratios_valid)
    raw_matrix = matrix(plasma, root.frequency)

track = scan(plasma, 1-1e-5j, "k", np.geomspace(.02, 1.3, 57), method="predict-bt")
print(track.complete, track.frequency[-3:], track.failure)
w, magnitude = dispersion_map(plasma, np.linspace(.9, 1.1, 21),
                              np.linspace(-.02, .02, 11), scaled=True)
```

`start` and returned complex frequencies use the plasma's normalization. The imaginary
part is signed growth (negative for damping). `Root.polarization` is a unit complex vector
in (dBy/B0, dBz/B0, dn/n0) order, defined up to a common phase. Check `success` and
`ratios_valid` separately. A failed solve has a NaN frequency and explanatory `status`.

Use `second=("theta", [60., 70.])` for a rectangular grid, or add `paired=True` to
follow two equally long arrays point by point. `ScanResult` contains `points`,
`frequency`, `by_over_bz`, `density_over_bz`, `roots`, `overlap` and `tracking`
for the completed prefix. On failure check `failed_point` and `failure`. Only the legacy
low-level `DR` and `DR_Solve` interfaces export a last matrix for existing clients.
Use `matrix` for independent evaluations.

### Example: low-beta proton-cyclotron instability

[Dubart et al. (2023), Sec. III A](https://doi.org/10.1063/5.0176376) used the
proton-cyclotron growth curve to choose a spatial resolution for their simulations.
They reported difficulty computing growth rates for $\beta_{i\parallel}<1$.
This example uses one point from their Fig. 1b grid, not their original scan settings.

At small wavenumber the two circularly polarized branches have nearly the same
frequency. To select the unstable branch, **start at marginal stability and scan
toward smaller wavenumbers**. For a bi-Maxwellian ion population, zero resistivity
and parallel propagation, let $A=T_\perp/T_\parallel>1$, $K=k_\parallel d_i$
and $w=\omega/\Omega_i$. The resonant term vanishes when $Aw=A-1$, leaving
$K^2=A-1-w$. The marginal point is therefore

$$
K_c = \frac{A-1}{\sqrt{A}}, \qquad w_c = \frac{A-1}{A}, \qquad \mathrm{Im}\,w_c=0.
$$

HYDROS requires a nonzero angle, so use the parallel result as a seed at
0.0001°. In normalization 1, `k` is the magnitude $K/\cos\theta$ and
`Tpar_Tperp` is the **inverse** of $A$.

```python
import numpy as np
from hydros import Plasma, scan

A = 10**(12/19)  # approximately 4.28, from the logarithmic grid in Appendix A
theta = 0.0001
Kc = (A - 1) / np.sqrt(A)
wc = (A - 1) / A
K = np.linspace(Kc, 0.05*Kc, 161)
k = K / np.cos(np.deg2rad(theta))
plasma = Plasma(beta=0.01, Tpar_Tperp=1/A, k=k[0], theta=theta, normalization=1)
track = scan(plasma, wc, "k", k, method="predict-bt")
if not track.complete:
    raise RuntimeError((track.failed_point, track.failure))

growth = track.frequency.imag
peak = np.argmax(growth)
# K decreases, so the first half-height crossing is on the high-K side.
K_half = np.interp(growth[peak]/2, growth[:peak+1], K[:peak+1])
print(K[peak], growth[peak], K_half)
```

On this grid the maximum sampled growth is $\gamma/\Omega_i \approx 0.002907$
at $K \approx 1.407$. The upper half-height crossing is at $K \approx 1.5334$.

## Input reference

- `wavevector_mode=1`: supply `kperp` and `kpar`. Mode 2 uses magnitude `k` and
  `theta` in degrees. Both components must be positive. The causal prescription
  assumes kpar > 0, and the exact parallel and perpendicular limits are singular.
- `beta` is parallel ion beta, `tau` is Tᵢ∥/Tₑ, and `Tpar_Tperp` is Tᵢ∥/Tᵢ⊥.
  All must be positive, as must the electron polytropic coefficient `gam` (1 for
  isothermal, 5/3 for adiabatic). Resistivity `eta` must be nonnegative.
- `nb` caps positive and negative harmonics. The solver sums a fixed band through
  the cap except for trailing Bessel weights that underflow to zero. Missing Bessel
  mass, second moment and edge weights, including possible resonance enhancement,
  enter the 1e-12 tail check. This is an indicator, not a frequency error bound.
  Increase `nb` to check resolution. Compare weak growth or damping separately:
  agreement in the real frequency can hide an unresolved rate.
  `start` is [real frequency, signed growth].
- `scan_type` is `1d`, `2d` or `DR-map`. The first variable varies fastest in
  a 2D grid. Each row starts from the first root of the preceding row.
- `scanvar` may be an active wavevector coordinate, `beta`, `tau`, `Tpar_Tperp`,
  `eta` or integer `nb`. The scan overrides the nominal value. Use `scan_range`
  = (first, last), `nval` and `log` = 0 (linear) or 1 (positive logarithmic).
- `scan_list1` overrides the range and spacing. Omit `nval` or set it to the
  list length for the exact points. A different count requests shape-preserving
  interpolation. All generated states are validated before the scan.
- The second axis uses `scanvar2`, `scan_range2`, `nval2`, `log2` and
  `scan_list2`. Two lists on a 1D path specify pairs, not a Cartesian product.
  Resampling a paired path requires strictly monotone first coordinates; the
  second variable is interpolated as a function of the first.
- `method='default'` starts from the previous thermal frequency. `predict`
  extrapolates from up to three prior points on the same row. The fit uses
  offsets from the latest point scaled by the local span. If the fit is
  singular or the prediction is nonfinite, the previous thermal frequency
  serves as the seed. A repeated point reuses its root.
  If the solve fails, HYDROS tries the previous frequency
  in cyclotron units (useful near a Bernstein harmonic) and in thermal units.
  The `-ldr` suffix adds a fallback seed with 25% less damping; it never
  biases an already successful prediction or reduces growth.
- Append `-bt` last, for example `predict-ldr-bt`, to try intermediate points
  before wider searches. This bisects failed steps and also refines changes
  above 10% in k∥ρᵢ∥ or complex frequency in either convention (frequency
  magnitude floor 1e-3 in each). At the seventh subdivision, a still-large
  jump is rejected rather than used as the starting point of the next step.
  Intermediate points never enter the requested grid.
  `radius` sets the largest ring search radius relative to the predicted frequency;
  zero disables rings. JSON `tracking` identifies the successful seed or
  refinement. Inspect recoveries: no predictor can
  guarantee a unique branch. Refine and reverse sensitive sections of a scan.
- `dev_limit` limits changes in complex-frequency and field-ratio magnitudes in
  decades. `cp_limit` limits phase changes in turns. The tracker also compares
  complex-frequency jumps and phase-independent overlap of the full fields.
  For this comparison only, it restores dBx = −(k∥/k⊥) dBz at each point
  before normalizing (dBx, dBy, dBz, dn). The exported polarization is unchanged.
  It requires overlap ≥ 0.5 and rejects jumps exceeding the larger of 1e-3
  and 75% of the larger frequency magnitude. When both real frequencies are
  below 1e-10 in thermal units or field ratios are unreliable, it requires overlap
  ≥ 0.99 in place of ratio tests. A branch split can require separate seeds
  for the two propagation directions.
- `resultfile` and `logfile` select scan and log filenames; the defaults are
  `scan.log` and `output.log`. The supplied example sets `resultfile='1dscan.log'`.

## Dispersion maps

Set `scan_type = DR-map` in a file named `map.in` and specify the desired
plasma and wavevector. No seed or scan axes are needed. For example:

```sh
python3 hydros.py map.in --output-dir maps --real 0 2 --imag -1 0 --shape 121 81 --scaled --plot map.png
python3 tools/PlotDR2d.py maps/DR2d.log --save redisplayed.png
```

The map contains Re ω, Im ω and determinant magnitude for a rectangular grid.
The default is the raw determinant; `--scaled` uses row normalization.
The default 101 × 101 window spans [0, 3] and [−3, 0] in internal units,
converted to the selected units. Explicit bounds always use the selected units.
The CLI checks that the generated coordinates are finite and strictly increasing,
including during `--check`. If map setup fails, all cells are masked and the log
records the reason.
An unresolved harmonic band, an internal growth rate below −20 or a nonfinite
evaluation gives a masked sample. Strongly damped resonances can make matrix
rows nearly proportional. Maps separate the amplified harmonic contributions
before taking the determinant; the scaled map still uses the original row norms.
Taking `det(matrix(...))` directly can lose precision in this regime. Use
`--scaled` if the raw magnitude overflows. Finite map values are not error
estimates, and a minimum on the map is **not** a confirmed root.
The standalone viewer also accepts legacy three-column maps without metadata,
assuming normalization 2 and a raw determinant.

Finally, if there are any further questions about aspects not covered in this brief manual, do not hesitate to send
an e-mail to daniel.told AT ipp.mpg.de.
