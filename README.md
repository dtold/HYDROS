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

===== How to use the code =====

Run `python3 hydros.py 1dscan` from the repository root, or replace `1dscan` with
your own input file. Use trusted inputs only: the reader evaluates Python expressions.
The driver writes to `output/` in the working directory and replaces existing files
with the same names, including the example logs. Run `python3 -m pytest -q` with
pytest installed to exercise the solver and scans in temporary directories.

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
**row-normalized determinant**. Direct `DR` calls and dispersion maps still use the
raw determinant. A local check probes the determinant in four directions with fixed row scales.
It rejects unresolved slopes or a large estimated frequency correction, including flat, nearly
singular regions. This checks for a resolved simple zero, not the identity of the physical branch.

## Python API

From the checkout (or with its root on the Python path), imports and calls do not
open files. Supply either `k` and `theta` in degrees or `kperp` and `kpar`.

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

===== Input parameters =====

-- wavevector_mode: Determines whether kperp and kpar are used to define the wave vector (set the parameter to 1),
   or whether k (the magnitude of the wavenumber) and theta are used (set the parameter to 2).

-- kperp: The component of the wavenumber perpendicular to the background magnetic field.

-- kpar: The component of the wavenumber parallel to the background magnetic field.

-- k: The absolute value of the wavenumber.

-- theta: The wave propagation angle (relative to the background magnetic field) in degrees.

-- beta: The ratio of the parallel ion thermal pressure to the magnetic pressure. (i.e. beta = 8 * pi *n * T_i|| / B^2)

-- tau: The ratio of the parallel ion temperature to the electron temperature (assumed isotropic).

-- Tpar_Tperp: The ratio of parallel to perpendicular ion temperature.

-- gam: The polytropic coefficient used for the electron equation of state. gam=1 corresponds to isothermal electrons,
   and gam=5/3 corresponds to adiabatic electrons.

-- eta: A normalized resistivity that can be added to the Ohm's law determining the electric field, which is often
   used in hybrid-kinetic turbulence codes. In both modes eta is magnetic diffusivity divided by
   rho_i||^2 Omega_ci. Divide a value in d_i^2 Omega_ci units by parallel beta before supplying it.

-- nb: Positive cyclotron harmonic cap. The solver sums both signs and the zero harmonic,
   retaining a fixed band through the cap except for trailing Bessel weights that underflow to zero.
   It checks the missing Bessel mass, second moment and edge weights, allowing for damped resonances
   outside the band. Increase nb if a solve reports insufficient resolution. The 1e-12 tail test
   is an indicator, not a bound on frequency error; check sensitive results by increasing nb.

-- start: Initial guess for complex frequency. Should be set close to a known value of the mode that is to be
   tracked. 

-- normalization: The normalization to be used for in/output of wave numbers and frequencies. A setting of 1
   corresponds to wavenumbers normalized in d_i units and frequencies normalized to the ion cyclotron frequency.
   A setting of 2 corresponds to wavenumbers normalized in rho_i|| units (i.e. thermal gyroradius computed with
   the parallel ion temperature) and frequencies normalized to k_|| * v_ti||. This is the setting the code uses
   internally. With normalization 1, the starting frequency uses the parallel wavenumber at the first scan
   point. Each output frequency, including its imaginary part, uses the local parallel wavenumber.
   Conversion is pointwise even in beta scans: k rho_i|| = (k d_i) sqrt(beta), and
   omega/Omega_ci = (kpar rho_i||) omega/(kpar v_ti||). Partial scans return the requested units too.
   Both components must be positive: the current Landau prescription requires positive kpar, and
   exact parallel and perpendicular propagation are singular. Use 0 < theta < 90 degrees.

-- scan_type: '1d' follows a single path. '2d' uses a rectangular grid with the first variable varying
   fastest. Each row starts from the first root of the preceding row. 'DR-map' instead writes a raw
   determinant map in the selected axis units to DR2d.log for a single set of parameters. The map window and
   resolution are set in src/scan_tools.py.

-- scanvar: Use kperp or kpar in wavevector mode 1, k or theta in mode 2, or beta, tau, Tpar_Tperp,
   eta or the integer harmonic cap nb in either mode.
   
-- scan_range: Defines the range of the scan in the format (start, end). The scan range variable will supercede
   the value defined for this variable in the top part of the file.
   
-- nval: The number of scanned values within the scan range. Using a higher number can be helpful if the solver
   loses track of the mode.
   
-- log: Set to 1 to use logarithmic spacing, or 0 to use linear spacing of the scan nodes.

-- scan_list1: Overrides scan_range and log. Set nval to the list length to use the exact values;
   otherwise the code uses shape-preserving interpolation to nval points.

The second dimension uses scanvar2, scan_range2, nval2, log2 and scan_list2. In a 2d scan the axes are
independent. In a 1d scan, two lists of equal length specify paired coordinates. If resampling a paired
path, supply strictly monotone first coordinates; the second variable is interpolated as a function
of the first.

-- radius: After the first root, if a solve or continuity check fails, probe around the predicted
   complex frequency and retry from the lowest-residual direction on each ring. The largest radius
   is this fraction of the predicted frequency magnitude. Set it to zero to disable the ring search.

-- dev_limit: Maximum change in the magnitudes of the complex frequency and the two field ratios
   between successive roots, in decades. The frequency magnitude has a floor of 1e-3 in internal units.

-- cp_limit: Maximum phase change of dBy/dBz and dn/dBz, as a fraction of a full turn.

The tracker checks changes in complex frequency and phase-independent overlap of unit polarization
vectors even through marginality. If both real frequencies have magnitude below 1e-3 in internal
units, ratios can diverge at a zero of dBz. In that case the tracker requires overlap of at least
0.99 instead of checking individual ratios. A failure at a branch split may require a new starting
guess for each propagation direction.

-- method: Which method to use for predicting the position of the new root. Possible choices are
   -- "default": use old solution as starting point
   -- "predict": use parabolic extrapolation to predict new root position
   -- if "-ldr" is appended to the method name, only damped predictions are biased toward zero, in
      order to prefer less damped solutions
   -- append "-bt" last (e.g. "predict-bt" or "default-ldr-bt") to enable backtracking.
      If local continuation fails after a successful point, HYDROS bisects the step and retries
      via the midpoint before trying ring searches, to a maximum depth of three. It checks continuity at every substep. The log
      records the retries; the result file contains only requested points, even at row boundaries.

If the initial solve or any later step fails after the available retries, the driver exits with a nonzero
status and leaves the completed part of the scan in the result file. Check the starting guess and the
log before interpreting a partial scan.

-- resultfile: Set the filename into which the results will be written. The output format is:
   var1 & var2 & frequency & damping rate & Re(dBy/dBz) & Im(dBy/dBz) & Re(dn/dBz) & Im(dn/dBz)
   The fourth column is the signed imaginary part of the frequency (negative for damping), despite
   the historical "-gamma" header.

-- logfile: Set the filename of the log file, into which the more verbose output of the root finding and scanning
   procedures are saved. It is recommended that this file be inspected in case of any unexpected problems. 

Finally, if there are any further questions about aspects not covered in this brief manual, do not hesitate to send
an e-mail to dtold &AT& ipp.mpg.de.
