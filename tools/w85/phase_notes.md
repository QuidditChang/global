# W85 phase audit

`PICES_W85_PHASE_INTERVAL` is read on rank zero and broadcast per translation unit.
An unset or zero value disables sampling. Set it to 10 for steps divisible by ten,
including initial Stokes assembly at step zero if called, or 1 for every step.
The heat balance uses only accepted thermal substeps. The audit repeats geometry
and thermodynamic evaluations, does separate MPI reductions and writes to the
rank-zero log. Include its time in diagnostics. Exclude sampled steps when
estimating uninstrumented throughput.

## Read the global log

- `W85_PHASE_HEAT` is emitted once per active phase per sampled timestep.
  Indices 0, 1, 2 and 3 refer to 410, 520, 660 km and pPv. The signed
  `pressure_input_nd` is positive for heating. Its sum equals the solver's
  `phase_pressure` and minus `phase_sink_nd`. The signed
  `capacity_storage_nd` is the excess frozen effective heat capacity
  multiplied by the actual nodal temperature increments and integrated with
  the solver's lumped weights. Their difference, `sensible_input_nd`, is the
  equivalent contribution to sensible heating. This rearranges the existing
  equation. Adding this term to the original ledger would double count it.
  Absolute integrals sum unsigned GP contributions before cancellations.
- `max_dX` is the maximum change due to an accepted heat update with depth
  held fixed. Apply the solver's 0.05 threshold only to `thermal=1`. For
  density-only pPv, the two heat integrals should be zero. Its buoyancy can
  remain nonzero. The GP volume × substep-duration fraction in the 10–90%
  interval uses each frozen state.
- `W85_PHASE_CHECK` compares the pressure input and sensible plus extra
  capacity storage to the solver ledger, and recomputed GP capacity to the
  restored frozen matrix coefficients. Check finite positive capacity and
  residuals small relative to the absolute integrals and storage. The two
  overlap fields give the fraction of whole-shell volume × duration with
  both phase fractions between 0.1 and 0.9 at the same point. They are not
  counts of crossing trajectories.
- `W85_PHASE_BUOY` compares the actual gravity-weighted, horizontally
  demeaned Stokes input to an independent sum of the nonphase input and
  the individual demeaned contributions reconstructed from cached phase
  fractions. Distinguish repeated assemblies by `visit`. Compare
  `max_closure_nd` to `max_total_nd` and per-phase maxima. RMS is over
  rank-local nodes including shared boundaries. It is not volume weighted.
  A small closure error verifies bookkeeping only. It cannot bound spatial
  sampling error.

## Reintegrate selected radial profiles

From the solver root, with NumPy installed, run

```sh
python3 -B tools/w85/phase_columns.py DATA/0/global.log --out audit
python3 -B tools/w85/phase_check.py
```

The second command is a self-contained fixture requiring mpicc. It compiles
the thermodynamic functions and both probe paths in a temporary directory,
uses identity collective operations and compares them with the Python replay.
Append `--mpi` to also validate two-rank vertical column assembly with real MPI
collectives and a synthetic geometry. Neither option runs the production solver.

The first command reads `W85_PHASE_COLUMNS`, `W85_PHASE_PARAM` and
`W85_PHASE_COLUMN`. It writes `phase_columns.csv` for the first accepted
heat substep and the first Stokes assembly of each sampled step. Selection
uses the coldest, nearest-reference and hottest local anomalies at the node
nearest each anchor across all ranks. Coincident selections are deduplicated.
Column IDs are relative to the MPI partition and can change between samples.
Coordinates and the anomaly at each anchor identify the cross section.
These extrema are stress tests, not area-representative means.

Rows carry nondimensional depth, temperature, reference temperature, density,
gravity, radial velocity, accepted temperature increment, colatitude and
longitude in radians. Buoyancy rows also include each cached nodal fraction
and its force before horizontal demeaning. Frozen local `rho*g` is interpolated
linearly for the phase argument. In the buoyancy reference both actual and
reference fractions are evaluated at interior quadrature points. The reference
uses the same phase widths and piecewise-linear fields as the native estimate.

- Heat `native_nd` uses the two radial Gauss points. Buoyancy `native_nd`
  integrates the piecewise-linear nodal force. Compare each against 64 points
  per radial interval. Inspect `ref32_64_l1_nd` before interpreting the result.
- `abs_error_over_ref_l1` measures absolute net load error relative to the
  integral of the absolute reference field. `nodal_l1_over_ref_l1` sums the
  absolute differences of projected nodal loads before normalizing. Ratios
  are fractions. A vanishing denominator yields a blank. For very small
  signals compare absolute errors and avoid ratios.
- Column comparisons are per unit area before removing the horizontal mean.
  They quantify vertical sampling effects on frozen fields. They do not
  reproduce lateral interpolation, spherical volume weights, time evolution
  or an independent 3-D solve. Use the in-solver records for global balances.
