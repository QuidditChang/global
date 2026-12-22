# EBA PICES production integration

The EBA PICES solver incorporates the numerical paths tested in TY 12606497
and the fixed-temperature particle update tested in TY 12623106. The joint
solver was 8847d869, the instrumented boundary trial was 3c209b2. These
identifiers describe the reference runs. Rebuild the integrated source before
running and start the 97-node case from its own input and reference state.

## Numerical scope

- When PICES and EBA are enabled together, integrate the 410, 520 and 660 km
  phase loads with two horizontal Gauss points per direction and four radial
  points. Subtract each phase's horizontal mean at each radial sample. Reuse
  those element loads for mechanical work. The geoid and W85_PHASE_BUOY
  retain the nodal diagnostic. The pPv density term remains nodal.
- The thermal update integrates phase pressure and excess capacity over
  16 points. Conductivity, sensible capacity and subgrid diffusivity keep
  the 8-point rule. The direct EBA operator applies the frozen conductivity
  to the temperature gradient. A conservative stability screen can trigger
  an exact element row-sum calculation. Compile with DIRECT_AUDIT to also
  evaluate the matrix reference for comparison.
- When returning a thermal increment to particles, omit the projected
  subgrid correction at prescribed-temperature nodes. Keep the instantaneous
  grid increment, the particle relaxation and interior corrections. No
  temperature clipping is applied. The Z97 probe snapshots and additional
  tracer passes used during the experiment are excluded.
- PG and non-EBA PICES retain the nodal force path. The configuration still
  controls the phase widths, pPv options, particle projection and Stokes
  tolerance. No mesh size is hard-coded in the quadrature rule.

## Reproduction and limits

The matching 120-step setup lives in the runs repository under
`w85_short/z97`. It keeps the 70/80/90 km widths, pPv latent heat off,
0.03 R assimilation, lumped projection and 5e-7 incompressibility tolerance.
Use the supplied coordinates and reference state together. The optional
reservoir and phase diagnostics are controlled by the launcher.

Run the following checks from the solver repository with Open MPI and
Python 3 with NumPy. Set RUNS to a checkout of the companion runs branch.

```bash
set -e
work=$(mktemp -d)
python3 -B tests/pices/test_p3_phase.py
python3 -B tests/pices/test_radial_work.py
python3 -B tests/pices/test_pPv_diagnostics.py
python3 -B tests/mechanical_power/test_eba_power.py
python3 -B tests/cbf/build_validation.py --build-dir "$work/build" --optimization O2
python3 -B tests/pices/build_manufactured.py "$work/build"
python3 -B tests/pices/run_p3_local.py "$work/build" "$RUNS/cmbhf_EBA_PICES_P2.cfg" --output "$work/p3"
python3 -B tests/pices/run_p4_local.py "$work/build" "$RUNS/cmbhf_EBA_PICES_P4.cfg" --output "$work/p4"
python3 -B tests/pices/check_radial_restart.py "$work/build" "$RUNS" --output "$work/restart"
```

The small MPI restart check compares continuous and resumed step 2 on
the same binary and partition. Full 97-node, 384-rank restart and long-term
thermal behavior still need independent verification. Do not reuse a 65-node
checkpoint or assume cross-build checkpoint compatibility.
