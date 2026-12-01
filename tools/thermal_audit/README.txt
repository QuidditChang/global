Vis7 B0.5 pPv short thermal audit
================================
Base: 59ba6085241cd28a8f5e8bb016474e7761b7a118 (original run's clean solver).
Branch: codex/vis7-thermal-audit. Source modifications are read-only diagnostic
calls and an exact-metadata restart allowlist entry for this one predecessor.
No transport, Stokes, viscosity, phase, timestep or composition algorithm changes.

Experiment: 5 control steps with diagnostics OFF, then 50 diagnostic steps ON,
from the same latest collectively complete checkpoint. 384 MPI ranks, 400 slots
on ten nodes, medium queue, 3 hours. No online plots/cleanup/rollover daemon.
Default destination: source real directory plus _THERMAL_DIAG. Reuse refused.
Two case directories share immutable checkpoint hardlinks (same filesystem).
The original run is read only. Strict MPI payload/hash/physics checks remain on.
A currently running original solver may continue; incomplete checkpoint sets
are skipped, inconsistent metadata fails. A source deleted during preparation
fails instead of silently selecting inconsistent inputs.

The setup chooses original native radial mesh surfaces closest to 660/2200 km.
Actual depths are printed. Element-center partitions are bounded by those faces.
THERMAL_AUDIT_STAGE gives per-layer frozen-capacity energies: cached entry,
new step capacity, after remap, after pre-heat TA, before/after heat capacity,
after each heat substep, accepted state. Their sum must match global storage.
THERMAL_AUDIT_SOURCE gives integrated accepted-step sources per layer, with
adiabatic/phase sink-positive signs. No temporal interpolation is used here.

THERMAL_AUDIT_FLUX is an independent native-face GLL estimate before transport:
reference rho*Cp*T*Vr and absolute-T version, volume flux, and separate radial
conductive estimates from each adjacent element. No regridded sphere is used.
Conductive estimates use cell-average k and radial finite differences; they are
NOT the exact CBF/discrete heat operator. Advective sensible flux is NOT the
PIC remapping operator or a latent-enthalpy flux. Differences from discrete
storage are diagnostic evidence, not automatically numerical heat production.
Flux scale W = k0 * DeltaT * R; stage energy scale is PICES energy_scale_J.

Every step saves compact radial NPZ and native CBF diagnostics; bulk ASCII
fields and new checkpoints are disabled for this short non-resumable replay.
Both runs use identical output cadence. Do not use runtime timing as a speed
benchmark. The original checkpoint is retained in Restart for reproducibility.

report.py validates completion, layer sums, per-step closure and identical
first-five-step diagnostic state (atol=1e-12, rtol=1e-10). It writes result.json,
parsed_diagnostics.json and thermal_diagnostic.png/pdf. Failed checks cause a
nonzero job exit. The first recorded cached-entry capacity may come from restart
initialization; use subsequent steps for inter-step continuity attribution.

Local validation:
python3 tools/thermal_audit/check_local.py --mpi /path/to/matching/mpiexec
Tests compile production C, verify analytic 1/2-rank integrals, field immutability,
384-rank synthetic checkpoint publication/preparation, source immutability,
incomplete/invalid checkpoints, destination reuse and incomplete reports.
The original multi-GB HPC checkpoint is not present locally: its full replay
and diagnostic-on/off regression are explicitly checked by the submitted job.

HPC build: bash config_script (in this independent checkout).
HPC submit:
bsub -env "all,SOURCE_RUNROOT=/absolute/original/run,CODE_DIR=/absolute/diagnostic/checkout" < tools/thermal_audit/submit.lsf
Optional env: RESTART_STEP, DIAG_STEPS (5..200), DIAG_RUNROOT.
After completion: cat <diagnostic-root>/result.json
