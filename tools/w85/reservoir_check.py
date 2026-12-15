#!/usr/bin/env python3
"""Exercise the reservoir hooks and reject missing or inconsistent short-run logs."""
import argparse
import csv
import json
import math
import os
import re
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def companion_records(n, interval):
    """Controlled non-reservoir records, including two accepted heat substeps."""
    for s in range(11):
        yield (f"PICES_STOKES step={s} status=PASS iterations=1 dvelocity=1e-4 dpressure=1e-5 "
               "incompressibility=3e-7 incompressibility_tolerance=5e-7 seconds=0.01")
        if s:
            yield (f"PICES_STEP step={s} rank=0 substeps=2 dt=0.0002 cfl=0.3 cfl_target=0.5 "
                   "mismatch=0 subgrid_max=0 Tmin=.63 Tmax=.69")
            for stage, q in (("after_remap", -1), ("after_ta_before_heat", -1),
                             ("heat_before_particle", 0), ("after_particle_heat", 0),
                             ("heat_before_particle", 1), ("after_particle_heat", 1)):
                for field in ("grid", "particle"):
                    yield (f"PICES_STAGE step={s} stage={stage} substep={q} field={field} "
                           "Tmin_K=2442 rank=0 index=1 lon_deg=0 lat_deg=0 depth_km=50")
            yield (f"PICES_TA step={s} calls=1 dt=0.0002 stage=before_heat storage=0 "
                   f"reconciliation_storage={.06*n} delta_max=.02")
            for k in ("top", "bottom"):
                yield f"CBF_GLL_Q1 boundary={k} mean_W_m2=0.03 area_nd=1"
            yield f"CBF_NATIVE_COMPLETE step={s} max_wall_seconds=0.1"
        if interval and s % interval == 0:
            for phase in range(4):
                yield (f"W85_PHASE_BUOY step={s} visit=1 phase={phase} node_rms_nd=1 "
                       "max_abs_nd=2 max_total_nd=4 max_closure_nd=0")
                if s:
                    q = n*.01 if phase < 3 else 0
                    yield (f"W85_PHASE_HEAT step={s} phase={phase} thermal={int(phase<3)} "
                           f"pressure_input_nd={-q} capacity_storage_nd={q} sensible_input_nd={-2*q} "
                           f"abs_pressure_nd={q} abs_capacity_nd={q} max_dX=0.02 active_vol_dt_fraction=.02")
            if s:
                yield (f"W85_PHASE_CHECK step={s} accepted=2 pressure_residual_nd=0 storage_residual_nd=0 "
                       f"sensible_storage_nd={.57*n} min_capacity_nd=1 max_capacity_mismatch_nd=0 "
                       "overlap410_520=0 overlap520_660=0")


def verify(tmp, text, passed=True, count=10):
    log = tmp/"global.log"
    out = tmp/"audit"
    log.write_text(text)
    proc = subprocess.run([sys.executable, "-B", str(HERE/"reservoir_report.py"), str(log),
                           "--out", str(out), "--expect-steps", str(count)], text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != int(not passed):
        raise RuntimeError(proc.stdout + proc.stderr)
    result = json.loads((out/"reservoir_summary.json").read_text())
    assert (result["status"] == "PASS") == passed
    assert (out/"phase_columns.csv").read_text() == "unchanged"
    return result


def replay(text):
    """Build a restored 50→100 sequence from five ten-step blocks."""
    yield "PICES_RESTORE step=50 time=.01"
    yield "CBF_GLL_Q1 boundary=top mean_W_m2=.03 area_nd=1"
    yield "CBF_GLL_Q1 boundary=bottom mean_W_m2=.03 area_nd=1"
    yield "CBF_NATIVE_COMPLETE step=50 max_wall_seconds=.1"
    for block in range(5):
        for raw in text.splitlines():
            match = re.search(r"\bstep=(\d+)", raw)
            if not match:
                if not block or not raw.startswith("W85_RESERVOIR_CONFIG "):
                    yield raw
                continue
            i = int(match[1])
            if i == 0 or (block and i == 1 and raw.startswith("W85_")):
                continue
            step = 50+10*block+i
            raw = raw.replace(match[0], "step="+str(step), 1)
            yield re.sub(r"\btime_nd=\S+", "time_nd="+str(step*.0002), raw)


def fixture(tmp):
    """Use the solver's own conductivity functions, with no pPv multiplier."""
    source = (HERE/"reservoir_probe.c").read_text()
    mat = (HERE.parents[1]/"lib/Material_properties.c").read_text()
    funcs = mat[mat.index("double conductivity_depth_factor("):
                mat.index("double nodal_conductivity_diagnostic(")]
    source += """
void parallel_process_termination(void) { abort(); }
double pPv_fraction_at_gp(const struct All_variables *E,int m,int e,int g,double t)
{ abort(); }
double pPv_conductivity_factor(const struct All_variables *E,double f)
{ abort(); }
""" + funcs
    # Two different GP temperatures with the same element average. Move
    # C24 from 1/8 to 1/4 between sampling the initial and final inventories.
    source = source.replace("E->N.vpt[GNVINDEX(a,g)]=.125;", """
        E->N.vpt[GNVINDEX(a,g)]=.125*(1+.25*v[ien[1].node[a]]*(g>4?1:-1));
    E->control.kC_primordial_flavor=24;E->control.kC_ratio=2;E->control.kT_exponent=1;
    E->control.reference_conductivity=1;E->data.ks=1;
    E->control.kd_upper_prefactor=E->control.kd_lower_prefactor=1;
    E->control.kd_mantle_thickness_km=2891;
    """).replace("w85_res_before(E,T);", """
        for(int e=1;e<=6;e++)c24[e]=.125;
        w85_res_before(E,T);
        for(int e=1;e<=6;e++)c24[e]=.25;
    """)
    path = tmp/"case.c"
    path.write_text(source)
    return path


def run(tmp, n, interval):
    exe = tmp/"probe"
    cmd = [os.environ.get("MPICC", "mpicc"), "-std=gnu99", "-O1", "-I", str(HERE.parents[1]/"lib"),
           str(fixture(tmp)), "-o", str(exe), "-lm"]
    if n > 1:
        cmd.append("-DRES_MPI")
    subprocess.run(cmd, check=True)
    launch = [os.environ.get("MPIEXEC", "mpirun"), "-np", str(n)] if n > 1 else []
    output = subprocess.check_output(launch + [str(exe)], text=True,
                                     env=dict(os.environ, PICES_W85_RESERVOIR_INTERVAL=str(interval)))
    text = output+"\n".join(companion_records(n, interval))+"\n"
    if not interval:
        assert "W85_" not in output
        verify(tmp, text, False)
        print("PASS W85 disabled emits no reservoir records and cannot pass validation")
        return
    result = verify(tmp, text)
    want = [1, 10] if interval == 10 else list(range(1, 11))
    assert result["sampled_steps"] == want and result["phase_steps"] == (want if interval == 1 else [10])
    worst = max(result["peak_abs_checks_nd"].values())
    assert worst < 1.e-12

    def rows(kind, count):
        with (tmp/"audit"/("reservoir_"+kind+".csv")).open() as f:
            data = list(csv.DictReader(f))
        assert len(data) == count*len(want)
        return data

    for r in rows("bands", 6):
        assert math.isclose(float(r["T_K"]), 2544)
        assert math.isclose(float(r["c24_volume_km3"])/float(r["volume_km3"]), .25)
        assert math.isclose(float(r["other_sensible_J"])/float(r["sensible_J"]), .75)
        assert math.isclose(float(r["delta_sensible_J"]), .16*n*4000*1280*3400*(6371e3)**3)
    for r in rows("global_partitions", 3):
        assert float(r["T_p95_bin_lo_K"]) == float(r["T_p99_bin_lo_K"]) == 2565.
        assert math.isclose(float(r["T_max_gp_K"]), 2569.5)
        assert math.isclose(float(r["kC"]), 1.25)
    for r in rows("partitions", 18):
        temp = .5*(300/2518.5 + 300/2569.5)
        assert math.isclose(float(r["kT"]), temp)
        assert math.isclose(float(r["kC"]), 1.25)
        assert math.isclose(float(r["k_W_m_K"]), temp*1.25*5.12, rel_tol=1.e-6)
        assert float(r["T_p95_bin_lo_K"]) == float(r["T_p99_bin_lo_K"]) == 2565.
        assert math.isclose(float(r["T_max_gp_K"]), 2569.5)
        assert float(r["overflow_fraction"]) == 0
        f, heat, move = {"all": (1, .16, 0), "c24": (.25, .03, .01625),
                         "other": (.75, .13, -.01625)}[r["region"]]
        factor = n*4000*1280*3400*(6371e3)**3
        assert math.isclose(float(r["internal_input_nd"]), f*.1*n)
        assert math.isclose(float(r["viscous_input_nd"]), f*.05*n)
        assert math.isclose(float(r["delta_temperature_J"]), heat*factor)
        assert math.isclose(float(r["delta_composition_J"]), move*factor)
    for r in rows("ledger", 6):
        assert abs(float(r["heat_exchange_nd"])) < 1.e-12
        assert abs(float(r["ta_positive_nd"])-.01*n) < 1.e-12
        assert abs(float(r["ta_negative_nd"])+.01*n) < 1.e-12
    for r in rows("interfaces", 5):
        assert abs(float(r["vr_mm_yr"])) < 1.e-12
        assert math.isclose(float(r["covariance_TW"]), .01*n*5.12*6371e3*3400/1e12, rel_tol=1.e-6)
        assert math.isclose(float(r["area_m2"]), n*(6371e3)**2)
    for r in rows("ta", 7):
        if float(r["particle_count"]):
            assert math.isclose(float(r["alpha_mean"]), .15)
            assert math.isclose(float(r["T_before_K"]), 2204)
            assert math.isclose(float(r["T_after_K"]), 2204)
        else:
            assert r["alpha_mean"] == r["T_before_K"] == r["T_after_K"] == ""
    print("PASS W85 ranks=%d interval=%d max discrepancy=%.4g nd" % (n, interval, worst))
    if n == 1 and interval == 10:
        restart = "\n".join(replay(text))+"\n"
        restored = verify(tmp, restart, count=50)
        assert restored["sampled_steps"] == [51, 60, 70, 80, 90, 100]
        assert restored["phase_steps"] == [60, 70, 80, 90, 100]
        assert restored["cbf_steps"] == 50 and restored["cbf_baseline_record"]
        assert restored["restored_step"] == 50 and restored["last_step"] == 100
        verify(tmp, restart.replace("PICES_RESTORE", "NO_RESTORE"), False, count=50)
        verify(tmp, restart, False, count=51)
        print("PASS W85 restart at 50 with restored velocity and baseline CBF through 100")
        for tag in ("W85_RESERVOIR_CONFIG", "W85_RESERVOIR", "W85_PARTITION", "W85_PARTITION_GLOBAL", "W85_LEDGER", "W85_TA",
                    "W85_INTERFACE", "W85_RESERVOIR_CHECK", "PICES_DIAGNOSTICS",
                    "PICES_STOKES", "PICES_STEP", "PICES_STAGE", "PICES_TA", "CBF_GLL_Q1",
                    "W85_PHASE_HEAT", "W85_PHASE_CHECK", "W85_PHASE_BUOY"):
            line = next(x for x in text.splitlines() if x.startswith(tag+" "))
            verify(tmp, text.replace(line+"\n", "", 1), False)
        for old, new in (("kC=1.25", "kC=1.8"), ("T_p95_bin_lo_K=2565", "T_p95_bin_lo_K=5000"),
                         ("max_closure_nd=0", "max_closure_nd=2"), ("min_capacity_nd=1", "min_capacity_nd=0"),
                         ("phase_sink_nd=", "phase_sink_nd=NaN missing="), ("max_dX=0.02", "max_dX=0.06"),
                         ("dt_nd=0.0002", "dt_nd=0.005"), ("area_nd=1", "area_nd=3"),
                         ("pressure_input_nd=-0.01", "pressure_input_nd=0.01")):
            assert old in text
            verify(tmp, text.replace(old, new, 1), False)
        verify(tmp, text+text, False)
        verify(tmp, "", False)
        print("PASS W85 missing records, duplicates, non-finite data and corrupt balances are rejected")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mpi", action="store_true", help="add a two-rank OpenMPI/MPICH run")
    args = p.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        (root/"audit").mkdir()
        (root/"audit/phase_columns.csv").write_text("unchanged")
        for frequency in (0, 1, 10):
            run(root, 1, frequency)
        if args.mpi:
            run(root, 2, 10)
