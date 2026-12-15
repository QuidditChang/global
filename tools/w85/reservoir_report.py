#!/usr/bin/env python3
"""Verify a single W85 short-run rank-zero global.log and export compact CSV/JSON."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys
from zipfile import BadZipFile

BANDS = 6
DEPTHS = (200, 410, 660, 1500, 2200)
TA_TOPS = (0, 60, 80, 105, 130, 190, 200)
PHASES = range(4)  # 410, 520, 660, density-only pPv in this experiment
YEAR = 365.25 * 86400
ND_TOL = 1.e-10
LEDGER = ("energy_before_nd energy_after_nd remap_nd capacity_rebase_nd heat_storage_nd "
          "boundary_reaction_nd ta_storage_nd reconciliation_nd internal_input_nd "
          "adiabatic_sink_nd viscous_input_nd phase_sink_nd viscous_raw_nd").split()
STAGES = ("interstep_rebase_nd after_remap_nd ta_rebase_nd after_ta_nd "
          "ta_positive_nd ta_negative_nd heat_exchange_nd stage_residual_nd").split()
INVENTORY = ("volume_km3 T_K mass_kg capacity_J_K sensible_J delta_sensible_J "
             "sensible_TW initial_volume_km3 initial_T_K").split()
LEVELS = ("", "c24_", "other_")
REGIONS = ("all", "c24", "other")
CHECKS = ("max_ledger_diff_nd partition_diff_nd max_stage_residual_nd "
          "ta_sign_diff_nd ta_bin_diff_nd").split()
# Each record is keyed by step followed by its additional indices.
INDEX = {"W85_PARTITION_GLOBAL": "region", "W85_PARTITION": "band region", "PICES_STAGE": "stage substep field", "W85_LEDGER": "band", "W85_RESERVOIR": "band", "W85_TA": "bin",
         "W85_INTERFACE": "face", "W85_PHASE_HEAT": "phase",
         "W85_PHASE_BUOY": "visit phase"}
FIELDS = {
    "W85_RESERVOIR_CONFIG": "interval bands faces bins c24_available sensible_reference sampled_step_only",
    "W85_RESERVOIR_CHECK": " ".join(CHECKS),
    "W85_RESERVOIR": "top_km bottom_km dt_s " + " ".join(p+k for p in LEVELS for k in INVENTORY),
    "W85_LEDGER": "dt_nd energy_scale_J " + " ".join(LEDGER + STAGES),
    "W85_PARTITION_GLOBAL": ("volume_km3 T_p95_bin_lo_K T_p99_bin_lo_K T_max_gp_K "
                             "bin_K overflow_K overflow_fraction"),
    "W85_PARTITION": ("stage k_W_m_K kT kC T_p95_bin_lo_K T_p99_bin_lo_K T_max_gp_K "
                      "bin_K overflow_K overflow_fraction internal_input_nd viscous_input_nd "
                      "delta_temperature_J delta_composition_J"),
    "W85_INTERFACE": ("stage requested_km depth_km area_m2 vr_mm_yr volume_out_m3_s "
                      "advective_TW background_TW covariance_TW conductive_deeper_TW conductive_shallower_TW"),
    "W85_TA": ("top_km bottom_km T_before_K T_after_K capacity_nd ta_positive_nd "
               "ta_negative_nd particle_count active_count alpha_mean alpha_active_mean"),
    "W85_PHASE_HEAT": ("thermal pressure_input_nd capacity_storage_nd sensible_input_nd "
                       "abs_pressure_nd abs_capacity_nd max_dX active_vol_dt_fraction"),
    "W85_PHASE_CHECK": ("accepted pressure_residual_nd storage_residual_nd sensible_storage_nd "
                        "min_capacity_nd max_capacity_mismatch_nd overlap410_520 overlap520_660"),
    "W85_PHASE_BUOY": "node_rms_nd max_abs_nd max_total_nd max_closure_nd",
    "PICES_DIAGNOSTICS": ("stage scope dt_nd time_nd energy_scale_J heat_residual_nd closure_residual_nd "
                          "particle_count_global grid_Tmin_K grid_Tmax_K particle_Tmin_K particle_Tmax_K "
                          "particle_Tmean_count_K " + " ".join(LEDGER)),
    "PICES_RESTORE": "time",
    "PICES_STAGE": "Tmin_K rank index lon_deg lat_deg depth_km",
    "PICES_TA": "stage calls dt storage reconciliation_storage delta_max",
    "PICES_STEP": "rank dt substeps cfl cfl_target mismatch subgrid_max Tmin Tmax",
    "PICES_STOKES": "status iterations dvelocity dpressure incompressibility incompressibility_tolerance seconds",
    "CBF_GLL_Q1": "boundary mean_W_m2 area_nd",
    "CBF_NATIVE_COMPLETE": "max_wall_seconds",
}
TEXT = {"region", "field", "sensible_reference", "stage", "scope", "status", "boundary"}
INTS = set("interval bands faces bins band face bin c24_available sampled_step_only phase "
           "visit step thermal accepted calls rank iterations substeps substep".split())
CONFIG = "W85_RESERVOIR_CONFIG"
DIAG = "PICES_DIAGNOSTICS"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def parse(line, tag):
    tokens = [part.split("=", 1) for part in line.split()[1:]]
    require(all(len(t) == 2 for t in tokens), "malformed " + tag)
    data = dict(tokens)
    require(len(data) == len(tokens), "duplicate field in " + tag)
    keys = [] if tag in (CONFIG, "CBF_GLL_Q1") else ["step"] + INDEX.get(tag, "").split()
    row = {}
    for key in keys + FIELDS[tag].split():
        require(key in data, tag + " missing " + key)
        value = data[key]
        if key not in TEXT:
            value = int(value) if key in INTS else float(value)
            require(math.isfinite(value), tag + " nonfinite " + key)
        row[key] = value
    return tuple(row[k] for k in keys), row


def read_log(path):
    tables = {tag: {} for tag in FIELDS}
    flux = {}
    with path.open(errors="replace") as stream:
        for i, line in enumerate(stream, 1):
            tag = line.partition(" ")[0].strip()
            if tag not in FIELDS:
                require(tag != "PICES_ERROR", "PICES_ERROR at line %d" % i)
                continue
            try:
                key, row = parse(line, tag)
                if tag == "CBF_GLL_Q1":
                    side = row["boundary"]
                    require(side in ("top", "bottom") and side not in flux and row["area_nd"] > 0,
                            "invalid or duplicate CBF boundary")
                    flux[side] = row["area_nd"] * row["mean_W_m2"]
                    continue
                if tag == "CBF_NATIVE_COMPLETE":
                    require(len(flux) == 2, "incomplete CBF pair")
                    row.update(flux)
                    flux.clear()
                require(key not in tables[tag], "duplicate %s %s" % (tag, key))
                tables[tag][key] = row
            except ValueError as err:
                raise ValueError("line %d: %s" % (i, err)) from err
    require(not flux, "incomplete CBF pair at EOF")
    return tables


def coverage(tables, args):
    config = tables[CONFIG].get(())
    require(config, "missing W85_RESERVOIR_CONFIG (reservoir diagnostics off?)")
    interval = config["interval"]
    require(interval > 0 and config["bands"] == BANDS and config["faces"] == len(DEPTHS)
            and config["bins"] == len(TA_TOPS) and config["c24_available"] == 1
            and config["sensible_reference"] == "Tref" and config["sampled_step_only"] == 1,
            "unexpected reservoir configuration")
    steps = [k[0] for k in tables[DIAG]]
    require(steps, "no PICES_DIAGNOSTICS")
    restore = tables["PICES_RESTORE"]
    require(len(restore) <= 1, "multiple restart states in a single log")
    initial = next(iter(restore))[0] if restore else 0
    require(steps[0] == initial+1 and (args.first_step is None or steps[0] == args.first_step)
            and all(b == a+1 for a, b in zip(steps, steps[1:])),
            "missing or out-of-order accepted steps")
    if args.expect_steps is not None:
        require(len(steps) == args.expect_steps, "expected %d accepted steps, got %d" %
                (args.expect_steps, len(steps)))
    samples = [s for s in steps if s == steps[0] or s % interval == 0]
    pi = interval if args.phase_interval is None else args.phase_interval
    phases = [s for s in steps if pi and s % pi == 0]
    # Solver.launch restores the accepted velocity without running Stokes.
    stokes = steps if restore else [0]+steps
    buoy = [s for s in stokes if pi and s % pi == 0]
    require(not pi or phases, "no accepted step due for phase checks")
    cbf = [s for s in steps if args.cbf_interval and s % args.cbf_interval == 0]
    if restore and args.cbf_interval and initial % args.cbf_interval == 0 and initial > 0:
        cbf.insert(0, initial)  # valid restored P4 residual, no new heat increment

    def exact(tag, schedule, indices=None):
        expected = {(s,) for s in schedule} if indices is None else {
            (s, i) for s in schedule for i in indices}
        got = set(tables[tag])
        if got != expected:
            raise ValueError("%s missing=%s extra=%s" %
                             (tag, sorted(expected-got)[:5], sorted(got-expected)[:5]))

    for tag in ("PICES_TA", "PICES_STEP"):
        exact(tag, steps)
    exact("PICES_STOKES", stokes)
    for s in stokes:
        require(tables["PICES_STOKES"][s,]["status"] == "PASS", "Stokes failed step %d" % s)
    expected_stage_count = 0
    for s in steps:
        n = tables["PICES_STEP"][s,]["substeps"]
        require(0 < n <= len(tables["PICES_STAGE"]), "invalid substep count or missing PICES_STAGE")
        stages = [("after_remap", -1), ("after_ta_before_heat", -1)]
        stages.extend((stage, q) for q in range(n) for stage in ("heat_before_particle", "after_particle_heat"))
        expected_stage_count += 2*len(stages)
        for field in ("grid", "particle"):
            for stage, q in stages:
                key = (s, stage, q, field)
                require(key in tables["PICES_STAGE"], "missing PICES_STAGE %s" % (key,))
            final = tables["PICES_STAGE"][s, "after_particle_heat", n-1, field]
            near(final["Tmin_K"], tables[DIAG][s,][field+"_Tmin_K"], "last stage "+field+" Tmin_K", 1.e-7)
    require(len(tables["PICES_STAGE"]) == expected_stage_count, "extra PICES_STAGE records")
    exact("CBF_NATIVE_COMPLETE", cbf)
    exact("W85_RESERVOIR_CHECK", samples)
    for tag, count in (("W85_RESERVOIR", BANDS), ("W85_LEDGER", BANDS),
                       ("W85_TA", len(TA_TOPS)), ("W85_INTERFACE", len(DEPTHS))):
        exact(tag, samples, range(count))
    expected = {(s, b, r) for s in samples for b in range(BANDS) for r in REGIONS}
    require(set(tables["W85_PARTITION"]) == expected, "missing or unexpected W85_PARTITION")
    exact("W85_PARTITION_GLOBAL", samples, REGIONS)
    exact("W85_PHASE_HEAT", phases, PHASES)
    exact("W85_PHASE_CHECK", phases)
    visits = {}
    for s, v, j in tables["W85_PHASE_BUOY"]:
        require(s in buoy and v > 0 and j in PHASES, "unexpected phase buoyancy record")
        visits.setdefault(s, {}).setdefault(v, set()).add(j)
    for s in buoy:
        groups = visits.get(s, {})
        require(groups and sorted(groups) == list(range(1, len(groups)+1))
                and all(ids == set(PHASES) for ids in groups.values()),
                "step %d missing phase buoyancy visit/phase" % s)
    return steps, samples, phases


def storage_error(r):
    return (r["energy_after_nd"] - r["energy_before_nd"] - r["remap_nd"]
            - r["capacity_rebase_nd"] - r["reconciliation_nd"]
            - r["ta_storage_nd"] - r["heat_storage_nd"])


def heat_error(r):
    return (r["heat_storage_nd"] - r["internal_input_nd"] + r["adiabatic_sink_nd"]
            - r["viscous_input_nd"] + r["phase_sink_nd"] - r["boundary_reaction_nd"])


def power(row, scale, fields):
    for key in fields:
        row[key[:-3]+"_TW"] = row[key] * scale


def near(a, b, name, tol=ND_TOL, rel=0.):
    require(math.isclose(a, b, abs_tol=tol, rel_tol=rel), "%s: %.12g vs %.12g" % (name, a, b))


def accepted(t, s, seconds, args):
    d = t[DIAG][s,]
    step = t["PICES_STEP"][s,]
    ta = t["PICES_TA"][s,]
    flow = t["PICES_STOKES"].get((s-1,), {})
    dt = d["dt_nd"]
    require(d["scope"] == "global" and d["stage"] == "accepted_step"
            and dt > 0 and d["energy_scale_J"] > 0 and d["particle_count_global"] > 0,
            "invalid accepted step")
    require(0 <= d["grid_Tmin_K"] <= d["grid_Tmax_K"] and
            0 <= d["particle_Tmin_K"] <= d["particle_Tmean_count_K"] <= d["particle_Tmax_K"],
            "invalid temperature range")
    if (s-1,) in t[DIAG]:
        near(d["time_nd"], t[DIAG][s-1,]["time_nd"] + dt, "elapsed time", 1.e-15, 1.2e-7)
    require(ta["stage"] == "before_heat" and ta["calls"] == 1, "unexpected TA stage/count")
    near(ta["storage"], d["ta_storage_nd"], "TA storage")
    near(ta["reconciliation_storage"], d["reconciliation_nd"], "TA reconciliation")
    for r in (ta, step):
        near(r["dt"], dt, "step dt", 1.e-18, 1.e-10)
    require(step["rank"] == 0 and step["substeps"] > 0 and step["cfl_target"] > 0
            and 0 <= step["cfl"] <= step["cfl_target"]*(1+1.e-6), "invalid rank, substeps or CFL")
    near(storage_error(d), 0, "global stage residual")
    near(heat_error(d), 0, "global heat residual")
    near(d["closure_residual_nd"], 0, "logged closure residual")
    near(d["heat_residual_nd"], 0, "logged heat residual")
    row = dict(d, dt_s=dt*seconds, dt_kyr=dt*seconds/(1000*YEAR), driving_stokes_step=s-1,
               driving_velocity_source="stokes" if flow else "checkpoint",
               ta_delta_max_nd=ta["delta_max"], grid_Tmin_nd=step["Tmin"], grid_Tmax_nd=step["Tmax"])
    require(step["Tmin"] <= step["Tmax"], "invalid nondimensional temperature range")
    for fld in ("grid", "particle"):
        for stage in ("after_remap", "after_ta_before_heat"):
            row[fld+"_"+stage+"_Tmin_K"] = t["PICES_STAGE"][s, stage, -1, fld]["Tmin_K"]
    row.update({k: step[k] for k in ("substeps", "cfl", "cfl_target", "mismatch", "subgrid_max")})
    row.update({"driving_"+k: v for k, v in flow.items() if k not in ("step", "status")})
    scale = d["energy_scale_J"] / row["dt_s"] * 1.e-12
    power(row, scale, LEDGER[2:])
    row["viscous_removed_TW"] = row["viscous_raw_TW"] - row["viscous_input_TW"]
    cbf = t["CBF_NATIVE_COMPLETE"].get((s,))
    if cbf:
        for side in ("top", "bottom"):
            row["cbf_"+side+"_TW"] = cbf[side] * args.radius_km**2 * 1.e-6
        row["cbf_gap_TW"] = row["cbf_bottom_TW"] - row["cbf_top_TW"] - row["boundary_reaction_TW"]
        near(row["cbf_gap_TW"], 0., "CBF closure in TW", 1.e-3)
    return row


def partition(t, s, b, inventory, ledger, d, scale):
    """Test the weighted split on extensive terms, including changing support."""
    rows = [t["W85_PARTITION"][s, b, region] for region in REGIONS]
    energy = d["energy_scale_J"]
    for row, prefix in zip(rows, LEVELS):
        row["volume_km3"] = inventory[prefix+"volume_km3"]
        row["T_K"] = inventory[prefix+"T_K"]
        row["top_km"], row["bottom_km"] = inventory["top_km"], inventory["bottom_km"]
        require(row["stage"] == "endpoint_gp" and row["bin_K"] == 5 and row["overflow_K"] == 5000,
                "unexpected GP sampling or histogram convention")
        near((row["delta_temperature_J"]+row["delta_composition_J"]
              -inventory[prefix+"delta_sensible_J"])/energy, 0, "sensible decomposition")
        for k in ("delta_temperature", "delta_composition"):
            row[k+"_TW"] = row[k+"_J"]/d["dt_s"]*1.e-12
        power(row, scale, ("internal_input_nd", "viscous_input_nd"))
        if row["volume_km3"] > 0:
            require(all(row[k] > 0 for k in ("k_W_m_K", "kT", "kC")), "invalid conductivity")
            require(0 <= row["T_p95_bin_lo_K"] <= row["T_p99_bin_lo_K"] <= row["T_max_gp_K"]
                    and 0 <= row["overflow_fraction"] <= 1+1.e-10
                    and row["T_K"] <= row["T_max_gp_K"]+1.e-6, "invalid GP temperatures")
            for k in ("T_p95_bin_lo_K", "T_p99_bin_lo_K"):
                require(row[k] <= row["overflow_K"] and row[k] % row["bin_K"] == 0,
                        "invalid percentile bin")
        else:
            for k in ("k_W_m_K", "kT", "kC", "T_p95_bin_lo_K", "T_p99_bin_lo_K",
                      "T_max_gp_K", "overflow_fraction"):
                row[k] = None
    all_gp, c24, other = rows
    for k in ("k_W_m_K", "kT", "kC"):
        near(sum(r["volume_km3"]*(r[k] or 0) for r in (c24, other))/all_gp["volume_km3"],
             all_gp[k], "weighted partition "+k, rel=1.e-9)
    for k in ("internal_input_nd", "viscous_input_nd"):
        near(c24[k]+other[k], ledger[k], "source partition "+k)
        near(all_gp[k], ledger[k], "source total "+k)
    for k in ("delta_temperature_J", "delta_composition_J"):
        near((c24[k]+other[k]-all_gp[k])/energy, 0, "sum "+k)
    near(all_gp["delta_composition_J"]/energy, 0, "net composition weight change")
    near(max(c24["T_max_gp_K"] or 0., other["T_max_gp_K"] or 0.), all_gp["T_max_gp_K"],
         "partition maximum", 1.e-7)


def reservoir(t, s, d):
    check = t["W85_RESERVOIR_CHECK"][s,]
    for k in CHECKS:
        near(check[k], 0, k)
    bands = [t["W85_RESERVOIR"][s, b] for b in range(BANDS)]
    ledger = [t["W85_LEDGER"][s, b] for b in range(BANDS)]
    bins = [t["W85_TA"][s, b] for b in range(len(TA_TOPS))]
    energy = d["energy_scale_J"]
    scale = energy / d["dt_s"] * 1.e-12
    for k in LEDGER:
        near(math.fsum(r[k] for r in ledger), d[k], "band sum " + k)
    near(math.fsum(r["heat_exchange_nd"] for r in ledger), d["heat_residual_nd"], "interface exchange sum")
    for b, (r, l) in enumerate(zip(bands, ledger)):
        near(r["dt_s"], d["dt_s"], "step length", rel=1.e-10)
        near(l["dt_nd"], d["dt_nd"], "band timestep", 1.e-18, 1.e-10)
        near(l["energy_scale_J"], energy, "energy scale", rel=1.e-10)
        near(r["top_km"], bands[b-1]["bottom_km"] if b else 0, "band depth")
        require(r["bottom_km"] > r["top_km"] and r["volume_km3"] > 0
                and r["initial_volume_km3"] > 0, "empty or inverted layer %d" % b)
        for k in ("volume_km3", "initial_volume_km3", "mass_kg", "capacity_J_K"):
            near(r["c24_"+k]+r["other_"+k], r[k], k+" partition", rel=1.e-9)
        for k in ("sensible_J", "delta_sensible_J"):
            near((r["c24_"+k]+r["other_"+k]-r[k])/energy, 0, k+" partition")
        for p in LEVELS:
            near(r[p+"sensible_TW"], r[p+"delta_sensible_J"]/r["dt_s"]*1.e-12,
                 "sensible change", rel=1.e-9)
            for q in ("", "initial_"):
                vol = r[p+q+"volume_km3"]
                require(vol >= 0, "negative partition volume")
                if not vol:
                    r[p+q+"T_K"] = None
        partition(t, s, b, r, l, d, scale)
        near(storage_error(l), 0, "band stage closure")
        near(l["stage_residual_nd"], 0, "band residual")
        near(heat_error(l), l["heat_exchange_nd"], "band exchange")
        near(l["energy_before_nd"]+l["remap_nd"], l["after_remap_nd"], "remap stage")
        near(l["after_remap_nd"]+l["ta_rebase_nd"]+l["reconciliation_nd"]+l["ta_storage_nd"],
             l["after_ta_nd"], "TA stage")
        near(l["ta_positive_nd"]+l["ta_negative_nd"], l["ta_storage_nd"], "TA signs")
        require(l["ta_positive_nd"] >= 0 >= l["ta_negative_nd"], "invalid TA signs")
        power(l, scale, LEDGER[2:]+["ta_positive_nd", "ta_negative_nd", "heat_exchange_nd"])
    for i, depth in enumerate(DEPTHS):
        f = t["W85_INTERFACE"][s, i]
        require(f["stage"] == "before_transport" and f["area_m2"] > 0, "invalid interface")
        near(f["requested_km"], depth, "requested interface depth")
        near(f["depth_km"], bands[i]["bottom_km"], "actual interface depth")
        near(f["advective_TW"], f["background_TW"]+f["covariance_TW"], "advective terms", rel=1.e-9)
        near(f["volume_out_m3_s"], f["vr_mm_yr"]*f["area_m2"]/(1000*YEAR), "volume flow geometry",
             1.e-8, 1.e-9)
        f["conductive_gap_TW"] = f["conductive_deeper_TW"] - f["conductive_shallower_TW"]
    for i, r in enumerate(bins):
        near(r["top_km"], TA_TOPS[i], "TA top")
        near(r["bottom_km"], TA_TOPS[i+1] if i+1 < len(bins) else bands[-1]["bottom_km"], "TA bottom")
        require(0 <= r["active_count"] <= r["particle_count"] and r["capacity_nd"] >= 0
                and r["ta_positive_nd"] >= 0 >= r["ta_negative_nd"]
                and 0 <= r["alpha_mean"] <= 1 and 0 <= r["alpha_active_mean"] <= 1,
                "invalid TA weights or signs")
        near(r["alpha_mean"]*r["particle_count"], r["alpha_active_mean"]*r["active_count"],
             "TA particle weights", rel=1.e-9)
        if not r["capacity_nd"]:
            r["T_before_K"] = r["T_after_K"] = None
        if not r["particle_count"]:
            r["alpha_mean"] = None
        if not r["active_count"]:
            r["alpha_active_mean"] = None
        power(r, scale, ["ta_positive_nd", "ta_negative_nd"])
    near(sum(r["particle_count"] for r in bins), d["particle_count_global"], "TA particle count")
    for k in ("ta_positive_nd", "ta_negative_nd"):
        near(math.fsum(r[k] for r in ledger), math.fsum(r[k] for r in bins), "TA bins "+k)
        d[k[:-3]+"_TW"] = math.fsum(r[k] for r in bins)*scale
    d["sensible_change_TW"] = math.fsum(r["sensible_TW"] for r in bands)
    d["c24_sensible_change_TW"] = math.fsum(r["c24_sensible_TW"] for r in bands)
    d["c24_volume_km3"] = math.fsum(r["c24_volume_km3"] for r in bands)
    for region in REGIONS:
        subset = [t["W85_PARTITION"][s, b, region] for b in range(BANDS)]
        volume = math.fsum(r["volume_km3"] for r in subset)
        for k in ("k_W_m_K", "kT", "kC", "T_K"):
            d[region+"_"+k] = (math.fsum((r[k] or 0)*r["volume_km3"] for r in subset)/volume
                                if volume else None)
        pooled = t["W85_PARTITION_GLOBAL"][s, region]
        near(pooled["volume_km3"], volume, "global partition volume", rel=1.e-9)
        maximum = max((r["T_max_gp_K"] for r in subset if r["volume_km3"]), default=0.)
        near(pooled["T_max_gp_K"], maximum, "global partition Tmax", 1.e-7)
        require(pooled["bin_K"] == 5 and pooled["overflow_K"] == 5000 and
                0 <= pooled["T_p95_bin_lo_K"] <= pooled["T_p99_bin_lo_K"] <= maximum,
                "global histogram convention or percentile order")
        if volume:
            near(pooled["overflow_fraction"],
                 math.fsum((r["overflow_fraction"] or 0.)*r["volume_km3"] for r in subset)/volume,
                 "global histogram overflow", rel=1.e-9)
            for k in ("T_p95_bin_lo_K", "T_p99_bin_lo_K"):
                bins = [r[k] for r in subset if r["volume_km3"]]
                require(min(bins) <= pooled[k] <= max(bins) and pooled[k] % 5 == 0,
                        "inconsistent global "+k)
        for k in ("T_p95_bin_lo_K", "T_p99_bin_lo_K", "T_max_gp_K", "overflow_fraction"):
            if not volume:
                pooled[k] = None
            d[region+"_"+k] = pooled[k]
        for k in ("delta_temperature_TW", "delta_composition_TW", "internal_input_TW", "viscous_input_TW"):
            d[region+"_"+k] = math.fsum(r[k] for r in subset)
            pooled[k] = d[region+"_"+k]
        for k in ("T_K", "k_W_m_K", "kT", "kC"):
            pooled[k] = d[region+"_"+k]


def phase(t, s, d):
    check = t["W85_PHASE_CHECK"][s,]
    rows = [t["W85_PHASE_HEAT"][s, i] for i in PHASES]
    require(check["accepted"] == d["substeps"] and check["min_capacity_nd"] > 0,
            "phase substep count or nonpositive heat capacity")
    for k in ("pressure_residual_nd", "storage_residual_nd", "max_capacity_mismatch_nd"):
        near(check[k], 0, k)
    for k in ("overlap410_520", "overlap520_660"):
        require(0 <= check[k] <= 1, "invalid phase overlap")
    near(math.fsum(r["pressure_input_nd"] for r in rows), -d["phase_sink_nd"], "phase pressure")
    near(math.fsum(r["capacity_storage_nd"] for r in rows)+check["sensible_storage_nd"],
         d["heat_storage_nd"], "sensible and phase storage")
    for j, r in enumerate(rows):
        require(r["thermal"] == int(j < 3) and 0 <= r["active_vol_dt_fraction"] <= 1
                and 0 <= r["max_dX"] <= (0.05+1.e-12 if j < 3 else 1), "phase flags or dX")
        near(r["sensible_input_nd"], r["pressure_input_nd"]-r["capacity_storage_nd"],
             "phase sensible input")
        for k, q in (("abs_pressure_nd", "pressure_input_nd"), ("abs_capacity_nd", "capacity_storage_nd")):
            require(r[k]+1.e-15 >= abs(r[q]), "phase absolute integral")
            if j == 3:
                near(r[k], 0, "density-only pPv "+k, 1.e-15)
        power(r, d["energy_scale_J"]/d["dt_s"]*1.e-12,
              ["pressure_input_nd", "capacity_storage_nd", "sensible_input_nd"])


def profiles(args, steps, diagnostics, seconds):
    """Optional nodal extrema and volume means from Profile_output.c endpoints."""
    if not args.profiles_every:
        return [], []
    import numpy as np
    speed_scale = args.radius_km*1.e6*YEAR/seconds
    shells, global_stats = [], []
    for step in [steps[0]-1]+steps:
        if step % args.profiles_every:
            continue
        path = args.log.parent/("profiles_hist_%d.npz" % step)
        with np.load(path, allow_pickle=False) as f:
            require(int(f["step"]) == step, "wrong step in "+path.name)
            stats = {"step": step}
            depth = f["temperature_depth_km"]
            require(depth.ndim == 1 and len(depth) and np.all(np.isfinite(depth))
                    and np.all(np.diff(depth) > 0), "bad depths in "+path.name)
            rows = [dict(step=step, depth_km=float(z)) for z in depth]
            for tag, field, unit, factor in (("temperature", "grid_T", "K", 1.0),
                                            ("velocity_magnitude", "speed_", "mm_yr", speed_scale)):
                values = f[tag+"_stats"]*factor
                vol = f[tag+"_depth_volume_km3"]
                require(values.shape == (len(depth), 3) and np.all(np.isfinite(values))
                        and vol.shape == depth.shape and np.all(np.isfinite(vol)) and np.all(vol > 0)
                        and np.array_equal(f[tag+"_depth_km"], depth)
                        and np.min(values[:, 0]) >= 0 and np.min(np.diff(values, axis=1)) > -1.e-6,
                        "bad "+tag+" profile in "+path.name)
                means = [values[:, 0].min(), np.average(values[:, 1], weights=vol), values[:, 2].max()]
                for i, name in enumerate(("min", "mean", "max")):
                    key = field+name+"_"+unit
                    stats[key] = float(means[i])
                    for r, v in zip(rows, values[:, i]):
                        r[key] = float(v)
            if (step,) in diagnostics:
                d = diagnostics[step,]
                require(int(f["pices_diagnostics_valid"]) == 1 and int(f["pices_diagnostics_step"]) == step,
                        "invalid PICES profile metadata in "+path.name)
                for k in ("grid_Tmin_K", "grid_Tmax_K"):
                    near(stats[k], d[k], k+" in "+path.name, 1.e-6)
                for k in LEDGER+["dt_nd", "time_nd", "particle_Tmin_K", "particle_Tmax_K"]:
                    near(float(f["pices_"+k]), d[k], k+" in "+path.name, 1.e-16, 1.e-11)
            shells.extend(rows)
            global_stats.append(stats)
    require(global_stats, "no profile step covered by the requested interval")
    return shells, global_stats


def write_table(path, rows):
    rows = list(rows)
    with path.open("w", newline="") as f:
        if rows:
            keys = dict.fromkeys(k for r in rows for k in r)
            writer = csv.DictWriter(f, keys)
            writer.writeheader()
            writer.writerows(rows)


EXPORT = {"W85_PARTITION_GLOBAL": "global_partitions", "W85_PARTITION": "partitions", "PICES_STAGE": "stages", "PICES_STOKES": "stokes", "W85_RESERVOIR": "bands", "W85_LEDGER": "ledger", "W85_TA": "ta",
          "W85_INTERFACE": "interfaces", "W85_RESERVOIR_CHECK": "checks",
          "W85_PHASE_HEAT": "phase_heat", "W85_PHASE_BUOY": "phase_buoy",
          "W85_PHASE_CHECK": "phase_checks"}


def report(args):
    t = read_log(args.log)
    steps, samples, phases = coverage(t, args)
    # Use the solver's own time conversion, including its float scalet.
    seconds = t["W85_RESERVOIR"][steps[0], 0]["dt_s"] / t[DIAG][steps[0],]["dt_nd"]
    require(seconds > 0, "invalid time conversion")
    rows = []
    for s in steps:
        try:
            d = accepted(t, s, seconds, args)
            rows.append(d)
            if (s,) in t["W85_RESERVOIR_CHECK"]:
                reservoir(t, s, d)
            if (s,) in t["W85_PHASE_CHECK"]:
                phase(t, s, d)
        except ValueError as err:
            raise ValueError("step %d: %s" % (s, err)) from err
    buoy = t["W85_PHASE_BUOY"].values()
    for r in buoy:
        require(0 <= r["max_closure_nd"] <= 1.e-9+1.e-8*r["max_total_nd"],
                "phase buoyancy closure step %d" % r["step"])
    elapsed = math.fsum(r["dt_s"] for r in rows)
    sampled = [r for r in rows if "sensible_change_TW" in r]
    global_rates = [k[:-3]+"_TW" for k in LEDGER[2:]] + ["viscous_removed_TW"]
    def mean(rate, subset):
        return math.fsum(r["dt_s"]*r[rate] for r in subset)/math.fsum(r["dt_s"] for r in subset)
    summary = {
        "status": "PASS", "steps": len(steps), "first_step": steps[0], "last_step": steps[-1],
        "expected_steps": args.expect_steps, "elapsed_Myr": elapsed/(1.e6*YEAR),
        "scope": "requested_steps" if args.expect_steps else "observed_steps_only",
        "sampled_steps": samples, "phase_steps": phases, "phase_checked": bool(phases),
        "cbf_steps": sum("cbf_gap_TW" in r for r in rows), "config": t[CONFIG][()],
        "restored_step": steps[0]-1 if t["PICES_RESTORE"] else None,
        "cbf_baseline_record": (steps[0]-1,) in t["CBF_NATIVE_COMPLETE"],
        "actual_interfaces_km": [t["W85_INTERFACE"][steps[0], i]["depth_km"] for i in range(len(DEPTHS))],
        "global_dt_weighted": {k: mean(k, rows) for k in global_rates},
        "sampled_dt_weighted": {k: mean(k, sampled) for k in (
            "ta_positive_TW", "ta_negative_TW", "sensible_change_TW", "c24_sensible_change_TW",
            "c24_delta_temperature_TW", "c24_delta_composition_TW", "c24_internal_input_TW",
            "c24_viscous_input_TW", "other_internal_input_TW", "other_viscous_input_TW")},
        "grid_Tmin_K": min(r["grid_Tmin_K"] for r in rows),
        "grid_Tmax_K": max(r["grid_Tmax_K"] for r in rows),
        "peak_cfl": max(r["cfl"] for r in rows),
        "peak_driving_incompressibility": max((r["driving_incompressibility"] for r in rows
                                                if "driving_incompressibility" in r), default=None),
        "peak_abs_cbf_gap_TW": max((abs(r["cbf_gap_TW"]) for r in rows if "cbf_gap_TW" in r), default=None),
        "peak_abs_checks_nd": {k: max(abs(r[k]) for r in t["W85_RESERVOIR_CHECK"].values()) for k in CHECKS},
        "peak_abs_heat_residual_nd": max(abs(r["heat_residual_nd"]) for r in rows),
        "peak_abs_closure_residual_nd": max(abs(r["closure_residual_nd"]) for r in rows),
        "peak_phase_buoy_closure_nd": max((r["max_closure_nd"] for r in buoy), default=None),
        "peak_phase_thermal_dX": max((r["max_dX"] for r in t["W85_PHASE_HEAT"].values()
                                      if r["thermal"]), default=None),
    }
    shells, stats = profiles(args, steps, t[DIAG], seconds)
    summary["profiles_checked"] = [r["step"] for r in stats]
    if stats:
        summary["peak_speed_mm_yr"] = max(r["speed_max_mm_yr"] for r in stats)
        write_table(args.out/"reservoir_profiles.csv", shells)
        write_table(args.out/"reservoir_extrema.csv", stats)
    write_table(args.out/"reservoir_steps.csv", rows)
    for tag, name in EXPORT.items():
        write_table(args.out/("reservoir_"+name+".csv"), t[tag].values())
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log", type=Path)
    parser.add_argument("--out", type=Path, default=Path("audit"))
    parser.add_argument("--expect-steps", type=int, help="required count of accepted heat steps")
    parser.add_argument("--first-step", type=int, help="optional check on first accepted heat step")
    parser.add_argument("--phase-interval", type=int, help="default reservoir interval, 0 for disabled")
    parser.add_argument("--cbf-interval", type=int, default=1, help="default 1, 0 for disabled")
    parser.add_argument("--profiles-every", type=int, default=0,
                        help="also check profiles_hist_N.npz at this cadence (requires NumPy)")
    parser.add_argument("--radius-km", type=float, default=6371, help="CBF radius in km")
    args = parser.parse_args()
    if ((args.first_step is not None and args.first_step < 1) or args.profiles_every < 0
            or args.cbf_interval < 0 or (args.phase_interval or 0) < 0
            or (args.expect_steps is not None and args.expect_steps < 1)
            or not math.isfinite(args.radius_km) or args.radius_km <= 0):
        parser.error("invalid step, interval or radius")
    args.out.mkdir(parents=True, exist_ok=True)
    try:
        result = report(args)
    except (ValueError, OSError, ArithmeticError, KeyError, ImportError, BadZipFile, EOFError, TypeError) as err:
        result = {"status": "FAIL", "error": str(err)}
        result["csv_updated"] = False
    result["log"] = str(args.log)
    summary = args.out/"reservoir_summary.json"
    summary.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    print("Reservoir", result["status"], summary, result.get("error", ""))
    return int(result["status"] == "FAIL")


if __name__ == "__main__":
    sys.exit(main())
