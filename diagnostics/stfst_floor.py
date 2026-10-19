"""Noise floor of the same-place spatio-temporal F_st cells (CLAUDE.md 7.9.14B, TODO 1b).

Batch 7 showed that the 0-2 km cross-year cells (median F_st of site pairs <= 2 km apart, gaps 8 and
16 generations) read deme size and are kernel-insensitive, and that the observed values sit inside
the simulated range. Before either becomes a loss, its replicate noise at FIXED parameters has to
be small against (a) the shift it makes between two deme sizes and (b) its spread over the prior --
the 7.1-7.5 veto: if floor/sigma approaches 1, the statistic cannot rank trials.

Same pattern as fc_loss_floor.py: every replicate is a call to ABCAnalysisNoRedis.model(), i.e.
exactly what a CHTC trial runs, so the floor cannot drift from production. Re-rolled per replicate:
SLiM's forward mating, recapitation, the mutation overlay and the per-site subsample. Clustering
and the kernel are deterministic. Per replicate it records every (gap, distance bin) median of
stfst_common.summarise (retained_sites with ABC.EXCLUDED_SITES, as batch 7's features were built),
the derived same-place quantities, and every production loss.

Derived quantities (sp = same place, bin 0 = 0-2 km):
    sp8, sp16      median F_st, gap 8 / gap 16, 0-2 km              (batch 7 columns m8_0, m16_0)
    sp_mean        (sp8 + sp16) / 2
    sp_growth      sp16 - sp8
    sp_loss        mean(|sp8 - obs|, |sp16 - obs|)                  candidate loss, not installed

--summarize pools records that agree on every spec hash, constant and parameter except POPMULT,
then reports per POPMULT the replicate sd, the POPMULT lo -> hi separation in replicate sds, and
floor/sigma against batch 7 (sigma = 1.4826 MAD over out/batch7/stfst_features.csv, the whole
prior). All replicates of one invocation run in ONE process, so the code cannot change under them.

WRITES data/ IN PLACE, like production (CLAUDE.md 10). The files the pipeline overwrites are backed
up to out/stfst_floor/_backup/ first and restored on exit, including on error. If the process is
KILLED the restore does not run -- copy them back from there by hand.

Usage (from diagnostics/):
    python stfst_floor.py --popmult 2000 --reps 5
    python stfst_floor.py --popmult 5000 --reps 5
    python stfst_floor.py --summarize
"""
import argparse
import csv
import itertools
import json
import math
import shutil
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "Python_Code"))
import ABCAnalysisNoRedis as ABC   # noqa: E402
import fc_common as fcc            # noqa: E402
import ld_common as ldc            # noqa: E402
import scale_constants as sc       # noqa: E402
import stfst_common as stc         # noqa: E402
from fc_loss_floor import PeakRSS, _git_head, _stats   # noqa: E402

ROOT = HERE.parent
OUTDIR = ROOT / "out" / "stfst_floor"
BACKUP = OUTDIR / "_backup"
OVERWRITTEN = [ROOT / "data" / "cluster_data.csv", ROOT / "data" / "cluster_distances.csv",
               ROOT / "data" / "migration_rates.csv", ROOT / "out" / "simTreeSeq.trees"]
OUTPUT_DATA = ROOT / "data" / "Output_Data"
GENETIC_DATA = ROOT / "data" / "Genetic_Data"
STFST_OBS = ROOT / "data" / "empiricalStats" / "averaged_spatiotemporalFst.csv"
BATCH7_FEATURES = ROOT / "out" / "batch7" / "stfst_features.csv"

# Records pool only if ALL of these agree.
POOL_KEYS = ("stfst_spec", "fc_spec", "ld_spec", "excluded_sites", "m", "total_migration",
             "numClusters", "mutation_rate", "recombination_rate", "ancestral_Ne", "Q",
             "refound_k", "refound_m")

DERIVED = ("sp8", "sp16", "sp_mean", "sp_growth", "sp_loss")


def _backup():
    BACKUP.mkdir(parents=True, exist_ok=True)
    if any(BACKUP.iterdir()):
        raise SystemExit(f"{BACKUP} is not empty -- a previous run was killed before restoring. "
                         f"Restore those files by hand (or confirm they are stale) and delete it.")
    saved = []
    for p in OVERWRITTEN:
        if p.exists():
            shutil.copy2(p, BACKUP / p.name); saved.append(p)
    (BACKUP / "Output_Data").mkdir()
    for p in OUTPUT_DATA.glob("*.csv"):
        shutil.copy2(p, BACKUP / "Output_Data" / p.name); saved.append(p)
    return saved


def _restore(saved):
    had = {p.name for p in (BACKUP / "Output_Data").glob("*.csv")}
    for p in OVERWRITTEN:
        if (BACKUP / p.name).exists():
            shutil.copy2(BACKUP / p.name, p)
    for name in had:
        shutil.copy2(BACKUP / "Output_Data" / name, OUTPUT_DATA / name)
    for p in OUTPUT_DATA.glob("*.csv"):     # files the run CREATED go away
        if p.name not in had:
            p.unlink()
    shutil.rmtree(BACKUP)
    print(f"restored {len(saved)} files from backup", flush=True)


def _cells(path, keep):
    """{"m{gap}_{bin}": median} and {"n{gap}_{bin}": n_pairs}, batch 7's column naming."""
    s = stc.summarise(stc.read_pairs(path), keep)
    med = {f"m{g}_{k}": c["median"] for (g, k), c in s.items()}
    cnt = {f"n{g}_{k}": c["n_pairs"] for (g, k), c in s.items()}
    return med, cnt


def _derived(med, obs):
    sp8, sp16 = med["m8_0"], med["m16_0"]
    return {"sp8": sp8, "sp16": sp16, "sp_mean": (sp8 + sp16) / 2, "sp_growth": sp16 - sp8,
            "sp_loss": (abs(sp8 - obs["m8_0"]) + abs(sp16 - obs["m16_0"])) / 2}


def _observed(keep):
    med, cnt = _cells(STFST_OBS, keep)
    return med, cnt, _derived(med, med)


def main(a):
    if a.refound_k is None:
        raise SystemExit("--refound-k is required: -1 for the persistent-deme model (production "
                         "since 2026-10-03), or a founder number for re-founding.")
    keep = stc.retained_sites(GENETIC_DATA, ABC.EXCLUDED_SITES)
    obs_med, obs_cnt, obs_der = _observed(keep)
    obs = ABC.getObservedData()
    params = {"m": a.m, "total_migration": a.total_migration, "pop": a.popmult,
              "numClusters": a.num_clusters, "mutation_rate": sc.MUTATION_RATE,
              "recombination_rate": sc.RECOMBINATION_RATE,
              "refound_k": a.refound_k, "refound_m": a.refound_m}
    common = {"kind": "replicate", "popmult": a.popmult, "m": a.m,
              "total_migration": a.total_migration, "numClusters": a.num_clusters,
              "mutation_rate": sc.MUTATION_RATE, "recombination_rate": sc.RECOMBINATION_RATE,
              "ancestral_Ne": sc.ANCESTRAL_NE, "Q": sc.Q, "stfst_spec": stc.spec_hash(),
              "fc_spec": fcc.spec_hash(), "ld_spec": ldc.spec_hash(),
              "excluded_sites": sorted(ABC.EXCLUDED_SITES), "git": _git_head(),
              "refound_k": a.refound_k, "refound_m": a.refound_m,
              "obs_cells": obs_med, "obs_n_pairs": obs_cnt, "obs_derived": obs_der}
    deme = a.popmult * 3.33 / (33 * a.num_clusters)
    print(f"POPMULT={a.popmult} x{a.reps}  m={a.m} tm={a.total_migration} "
          f"demes={a.num_clusters * 33} (~{deme:.0f} per deme)  refound K={a.refound_k}  "
          f"stfst spec {common['stfst_spec']}  git {common['git']}", flush=True)
    print(f"  observed sp8={obs_der['sp8']:.5f} sp16={obs_der['sp16']:.5f} "
          f"(pairs {obs_cnt['n8_0']}/{obs_cnt['n16_0']})", flush=True)

    saved = _backup()
    try:
        for r in range(a.reps):
            stamp = time.strftime("%Y%m%d-%H%M%S")
            print(f"\n=== rep {r + 1}/{a.reps}  [{stamp}] ===", flush=True)
            t0 = time.perf_counter()
            with PeakRSS() as mem:
                sim = ABC.model(dict(params))
            dt = time.perf_counter() - t0
            losses = ABC.calculate_losses(obs, sim)
            med, cnt = _cells(ABC.STFST_SIM, keep)
            if cnt != obs_cnt:   # same sites, same coordinates -> the pair counts must agree
                raise RuntimeError(f"simulated cell pair counts differ from observed: {cnt} vs {obs_cnt}")
            der = _derived(med, obs_med)

            repdir = OUTDIR / f"p{int(a.popmult)}_{stamp}"
            repdir.mkdir(parents=True, exist_ok=True)
            for p in OUTPUT_DATA.glob("*.csv"):
                shutil.copy2(p, repdir / p.name)

            rec = {**common, "stamp": stamp, "seconds": round(dt, 1),
                   "peak_python_mb": round(mem.me / 2**20), "peak_children_mb": round(mem.kids / 2**20),
                   "losses": losses, "cells": med, "derived": der}
            with open(a.out, "a", encoding="utf-8") as f:
                f.write(json.dumps(rec) + "\n")
            print(f"  {dt / 60:.1f} min, peak python {rec['peak_python_mb']} MB / "
                  f"children {rec['peak_children_mb']} MB", flush=True)
            print("  " + "  ".join(f"{k}={v:.5f}" for k, v in der.items()), flush=True)
            print("  " + ABC._format_losses(losses), flush=True)
    finally:
        _restore(saved)


def _batch7_sigma():
    """{quantity: 1.4826 * MAD} over batch 7 (the whole prior), or {} if the file is absent."""
    if not BATCH7_FEATURES.exists():
        return {}
    with open(BATCH7_FEATURES, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    sp8 = np.array([float(r["m8_0"]) for r in rows])
    sp16 = np.array([float(r["m16_0"]) for r in rows])
    ok = np.isfinite(sp8) & np.isfinite(sp16)
    sp8, sp16 = sp8[ok], sp16[ok]
    cols = {"sp8": sp8, "sp16": sp16, "sp_mean": (sp8 + sp16) / 2, "sp_growth": sp16 - sp8}
    return {k: 1.4826 * float(np.median(np.abs(v - np.median(v)))) for k, v in cols.items()}


def summarize(a):
    recs = [json.loads(l) for l in open(a.out, encoding="utf-8") if l.strip()]
    recs = [r for r in recs if r.get("kind") == "replicate"]
    if not recs:
        raise SystemExit(f"no records in {a.out}")
    for k in POOL_KEYS:
        vals = {json.dumps(r[k]) for r in recs}
        if len(vals) > 1:
            raise SystemExit(f"refusing to pool: records disagree on {k} -> {sorted(vals)}")
    r0 = recs[0]
    print(f"{len(recs)} records; stfst spec {r0['stfst_spec']}, m={r0['m']}, "
          f"tm={r0['total_migration']}, demes={r0['numClusters'] * 33}, refound K={r0['refound_k']}, "
          f"git {sorted({r['git'] for r in recs}, key=str)}")
    od = r0["obs_derived"]
    print("observed  " + "  ".join(f"{k}={od[k]:.5f}" for k in ("sp8", "sp16", "sp_mean", "sp_growth")))
    sig = _batch7_sigma()
    if sig:
        print("batch 7 sigma (1.4826 MAD, whole prior)  "
              + "  ".join(f"{k}={v:.5f}" for k, v in sig.items()))

    by_p = {}
    for r in recs:
        by_p.setdefault(r["popmult"], []).append(r)
    table = {}
    for p in sorted(by_p):
        rs = by_p[p]
        deme = p * 3.33 / (33 * r0["numClusters"])
        print(f"\nPOPMULT={p} (~{deme:.0f}/deme)  n={len(rs)}  "
              f"mean {np.mean([r['seconds'] for r in rs]) / 60:.1f} min/rep, "
              f"peak python {max(r['peak_python_mb'] for r in rs)} MB")
        print(f"  {'quantity':<12} {'mean':>10} {'sd':>9} {'mean|diff|':>10} {'floor/sigma':>11} "
              f"{'obs pct':>7}")
        rows = [(k, [r["derived"][k] for r in rs]) for k in DERIVED]
        rows += [(k, [r["losses"][k] for r in rs]) for k in ("pi_loss", "fst_loss")]
        table[p] = {}
        for name, v in rows:
            m, sd, md = _stats(v)
            table[p][name] = (m, sd)
            fs = f"{sd / sig[name]:.2f}" if name in sig and sig[name] else ""
            pct = (f"{100 * np.mean(np.asarray(v) < od[name]):.0f}"
                   if name in od and name != "sp_loss" else "")
            print(f"  {name:<12} {m:>10.5f} {sd:>9.5f} {md:>10.5f} {fs:>11} {pct:>7}")

    ps = sorted(table)
    for lo, hi in itertools.combinations(ps, 2):
        print(f"\n--- signal POPMULT {lo} -> {hi}, in units of the replicate sd ---")
        for name in DERIVED + ("fst_loss",):
            (m1, s1), (m2, s2) = table[lo][name], table[hi][name]
            sd = float(np.sqrt((s1 ** 2 + s2 ** 2) / 2))
            sep = abs(m2 - m1) / sd if sd else math.nan
            fl = 100 * sd / abs(m2 - m1) if m2 != m1 else math.nan
            print(f"  {name:<12} {m1:.5f} -> {m2:.5f}   change {m2 - m1:+.5f}   pooled sd {sd:.5f}"
                  f"   separation {sep:.1f} sd   floor/signal {fl:.0f}%")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--popmult", type=float, default=2000)
    ap.add_argument("--reps", type=int, default=5)
    ap.add_argument("--m", type=float, default=1e-4,
                    help="kernel decay; 1e-4 is inside the hold-out's accepted band (4e-5 to 2.6e-4)")
    ap.add_argument("--total-migration", type=float, default=0.15, help="prior midpoint")
    ap.add_argument("--num-clusters", type=int, default=1, help="RAW draw; demes = 33x this")
    ap.add_argument("--refound-k", type=int, default=None,
                    help="REQUIRED for a run: -1 = persistent demes (production)")
    ap.add_argument("--refound-m", type=float, default=ABC.REFOUND_M)
    ap.add_argument("--out", default=str(ROOT / "out" / "stfst_floor.jsonl"))
    ap.add_argument("--summarize", action="store_true")
    args = ap.parse_args()
    summarize(args) if args.summarize else main(args)
