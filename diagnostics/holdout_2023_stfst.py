"""The hold-out WITH the spatio-temporal F_st (CLAUDE.md 1.1, 7.9.14B, 7.9.15). No simulation.

Question: does the same-place cross-year F_st improve OUT-OF-SAMPLE prediction? The production
stfst_loss cannot answer it -- its same-place pairs (<= SAME_POP_KM, retained sites) span every
collection pair, so fitting it leaks the hold-out year. Here the same-place pairs are split by
collection pair (observed counts in brackets):

  sp_15_19   median F_st of same-place 2015 x 2019 pairs (13; resampled a median ~1.8 km away)
  sp_19_23   median F_st of same-place 2019 x 2023 pairs (16; ~0.5 km, many at identical coords)
  sp_15_23   median F_st of same-place 2015 x 2023 pairs (18)

--holdout-year 2023 (the default, the CLAUDE.md 1.1 hold-out): fit 2015 + 2019, the fit cell is
  sp_15_19, the held-out cells sp_19_23 and sp_15_23.
--holdout-year 2015 (the REVERSE hold-out, added 2026-10-22 after the 2023 run): fit 2019 + 2023,
  the fit cell is sp_19_23 -- the tight revisit pairs -- and the held-out cells sp_15_19 and
  sp_15_23. It asks whether the statistic helps once its informative pairs are in the fit.
  Caveat: 2015 is the weakest year to predict (Mortensen9-2015 and two n <= 3 sites masked), and
  no H41-style isolate summary applies.
In both, sp_ho = mean of the two held-out cells.

Trials: batch 7 only (2,500, persistent demes) -- batches 3 and 6 kept no per-pair file. Detail
files from out/batch7/, CSV rows from out/batch7_stfst/ (re-scored with stfst_loss). Self-checks
before anything is fitted: the per-year pi/fst losses reproduce the CSV pi_loss/fst_loss, the full
same-place mean reproduces the CSV stfst_loss, and every same-place cell has the same pair count on
both sides.

Two fits, each on the two fit years only, sigma = 1.4826*MAD over the pool, weights = demographic
unique R2 of the fit losses (holdout_2023.py's rule), accept the top 5% by D:
  A  "base"     pi_loss, fst_loss
  B  "base+sp"  pi_loss, fst_loss, sp_fit_loss = |sim fit cell - obs fit cell|

PREDICT the hold-out year (2.5-97.5% interval over accepted trials):
  primary    fst_med (median off-diagonal F_st), logpi (mean log pi), sp_ho
  secondary  the two held-out cells; fst_med_noiso, logpi_noiso (2023 only, H41-2023 dropped);
             xy_med = median F_st of cross-year pairs touching the hold-out year at 2-100 km

PRE-REGISTERED CRITERIA (written 2026-10-22, before the first 2023 run; the 2015 run uses the same
criteria unchanged, fixed before it was run):
  1. CALIBRATION, per arm and primary: PASS iff the observed hold-out value lies inside that arm's
     95% interval.
  2. "THE STATISTIC HELPS PREDICTION" iff, under arm B, every primary still passes 1 AND the 95%
     interval of at least one primary is narrower than arm A's with the bootstrap 95% CI of the
     width ratio B/A entirely below 1, and no primary's ratio CI lies entirely above 1. Otherwise
     the report says it does not help (it may still be a useful validation statistic -- 1 for A).
  Bootstrap: resample trials with replacement (N_BOOT), sigmas and weights held at the full-pool
  values, re-accept the top 5% in each arm, ratio of interval widths.
Sensitivity (reported, not the verdict): equal weights; 10% and 20% acceptance.
Also reported, not judged: IQR of log kernel m, log Nm and log deme among accepted trials as a
fraction of the prior's, per arm. No pop posterior is reported (CLAUDE.md 7).

Usage (from diagnostics/):
    python holdout_2023_stfst.py [--holdout-year {2023,2015}] [--out DIR]
    default --out: ../out/holdout_stfst (2023), ../out/holdout_stfst_2015 (2015)
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent.parent / "Python_Code"))

import argparse
import csv
import json
import os
from pathlib import Path

import numpy as np

from holdout_2023 import _rank, demographic_r2, offd, robust_sigma

ROOT = Path(__file__).resolve().parent.parent
DETAIL_DIR = ROOT / "out" / "batch7"
CSV_DIR = ROOT / "out" / "batch7_stfst"
YEARS = ["2015", "2019", "2023"]
DEMOG = ["pop", "total_migration", "m", "numClusters"]
ACCEPT = 0.05
N_BOOT = 1000
SP_CELLS = {"sp_15_19": ("2015", "2019"), "sp_19_23": ("2019", "2023"), "sp_15_23": ("2015", "2023")}
HOLDOUT = {
    "2023": {"fit_cell": "sp_15_19", "ho_cells": ["sp_19_23", "sp_15_23"], "isolate": "H41-2023",
             "out": "holdout_stfst"},
    "2015": {"fit_cell": "sp_19_23", "ho_cells": ["sp_15_19", "sp_15_23"], "isolate": None,
             "out": "holdout_stfst_2015"},
}
PRIMARY = ["fst_med", "logpi", "sp_ho"]
ARMS = {"A": ["pi_loss", "fst_loss"], "B": ["pi_loss", "fst_loss", "sp_fit_loss"]}


def year_summaries(fst, pi, keep, iso_idx):
    """Hold-out-year summaries over the kept subpops (+ the isolate-dropped pair when iso_idx)."""
    out = {"fst_med": float(np.median(offd(fst, keep))),
           "logpi": float(np.mean(np.log(pi[keep])))}
    if iso_idx is not None:
        keep_ni = keep.copy()
        keep_ni[iso_idx] = False
        out["fst_med_noiso"] = float(np.median(offd(fst, keep_ni)))
        out["logpi_noiso"] = float(np.mean(np.log(pi[keep_ni])))
    return out


def stfst_summaries(rows, keep, stc, hy, ho_cells):
    """Same-place medians per collection pair, sp_ho, xy_med, and the production same-place mean
    (for the stfst_loss self-check). Pair counts are returned for the both-sides check."""
    cells = {k: [] for k in SP_CELLS}
    xy = []
    for r in rows:
        if (r["year_a"], r["site_a"]) not in keep or (r["year_b"], r["site_b"]) not in keep:
            continue
        b = stc.dist_bin(r["dist_km"])
        if r["gap"] > 0 and b == 0:
            cells[[k for k, v in SP_CELLS.items() if v == (r["year_a"], r["year_b"])][0]].append(r["fst"])
        elif r["gap"] > 0 and hy in (r["year_a"], r["year_b"]) and 1 <= b <= 4:
            xy.append(r["fst"])
    out = {k: float(np.median(v)) for k, v in cells.items()}
    out["sp_ho"] = (out[ho_cells[0]] + out[ho_cells[1]]) / 2
    out["xy_med"] = float(np.median(xy))
    counts = {k: len(v) for k, v in cells.items()}
    counts["xy"] = len(xy)
    gap8 = cells["sp_15_19"] + cells["sp_19_23"]
    out["_prod_sp"] = (float(np.median(gap8)) + float(np.median(cells["sp_15_23"]))) / 2
    return out, counts


def load(ABC, stc, obs, masks, keep, obs_counts, hy, cfg):
    rows = []
    for f in sorted(CSV_DIR.glob("abc_results_*.csv")):
        tail = f.stem[len("abc_results_"):]
        if not tail.isdigit():
            continue
        jid = int(tail)
        for r in csv.DictReader(open(f, newline="", encoding="utf-8")):
            if r.get("iteration") in (None, "iteration"):
                continue
            it = int(r["iteration"])
            dd = DETAIL_DIR / f"detailed_sim_results_{jid}" / f"run{it + 1}"
            o = {"job_id": jid, "iteration": it}
            o.update({p: float(r[p]) for p in DEMOG})
            for s in ["pi_loss", "fst_loss", "stfst_loss"]:
                o[f"csv_{s}"] = float(r[s])
            for y in YEARS:
                k = masks[y]
                kk = np.ix_(k, k)
                fst = ABC._read_matrix(dd / f"fst_{y}.csv")
                pi = ABC._read_vector(dd / f"diversities_{y}.csv")
                o[f"pi_{y}"] = ABC._pi_log_mean_abs_diff(obs[f"{y}_diversity"][k], pi[k])
                o[f"fst_{y}"] = ABC._offdiag_mean_abs_diff(obs[f"{y}_fst"][kk], fst[kk])
                if y == hy:
                    o.update({f"sim_{n}": v for n, v in
                              year_summaries(fst, pi, k, masks["iso"]).items()})
            st, counts = stfst_summaries(stc.read_pairs(dd / "spatiotemporal_fst.csv"), keep, stc,
                                         hy, cfg["ho_cells"])
            if counts != obs_counts:
                raise SystemExit(f"job {jid} iter {it}: pair counts {counts} != observed {obs_counts}")
            o.update({f"sim_{n}": v for n, v in st.items()})
            rows.append(o)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--holdout-year", choices=sorted(HOLDOUT), default="2023")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    hy = args.holdout_year
    cfg = HOLDOUT[hy]
    fit_years = [y for y in YEARS if y != hy]
    summ = PRIMARY + cfg["ho_cells"] + (["fst_med_noiso", "logpi_noiso"] if cfg["isolate"] else []) \
        + ["xy_med"]
    out = Path(args.out).resolve() if args.out else ROOT / "out" / cfg["out"]
    out.mkdir(parents=True, exist_ok=True)

    os.chdir(ROOT / "Python_Code")   # ABC reads its inputs by relative path
    import ABCAnalysisNoRedis as ABC
    import stfst_common as stc
    print(f"stfst_common spec {stc.spec_hash()}")
    print(f"HOLD-OUT YEAR {hy}: fit {' + '.join(fit_years)}, fit cell {cfg['fit_cell']}, "
          f"held-out cells {' + '.join(cfg['ho_cells'])}")

    obs = ABC.getObservedData()
    masks = {y: ABC.get_keep_mask(y) for y in YEARS}
    masks["iso"] = (ABC._specifier_site_names(hy).index(cfg["isolate"]) if cfg["isolate"]
                    else None)
    keep = stc.retained_sites(ABC.GENETIC_DATA, ABC.EXCLUDED_SITES)
    obs_st, obs_counts = stfst_summaries(obs["stfst"], keep, stc, hy, cfg["ho_cells"])
    obs_s = year_summaries(obs[f"{hy}_fst"], obs[f"{hy}_diversity"], masks[hy], masks["iso"])
    obs_s.update(obs_st)
    print(f"Observed pair counts: {obs_counts}")

    rows = load(ABC, stc, obs, masks, keep, obs_counts, hy, cfg)
    n = len(rows)
    T = {k: np.array([r[k] for r in rows], dtype=float) for k in rows[0]}
    print(f"Loaded {n} batch-7 trials; pair counts match the observed in every trial.")

    # --- self-checks against the CSV
    for s in ["pi", "fst"]:
        recon = np.mean(np.column_stack([T[f"{s}_{y}"] for y in YEARS]), axis=1)
        bad = ~np.isclose(recon, T[f"csv_{s}_loss"], rtol=1e-9, atol=1e-15)
        if bad.any():
            raise SystemExit(f"{s}_loss: {int(bad.sum())} trials do not reproduce the CSV")
    recon = np.abs(T["sim__prod_sp"] - obs_s["_prod_sp"])
    bad = ~np.isclose(recon, T["csv_stfst_loss"], rtol=1e-6, atol=1e-12)
    if bad.any():
        raise SystemExit(f"stfst_loss: {int(bad.sum())} trials do not reproduce the CSV "
                         f"(max abs diff {np.max(np.abs(recon - T['csv_stfst_loss'])):.3g})")
    print("Self-check: per-year pi/fst losses and the same-place mean reproduce the CSV losses.")

    # --- fit losses (fit years only)
    fc = cfg["fit_cell"]
    L = {"pi_loss": np.mean(np.column_stack([T[f"pi_{y}"] for y in fit_years]), axis=1),
         "fst_loss": np.mean(np.column_stack([T[f"fst_{y}"] for y in fit_years]), axis=1),
         "sp_fit_loss": np.abs(T[f"sim_{fc}"] - obs_s[fc])}
    sig = {s: robust_sigma(v) for s, v in L.items()}
    dem = {s: demographic_r2(v, T) for s, v in L.items()}
    W = {}
    for a, losses in ARMS.items():
        tot = sum(dem[s][0] for s in losses)
        W[a] = {s: dem[s][0] / tot for s in losses}
        W[a + "_eq"] = {s: 1 / len(losses) for s in losses}

    print(f"\nFIT LOSSES ({' + '.join(fit_years)} only; sp_fit_loss on {fc})")
    for s in L:
        print(f"  {s:14s} sigma {sig[s]:.6f}  R2_tot {dem[s][1]:.3f}  demographic {dem[s][0]:.3f}")
    for a in ARMS:
        print(f"  arm {a} weights: " + "  ".join(f"{s}={w:.3f}" for s, w in W[a].items()))
    print(f"  observed {fc} {obs_s[fc]:.6f} at the "
          f"{100 * np.mean(T[f'sim_{fc}'] < obs_s[fc]):.0f}th pct of all trials")
    print(f"  Spearman across all trials, sim {fc} vs: " + "  ".join(
        f"{s} {np.corrcoef(_rank(T[f'sim_{fc}']), _rank(T[f'sim_{s}']))[0, 1]:+.3f}"
        for s in cfg["ho_cells"] + ["sp_ho"]))
    print("  Spearman of the fit losses: " + "  ".join(
        f"{x}/{y} {np.corrcoef(_rank(L[x]), _rank(L[y]))[0, 1]:+.3f}"
        for x, y in [("pi_loss", "fst_loss"), ("sp_fit_loss", "fst_loss"),
                     ("sp_fit_loss", "pi_loss")]))

    Dv = {k: np.sqrt(sum(w[s] * (L[s] / sig[s]) ** 2 for s in w)) for k, w in W.items()}

    def accept(d, frac, idx=None):
        idx = np.arange(n) if idx is None else idx
        k = max(1, int(round(frac * len(idx))))
        return idx[np.argsort(d[idx], kind="mergesort")[:k]]

    def evaluate(acc):
        res = {}
        for s in summ:
            a, p, o = T[f"sim_{s}"][acc], T[f"sim_{s}"], obs_s[s]
            lo, hi = np.percentile(a, [2.5, 97.5])
            plo, phi = np.percentile(p, [2.5, 97.5])
            res[s] = {"obs": o, "acc_lo": lo, "acc_med": float(np.median(a)), "acc_hi": hi,
                      "acc_pct": float((a < o).mean() * 100), "prior_pct": float((p < o).mean() * 100),
                      "inside": bool(lo <= o <= hi), "width": float(hi - lo),
                      "width_ratio_prior": float((hi - lo) / (phi - plo))}
        return res

    def show(res, title, k):
        print(f"\n{title}  (accepted {k})")
        print(f"  {'summary':14s} {'observed':>10s} {'acc 2.5%':>10s} {'acc med':>10s} {'acc 97.5%':>10s}"
              f" {'obs pct':>8s} {'pr pct':>7s} {'w/prior':>7s}  verdict")
        for s in summ:
            x = res[s]
            print(f" {'*' if s in PRIMARY else ' '}{s:14s} {x['obs']:10.5f} {x['acc_lo']:10.5f} "
                  f"{x['acc_med']:10.5f} {x['acc_hi']:10.5f} {x['acc_pct']:7.1f}% {x['prior_pct']:6.1f}% "
                  f"{x['width_ratio_prior']:7.3f}  {'inside' if x['inside'] else 'OUTSIDE'}")

    acc = {a: accept(Dv[a], ACCEPT) for a in ARMS}
    res = {a: evaluate(acc[a]) for a in ARMS}
    for a in ARMS:
        show(res[a], f"ARM {a} ({' + '.join(ARMS[a])}), demographic-R2 weights, top {ACCEPT:.0%}",
             len(acc[a]))
    print(f"\n  accepted sets overlap: {len(set(acc['A']) & set(acc['B']))} of {len(acc['A'])}")

    # --- bootstrap the interval-width ratio B/A
    rng = np.random.default_rng(20261022)
    ratios = {s: [] for s in summ}
    for _ in range(N_BOOT):
        idx = rng.integers(0, n, n)
        aA, aB = accept(Dv["A"], ACCEPT, idx), accept(Dv["B"], ACCEPT, idx)
        for s in summ:
            wA = np.subtract(*np.percentile(T[f"sim_{s}"][aA], [97.5, 2.5]))
            wB = np.subtract(*np.percentile(T[f"sim_{s}"][aB], [97.5, 2.5]))
            ratios[s].append(wB / wA)
    print(f"\nINTERVAL WIDTH, arm B / arm A (bootstrap {N_BOOT} over trials, 95% CI)")
    ratio_ci = {}
    for s in summ:
        r = np.array(ratios[s])
        point = res["B"][s]["width"] / res["A"][s]["width"]
        lo, hi = np.percentile(r, [2.5, 97.5])
        ratio_ci[s] = {"point": point, "lo": lo, "hi": hi}
        print(f" {'*' if s in PRIMARY else ' '}{s:14s} {point:6.3f}  [{lo:.3f}, {hi:.3f}]")

    # --- pre-registered verdicts
    print("\nVERDICT (pre-registered)")
    for a in ARMS:
        print(f"  1. calibration, arm {a}: " + "  ".join(
            f"{s} {'PASS' if res[a][s]['inside'] else 'FAIL'}" for s in PRIMARY))
    calib_B = all(res["B"][s]["inside"] for s in PRIMARY)
    narrower = [s for s in PRIMARY if ratio_ci[s]["hi"] < 1]
    wider = [s for s in PRIMARY if ratio_ci[s]["lo"] > 1]
    helps = calib_B and bool(narrower) and not wider
    print(f"  2. helps prediction: {'YES' if helps else 'NO'}  (arm B calibrated: {calib_B}; "
          f"significantly narrower: {narrower or 'none'}; significantly wider: {wider or 'none'})")

    # --- sensitivity
    sens = {}
    for label, wa, wb, frac in [("equal_w_5pct", "A_eq", "B_eq", ACCEPT),
                                ("r2_w_10pct", "A", "B", 0.10), ("r2_w_20pct", "A", "B", 0.20)]:
        rA, rB = evaluate(accept(Dv[wa], frac)), evaluate(accept(Dv[wb], frac))
        sens[label] = {"A": rA, "B": rB}
        print(f"\nSENSITIVITY {label}: " + "  ".join(
            f"{s} A {'in' if rA[s]['inside'] else 'OUT'} ({rA[s]['acc_pct']:.0f}%) "
            f"B {'in' if rB[s]['inside'] else 'OUT'} ({rB[s]['acc_pct']:.0f}%) "
            f"B/A {rB[s]['width'] / rA[s]['width']:.2f}" for s in PRIMARY))

    # --- parameter-space concentration (not a posterior)
    deme = T["pop"] * 3.33 / (33 * T["numClusters"])
    par = {"log_kernel_m": np.log(T["m"]), "log_Nm": np.log(deme * T["total_migration"]),
           "log_deme": np.log(deme)}
    iqr = lambda v: np.subtract(*np.percentile(v, [75, 25]))
    print("\nIQR among accepted / IQR over all trials (not a posterior):")
    conc = {}
    for p, v in par.items():
        conc[p] = {a: float(iqr(v[acc[a]]) / iqr(v)) for a in ARMS}
        print(f"  {p:14s} " + "  ".join(f"arm {a} {conc[p][a]:.2f}" for a in ARMS))

    # --- write
    keys = ["job_id", "iteration"] + DEMOG + [f"{s}_{y}" for s in ["pi", "fst"] for y in YEARS] \
           + [f"sim_{fc}"] + [f"sim_{s}" for s in summ]
    with open(out / "holdout_stfst_trials.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(keys + ["D_A", "D_B", "accepted_A", "accepted_B"])
        sA, sB = set(acc["A"].tolist()), set(acc["B"].tolist())
        for i, r in enumerate(rows):
            w.writerow([r[k] for k in keys] + [Dv["A"][i], Dv["B"][i], int(i in sA), int(i in sB)])
    clean = lambda o: {k: v for k, v in o.items() if not k.startswith("_")}
    with open(out / "holdout_stfst_summary.json", "w") as fh:
        json.dump({"holdout_year": hy, "fit_years": fit_years, "fit_cell": fc,
                   "n_trials": n, "stfst_spec": stc.spec_hash(), "pair_counts": obs_counts,
                   "observed": clean(obs_s), "sigma": sig, "weights": W,
                   "demographic_r2": {s: d[0] for s, d in dem.items()},
                   "arms": res, "width_ratio_B_over_A": ratio_ci, "helps_prediction": helps,
                   "sensitivity": sens, "concentration": conc}, fh, indent=2)
    print(f"\nWrote {out / 'holdout_stfst_trials.csv'} and holdout_stfst_summary.json")


if __name__ == "__main__":
    main()
