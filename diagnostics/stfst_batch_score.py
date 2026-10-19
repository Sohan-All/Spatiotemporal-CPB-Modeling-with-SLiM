"""Score a batch offline on the candidate same-place spatio-temporal F_st loss (CLAUDE.md 7.9.14B).

The candidate, from the noise-floor run (stfst_floor.py; growth dropped there, floor/signal 97%):

    sp_loss = | (m8_0 + m16_0)/2  -  same, observed |

m{gap}_0 = median F_st of site pairs <= 2 km apart at that gap, from stfst_common.summarise with
retained_sites(..., ABC.EXCLUDED_SITES). Reads the per-trial feature table built for batch 7
(out/batch7/stfst_features.csv: every summarise cell + the trial's CSV row) -- no simulation.

Reports, in the same rank-space form as collect_batch.py section 7: the loss's R2_tot and unique R2
on each free parameter, its "demographic" R2 next to pi_loss / fst_loss, Spearman correlations with
the fitted losses and with deme size, floor/sigma against stfst_floor.jsonl's replicate floors, and
the weights collect_batch's rule (demographic R2 shares) would give with it added. Nothing is
installed: FITTED_STATS / WEIGHTS in abc_standardize.py are untouched.

Usage (from diagnostics/):
    python stfst_batch_score.py [--features ../out/batch7/stfst_features.csv]
"""
import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "Python_Code"))
import ABCAnalysisNoRedis as ABC   # noqa: E402
import stfst_common as stc         # noqa: E402
from collect_batch import _zrank, spearman   # noqa: E402

ROOT = HERE.parent
PARAMS = ["pop", "total_migration", "m", "numClusters"]
FITTED = ["pi_loss", "fst_loss"]


def decompose(cols, y):
    """(R2_tot, {param: unique R2}) of rank(y) on rank(params), as collect_batch section 7."""
    X = np.column_stack([np.ones(len(y))] + [_zrank(cols[p]) for p in PARAMS])
    z = _zrank(y)
    sst = float(np.sum((z - z.mean()) ** 2))

    def r2(Xm):
        b, *_ = np.linalg.lstsq(Xm, z, rcond=None)
        return 1.0 - float(np.sum((z - Xm @ b) ** 2)) / sst

    tot = r2(X)
    uniq = {p: tot - r2(X[:, [0] + [j + 1 for j in range(len(PARAMS)) if j != k]])
            for k, p in enumerate(PARAMS)}
    return tot, uniq


def main(a):
    keep = stc.retained_sites(ROOT / "data" / "Genetic_Data", ABC.EXCLUDED_SITES)
    obs = stc.summarise(stc.read_pairs(ROOT / "data" / "empiricalStats" /
                                       "averaged_spatiotemporalFst.csv"), keep)
    obs_sp = (obs[(8, 0)]["median"] + obs[(16, 0)]["median"]) / 2

    with open(a.features, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    cols = {k: np.array([float(r[k]) for r in rows]) for k in
            PARAMS + FITTED + ["m8_0", "m16_0"]}
    ok = np.all([np.isfinite(v) for v in cols.values()], axis=0)
    if not ok.all():
        print(f"dropping {int((~ok).sum())} trials with a non-finite cell or loss")
    cols = {k: v[ok] for k, v in cols.items()}
    sp = (cols["m8_0"] + cols["m16_0"]) / 2
    cols["sp_loss"] = np.abs(sp - obs_sp)
    deme = cols["pop"] * 3.33 / (33 * cols["numClusters"])
    n = len(sp)
    print(f"{n} trials from {a.features}")
    print(f"observed same-place mean {obs_sp:.6f}; simulated median {np.median(sp):.6f}, "
          f"observed at the {100 * np.mean(sp < obs_sp):.0f}th percentile")

    print(f"\n{'loss':10s} {'R2_tot':>7s} " + " ".join(f"{p[:10]:>11s}" for p in PARAMS)
          + f" {'demographic':>12s}")
    dem = {}
    for s in FITTED + ["sp_loss"]:
        tot, uniq = decompose(cols, cols[s])
        dem[s] = sum(max(0.0, u) for u in uniq.values())
        print(f"{s:10s} {tot:7.3f} " + " ".join(f"{uniq[p]:11.3f}" for p in PARAMS)
              + f" {dem[s]:12.4f}")

    print("\nSpearman")
    for x, y in [("sp_loss", "fst_loss"), ("sp_loss", "pi_loss"), ("fst_loss", "pi_loss")]:
        print(f"  {x:9s} vs {y:9s} {spearman(cols[x], cols[y])[0]:+.3f}")
    print(f"  same-place mean vs deme size {spearman(sp, deme)[0]:+.3f}; "
          f"sp_loss vs deme size {spearman(cols['sp_loss'], deme)[0]:+.3f}")

    sigma = 1.4826 * float(np.median(np.abs(cols["sp_loss"] - np.median(cols["sp_loss"]))))
    print(f"\nsp_loss batch sigma (1.4826 MAD) {sigma:.6f}")
    floor = Path(a.floor)
    if floor.exists():
        by_p = {}
        for l in open(floor, encoding="utf-8"):
            r = json.loads(l)
            if r.get("kind") == "replicate":
                d = r["derived"]
                by_p.setdefault(r["popmult"], []).append(abs(d["sp_mean"] - obs_sp))
        for p, v in sorted(by_p.items()):
            sd = float(np.std(v, ddof=1))
            print(f"  replicate floor POPMULT {p:g} (n={len(v)}): sd {sd:.6f}   floor/sigma {sd / sigma:.2f}")

    for frac in (0.10, 0.05):
        top = cols["fst_loss"] <= np.quantile(cols["fst_loss"], frac)
        print(f"\nwithin the best {100 * frac:.0f}% fst_loss ({int(top.sum())} trials): same-place mean vs "
              f"deme size Spearman {spearman(sp[top], deme[top])[0]:+.3f}; observed at the "
              f"{100 * np.mean(sp[top] < obs_sp):.0f}th percentile")

    print("\nweights by collect_batch's rule (demographic R2 shares) -- NOT installed:")
    for group in (FITTED, FITTED + ["sp_loss"]):
        t = sum(dem[s] for s in group)
        print("  " + "  ".join(f"{s}={dem[s] / t:.3f}" for s in group))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", default=str(ROOT / "out" / "batch7" / "stfst_features.csv"))
    ap.add_argument("--floor", default=str(ROOT / "out" / "stfst_floor.jsonl"))
    main(ap.parse_args())
