"""Elasticities of each statistic in deme size, total_migration and kernel, from all records:
OLS of log(stat) on log(deme), log(tm), log(kernel). Residual sd = replicate noise (log units)."""
import json
import sys
from collections import defaultdict

import numpy as np

recs = [json.loads(l) for l in open(sys.argv[1], encoding="utf-8")]
STATS = {
    "B2": lambda r: r["B2"], "B4": lambda r: r["B4"], "B8": lambda r: r["B8"],
    "W2": lambda r: r["W2"], "W4": lambda r: r["W4"], "W8": lambda r: r["W8"],
    "W2/B2": lambda r: r["W2"] / r["B2"], "W4/B4": lambda r: r["W4"] / r["B4"],
    "W8/B8": lambda r: r["W8"] / r["B8"],
    "Bnear2/Bfar2": lambda r: r["Bnear2"] / r["Bfar2"],
    "Fst same-year": lambda r: r["fst_sy_mean_an"],
    "Fst sy median": lambda r: r["fst_sy_median_an"],
    "same-place st8": lambda r: r["st8_mean_an"],
    "same-place st16": lambda r: r["st16_mean_an"],
}
groups = defaultdict(list)
for r in recs:
    groups[(r["popmult"], r["tm"], r["kernel"])].append(r)
print(f"{len(recs)} records, {len(groups)} points")
hdr = f"{'popmult':>8}{'tm':>7}{'kernel':>9}{'n':>3}{'deme':>6}"
names = ["B2", "W2", "W2/B2", "W8/B8", "Bnear2/Bfar2", "Fst same-year", "same-place st8", "same-place st16"]
print(hdr + "".join(f"{n:>22}" for n in names))
for k in sorted(groups):
    g = groups[k]
    row = f"{k[0]:>8}{k[1]:>7}{k[2]:>9g}{len(g):>3}{np.mean([r['deme_mean'] for r in g]):>6.0f}"
    for n in names:
        v = np.array([STATS[n](r) for r in g])
        row += f"{v.mean():>12.5f} ({v.std(ddof=1) / abs(v.mean()) * 100:>4.0f}%)"
    print(row)

X = np.column_stack([np.ones(len(recs)), np.log([r["deme_mean"] for r in recs]),
                     np.log([r["tm"] for r in recs]), np.log([r["kernel"] for r in recs])])
print(f"\n{'statistic':<17}{'d ln/d ln deme':>18}{'d ln/d ln tm':>18}{'d ln/d ln kernel':>18}{'resid sd (ln)':>15}")
for n, f in STATS.items():
    y = np.array([f(r) for r in recs], float)
    ok = y > 0
    b, res, *_ = np.linalg.lstsq(X[ok], np.log(y[ok]), rcond=None)
    resid = np.log(y[ok]) - X[ok] @ b
    s = np.sqrt((resid**2).sum() / (ok.sum() - 4))
    se = s * np.sqrt(np.diag(np.linalg.inv(X[ok].T @ X[ok])))
    print(f"{n:<17}" + "".join(f"{b[i]:>+10.2f} +-{se[i]:>5.2f}" for i in (1, 2, 3)) + f"{s:>13.3f}"
          + (f"   ({(~ok).sum()} non-positive dropped)" if (~ok).any() else ""))
