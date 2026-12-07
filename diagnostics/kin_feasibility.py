"""Scratch: how many close-kin pairs exist within vs between sites, and at what distance?
Read-only. Uses diagnostics/kinship_correct.fit_year (het-deficit-corrected KING)."""
import csv, sys
from pathlib import Path
import numpy as np
ROOT = Path(sys.argv[1])
sys.path.insert(0, str(ROOT / "diagnostics"))
import kinship_correct as kc

def hav(lat1, lon1, lat2, lon2):
    R = 6371.0
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dphi = p2 - p1; dl = np.radians(lon2 - lon1)
    a = np.sin(dphi/2)**2 + np.cos(p1)*np.cos(p2)*np.sin(dl/2)**2
    return 2*R*np.arcsin(np.sqrt(a))

for y in kc.YEARS:
    fy = kc.fit_year(y)
    coords = {}
    with open(ROOT / "data" / "Genetic_Data" / f"specifier_matrix_{y}.csv") as f:
        for r in csv.reader(f):
            coords[r[0]] = (float(r[1]), float(r[2]))
    n, e, a, b = fy["names"], fy["e"], fy["a"], fy["b"]
    ok = np.maximum(e[a], e[b]) <= kc.FAILED_E
    c = fy["corrected"]; w = fy["within"]
    sa = [fy["site_of"][n[i]] for i in a]; sb = [fy["site_of"][n[i]] for i in b]
    miss = {s for s in set(sa) | set(sb) if s not in coords}
    d = np.array([hav(*coords[x], *coords[z]) if x in coords and z in coords else np.nan
                  for x, z in zip(sa, sb)])
    print(f"\n=== {y}: {len(n)} inds, {int(w.sum())} within-site pairs, {int((~w).sum())} between; "
          f"sites missing coords: {sorted(miss)}")
    bw = (~w) & ok
    print(f"between-site corrected kinship: mean {c[bw].mean():+.4f} sd {c[bw].std():.4f} "
          f"1/50/99 pct {np.percentile(c[bw], [1, 50, 99]).round(4)}  max {c[bw].max():+.4f}")
    wi = w & ok
    print(f"within-site  corrected kinship: mean {c[wi].mean():+.4f} sd {c[wi].std():.4f} "
          f"median {np.median(c[wi]):+.4f}")
    for cut, name in ((0.177, ">=1st"), (0.0884, ">=2nd"), (0.0442, ">=3rd"), (0.0221, ">=4th-ish")):
        print(f"  {name:>9}: within {int((c[wi] > cut).sum()):>3}/{int(wi.sum())}   "
              f"between {int((c[bw] > cut).sum()):>3}/{int(bw.sum())}")
    print("  between-site by distance (km): n pairs, mean corrected phi, frac > 0.0221, frac > 0.0442")
    for lo, hi in ((0, 2), (2, 5), (5, 10), (10, 20), (20, 50), (50, 100), (100, 1e4)):
        s = bw & (d >= lo) & (d < hi)
        if s.sum():
            print(f"    {lo:>4}-{hi:<6g} {int(s.sum()):>5}  {c[s].mean():+.5f}  "
                  f"{(c[s] > 0.0221).mean():.4f}  {(c[s] > 0.0442).mean():.4f}")
    print(f"    within-site  {int(wi.sum()):>5}  {c[wi].mean():+.5f}  "
          f"{(c[wi] > 0.0221).mean():.4f}  {(c[wi] > 0.0442).mean():.4f}")
    top = np.argsort(-np.where(bw, c, -9))[:8]
    print("  top between-site pairs:")
    for k in top:
        print(f"    {n[a[k]]:>5} x {n[b[k]]:<5} {sa[k]:<22} {sb[k]:<22} {d[k]:6.1f} km  phi {c[k]:+.4f}")
