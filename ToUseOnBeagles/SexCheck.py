"""Is chr 6's low-heterozygosity group the males? Compare it with the real X.

Run from the directory holding the popfiles:
    python3 SexCheck.py lnr_all_100k <X GL file, ANGSD beagle.gz>

Per beetle, on each autosome in <dir> (chr{c}_pilot.beagle.gz), on chr 6 and on the X file:
  H     fraction of covered sites whose AB likelihood is >= 0.9 (reads show both alleles)
  D     rough reads per covered site: log2(top / AB likelihood) at homozygous-looking sites,
        the same estimate as gl_depth.py (good to ~+-1 read, fine for a 2x contrast)
Both as ratios to the beetle's own median over the autosomes other than chr 6.
The X file is thinned here on the fly (>= THIN bp, <= 30% unread, crude MAF >= 0.05).

Reading:
  hemizygous chromosome -> its males have H ratio near 0 AND D ratio near 0.5
  inversion homozygote  -> H ratio near 0, D ratio near 1
  chr 6 sex-linked      <=> its low group is the X's low group
Writes <dir>/sex_check.tsv.
"""
import csv
import gzip
import os
import sys

import numpy as np

POPFILES = ["popFile2015", "popFile2019", "popFile2023"]
FAILED = {"S32", "S212", "S221", "S222", "S223"}
HET_GL, LOW, THIN, MAX_UNREAD, MIN_MAF = 0.9, 0.4, 100_000, 0.30, 0.05


def scan(path, cols, thin=None):
    """Per-beetle H and D over one GL file. thin=None: use every site (already thinned)."""
    het = np.zeros(len(cols)); cov = np.zeros(len(cols))
    dsum = np.zeros(len(cols)); dn = np.zeros(len(cols))
    last, n_sites = -10 ** 12, 0
    with gzip.open(path, "rt") as f:
        hdr = f.readline().split()
        if (len(hdr) - 3) % 3 or max(cols) >= (len(hdr) - 3) // 3:
            raise SystemExit(f"{path}: header has {len(hdr)} columns, not 3 + 3 x individuals")
        for line in f:
            if thin:
                pos = int(line.split(None, 1)[0].rsplit("_", 1)[1])
                if pos < last + thin:
                    continue
            p = line.split()
            gl = np.array(p[3:], dtype=float).reshape(-1, 3)[cols]
            covered = gl.max(axis=1) - gl.min(axis=1) > 1e-3
            if thin:
                if 1 - covered.mean() > MAX_UNREAD:
                    continue
                q = (gl[covered, 1] + 2 * gl[covered, 2]).mean() / 2
                if not MIN_MAF <= q <= 1 - MIN_MAF:
                    continue
                last = pos
            n_sites += 1
            cov += covered
            het += covered & (gl[:, 1] >= HET_GL)
            top = gl.max(axis=1)
            hom = covered & (gl[:, 1] < top) & (gl.min(axis=1) < 1e-3) & (gl[:, 1] > 1e-6)
            dsum[hom] += np.log2(top[hom] / gl[hom, 1])
            dn += hom
    with np.errstate(invalid="ignore", divide="ignore"):
        return het / cov, dsum / dn, n_sites


def main():
    d, xfile = sys.argv[1], sys.argv[2]
    samples, site_of = [], {}
    for pf in POPFILES:
        for line in open(pf):
            p = line.split()
            if len(p) >= 2 and p[0] not in FAILED:
                samples.append(p[0]); site_of[p[0]] = p[1]
    cols = np.array([int(s.lstrip("S")) - 1 for s in samples])

    H, D = {}, {}
    chrs = sorted(int(f[3:-len("_pilot.beagle.gz")]) for f in os.listdir(d)
                  if f.startswith("chr") and f.endswith("_pilot.beagle.gz"))
    for c in chrs:
        H[c], D[c], _ = scan(os.path.join(d, f"chr{c}_pilot.beagle.gz"), cols)
        print(f"read chr{c}", file=sys.stderr)
    H["X"], D["X"], nx = scan(xfile, cols, thin=THIN)
    print(f"read X: {nx} sites kept", file=sys.stderr)
    if 6 not in H:
        raise SystemExit(f"no chr6_pilot.beagle.gz in {d}")

    auto = [c for c in chrs if c != 6]
    h_ref = np.nanmedian(np.array([H[c] for c in auto]), axis=0)
    d_ref = np.nanmedian(np.array([D[c] for c in auto]), axis=0)
    hr = {k: H[k] / h_ref for k in (6, "X")}
    dr = {k: D[k] / d_ref for k in (6, "X")}

    with open(os.path.join(d, "sex_check.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["sample", "site", "auto_H", "auto_reads", "H_ratio_chr6", "H_ratio_X",
                    "reads_ratio_chr6", "reads_ratio_X"])
        for i, s in enumerate(samples):
            w.writerow([s, site_of[s], f"{h_ref[i]:.4f}", f"{d_ref[i]:.2f}", f"{hr[6][i]:.3f}",
                        f"{hr['X'][i]:.3f}", f"{dr[6][i]:.3f}", f"{dr['X'][i]:.3f}"])

    edges = [0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, np.inf]
    print(f"\n{len(samples)} beetles; X file: {nx} sites after thinning to {THIN // 1000} kb")
    print("ratio to own autosome median     histogram 0-.2 .2-.4 .4-.6 .6-.8 .8-1 1-1.2 >1.2")
    for lab, arr in (("het, chr 6", hr[6]), ("het, X", hr["X"]),
                     ("reads, chr 6", dr[6]), ("reads, X", dr["X"])):
        a = arr[~np.isnan(arr)]
        print(f"  {lab:<14} median {np.median(a):5.2f}    "
              + " ".join(f"{h:>5}" for h in np.histogram(a, bins=edges)[0]))

    low6, lowx = hr[6] < LOW, hr["X"] < LOW
    print(f"\nlow (< {LOW}) on chr 6 vs low on X:")
    print(f"                 X low   X not low")
    print(f"  chr 6 low      {np.sum(low6 & lowx):>5}   {np.sum(low6 & ~lowx):>9}")
    print(f"  chr 6 not low  {np.sum(~low6 & lowx):>5}   {np.sum(~low6 & ~lowx):>9}")

    print("\nmedian reads ratio (chromosome / own autosomes) by group:")
    for lab, g in (("chr 6 low", low6), ("chr 6 not low", ~low6), ("X low", lowx), ("X not low", ~lowx)):
        print(f"  {lab:<14} n={g.sum():>3}   on chr 6 {np.nanmedian(dr[6][g]):.2f}   "
              f"on X {np.nanmedian(dr['X'][g]):.2f}")


if __name__ == "__main__":
    main()
