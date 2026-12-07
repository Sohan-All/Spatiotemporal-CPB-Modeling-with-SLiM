"""Per-individual heterozygosity on each chromosome, from the thinned GL files.

Question it answers: is one chromosome the X? Coleoptera males are commonly X0 / Xy, i.e.
hemizygous for the X, so on the X every male reads homozygous at every site. LocalNgsRelate
assumes Hardy-Weinberg diploids; two hemizygous males then look like they share haplotypes
everywhere, which would produce chromosome-wide false IBD (chr 6 in the pass-1 runs).

Run from the directory holding the popfiles, giving a PrepLocalNgsRelate --outdir:
    python3 GLHetByChr.py lnr_all_100k

Reads <dir>/chr{c}_pilot.beagle.gz (all 17) and, if present, <dir>/pilot_summary_bychr.tsv.
Per individual and chromosome: H = fraction of covered sites where the AB likelihood is >= 0.9
(reads show both alleles). Low depth hides hets, so H is compared with the individual's own
median over chromosomes (the ratio removes depth). A hemizygous chromosome shows up as a
bimodal ratio: about half the beetles (the males) near 0, the rest near 1.
Writes <dir>/het_by_chr.tsv.
"""
import csv
import gzip
import os
import sys

import numpy as np

POPFILES = ["popFile2015", "popFile2019", "popFile2023"]
FAILED = {"S32", "S212", "S221", "S222", "S223"}
CHRS = range(1, 18)
HET_GL = 0.9
LOW_RATIO = 0.4
MIN_COVERED = 100


def main():
    d = sys.argv[1] if len(sys.argv) > 1 else "."
    samples = []
    site_of = {}
    for pf in POPFILES:
        for line in open(pf):
            p = line.split()
            if len(p) >= 2 and p[0] not in FAILED:
                samples.append(p[0])
                site_of[p[0]] = p[1]
    cols = np.array([int(s.lstrip("S")) - 1 for s in samples])

    H = np.full((len(samples), max(CHRS) + 1), np.nan)
    for c in CHRS:
        path = os.path.join(d, f"chr{c}_pilot.beagle.gz")
        het = np.zeros(len(cols))
        cov = np.zeros(len(cols))
        with gzip.open(path, "rt") as f:
            f.readline()
            for line in f:
                gl = np.array(line.split()[3:], dtype=float).reshape(-1, 3)[cols]
                covered = gl.max(axis=1) - gl.min(axis=1) > 1e-3
                cov += covered
                het += covered & (gl[:, 1] >= HET_GL)
        H[cov >= MIN_COVERED, c] = het[cov >= MIN_COVERED] / cov[cov >= MIN_COVERED]
        print(f"read chr{c}", file=sys.stderr)

    Hc = H[:, list(CHRS)]
    ratio = Hc / np.nanmedian(Hc, axis=1, keepdims=True)

    with open(os.path.join(d, "het_by_chr.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["sample", "site"] + [f"H_chr{c}" for c in CHRS] + [f"ratio_chr{c}" for c in CHRS])
        for i, s in enumerate(samples):
            w.writerow([s, site_of[s]] + [f"{v:.4f}" for v in Hc[i]] + [f"{v:.3f}" for v in ratio[i]])

    edges = [0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, np.inf]
    print(f"\nheterozygosity ratio (own chr / own median over chromosomes), {len(samples)} beetles")
    print("chr   median H   median ratio   frac < 0.4    histogram 0-.2 .2-.4 .4-.6 .6-.8 .8-1 1-1.2 >1.2")
    for j, c in enumerate(CHRS):
        r = ratio[:, j][~np.isnan(ratio[:, j])]
        hist = np.histogram(r, bins=edges)[0]
        print(f"{c:>3}   {np.nanmedian(Hc[:, j]):8.4f}   {np.median(r):12.2f}   {np.mean(r < LOW_RATIO):10.2f}"
              f"    " + " ".join(f"{h:>5}" for h in hist))

    low = {s: {c for j, c in enumerate(CHRS) if ratio[i, j] < LOW_RATIO} for i, s in enumerate(samples)}
    combos = {}
    for s, cs in low.items():
        combos[tuple(sorted(cs))] = combos.get(tuple(sorted(cs)), 0) + 1
    print("\nbeetles by the set of chromosomes where they are low (< 0.4):")
    for k, n in sorted(combos.items(), key=lambda kv: -kv[1])[:10]:
        print(f"  {n:>4}  {list(k) if k else 'none'}")

    bychr = os.path.join(d, "pilot_summary_bychr.tsv")
    if not os.path.exists(bychr):
        return
    print("\nrandom pairs (within + between): fraction with dll > 2 (called or ceiling), by how many "
          "of the two beetles are low on that chromosome")
    print("chr      0 low          1 low          2 low")
    tab = {}
    for r in csv.DictReader(open(bychr), delimiter="\t"):
        if r["class"] not in ("within", "between"):
            continue
        c = int(r["chr"])
        k = (c in low.get(r["sample_a"], set())) + (c in low.get(r["sample_b"], set()))
        hit = int(r["called"]) or int(r["ceiling_hit"])
        t = tab.setdefault(c, [[0, 0], [0, 0], [0, 0]])
        t[k][0] += hit
        t[k][1] += 1
    for c in CHRS:
        if c in tab:
            print(f"{c:>3}  " + "  ".join(f"{h:>4}/{n:<4} {h / n if n else 0:.2f}" for h, n in tab[c]))


if __name__ == "__main__":
    main()
