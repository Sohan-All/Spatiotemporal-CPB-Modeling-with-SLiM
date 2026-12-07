"""Summarise LocalNgsRelate runs made from PrepLocalNgsRelate.py -- CLAUDE.md 7.9.18, TODO step 2.

Run inside the prep --outdir after the commands in pilot_cmds.txt have finished:
    python3 SummarizeLocalNgsRelate.py
Reads pilot_pairs.tsv and lnr_out/chr*/<base>.{parameters,fulllog,IBDtractinference.gz}.

Writes
  pilot_summary_bychr.tsv  one row per (chromosome, pair)
  pilot_summary_pairs.tsv  one row per pair, over all chromosomes
  lnr_blocks.tsv           candidate shared-haplotype blocks -> PrepLocalNgsRelate.py --mask
and prints per-class tables, the family/S85 pairs chromosome by chromosome, and the blocks.

Per (chromosome, pair):
  a, k0, k1, k2, loglike   from .parameters
  dll                      loglike - 'loglike for unrelated' (from .fulllog)
  called                   dll > DLL_MIN and a < A_MAX. The chr 9 pilot's rule: every random-pair
                           false positive sat at a = 0.100 (the default -maxA); every real relative
                           was interior (CLAUDE.md 7.9.18)
  ceiling_hit              dll > DLL_MIN and a >= A_MAX
  mean_ibd, mean_ibd2      mean over sites of Post1 + Post2, and of Post2 alone
  tracts                   runs of Viterbi != 0, cut where consecutive sites are > MAX_GAP_BP apart
                           (a masked block is never bridged); length in cM at R_TRUE (1.02e-8/bp,
                           CLAUDE.md 6), the real map

Blocks. On each chromosome, take the random pairs' (within + between) ceiling hits and their tracts
>= BLOCK_MIN_TRACT_CM; count, per BIN_BP bin, the distinct pairs whose tract overlaps it. A core is
a bin reached by >= BLOCK_MIN_PAIRS pairs; it is extended outward while bins keep >= BLOCK_EDGE_PAIRS,
then padded by PAD_BP each side. On the chr 9 pilot's tracts this rule is meant to recover ~22-40 Mb;
it has not been checked on real output yet, so read lnr_blocks.tsv before using it as a mask.
"""
import csv
import glob
import gzip
import os
import re
import statistics as st
from collections import defaultdict

# --- CONFIG ---------------------------------------------------------------
PAIRS = "pilot_pairs.tsv"
CM_PER_BP = 1.02e-8 * 100
DLL_MIN = 2.0
A_MAX = 0.0999
MAX_GAP_BP = 1_000_000
MIN_TRACT_CM = 1.0                # tracts shorter than this are not counted in n_tracts
BIN_BP = 1_000_000
BLOCK_MIN_TRACT_CM = 2.0
BLOCK_MIN_PAIRS = 5
BLOCK_EDGE_PAIRS = 2
PAD_BP = 1_000_000
SEG_CM = (2.0, 4.0, 8.0)          # segment-count thresholds (the sim probe's 2/4/8 cM, CLAUDE.md 7.9.18)
RELATIVE_MIN_CHR = 3              # a random pair called on >= this many chromosomes is a relative
# --------------------------------------------------------------------------

UNREL = re.compile(r"loglike for unrelated is:\s*([-0-9.eE]+)")


def tracts(rows):
    """[(start_bp, end_bp)] of runs with Viterbi != 0, never bridging a gap > MAX_GAP_BP."""
    out, start, last = [], None, None
    for pos, vit in rows:
        if start is not None and pos - last > MAX_GAP_BP:
            out.append((start, last))
            start = None
        if vit != 0:
            if start is None:
                start = pos
            last = pos
        elif start is not None:
            out.append((start, last))
            start = None
        if start is None:
            last = pos
    if start is not None:
        out.append((start, last))
    return out


def read_one(base):
    a, k0, k1, k2, ll = (float(x) for x in open(base + ".parameters").read().split()[:5])
    m = UNREL.search(open(base + ".fulllog").read())
    ll_unrel = float(m.group(1)) if m else float("nan")
    sites, p12, p2 = [], [], []
    with gzip.open(base + ".IBDtractinference.gz", "rt") as g:
        ci = {c: i for i, c in enumerate(g.readline().split())}
        for line in g:
            c = line.split()
            sites.append((int(c[ci["Pos"]]), int(float(c[ci["Viterbi"]]))))
            p1, pp2 = float(c[ci["Post1"]]), float(c[ci["Post2"]])
            p12.append(p1 + pp2)
            p2.append(pp2)
    tr = tracts(sites)
    lens = [(e - s) * CM_PER_BP for s, e in tr]
    dll = ll - ll_unrel
    pos = [p for p, _ in sites]
    map_cm = sum(d for d in (b - a_ for a_, b in zip(pos, pos[1:])) if d <= MAX_GAP_BP) * CM_PER_BP
    return {"a": a, "k0": k0, "k1": k1, "k2": k2, "kinship": k1 / 4 + k2 / 2, "loglike": ll,
            "ll_unrel": ll_unrel, "dll": dll,
            "called": int(dll > DLL_MIN and a < A_MAX), "ceiling_hit": int(dll > DLL_MIN and a >= A_MAX),
            "mean_ibd": sum(p12) / len(p12), "mean_ibd2": sum(p2) / len(p2), "n_sites": len(sites),
            "n_tracts": sum(x >= MIN_TRACT_CM for x in lens), "max_tract_cM": max(lens, default=0.0),
            "sum_tract_cM": sum(x for x in lens if x >= MIN_TRACT_CM),
            "map_cM": map_cm,
            "_tracts": [(s, e) for (s, e), x in zip(tr, lens) if x >= BLOCK_MIN_TRACT_CM],
            "_segs": [(s, e, x) for (s, e), x in zip(tr, lens) if x >= min(SEG_CM)]}


def find_blocks(hits_by_chr):
    """hits_by_chr: {chr: [(pair, [(s, e), ...]), ...]} -> [(chr, start, end, peak_pairs)]."""
    blocks = []
    for c, hits in sorted(hits_by_chr.items()):
        cover = defaultdict(set)
        for pair, trs in hits:
            for s, e in trs:
                for b in range(s // BIN_BP, e // BIN_BP + 1):
                    cover[b].add(pair)
        n = {b: len(v) for b, v in cover.items()}
        used = set()
        for b in sorted(n):
            if n[b] < BLOCK_MIN_PAIRS or b in used:
                continue
            lo = hi = b
            while n.get(lo - 1, 0) >= BLOCK_EDGE_PAIRS:
                lo -= 1
            while n.get(hi + 1, 0) >= BLOCK_EDGE_PAIRS:
                hi += 1
            used.update(range(lo, hi + 1))
            blocks.append((c, max(0, lo * BIN_BP - PAD_BP), (hi + 1) * BIN_BP + PAD_BP,
                           max(n[x] for x in range(lo, hi + 1))))
    return blocks


def main():
    with open(PAIRS) as f:
        pairs = list(csv.DictReader(f, delimiter="\t"))
    chrs = sorted(int(os.path.basename(d)[3:]) for d in glob.glob("lnr_out/chr*") if os.path.isdir(d))
    if not chrs:
        raise SystemExit("no lnr_out/chr*/ directories -- run inside the prep --outdir")
    rows, missing = [], []
    for c in chrs:
        for p in pairs:
            base = f"lnr_out/chr{c}/{p['base']}"
            try:
                r = read_one(base)
            except (OSError, ValueError, KeyError, IndexError) as e:
                missing.append(f"{base}: {e}")
                continue
            r.update({"chr": c, "class": p["class"], "sample_a": p["sample_a"],
                      "sample_b": p["sample_b"], "site_a": p["site_a"], "site_b": p["site_b"]})
            rows.append(r)
    if not rows:
        raise SystemExit(f"no pair outputs readable ({len(missing)} missing), e.g.\n  "
                         + "\n  ".join(missing[:3]) + "\nHave the commands in pilot_cmds.txt been run?")

    keys = ["chr", "class", "sample_a", "sample_b", "site_a", "site_b", "a", "k0", "k1", "k2",
            "kinship", "loglike", "ll_unrel", "dll", "called", "ceiling_hit", "mean_ibd", "mean_ibd2",
            "n_sites", "n_tracts", "max_tract_cM", "sum_tract_cM"]
    fmt = lambda v: f"{v:.5g}" if isinstance(v, float) else v
    with open("pilot_summary_bychr.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(keys)
        for r in rows:
            w.writerow([fmt(r[k]) for k in keys])

    by_pair = defaultdict(list)
    for r in rows:
        by_pair[(r["class"], r["sample_a"], r["sample_b"])].append(r)
    pair_rows = []
    for (cls, a, b), rs in by_pair.items():
        pair_rows.append({"class": cls, "sample_a": a, "sample_b": b, "site_a": rs[0]["site_a"],
                          "site_b": rs[0]["site_b"], "n_chr": len(rs),
                          "n_called": sum(r["called"] for r in rs),
                          "n_ceiling": sum(r["ceiling_hit"] for r in rs),
                          "sum_dll_called": sum(r["dll"] for r in rs if r["called"]),
                          "n_chr_ibd_gt_0.9": sum(r["mean_ibd"] > 0.9 for r in rs),
                          "mean_ibd": st.mean(r["mean_ibd"] for r in rs),
                          "mean_ibd2": st.mean(r["mean_ibd2"] for r in rs),
                          "median_kinship": st.median(r["kinship"] for r in rs),
                          "map_cM": sum(r["map_cM"] for r in rs),
                          **{f"seg{L:g}_all": sum(x >= L for r in rs for _, _, x in r["_segs"])
                             for L in SEG_CM},
                          **{f"seg{L:g}_called": sum(x >= L for r in rs if r["called"]
                                                     for _, _, x in r["_segs"]) for L in SEG_CM}})
    with open("pilot_summary_pairs.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(pair_rows[0]), delimiter="\t")
        w.writeheader()
        for r in pair_rows:
            w.writerow({k: fmt(v) for k, v in r.items()})

    print(f"{len(rows)} (chromosome, pair) results over chromosomes {chrs}")
    if missing:
        print(f"{len(missing)} missing or unreadable, e.g. {missing[:2]}")

    classes = ("family", "s85", "within", "between")
    print(f"\nper chromosome: called = dll > {DLL_MIN} and a < ceiling; ceiling = dll > {DLL_MIN}, a at ceiling")
    print("chr   n_sites  " + "  ".join(f"{c + ' called/ceil':>20}" for c in classes)
          + "   between dll 99th")
    for c in chrs:
        rc = [r for r in rows if r["chr"] == c]
        cells = []
        for cls in classes:
            rs = [r for r in rc if r["class"] == cls]
            cells.append(f"{sum(r['called'] for r in rs):>3}/{sum(r['ceiling_hit'] for r in rs):<3} of {len(rs):<4}")
        bt = sorted(r["dll"] for r in rc if r["class"] == "between")
        ns = st.median(r["n_sites"] for r in rc)
        q99 = f"   {bt[int(0.99 * (len(bt) - 1))]:>8.2f}" if bt else ""
        print(f"{c:>3}  {ns:>7.0f}  " + "  ".join(f"{x:>20}" for x in cells) + q99)

    print("\nover all chromosomes, per pair: how many chromosomes called")
    for cls in classes:
        rs = [r for r in pair_rows if r["class"] == cls]
        if rs:
            nc = [r["n_called"] for r in rs]
            print(f"  {cls:<8} {len(rs):>4} pairs: called on >=1 chr {sum(x >= 1 for x in nc):>4}, "
                  f">=3 chr {sum(x >= 3 for x in nc):>4}; median {st.median(nc)}, max {max(nc)}")

    print("\nfamily and S85 pairs, per chromosome: mean posterior IBD (Post1+Post2); * = called")
    print("            " + " ".join(f"{c:>5}" for c in chrs) + "   called  chr>0.9  mean_ibd2")
    for pr in pair_rows:
        if pr["class"] not in ("family", "s85"):
            continue
        rs = {r["chr"]: r for r in by_pair[(pr["class"], pr["sample_a"], pr["sample_b"])]}
        cells = " ".join((f"{rs[c]['mean_ibd']:.2f}" + ("*" if rs[c]["called"] else " ")) if c in rs
                         else "  -  " for c in chrs)
        print(f"{pr['sample_a']:>5}-{pr['sample_b']:<5} {cells}   {pr['n_called']:>3}/{pr['n_chr']:<3}"
              f" {pr['n_chr_ibd_gt_0.9']:>5}    {pr['mean_ibd2']:.3f}")
    print("  (parent-offspring: IBD1 on EVERY chromosome, mean_ibd near 1 and mean_ibd2 near 0)")

    hits = defaultdict(list)
    for r in rows:
        if r["class"] in ("within", "between") and r["ceiling_hit"] and r["_tracts"]:
            hits[r["chr"]].append(((r["sample_a"], r["sample_b"]), r["_tracts"]))
    blocks = find_blocks(hits)
    with open("lnr_blocks.tsv", "w") as f:
        f.write("chr\tstart\tend\tpeak_pairs\n")
        for c, s, e, n in blocks:
            f.write(f"{c}\t{s}\t{e}\t{n}\n")
    print(f"\ncandidate blocks (>= {BLOCK_MIN_PAIRS} random-pair ceiling hits sharing a {BIN_BP // 10**6} Mb "
          f"bin) -> lnr_blocks.tsv:")
    for c, s, e, n in blocks:
        print(f"  chr{c}: {s / 1e6:.1f}-{e / 1e6:.1f} Mb  (peak {n} pairs)")
    if not blocks:
        print("  none")

    segment_report(rows, pair_rows, chrs)


def year_of(site):
    m = re.search(r"(\d{4})$", site)
    return m.group(1) if m else "?"


def segment_report(rows, pair_rows, chrs):
    """Long-segment sharing -- the empirical side of the sim probe's W and B (CLAUDE.md 7.9.18).

    A segment = a Viterbi IBD tract (cut at > MAX_GAP_BP gaps), length in cM at R_TRUE.
      _all     every tract, whatever the chromosome-level call
      _called  only tracts on chromosomes where the pair is called (dll > DLL_MIN, a < A_MAX)
    Rates are per pair per Morgan of analysed map (masked stretches and gaps > MAX_GAP_BP excluded),
    so runs with different masks compare. Random pairs called on >= RELATIVE_MIN_CHR chromosomes are
    treated as relatives and reported apart. Writes lnr_segments.tsv: every segment >= min(SEG_CM).
    """
    called_chr = {(r["class"], r["sample_a"], r["sample_b"]): r["n_called"] for r in pair_rows}
    with open("lnr_segments.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["chr", "class", "sample_a", "sample_b", "site_a", "site_b", "start", "end", "cM",
                    "chr_called", "chr_dll", "chr_a", "pair_n_called"])
        for r in rows:
            for s, e, x in r["_segs"]:
                w.writerow([r["chr"], r["class"], r["sample_a"], r["sample_b"], r["site_a"], r["site_b"],
                            s, e, f"{x:.3f}", r["called"], f"{r['dll']:.3f}", f"{r['a']:.4f}",
                            called_chr[(r["class"], r["sample_a"], r["sample_b"])]])

    def group(name, rs):
        if not rs:
            return
        morgans = sum(p["map_cM"] for p in rs) / 100
        cells = []
        for kind in ("all", "called"):
            for L in SEG_CM:
                n = sum(p[f"seg{L:g}_{kind}"] for p in rs)
                cells.append(f"{n / morgans:8.4f}")
        any2 = sum(p[f"seg{SEG_CM[0]:g}_called"] > 0 for p in rs)
        print(f"  {name:<26} {len(rs):>4}  {morgans / len(rs):6.2f}  " + " ".join(cells)
              + f"   {any2:>4}")

    print(f"\nlong-segment sharing, segments per pair per Morgan of analysed map -> lnr_segments.tsv")
    hdr = " ".join(f"{'>=' + format(L, 'g') + 'cM':>8}" for L in SEG_CM)
    print(f"  {'':<26} {'pairs':>4}  {'M/pair':>6}  {'all tracts':^26} {'on called chr only':^26}"
          f"   pairs w/")
    print(f"  {'':<26} {'':>4}  {'':>6}  {hdr} {hdr}   called seg")
    group("family", [p for p in pair_rows if p["class"] == "family"])
    group("s85 x Mortensen9", [p for p in pair_rows if p["class"] == "s85"])
    for cls in ("within", "between"):
        rs = [p for p in pair_rows if p["class"] == cls]
        rel = [p for p in rs if p["n_called"] >= RELATIVE_MIN_CHR]
        unrel = [p for p in rs if p["n_called"] < RELATIVE_MIN_CHR]
        group(f"{cls}, unrelated", unrel)
        if rel:
            group(f"{cls}, relatives (>= {RELATIVE_MIN_CHR} chr)", rel)
        if cls == "between":
            group("  between, same year", [p for p in unrel if year_of(p["site_a"]) == year_of(p["site_b"])])
            group("  between, cross-year", [p for p in unrel if year_of(p["site_a"]) != year_of(p["site_b"])])

    print(f"\nunrelated between-site pairs, per chromosome: segments >= {SEG_CM[0]:g} cM per pair per Morgan"
          " (all / called chr only) -- a flat background should look the same on every chromosome")
    unrel_b = {(p["sample_a"], p["sample_b"]) for p in pair_rows
               if p["class"] == "between" and p["n_called"] < RELATIVE_MIN_CHR}
    for c in chrs:
        rc = [r for r in rows if r["chr"] == c and r["class"] == "between"
              and (r["sample_a"], r["sample_b"]) in unrel_b]
        if not rc:
            continue
        morgans = sum(r["map_cM"] for r in rc) / 100
        n_all = sum(x >= SEG_CM[0] for r in rc for _, _, x in r["_segs"])
        n_cal = sum(x >= SEG_CM[0] for r in rc if r["called"] for _, _, x in r["_segs"])
        print(f"  chr{c:<3} {morgans / len(rc):5.2f} M   {n_all / morgans:7.4f}   {n_cal / morgans:7.4f}")
    print("  (sim probe, TRUE segments, deme 421-843: between-deme >= 2 cM ~0.08-0.15 per pair per Morgan;"
          " falls ~1/N, and real N is likely far larger)")


if __name__ == "__main__":
    main()
