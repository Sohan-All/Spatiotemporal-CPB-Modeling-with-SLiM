"""Score LocalNgsRelate calls on simulated GLs against the true segments (TODO step 4).

    python3 sim_gl_compare.py DIR [DIR ...]       # DIRs made by sim_gl.py, after
                                                  # SummarizeLocalNgsRelate.py has run in each
Pure standard library, so it runs on the Beagle machine or locally on the copied-back files:
pilot_pairs.tsv, truth_segments.tsv, pilot_summary_bychr.tsv, pilot_summary_pairs.tsv,
lnr_segments.tsv. Several DIRs pool (e.g. replicate runs, or one parameter point each -- pool only
like with like; sim_meta.json's parameters are printed per DIR).

Reports
  power      true segments >= 2 cM by length bin: fraction recovered by a called tract that covers
             >= HALF of it -- 'any' tract, or only on chromosomes the pair is called on (the real
             rule: dll > 2, a below the ceiling)
  false      tracts >= 2 cM overlapping true IBD (>= 1 cM truth) on < HALF of their length, per
             pair per Morgan, random classes only -- compare the real data's all/called rates
  rates      measured vs true segments >= 2 cM per pair per Morgan in the RANDOM classes: the
             conversion a real rate needs before it says anything about N
  chr calls  share of (chromosome, random pair) called, with / without a true >= 2 cM segment
"""
import csv
import json
import os
import sys
from collections import defaultdict

HALF = 0.5
BINS = [(2, 4), (4, 8), (8, 16), (16, 1e9)]
RANDOM = ("within", "between")
# real data, clean 10 chromosomes at 100 kb, 2026-12-06 (CLAUDE.md 7.9.18): unrelated between-site
REAL = {"all": 0.0279, "called": 0.0038}


def tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def overlap(intervals, s, e):
    return sum(max(0, min(e, b) - max(s, a)) for a, b in intervals)


cls_of, map_cm, chr_called = {}, {}, {}
truth, tracts = defaultdict(list), defaultdict(list)
n_chr = 0
for d in sys.argv[1:]:
    tag = os.path.basename(os.path.abspath(d))
    meta_path = os.path.join(d, "sim_meta.json")
    if os.path.exists(meta_path):
        m = json.load(open(meta_path))
        print(f"{tag}: popmult {m['popmult']} tm {m['tm']} kernel {m['kernel']} thin {m['thin']} "
              f"depth {m['depth']} reps {len(m['reps'])}; kept sites "
              f"{[r['kept'] for r in m['reps']]}; unread median {[round(r['unread_median_ind'], 3) for r in m['reps']]}")
    for p in tsv(os.path.join(d, "pilot_pairs.tsv")):
        cls_of[(tag, p["sample_a"], p["sample_b"])] = p["class"]
    for p in tsv(os.path.join(d, "pilot_summary_pairs.tsv")):
        map_cm[(tag, p["sample_a"], p["sample_b"])] = float(p["map_cM"])
    chrs = set()
    for r in tsv(os.path.join(d, "pilot_summary_bychr.tsv")):
        chr_called[(tag, r["chr"], r["sample_a"], r["sample_b"])] = int(r["called"])
        chrs.add(r["chr"])
    n_chr += len(chrs)
    for t in tsv(os.path.join(d, "truth_segments.tsv")):
        truth[(tag, t["chr"], t["sample_a"], t["sample_b"])].append(
            (int(t["start"]), int(t["end"]), float(t["cM"]), float(t["tmrca_min"])))
    for s in tsv(os.path.join(d, "lnr_segments.tsv")):
        tracts[(tag, s["chr"], s["sample_a"], s["sample_b"])].append(
            (int(s["start"]), int(s["end"]), float(s["cM"]), int(s["chr_called"])))

missing = [k for k in truth if k not in chr_called]
if missing:
    print(f"WARNING: {len(missing)} (chr, pair) with truth but no LocalNgsRelate result, e.g. {missing[:2]}")

# ---------------------------------------------------------------- power
print(f"\nPOWER: true segments recovered by a tract covering >= {HALF:.0%} of them")
print(f"  {'true length':<12} {'n':>5}  {'any tract':>9}  {'called chr':>10}  {'median tract/true':>17}")
for lo, hi in BINS:
    n = got_any = got_called = 0
    ratios = []
    for key, segs in truth.items():
        if key not in chr_called:
            continue
        for s, e, cm, _ in segs:
            if not lo <= cm < hi:
                continue
            n += 1
            hit = [(ts_, te, tcm, c) for ts_, te, tcm, c in tracts.get(key, [])
                   if overlap([(ts_, te)], s, e) >= HALF * (e - s)]
            if hit:
                got_any += 1
                ratios.append(max(h[2] for h in hit) / cm)
                if any(h[3] for h in hit):
                    got_called += 1
    lab = f"{lo}-{hi:g} cM" if hi < 1e9 else f">= {lo} cM"
    if n:
        ratios.sort()
        med = f"{ratios[len(ratios) // 2]:.2f}" if ratios else "-"
        print(f"  {lab:<12} {n:>5}  {got_any / n:>9.2f}  {got_called / n:>10.2f}  {med:>17}")
    else:
        print(f"  {lab:<12} {0:>5}")

# ---------------------------------------------------------------- rates in the random classes
print("\nRATES, random classes: segments >= 2 cM per pair per Morgan of analysed map")
print(f"  {'class':<8} {'pairs':>5} {'true':>8} {'meas all':>9} {'meas called':>12} {'false all':>10} "
      f"{'false called':>13}")
for cls in RANDOM:
    pkeys = [k for k, c in cls_of.items() if c == cls and k in map_cm]
    if not pkeys:
        continue
    morgans = sum(map_cm[k] for k in pkeys) / 100
    tru = m_all = m_cal = f_all = f_cal = 0
    pset = set(pkeys)
    for key, segs in truth.items():
        if (key[0], key[2], key[3]) in pset and key in chr_called:
            tru += sum(cm >= 2 for _, _, cm, _ in segs)
    for key, trs in tracts.items():
        if (key[0], key[2], key[3]) not in pset:
            continue
        tiv = [(s, e) for s, e, _, _ in truth.get(key, [])]
        for s, e, cm, called in trs:
            if cm < 2:
                continue
            false = overlap(tiv, s, e) < HALF * (e - s)
            m_all += 1
            m_cal += called
            f_all += false
            f_cal += false and called
    r = lambda x: f"{x / morgans:.4f}"
    print(f"  {cls:<8} {len(pkeys):>5} {r(tru):>8} {r(m_all):>9} {r(m_cal):>12} {r(f_all):>10} {r(f_cal):>13}")
print(f"  real data, unrelated between-site, clean chromosomes: meas all {REAL['all']}, "
      f"meas called {REAL['called']}")

# ---------------------------------------------------------------- chromosome-level calls
print("\nCHROMOSOME CALLS, random classes: share of (chr, pair) called (dll > 2, a below ceiling)")
for cls in RANDOM:
    with_t, without = [], []
    for key, called in chr_called.items():
        if cls_of.get((key[0], key[2], key[3])) != cls:
            continue
        has = any(cm >= 2 for _, _, cm, _ in truth.get(key, []))
        (with_t if has else without).append(called)
    f = lambda v: f"{sum(v) / len(v):.3f} of {len(v)}" if v else "-"
    print(f"  {cls:<8} with a true >= 2 cM segment: {f(with_t):<16}  without: {f(without)}")
print("  real data, between-site, clean chromosomes: 6 of 3000 = 0.002 called")
