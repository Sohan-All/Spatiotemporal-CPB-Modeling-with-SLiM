"""Scratch test: does long-IBD-segment sharing separate deme size along the F_st (Nm) ridge?

One invocation = one SLiM run of the PRODUCTION script (persistent demes, 33 demes) in a private
work dir (repo data/ and out/ are never written), then:
  * IBD: 7 diploids per deme per sampling time (t = 0, 8, 16 gens ago), true IBD segments from the
    raw SLiM tree sequence (no recapitation), MRCA <= MAXT generations, abutting pieces merged,
    counted per individual pair at >= 2 / 4 / 8 cM (cM = bp * r * 100, r = the scaled RECOMB).
  * F_st: the same subsample recapitated (recapitate_util, keep_input_roots) -> branch-mode Hudson
    F_st, same-year between demes and same-deme across years (the st-F_st analogue), to check the
    points really sit at one F_st level.
Appends one JSON record to --out.
"""
import argparse
import itertools
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import psutil
import tskit

ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True)
ap.add_argument("--work", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--popmult", type=int, required=True)
ap.add_argument("--tm", type=float, required=True)
ap.add_argument("--kernel", type=float, default=1e-4)
ap.add_argument("--k", type=int, default=7)
ap.add_argument("--label", default="")
ap.add_argument("--no-recap", action="store_true")
args = ap.parse_args()

ROOT = Path(args.root)
WORK = Path(args.work)
sys.path.insert(0, str(ROOT / "Python_Code"))
import GenerateSimulationParams as GSP   # noqa: E402
import scale_constants as sc             # noqa: E402

R = sc.RECOMBINATION_RATE
CM_BP = 0.01 / R                 # bp per centimorgan
THRESH_CM = (2.0, 4.0, 8.0)
MIN_CM = 0.25
MAXT = 150
TIMES = (0.0, 8.0, 16.0)

rec = dict(label=args.label, popmult=args.popmult, tm=args.tm, kernel=args.kernel, k=args.k,
           recomb=R, maxt=MAXT, min_cm=MIN_CM, tskit=tskit.__version__)

# ---------------------------------------------------------------- SLiM, in a private work dir
for d in ("run", "data", "out"):
    (WORK / d).mkdir(parents=True, exist_ok=True)
shutil.copy(ROOT / "data" / "cluster_data.csv", WORK / "data" / "cluster_data.csv")
dist = np.loadtxt(ROOT / "data" / "cluster_distances.csv", delimiter=",")
assert dist.shape == (34, 34), dist.shape
GSP.determine_migration_rates(dist, total_migration=args.tm, scale=args.kernel,
                              output_path=WORK / "data" / "migration_rates.csv")
trees = WORK / "out" / "simTreeSeq.trees"
if trees.exists():
    trees.unlink()
cmd = ["slim", "-l", "0", "-d", f"POPMULT={args.popmult}", "-d", f"RECOMB={R!r}",
       "-d", "REFOUND_K=-1", "-d", "REFOUND_M=1.0", str(ROOT / "SLiM_Code" / "CPBSampleSimWin.slim")]
t0 = time.time()
p = psutil.Popen(cmd, cwd=str(WORK / "run"), stdout=subprocess.DEVNULL)
peak = 0
while p.poll() is None:
    try:
        rss = p.memory_info().rss + sum(c.memory_info().rss for c in p.children(recursive=True))
        peak = max(peak, rss)
    except psutil.Error:
        pass
    time.sleep(0.3)
if p.returncode != 0:
    raise SystemExit(f"slim exited {p.returncode}")
rec["slim_s"] = round(time.time() - t0, 1)
rec["slim_peak_gb"] = round(peak / 2**30, 2)
rec["trees_mb"] = round(trees.stat().st_size / 2**20, 1)
print(f"SLiM done {rec['slim_s']} s, peak {rec['slim_peak_gb']} GB, file {rec['trees_mb']} MB", flush=True)

# ---------------------------------------------------------------- subsample
rng = np.random.default_rng()
ts = tskit.load(str(trees))
nt, npop, nind = ts.nodes_time, ts.nodes_population, ts.nodes_individual
is_s = (ts.nodes_flags & tskit.NODE_IS_SAMPLE) != 0
chosen, h_time, h_deme, h_ind = [], [], [], []
n_ind = 0
for ti, t in enumerate(TIMES):
    idx = np.where(is_s & (nt == t))[0]
    idx = idx[np.argsort(nind[idx], kind="stable")]
    assert len(idx) % 2 == 0
    pairs = idx.reshape(-1, 2)
    assert (nind[pairs[:, 0]] == nind[pairs[:, 1]]).all() and (nind[pairs[:, 0]] >= 0).all()
    deme = npop[pairs[:, 0]]
    if ti == 0:
        sizes = np.bincount(deme, minlength=33)
        rec["n_demes"] = int((sizes > 0).sum())
        rec["deme_mean"] = float(sizes[sizes > 0].mean())
        rec["deme_min"] = int(sizes[sizes > 0].min())
        rec["deme_max"] = int(sizes.max())
    for d in np.unique(deme):
        rows = np.where(deme == d)[0]
        for row in rng.choice(rows, size=args.k, replace=False):
            for node in pairs[row]:
                chosen.append(int(node)); h_time.append(ti); h_deme.append(int(d)); h_ind.append(n_ind)
            n_ind += 1
h_time, h_deme, h_ind = map(np.array, (h_time, h_deme, h_ind))
i_time, i_deme = h_time[::2], h_deme[::2]
sts = ts.simplify(samples=chosen, filter_populations=False, keep_input_roots=True)
del ts
rec["nm"] = rec["deme_mean"] * args.tm
print(f"{n_ind} individuals, mean deme {rec['deme_mean']:.0f}, Nm {rec['nm']:.0f}", flush=True)

# ---------------------------------------------------------------- IBD
t0 = time.time()
cnt = {L: np.zeros((n_ind, n_ind), np.float32) for L in THRESH_CM}
tot2 = np.zeros((n_ind, n_ind), np.float32)       # cM in segments >= 2 cM
min_bp = MIN_CM * CM_BP
nseg_raw = 0
for ti in range(len(TIMES)):
    hn = np.where(h_time == ti)[0]
    res = sts.ibd_segments(within=hn, min_span=min_bp, max_time=MAXT,
                           store_pairs=True, store_segments=True)
    nseg_raw += res.num_segments
    for (a, b), sl in res.items():
        ia, ib = h_ind[a], h_ind[b]
        if ia == ib:
            continue
        l, r = np.asarray(sl.left), np.asarray(sl.right)
        if len(l) > 1:
            o = np.argsort(l)
            l, r = l[o], r[o]
            brk = np.r_[True, l[1:] > r[:-1]]
            l, r = l[brk], r[np.r_[brk[1:], True]]
        length = (r - l) / CM_BP
        if length.max() < THRESH_CM[0]:
            continue
        lo, hi = (ia, ib) if ia < ib else (ib, ia)
        for L in THRESH_CM:
            cnt[L][lo, hi] += (length >= L).sum()
        tot2[lo, hi] += length[length >= THRESH_CM[0]].sum()
    del res
rec["ibd_s"] = round(time.time() - t0, 1)
rec["nseg_raw"] = int(nseg_raw)

D = dist[1:, 1:] / 1000.0                                   # km between deme centroids
iu, ju = np.triu_indices(n_ind, 1)
same_t = i_time[iu] == i_time[ju]
iu, ju = iu[same_t], ju[same_t]
within = i_deme[iu] == i_deme[ju]
dkm = D[i_deme[iu], i_deme[ju]]
near, far = (~within) & (dkm < 20), (~within) & (dkm >= 50)
rec["pairs"] = dict(within=int(within.sum()), between=int((~within).sum()),
                    near=int(near.sum()), far=int(far.sum()))
for L in THRESH_CM:
    c = cnt[L][iu, ju]
    tag = f"{L:g}"
    rec[f"W{tag}"] = float(c[within].mean())
    rec[f"B{tag}"] = float(c[~within].mean())
    rec[f"Bnear{tag}"] = float(c[near].mean())
    rec[f"Bfar{tag}"] = float(c[far].mean())
c2 = tot2[iu, ju]
rec["Wlen2"], rec["Blen2"] = float(c2[within].mean()), float(c2[~within].mean())
# per deme-year within-deme mean (>= 2 cM), for a design-level bootstrap
c = cnt[2.0][iu, ju]
key = i_time[iu] * 100 + i_deme[iu]
rec["W2_by_demeyear"] = [float(c[within & (key == kk)].mean()) for kk in np.unique(key[within])]
print(f"IBD done {rec['ibd_s']} s: W2 {rec['W2']:.4f} B2 {rec['B2']:.4f} | W4 {rec['W4']:.4f} "
      f"B4 {rec['B4']:.4f} | W8 {rec['W8']:.4f} B8 {rec['B8']:.4f}", flush=True)

# ---------------------------------------------------------------- F_st on the same subsample
sets, s_time, s_deme = [], [], []
for ti in range(len(TIMES)):
    for d in np.unique(h_deme):
        sets.append(np.where((h_time == ti) & (h_deme == d))[0])
        s_time.append(ti); s_deme.append(d)
s_time, s_deme = np.array(s_time), np.array(s_deme)
idx = [(a, b) for a, b in itertools.combinations(range(len(sets)), 2)
       if s_time[a] == s_time[b] or s_deme[a] == s_deme[b]]
ia = np.array([a for a, _ in idx]); ib = np.array([b for _, b in idx])
sy = s_time[ia] == s_time[ib]
gap = np.abs(s_time[ia] - s_time[ib])


def fst_summaries(pi, dxy, suffix):
    fst = 1.0 - 0.5 * (pi[ia] + pi[ib]) / dxy
    rec["fst_sy_mean" + suffix] = float(fst[sy].mean())
    rec["fst_sy_median" + suffix] = float(np.median(fst[sy]))
    rec["fst_sy_roa" + suffix] = float(1.0 - (0.5 * (pi[ia] + pi[ib]))[sy].mean() / dxy[sy].mean())
    rec["st8_median" + suffix] = float(np.median(fst[(~sy) & (gap == 1)]))
    rec["st16_median" + suffix] = float(np.median(fst[(~sy) & (gap == 2)]))
    rec["st8_mean" + suffix] = float(fst[(~sy) & (gap == 1)].mean())
    rec["st16_mean" + suffix] = float(fst[(~sy) & (gap == 2)].mean())
    rec["pi_branch" + suffix] = float(pi.mean())
    print(f"Fst{suffix or ' (recap)'}: same-year mean {rec['fst_sy_mean' + suffix]:.5f} median "
          f"{rec['fst_sy_median' + suffix]:.5f} | same-place gap8 {rec['st8_median' + suffix]:.5f} "
          f"gap16 {rec['st16_median' + suffix]:.5f} | pi {rec['pi_branch' + suffix]:.1f}", flush=True)


# Analytic recapitation. Every deme merges into ONE ancestral population of size ANCESTRAL_NE at
# the root time, so a pair not coalesced in the forward window has expected extra TMRCA 2*Ne, i.e.
# extra branch length 4*Ne. P(not coalesced) per pair class comes from pushing the roots back by
# DELTA and seeing how much the branch statistic grows (2*DELTA per uncoalesced pair).
DELTA = 1000.0
tabs = sts.dump_tables()
tt = tabs.nodes.time.copy()
tt[tt == tt.max()] += DELTA
tabs.nodes.time = tt
sts_shift = tabs.tree_sequence()
pi0, pi1 = sts.diversity(sets, mode="branch"), sts_shift.diversity(sets, mode="branch")
d0 = sts.divergence(sets, indexes=idx, mode="branch")
d1 = sts_shift.divergence(sets, indexes=idx, mode="branch")
pnc_pi, pnc_d = (pi1 - pi0) / (2 * DELTA), (d1 - d0) / (2 * DELTA)
rec["p_coal_within"] = float(1 - pnc_pi.mean())
rec["p_coal_between_sy"] = float(1 - pnc_d[sy].mean())
fst_summaries(pi0 + pnc_pi * 4 * sc.ANCESTRAL_NE, d0 + pnc_d * 4 * sc.ANCESTRAL_NE, "_an")
del sts_shift

if not args.no_recap:
    import recapitate_util   # noqa: E402
    t0 = time.time()
    rts = recapitate_util.recapitate(sts, ancestral_Ne=sc.ANCESTRAL_NE, recombination_rate=R)
    fst_summaries(rts.diversity(sets, mode="branch"),
                  rts.divergence(sets, indexes=idx, mode="branch"), "")
    rec["recap_s"] = round(time.time() - t0, 1)

trees.unlink()
with open(args.out, "a", encoding="utf-8") as f:
    f.write(json.dumps(rec) + "\n")
print("record written", flush=True)
