"""TODO step 4 (CLAUDE.md 7.9.18): simulated genotype likelihoods for LocalNgsRelate calibration.

Every output is written with Unix line endings (LF_ONLY below): the files run on Linux, and a
Windows CR-LF in pilot_cmds.txt breaks every command ("sh: Bad fd number", 2026-12-06).

Question: at the real data's depth and thinning, how many TRUE IBD segments of each length does
LocalNgsRelate call, and how many false ones? Without that, the real between-site null
(~0.004 called segments >= 2 cM per pair per Morgan, 2026-12-06) cannot be read as a bound on N.

One invocation = one output directory laid out EXACTLY like a PrepLocalNgsRelate.py --outdir, so
the real pipeline runs on it unchanged (on the Beagle machine, where localngsrelate is built):
    xargs -d '\\n' -P 8 -I CMD sh -c 'CMD' < pilot_cmds.txt
    python3 SummarizeLocalNgsRelate.py
    python3 sim_gl_compare.py .          (or locally, on the copied-back files)

Per replicate r = 1..--reps (each a separate SLiM run = an independent "chromosome" chr{r}):
  1. PRODUCTION .slim, persistent demes, 33 demes, in a private --work dir (repo data/ and out/
     are never written) -- as diagnostics/ibd_probe.py.
  2. --k diploids per deme per sampling time (t = 0/8/16 -> labelled 2023/2019/2015). The same
     (time, deme, slot) gets the same individual index in every replicate, so one pair list
     serves all chromosomes. Simplify with filter_populations=False, keep_input_roots=True.
  3. Recapitate (recapitate_util) and overlay binary mutations at MUTATION_RATE -- the deep
     genealogy sets the allele-frequency spectrum LocalNgsRelate conditions on.
  4. TRUE segments: ibd_segments over all sampled haplotypes, MRCA <= MAXT_TRUTH, span >= 1 cM;
     the four haplotype pairs of an individual pair are UNIONED (the caller sees unphased IBD
     state, invariant 9); stored with the youngest MRCA among the merged pieces.
  5. Reads and GLs. Real coordinate = sim bp x Q, so cM = real bp x R_TRUE x 100 = sim bp x RECOMB
     x 100 (time is not rescaled, CLAUDE.md 6) and --thin is in REAL bp, as on the real side.
     Walk the sites with PrepLocalNgsRelate's rule (first site >= thin past the last kept, then its
     MAX_UNREAD and MIN_MAF filters on EM frequencies -- imported, not copied). Per individual a
     mean depth ~ lognormal(median --depth, sd --depth-sd on log scale); per site depth ~ negative
     binomial (size --nb-k); alt reads ~ Binomial(depth, {eps, 0.5, 1-eps}) for 0/1/2 alt copies;
     GL(g) = P(reads | g), normalised; no reads -> 1/3,1/3,1/3 (ANGSD's convention). Defaults
     match depth_chr9.txt: median 3.8x, 5-95% 2.5-5x, ~13.5% unread at the median individual.

Writes in --outdir:
  chr{r}_pilot.beagle.gz, chr{r}_pilot.freq, lnr_out/chr{r}/   as PrepLocalNgsRelate
  pilot_pairs.tsv, pilot_cmds.txt                              same columns / command form
  truth_segments.tsv     chr, sample_a, sample_b, start, end (real bp), cM, tmrca_min -- every true
                         segment >= 1 cM of every PAIRED individual pair
  sim_meta.json          parameters, per-replicate site counts, realised depth/unread

Pairs (all -fixk2to0 1, as the real random pairs):
  within       N_WITHIN random same-deme same-time pairs  -- the real "within-site" class
  between      N_BETWEEN random different-deme pairs, any times -- the real "between-site" class
  truewithin   up to N_TRUE_WITHIN other same-deme pairs carrying a true segment >= 2 cM on some
  truebetween  up to N_TRUE_BETWEEN other between-deme pairs carrying one     replicate (for power)
Random classes estimate the measured rate and the false positives; the true* classes add true
segments so power by length has enough events. Sites are named D<deme>-<year> so the summariser's
same-year / cross-year split works.
"""
import argparse
import json
import random
import shutil
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

import gzip
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True, help="repo root")
ap.add_argument("--work", required=True, help="private SLiM work dir (created)")
ap.add_argument("--outdir", required=True)
ap.add_argument("--reps", type=int, default=3, help="independent chromosomes (SLiM runs)")
ap.add_argument("--popmult", type=int, default=4000)
ap.add_argument("--tm", type=float, default=0.135)
ap.add_argument("--kernel", type=float, default=1e-4)
ap.add_argument("--k", type=int, default=7, help="diploids per deme per sampling time")
ap.add_argument("--thin", type=int, default=100000, help="REAL bp between kept sites")
ap.add_argument("--depth", type=float, default=3.8, help="median per-individual mean depth")
ap.add_argument("--depth-sd", type=float, default=0.17, help="log-scale sd of individual depth")
ap.add_argument("--nb-k", type=float, default=1.8, help="negative-binomial size of per-site depth")
ap.add_argument("--eps", type=float, default=0.01, help="per-read error")
ap.add_argument("--seed", type=int, default=None)
args = ap.parse_args()

ROOT, WORK, OUT = (Path(p).resolve() for p in (args.root, args.work, args.outdir))
sys.path.insert(0, str(ROOT / "Python_Code"))
sys.path.insert(0, str(ROOT / "ToUseOnBeagles"))
import GenerateSimulationParams as GSP   # noqa: E402
import msprime                           # noqa: E402
import recapitate_util                   # noqa: E402
import scale_constants as sc             # noqa: E402
import tskit                             # noqa: E402
import PrepLocalNgsRelate as prep        # noqa: E402   thinning/filters/EM/command form

R = sc.RECOMBINATION_RATE
CM_PER_SIMBP = R * 100
TIMES = (0.0, 8.0, 16.0)
YEAR = {0: 2023, 1: 2019, 2: 2015}
MAXT_TRUTH = 1000            # a 1 cM segment is ~50 generations old; >1000 is negligibly short
TRUTH_MIN_CM = 1.0
SEG_MIN_CM = 2.0
LF_ONLY = dict(newline=chr(10))   # never let Windows write CR-LF into files read on Linux
N_WITHIN, N_BETWEEN, N_TRUE_WITHIN, N_TRUE_BETWEEN = 40, 300, 60, 200
rng = np.random.default_rng(args.seed)
prng = random.Random(args.seed)

for d in ("run", "data", "out"):
    (WORK / d).mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)
shutil.copy(ROOT / "data" / "cluster_data.csv", WORK / "data" / "cluster_data.csv")
dist = np.loadtxt(ROOT / "data" / "cluster_distances.csv", delimiter=",")
assert dist.shape == (34, 34), dist.shape
GSP.determine_migration_rates(dist, total_migration=args.tm, scale=args.kernel,
                              output_path=WORK / "data" / "migration_rates.csv")
slim_file = ROOT / "SLiM_Code" / ("CPBSampleSimWin.slim" if sys.platform == "win32"
                                  else "CPBSampleSimLinux.slim")
trees = WORK / "out" / "simTreeSeq.trees"

meta = dict(vars(args), recomb=R, q=sc.Q, mu=sc.MUTATION_RATE, ancestral_ne=sc.ANCESTRAL_NE,
            maxt_truth=MAXT_TRUTH, truth_min_cm=TRUTH_MIN_CM, prep_max_unread=prep.MAX_UNREAD,
            prep_min_maf=prep.MIN_MAF, tskit=tskit.__version__, msprime=msprime.__version__, reps=[])

# individual depths are a property of the individual, fixed across chromosomes (as in real data)
ind_depth = None
labels = None            # [(sample, site, time_idx, deme)]
truth = {}               # (rep, ia, ib) -> [(l, r, tmin)] in sim bp


def run_slim():
    if trees.exists():
        trees.unlink()
    cmd = ["slim", "-l", "0", "-d", f"POPMULT={args.popmult}", "-d", f"RECOMB={R!r}",
           "-d", "REFOUND_K=-1", "-d", "REFOUND_M=1.0", str(slim_file)]
    p = subprocess.run(cmd, cwd=str(WORK / "run"), stdout=subprocess.DEVNULL)
    if p.returncode != 0:
        raise SystemExit(f"slim exited {p.returncode}")
    return tskit.load(str(trees))


def subsample(ts):
    nt, npop, nind = ts.nodes_time, ts.nodes_population, ts.nodes_individual
    is_s = (ts.nodes_flags & tskit.NODE_IS_SAMPLE) != 0
    chosen, lab = [], []
    for ti, t in enumerate(TIMES):
        idx = np.where(is_s & (nt == t))[0]
        idx = idx[np.argsort(nind[idx], kind="stable")]
        pairs = idx.reshape(-1, 2)
        assert (nind[pairs[:, 0]] == nind[pairs[:, 1]]).all() and (nind[pairs[:, 0]] >= 0).all()
        deme = npop[pairs[:, 0]]
        for d in np.unique(deme):
            rows = np.where(deme == d)[0]
            for row in rng.choice(rows, size=args.k, replace=False):
                chosen += [int(x) for x in pairs[row]]
                lab.append((ti, int(d)))
    return ts.simplify(samples=chosen, filter_populations=False, keep_input_roots=True), lab


def true_segments(ts, n_ind):
    res = ts.ibd_segments(min_span=TRUTH_MIN_CM / CM_PER_SIMBP, max_time=MAXT_TRUTH,
                          store_pairs=True, store_segments=True)
    per = defaultdict(list)
    for (a, b), sl in res.items():
        ia, ib = a // 2, b // 2            # simplify puts sample nodes 0..2n-1 in `chosen` order
        if ia == ib:
            continue
        key = (ia, ib) if ia < ib else (ib, ia)
        for seg in sl:
            per[key].append((seg.left, seg.right, ts.nodes_time[seg.node]))
    out = {}
    for key, segs in per.items():          # union over the 4 haplotype pairs
        segs.sort()
        merged = [list(segs[0])]
        for l, r, t in segs[1:]:
            if l <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], r)
                merged[-1][2] = min(merged[-1][2], t)
            else:
                merged.append([l, r, t])
        merged = [m for m in merged if (m[1] - m[0]) * CM_PER_SIMBP >= TRUTH_MIN_CM]
        if merged:
            out[key] = merged
    return out


# LocalNgsRelate reads every beagle line with gzgets into a fixed 16384-byte buffer (LENS in
# filehandlingfunctions.cpp, readBeagle) and segfaults on atof(NULL) when a line is longer: 693
# individuals at ANGSD's 6 decimals is ~18.7 KB (crashed 2026-12-06); the real 481 is ~13 KB.
# So GLs are written with 5 decimals and no leading zero ('.88588', '1', '0'), <= 6 chars, which
# keeps 693 individuals at ~14.6 KB. Values below 5e-6 print as 0 (ANGSD's own cut is 5e-7).
LNR_LINE_MAX = 16383


def gl_str(x):
    s = f"{x:.5f}".rstrip("0").rstrip(".")
    return s[1:] if s.startswith("0.") else (s or "0")


def write_gl(ts, rep, n_ind):
    """Walk sites with PrepLocalNgsRelate's rule; write chr{rep}_pilot.beagle.gz / .freq."""
    prefix = prep.PREFIX.format(c=rep)
    p_alt = np.array([args.eps, 0.5, 1 - args.eps])
    lp, lq = np.log(p_alt), np.log(1 - p_alt)
    last_kept = -10 ** 12
    n_seen = n_kept = n_unread = n_maf = 0
    freqs, unread_frac = [], []
    with gzip.open(OUT / f"{prefix}.beagle.gz", "wt", **LF_ONLY) as g:
        g.write("marker\tallele1\tallele2\t" + "\t".join(f"Ind{i}\tInd{i}\tInd{i}" for i in range(n_ind))
                + "\n")
        for v in ts.variants():
            if len(v.alleles) != 2 or v.alleles[1] is None:
                continue
            pos = int(v.site.position) * sc.Q
            if pos - last_kept < args.thin:
                continue
            geno = v.genotypes.reshape(-1, 2).sum(axis=1)
            if geno.min() == geno.max():
                continue
            n_seen += 1
            nb_p = args.nb_k / (args.nb_k + ind_depth)
            dep = rng.negative_binomial(args.nb_k, nb_p)
            alt = rng.binomial(dep, p_alt[geno])
            ll = alt[:, None] * lp[None, :] + (dep - alt)[:, None] * lq[None, :]
            gl = np.exp(ll - ll.max(axis=1, keepdims=True))
            gl /= gl.sum(axis=1, keepdims=True)
            unread = dep == 0
            gl[unread] = 1 / 3
            if unread.mean() > prep.MAX_UNREAD:
                n_unread += 1
                continue
            p = prep.em_freq(gl[~unread])
            if min(p, 1 - p) < prep.MIN_MAF:
                n_maf += 1
                continue
            last_kept = pos
            n_kept += 1
            freqs.append(p)
            unread_frac.append(unread)
            line = f"{rep}_{pos}\t0\t2\t" + "\t".join(gl_str(x) for x in gl.ravel()) + "\n"
            if len(line) > LNR_LINE_MAX:
                raise SystemExit(f"beagle line {len(line)} bytes > LocalNgsRelate's {LNR_LINE_MAX}")
            g.write(line)
    with open(OUT / f"{prefix}.freq", "w", **LF_ONLY) as f:
        for p in freqs:
            f.write(f"{p:.6f}\n")
    uf = np.mean(unread_frac, axis=0)
    return dict(rep=rep, sites_considered=n_seen, kept=n_kept, fail_unread=n_unread, fail_maf=n_maf,
                unread_median_ind=float(np.median(uf)), unread_5_95=[float(np.quantile(uf, .05)),
                                                                     float(np.quantile(uf, .95))])


for rep in range(1, args.reps + 1):
    t0 = time.time()
    ts = run_slim()
    sts, lab = subsample(ts)
    del ts
    trees.unlink()
    n_ind = len(lab)
    if labels is None:
        labels = [(f"S{i + 1}", f"D{d:02d}-{YEAR[ti]}", ti, d) for i, (ti, d) in enumerate(lab)]
        ind_depth = np.exp(np.log(args.depth) + args.depth_sd * rng.standard_normal(n_ind))
        meta["depth_5_50_95"] = [float(np.quantile(ind_depth, q)) for q in (.05, .5, .95)]
    elif [(l[2], l[3]) for l in labels] != lab:
        raise SystemExit("replicate sampled a different (time, deme) layout -- deme set changed?")
    t1 = time.time()
    rts = recapitate_util.recapitate(sts, ancestral_Ne=sc.ANCESTRAL_NE, recombination_rate=R)
    rts = msprime.sim_mutations(rts, rate=sc.MUTATION_RATE, model=msprime.BinaryMutationModel(),
                                discrete_genome=True)
    t2 = time.time()
    for key, segs in true_segments(rts, n_ind).items():
        truth[(rep,) + key] = segs
    t3 = time.time()
    info = write_gl(rts, rep, n_ind)
    info.update(slim_s=round(t1 - t0, 1), recap_mut_s=round(t2 - t1, 1), truth_s=round(t3 - t2, 1),
                gl_s=round(time.time() - t3, 1), n_ind=n_ind, sites_total=rts.num_sites)
    meta["reps"].append(info)
    print(f"chr{rep}: {info}", flush=True)
    del sts, rts

# ---------------------------------------------------------------- pairs
n_ind = len(labels)
same_site = lambda a, b: labels[a][2] == labels[b][2] and labels[a][3] == labels[b][3]
pairs = []                                     # (class, ia, ib)
used = set()
within_all = [(a, b) for a in range(n_ind) for b in range(a + 1, n_ind) if same_site(a, b)]
for a, b in prng.sample(within_all, N_WITHIN):
    pairs.append(("within", a, b)); used.add((a, b))
while sum(c == "between" for c, _, _ in pairs) < N_BETWEEN:
    a, b = sorted(prng.sample(range(n_ind), 2))
    if not same_site(a, b) and (a, b) not in used:
        pairs.append(("between", a, b)); used.add((a, b))
carriers = sorted({(a, b) for (_, a, b), segs in truth.items()
                   if any((r - l) * CM_PER_SIMBP >= SEG_MIN_CM for l, r, _ in segs)} - used)
cw = [p for p in carriers if same_site(*p)]
cb = [p for p in carriers if not same_site(*p)]
for cls, pool, cap in (("truewithin", cw, N_TRUE_WITHIN), ("truebetween", cb, N_TRUE_BETWEEN)):
    for a, b in prng.sample(pool, min(cap, len(pool))):
        pairs.append((cls, a, b))
meta["carriers_available"] = {"within": len(cw), "between": len(cb)}

with open(OUT / "pilot_pairs.tsv", "w", **LF_ONLY) as fp:
    fp.write("class\tsample_a\tsample_b\tsite_a\tsite_b\tidx_a\tidx_b\tfixk2to0\tbase\n")
    for cls, a, b in pairs:
        sa, sb = labels[a][0], labels[b][0]
        fp.write(f"{cls}\t{sa}\t{sb}\t{labels[a][1]}\t{labels[b][1]}\t{a}\t{b}\t1\t{cls}_{sa}_{sb}\n")
with open(OUT / "pilot_cmds.txt", "w", **LF_ONLY) as fc:
    for rep in range(1, args.reps + 1):
        (OUT / "lnr_out" / f"chr{rep}").mkdir(parents=True, exist_ok=True)
        prefix = prep.PREFIX.format(c=rep)
        for cls, a, b in pairs:
            out = f"lnr_out/chr{rep}/{cls}_{labels[a][0]}_{labels[b][0]}"
            fc.write(f"{prep.LNR} -gbeagle {prefix} -f {prefix}.freq -n {n_ind} -a {a} -b {b} "
                     f"-N {prep.N_ROUNDS} -fixk2to0 1 -O {out} > {out}.fulllog 2>&1\n")
paired = {(a, b) for _, a, b in pairs}
with open(OUT / "truth_segments.tsv", "w", **LF_ONLY) as ft:
    ft.write("chr\tsample_a\tsample_b\tstart\tend\tcM\ttmrca_min\n")
    for (rep, a, b), segs in sorted(truth.items()):
        if (a, b) in paired:
            for l, r, t in segs:
                ft.write(f"{rep}\t{labels[a][0]}\t{labels[b][0]}\t{int(l) * sc.Q}\t{int(r) * sc.Q}\t"
                         f"{(r - l) * CM_PER_SIMBP:.3f}\t{t:.1f}\n")
meta["pairs"] = {c: sum(p[0] == c for p in pairs) for c in ("within", "between", "truewithin", "truebetween")}
meta["commands"] = args.reps * len(pairs)
(OUT / "sim_meta.json").write_text(json.dumps(meta, indent=1), **LF_ONLY)
shutil.copy(ROOT / "ToUseOnBeagles" / "SummarizeLocalNgsRelate.py", OUT)
shutil.copy(ROOT / "diagnostics" / "sim_gl_compare.py", OUT)
print(json.dumps({k: meta[k] for k in ("pairs", "commands", "carriers_available", "depth_5_50_95")}))
print(f"done -> {OUT}. Copy it to the Beagle machine; inside it, with ./localngsrelate present:\n"
      "  xargs -d '\\n' -P 8 -I CMD sh -c 'CMD' < pilot_cmds.txt && python3 SummarizeLocalNgsRelate.py "
      "> summary.txt && python3 sim_gl_compare.py . | tee compare.txt")
