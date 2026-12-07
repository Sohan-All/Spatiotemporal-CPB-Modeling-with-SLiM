"""LocalNgsRelate inputs, any set of chromosomes (CLAUDE.md 7.9.18; TODO step 2).

Runs on the Beagle machine, from the directory holding cpbWGS_genolike_chr{i}.beagle.gz,
popFile{2015,2019,2023} and (optionally) depth_chr9.txt. Writes nothing outside --outdir.

Two-pass use (TODO 2c):
    python3 PrepLocalNgsRelate.py --outdir lnr_all                          # pass 1, unmasked
    ... run, then SummarizeLocalNgsRelate.py in lnr_all -> lnr_blocks.tsv
    python3 PrepLocalNgsRelate.py --outdir lnr_all_mask --mask lnr_all/lnr_blocks.tsv   # pass 2
The chr 9 pilot is `--chrs 9` (its masked run: a mask file holding "9 22000000 40000000").

Per chromosome c, in --outdir (LocalNgsRelate README: github.com/idamoltke/LocalNgsRelate):
  chr{c}_pilot.beagle.gz  thinned GL file, ALL 481 individuals kept so a column index is still
                          S-number - 1; markers renamed '<c>_<pos>' (README's chromosome_position)
  chr{c}_pilot.freq       one allele2 frequency per kept site, EM over the genotype likelihoods of
                          the FREQ individuals (below) -- ANGSD's -doMaf style; no .mafs file exists
Once:
  pilot_pairs.tsv         the pairs (identical to the chr 9 pilot's: same seed, same rules)
  pilot_cmds.txt          one localngsrelate command per (chromosome, pair), for xargs -P
  lnr_out/chr{c}/         empty, for the runs' output
  prep_log.txt            what was kept per chromosome (also printed)

Sites. Drop sites inside the --mask blocks; walk the chromosome, take the first site at least
--thin bp past the last kept one with <= MAX_UNREAD of the FREQ individuals unread and minor allele
frequency >= MIN_MAF. The method assumes no LD; the empirical LD decay reaches its background by
~10-20 kb, so 20 kb (the README's spacing) is the default. Chr 9 pilot: at 20 kb with its 22-40 Mb
block masked the between-site null was clean (CLAUDE.md 7.9.18).

Individuals. Ind N = S(N+1) is ASSUMED (the five failed samples are the five shallowest columns);
re-checked on every chromosome's kept sites -- the FAILED samples must be the five most-unread
popfile individuals, or it raises. FREQ individuals = popfile samples (the 420 Wisconsin beetles)
minus FAILED. The 61 GL columns in no popfile are left out of the frequencies and never paired.

Pairs (seeded):
  family    all 10 pairs of Mortensen9-2015 (S175-S179) -- the positive control; k2 free
  s85       S85 (C5-2015) with each Mortensen9 beetle -- k2 free
  within    N_WITHIN random within-site pairs, other sites, Mortensen9 and FAILED excluded
  between   N_BETWEEN random between-site pairs, any years
  Random pairs skip individuals below MIN_DEPTH in depth_chr9.txt when that file is present, and
  run with -fixk2to0 1.

Then, in --outdir:
    xargs -d '\\n' -P 8 -I CMD sh -c 'CMD' < pilot_cmds.txt
"""
import argparse
import gzip
import os
import random
from multiprocessing import Pool

import numpy as np

# --- CONFIG ---------------------------------------------------------------
GL_FILE = "cpbWGS_genolike_chr{c}.beagle.gz"
POPFILES = ["popFile2015", "popFile2019", "popFile2023"]
DEPTH_FILE = "depth_chr9.txt"           # optional; output of gl_depth.py
PREFIX = "chr{c}_pilot"
LNR = "./localngsrelate"                 # path to the binary, as seen from --outdir
MAX_UNREAD = 0.30
MIN_MAF = 0.05
EM_ITERS, EM_TOL = 200, 1e-7
FAILED = ["S32", "S212", "S221", "S222", "S223"]   # fc_common.EXCLUDED_SAMPLES minus S27 (a sib, fine here)
FAMILY_SITE = "Mortensen9-2015"
S85 = "S85"
N_WITHIN, N_BETWEEN = 40, 300
MIN_DEPTH = 2.0
SEED = 20261116
N_ROUNDS = 20                            # localngsrelate -N
# --------------------------------------------------------------------------


def read_popfiles():
    site_of = {}
    for pf in POPFILES:
        with open(pf) as f:
            for line in f:
                parts = line.split()
                if len(parts) < 2:
                    continue
                s, site = parts[0], parts[1]
                if s in site_of:
                    raise SystemExit(f"{s} appears twice across the popfiles")
                site_of[s] = site
    return site_of


def read_mask(path):
    """{chrom: [(lo, hi), ...]} from a whitespace file with columns chr start end [...];
    a header line starting with 'chr' is skipped."""
    mask = {}
    if not path:
        return mask
    with open(path) as f:
        for line in f:
            c = line.split()
            if not c or c[0].lower() == "chr" or c[0].startswith("#"):
                continue
            mask.setdefault(int(c[0]), []).append((int(c[1]), int(c[2])))
    return mask


def idx(sample):
    return int(sample.lstrip("S")) - 1


def em_freq(gl):
    """ML frequency of allele2 from an (n x 3) array of genotype likelihoods (AA, AB, BB)."""
    p = 0.5
    for _ in range(EM_ITERS):
        prior = np.array([(1 - p) ** 2, 2 * p * (1 - p), p ** 2])
        post = gl * prior
        post /= post.sum(axis=1, keepdims=True)
        p_new = (post[:, 1] + 2 * post[:, 2]).mean() / 2
        if abs(p_new - p) < EM_TOL:
            return p_new
        p = p_new
    return p


def prep_chrom(job):
    """Thin one chromosome. Returns (chrom, n_ind, summary line)."""
    c, outdir, thin, mask, freq_cols, pop_cols, pop_samples = job
    prefix = PREFIX.format(c=c)
    gl_path = GL_FILE.format(c=c)
    n_read = n_kept = n_fail_unread = n_fail_maf = n_masked = 0
    last_kept = -10 ** 12
    unread_count = np.zeros(len(pop_cols))
    freqs = []
    with gzip.open(gl_path, "rt") as fin, \
            gzip.open(os.path.join(outdir, prefix + ".beagle.gz"), "wt") as gout:
        header = fin.readline().split()
        n_ind = (len(header) - 3) // 3
        if n_ind * 3 + 3 != len(header) or max(pop_cols) >= n_ind:
            raise RuntimeError(f"{gl_path}: header has {len(header)} columns ({n_ind} individuals); "
                             f"popfiles need up to index {max(pop_cols)}")
        gout.write("\t".join(header) + "\n")
        for line in fin:
            n_read += 1
            marker = line.split("\t", 1)[0]
            pos = int(marker.rsplit("_", 1)[1])
            if any(lo <= pos < hi for lo, hi in mask):
                n_masked += 1
                continue
            if pos - last_kept < thin:
                continue
            f = line.split()
            gl = np.asarray(f[3:], dtype=float).reshape(n_ind, 3)
            unread = np.all(np.abs(gl - 1 / 3) < 1e-4, axis=1)
            if unread[freq_cols].mean() > MAX_UNREAD:
                n_fail_unread += 1
                continue
            p = em_freq(gl[freq_cols[~unread[freq_cols]]])
            if min(p, 1 - p) < MIN_MAF:
                n_fail_maf += 1
                continue
            last_kept = pos
            n_kept += 1
            unread_count += unread[pop_cols]
            freqs.append(p)
            gout.write(f"{c}_{pos}\t" + "\t".join(f[1:]) + "\n")
    with open(os.path.join(outdir, prefix + ".freq"), "w") as ff:
        for p in freqs:
            ff.write(f"{p:.6f}\n")
    if n_kept < 100:
        raise RuntimeError(f"chr{c}: only {n_kept} sites kept of {n_read} read -- {n_masked} masked by "
                           f"{mask or 'no mask'}, {n_fail_unread} missingness, {n_fail_maf} MAF. "
                           f"Check the mask file / --thin, or leave chr{c} out of --chrs")
    worst = {pop_samples[i] for i in np.argsort(-unread_count)[:len(FAILED)]}
    if worst != set(FAILED):
        raise RuntimeError(f"chr{c}: Ind N = S(N+1) check FAILED: most-unread are "
                         f"{sorted(worst, key=idx)}, expected {FAILED}. Find the BAM list.")
    freqs = np.array(freqs)
    return c, n_ind, (f"chr{c}: {n_read} sites read, {n_kept} kept, last kept at {last_kept}; "
                      f"masked {n_masked} ({mask or 'none'}); after spacing rejected "
                      f"{n_fail_unread} missingness / {n_fail_maf} MAF; allele2 freq median "
                      f"{np.median(freqs):.3f}, >0.5 {np.mean(freqs > 0.5):.3f}; mapping check ok")


def choose_pairs(site_of, pop_samples):
    depth = {}
    if os.path.exists(DEPTH_FILE):
        with open(DEPTH_FILE) as f:
            for line in f:
                if line.startswith("Ind"):
                    c = line.split()
                    depth[f"S{int(c[0][3:]) + 1}"] = float(c[4])
    fam = sorted((s for s, site in site_of.items() if site == FAMILY_SITE), key=idx)
    pairs = []  # (class, a, b, fixk2)
    for i in range(len(fam)):
        for j in range(i + 1, len(fam)):
            pairs.append(("family", fam[i], fam[j], False))
    for s in fam:
        pairs.append(("s85", S85, s, False))
    rng = random.Random(SEED)
    pool = [s for s in pop_samples
            if s not in FAILED and site_of[s] != FAMILY_SITE and depth.get(s, 99) >= MIN_DEPTH]
    by_site = {}
    for s in pool:
        by_site.setdefault(site_of[s], []).append(s)
    within_all = [(a, b) for ss in by_site.values() for k, a in enumerate(ss) for b in ss[k + 1:]]
    for a, b in rng.sample(within_all, N_WITHIN):
        pairs.append(("within", a, b, True))
    seen = set()
    while len(seen) < N_BETWEEN:
        a, b = sorted(rng.sample(pool, 2), key=idx)
        if site_of[a] != site_of[b] and (a, b) not in seen:
            seen.add((a, b))
            pairs.append(("between", a, b, True))
    note = (f"{DEPTH_FILE}: random pairs skip {sum(1 for s in site_of if depth.get(s, 99) < MIN_DEPTH)} "
            f"popfile individuals below {MIN_DEPTH}x" if depth else
            f"no {DEPTH_FILE}: random pairs not depth-filtered")
    return pairs, note


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--chrs", default="1-17", help="e.g. 1-17, or 9, or 1,5,9")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--mask", default=None, help="blocks file: chr start end [...] (bp, half-open)")
    ap.add_argument("--thin", type=int, default=20000, help="minimum spacing between kept sites, bp")
    ap.add_argument("--procs", type=int, default=8, help="chromosomes prepared in parallel")
    args = ap.parse_args()
    chrs = []
    for part in args.chrs.split(","):
        lo, _, hi = part.partition("-")
        chrs += list(range(int(lo), int(hi or lo) + 1))

    site_of = read_popfiles()
    for s in FAILED + [S85]:
        if s not in site_of:
            raise SystemExit(f"{s} not in the popfiles")
    freq_cols = np.array(sorted(idx(s) for s in site_of if s not in FAILED))
    pop_samples = sorted(site_of, key=idx)
    pop_cols = np.array([idx(s) for s in pop_samples])
    mask = read_mask(args.mask)

    os.makedirs(args.outdir, exist_ok=True)
    jobs = [(c, args.outdir, args.thin, mask.get(c, []), freq_cols, pop_cols, pop_samples)
            for c in chrs]
    # Workers raise RuntimeError, never SystemExit: Pool does not catch SystemExit, so the worker
    # dies, its result never arrives and pool.map hangs forever (this cost a week, 2026-11/12).
    with Pool(min(args.procs, len(jobs))) as pool:
        try:
            results = sorted(pool.map(prep_chrom, jobs))
        except RuntimeError as e:
            raise SystemExit(f"ERROR: {e}")
    n_inds = {n for _, n, _ in results}
    if len(n_inds) != 1:
        raise SystemExit(f"chromosomes disagree on the number of individuals: {n_inds}")
    n_ind = n_inds.pop()

    pairs, depth_note = choose_pairs(site_of, pop_samples)
    with open(os.path.join(args.outdir, "pilot_pairs.tsv"), "w") as fp:
        fp.write("class\tsample_a\tsample_b\tsite_a\tsite_b\tidx_a\tidx_b\tfixk2to0\tbase\n")
        for cls, a, b, fix in pairs:
            fp.write(f"{cls}\t{a}\t{b}\t{site_of[a]}\t{site_of[b]}\t{idx(a)}\t{idx(b)}\t{int(fix)}"
                     f"\t{cls}_{a}_{b}\n")
    with open(os.path.join(args.outdir, "pilot_cmds.txt"), "w") as fc:
        for c in chrs:
            os.makedirs(os.path.join(args.outdir, "lnr_out", f"chr{c}"), exist_ok=True)
            prefix = PREFIX.format(c=c)
            for cls, a, b, fix in pairs:
                out = f"lnr_out/chr{c}/{cls}_{a}_{b}"
                fc.write(f"{LNR} -gbeagle {prefix} -f {prefix}.freq -n {n_ind} -a {idx(a)} "
                         f"-b {idx(b)} -N {N_ROUNDS} {'-fixk2to0 1 ' if fix else ''}-O {out} "
                         f"> {out}.fulllog 2>&1\n")

    counts = {c: sum(p[0] == c for p in pairs) for c in ("family", "s85", "within", "between")}
    lines = [f"args: {vars(args)}", f"individuals: {n_ind} in file, {len(freq_cols)} used for "
             f"frequencies"] + [r for _, _, r in results] + [
        depth_note, f"pairs: {counts}; commands: {len(chrs) * len(pairs)} in pilot_cmds.txt"]
    with open(os.path.join(args.outdir, "prep_log.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
