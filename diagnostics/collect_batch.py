"""Concatenate a CHTC batch into one results CSV, and decide the fitted-statistic set.

Two jobs, deliberately in one script because the second depends on the first being clean.

1. CONCATENATE. Each job writes its own header (ABCAnalysisNoRedis.py:495), so a plain `cat`
   interleaves N header rows with the data. This dedupes them and adds a `job_id` column
   recovered from the filename -- job_id is NOT in the CSV, and `iteration` restarts at 0 in
   every job, so without it the only per-job provenance in the batch is the filename, and it is
   gone the moment the files are concatenated.

   That provenance is what the landing checks in TODO 4 need. A failed trial writes NO row
   (ABCAnalysisNoRedis.py:548-550 catches and continues), so a short file is a silent failure
   rather than skipped work; an OOM kills the process and loses the whole job. Both bias the
   pool, and rejection ABC pools whatever survived. If short/absent jobs cluster at high `pop`,
   that is the 3.1 memory extrapolation being wrong -- and the resulting posterior is biased
   toward the small draws that finished, with nothing in the output saying so.

2. DECIDE THE STATISTICS. This batch is the pilot that the deferred F_st noise floor (TODO 4)
   would otherwise have provided. abc_standardize.py builds

       D = sqrt( sum_j w_j * (loss_j / sigma_j)^2 ),   sigma_j = 1.4826 * MAD

   so MAD-standardization equalises each statistic's SPREAD across the batch. That is exactly
   the wrong thing to do blind: it inflates a statistic whose spread is mostly noise up to
   parity with one whose spread is signal. 7.3 measured that risk directly -- fst_loss is 2%
   noise, pi_loss is 30% -- so equal weights would seat a 30%-noise statistic beside a 2%-noise
   one. This script reports, per statistic:

     - sigma_j across the batch (the number abc_standardize.py will freeze),
     - sigma_j against the 7.3 replicate noise floor -> the signal fraction,
     - rank correlation against each PARAMETER -> does it carry information about `pop` at all,
     - rank correlation against the other losses -> 7.2's double-counting risk, now measurable
       across the prior rather than inferred from the observed matrices.

CAVEAT ON THE NOISE FLOOR (TODO 4, deferred deliberately). It was measured on the OLD Nei
estimator for fst_loss and ibd_loss. Only ONE conversion point exists (fst_loss 0.008715 ->
0.015714, x1.80), and one point is not a floor. Those two rows are therefore an ARGUMENT, not a
measurement, and are printed flagged. pi_loss/dxy_loss/genrel_loss are unaffected by 6.7 and
stand as measured.

Usage:
    python collect_batch.py                        # concatenate + full report
    python collect_batch.py --no-write             # report only, touch nothing
    python collect_batch.py --raw-dir ../out/batch2_raw --out ../out/abc_results_b2.csv
    python collect_batch.py --raw-dir ../out/batch6 --no-write --by-arm   # re-founding ON / OFF
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent.parent / 'Python_Code'))
import ABCAnalysisNoRedis as ABC

import argparse
import csv
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "Python_Code"))
from abc_standardize import robust_sigma  # noqa: E402  -- the EXACT sigma the pass will freeze

# The column layout ABCAnalysisNoRedis.py writes. A file whose header differs is from a different
# code revision and must NOT be pooled (TODO 0: never pool across the fitted-set change).
#
# This constant is the mechanical guard against pooling. Because it is matched EXACTLY, a batch-1
# file and a post-ld_loss file cannot both be read by the same invocation -- one of them always
# fails the header check. Keep it that way: do not "helpfully" accept both layouts.
# Derived from ABCAnalysisNoRedis, which defines the statistic set ONCE (CLAUDE.md 10.2). This
# file was the FOURTH place that bug class showed up: ld_loss was in EXPECTED_FIELDS but missing
# from LOSSES and FITTED, so the pilot parsed perfectly and every analysis section silently
# omitted the statistic the batch existed to measure.
#
# The match stays EXACT, deliberately -- a batch-1 file (12 cols), a pilot file (13) and an
# fc-enabled file (14) must not be poolable. Consequence: COMPUTE_FC here must match the run.
# It defaults ON (2026-09-12), so re-analysing an older batch WITHOUT fc_loss needs COMPUTE_FC=0.
EXPECTED_FIELDS = list(ABC.CSV_FIELDNAMES)
# 2026-09-22: refound_k/refound_m joined the parameter columns (the re-founding toggle, CLAUDE.md
# 7.9.12G). Batch 3 and earlier predate them; read those with --pre-refound, which swaps in the
# old layout for the whole invocation. Still an EXACT match -- the two layouts never pool.
# 2026-10-18: stfst_loss joined the loss columns, LAST (CLAUDE.md 7.9.14B). Batches 6 and 7 predate
# it (16 columns); read them with --pre-stfst. Batch 3 predates both, so --pre-refound drops it too.
# Batch 7 can instead be re-scored WITH the column from its detail files: rescore_stfst.py.
_NO_STFST_LOSSES = [s for s in ABC.LOSS_NAMES if s != "stfst_loss"]
PRE_REFOUND_FIELDS = ["iteration"] + list(ABC.PRE_REFOUND_PARAM_NAMES) + _NO_STFST_LOSSES
PRE_STFST_FIELDS = ["iteration"] + list(ABC.PARAM_NAMES) + _NO_STFST_LOSSES

# Earlier layouts, recognised ONLY so the error message can say which batch a file came from
# instead of "header does not match". Built from the base columns, not from EXPECTED_FIELDS, so
# they stay correct whichever way COMPUTE_FC is set.
_BASE_FIELDS = ["iteration"] + list(ABC.PRE_REFOUND_PARAM_NAMES)
LEGACY_LAYOUTS = {
    "BATCH 1 (12 columns: no ld_loss, no fc_loss)":
        _BASE_FIELDS + [s for s in ABC._BASE_LOSSES if s != "ld_loss"],
    "BATCH 2 / LD pilot (13 columns: ld_loss, no fc_loss)":
        _BASE_FIELDS + list(ABC._BASE_LOSSES),
    "an F_c batch before the re-founding toggle, e.g. batch 3 (14 columns) -- use --pre-refound":
        _BASE_FIELDS + list(ABC._BASE_LOSSES) + ["fc_loss"],
    "a batch before stfst_loss, e.g. batch 6 or 7 (16 columns) -- use --pre-stfst, or "
    "rescore_stfst.py for batch 7":
        ["iteration"] + list(ABC.PARAM_NAMES) + list(ABC._BASE_LOSSES) + ["fc_loss"],
}

LOSSES = list(ABC.LOSS_NAMES)
# 7: the fitted set this batch is being asked to weight. Keep this list in step with
# EXPECTED_FIELDS: a statistic missing here is silently dropped from every section below.
# Hand-set: which statistics ENTER D is a judgement, not a consequence of what is computed.
# BATCH 3 (2026-09-12): pi_loss, fst_loss, fc_loss. ld_loss is computed and RETIRED (CLAUDE.md
# 7.5) -- it stays in LOSSES for the diagnostic sections but must not be weighted. Batch 2 was
# analysed with ["pi_loss", "fst_loss", "ld_loss"]; to re-run that, set this back AND COMPUTE_FC=0.
# 2026-10-03: fc_loss DEMOTED to diagnostic (CLAUDE.md 7.9.14A/E) -- still computed (COMPUTE_FC stays
# ON) and still reported, but not weighted. Batches 3-6 were analysed with fc_loss in this list.
# 2026-10-18: stfst_loss FITTED (CLAUDE.md 7.9.14B). 2026-10-31: DEMOTED to a validation target --
# it leaks 2023 into the hold-out and its leak-free part narrows no prediction. Still computed and
# reported. --pre-refound / --pre-stfst drop it from LOSSES, since those batches have no such column.
# Validated against LOSSES below so a rename cannot leave a dangling name.
FITTED = ["pi_loss", "fst_loss"]
_unknown = [f for f in FITTED if f not in LOSSES]
if _unknown:
    raise SystemExit(f"FITTED names not in LOSSES: {_unknown}. fc_loss needs COMPUTE_FC=1 (the "
                     f"default); an older batch without it needs FITTED edited as well.")
PARAMS = ["pop", "total_migration", "m", "numClusters", "mutation_rate", "refound_k"]

# Replicate noise floor: run-to-run mean pairwise |diff| at IDENTICAL parameters, all five dice
# re-rolled. Re-measured 2026-09-12 by diagnostics/fc_loss_floor.py (CLAUDE.md 7.9.10C): 5 reps at
# POPMULT=5000, m=5e-5, total_migration=0.05, 33 demes, Q=100 constants, through the real
# model() -> calculate_losses(). This REPLACES the 7.3 (old constants, Nei F_st) / 7.5.5 / 7.9.8
# entries, so the old Nei->Hudson scaling assumption is gone: fst_loss and ibd_loss are now
# measured on the Hudson estimator batch 3 uses.
# Caveats: ONE parameter point, and floors are level-dependent -- at POPMULT=2000 fc_loss's is
# ~0.0021 and pi_loss's ~0.011 (7x larger). Section 4 is a sanity check, not a weight (7.4.1).
# Batches 1 and 2 ran at the old constants, so these floors do not describe them.
NOISE_FLOOR = {"pi_loss": 0.00170, "fst_loss": 0.000258, "ld_loss": 0.000429,
               "ibd_loss": 0.000114, "dxy_loss": 0.000096, "genrel_loss": 6.6e-07,
               "fc_loss": 0.00222,
               # stfst_floor.py, 2026-10-18: POPMULT 5000, 33 demes, m 1e-4, tm 0.15, 6 reps --
               # a DIFFERENT parameter point from the rest of this table (CLAUDE.md 7.9.14B)
               "stfst_loss": 0.000529}
NEI_SCALED = {}   # empty since 2026-09-12: the floors above are measured on Hudson F_st

PRIOR_POP = (2000.0, 25000.0)      # ABCAnalysisNoRedis.py -- U(2000, 25000) since 2026-08-26
CLUSTER_MULT = 33                  # numClusters in the CSV is the raw draw; actual count is x33


# ------------------------------------------------------------------ rank statistics

def _rank(x):
    """Ranks with ties averaged."""
    order = np.argsort(x, kind="mergesort")
    xs = x[order]
    r = np.empty(len(x), dtype=float)
    r[order] = np.arange(len(x), dtype=float)
    i = 0
    while i < len(xs):
        j = i
        while j + 1 < len(xs) and xs[j + 1] == xs[i]:
            j += 1
        if j > i:
            r[order[i:j + 1]] = 0.5 * (i + j)
        i = j + 1
    return r


def spearman(x, y):
    """Spearman rho + two-sided p via the Fisher-z normal approximation.

    A normal approximation is fine here and a permutation test is NOT needed -- unlike 7.1/7.2.1,
    where the units were few, coupled sites. These are independent prior draws, n ~ 2500.
    """
    m = np.isfinite(x) & np.isfinite(y)
    n = int(m.sum())
    if n < 5:
        return float("nan"), float("nan")
    rx, ry = _rank(x[m]), _rank(y[m])
    if rx.std() == 0 or ry.std() == 0:
        return float("nan"), float("nan")
    rho = float(np.corrcoef(rx, ry)[0, 1])
    if abs(rho) >= 1.0:
        return rho, 0.0
    z = math.atanh(rho) * math.sqrt(n - 3)
    p = math.erfc(abs(z) / math.sqrt(2.0))
    return rho, p


def stars(p):
    if not np.isfinite(p):
        return "   "
    return "***" if p < 1e-3 else ("** " if p < 1e-2 else ("*  " if p < 0.05 else "   "))


# ------------------------------------------------------------------ loading

def load_jobs(raw_dir, prefix):
    """Read every {prefix}<id>.csv. Returns (jobs, problems).

    jobs: {job_id: [row dicts]} -- rows in file order, header rows stripped.
    """
    jobs, problems = {}, []
    paths = sorted(raw_dir.glob(f"{prefix}*.csv"))
    if not paths:
        raise FileNotFoundError(f"No {prefix}*.csv under {raw_dir.resolve()}")

    width = len(EXPECTED_FIELDS)
    for path in paths:
        stem = path.stem[len(prefix):]
        if not stem.lstrip("-").isdigit():
            problems.append(f"{path.name}: filename tail {stem!r} is not an integer job id -- SKIPPED")
            continue
        jid = int(stem)

        with open(path, newline="", encoding="utf-8") as fh:
            rows = [r for r in csv.reader(fh) if r and any(c.strip() for c in r)]

        hdr_idx = [i for i, r in enumerate(rows) if r == EXPECTED_FIELDS]
        if not hdr_idx:
            got = rows[0] if rows else []
            which = next((name for name, lay in LEGACY_LAYOUTS.items()
                          if rows and rows[0] == lay), None)
            if which:
                problems.append(
                    f"{path.name}: this is a file from {which}, but this invocation expects "
                    f"{len(EXPECTED_FIELDS)} columns (COMPUTE_FC={int(ABC.COMPUTE_FC)}). Batches "
                    f"with different statistic sets MUST NOT be pooled -- point --raw-dir at one "
                    f"batch, and set COMPUTE_FC (and FITTED) to match it.")
                continue
            problems.append(f"{path.name}: no header matching the expected layout (first row: {got}) "
                            f"-- DIFFERENT CODE REVISION? not pooled")
            continue
        if hdr_idx[0] != 0:
            problems.append(f"{path.name}: header is at line {hdr_idx[0]}, not line 0")
        if len(hdr_idx) > 1:
            problems.append(f"{path.name}: {len(hdr_idx)} header rows -- the file was appended to "
                            f"more than once (a re-run wrote into an existing file)")

        skip = set(hdr_idx)
        data = []
        for i, r in enumerate(rows):
            if i in skip:
                continue
            if len(r) != width:
                problems.append(f"{path.name} line {i}: {len(r)} fields, expected {width} -- row dropped")
                continue
            data.append(dict(zip(EXPECTED_FIELDS, r)))

        if jid in jobs:
            problems.append(f"job id {jid} seen twice -- rows CONCATENATED. Duplicate ids re-draw "
                            f"identical parameters (np.random.seed(job_id)) and bias the pool.")
            jobs[jid].extend(data)
        else:
            jobs[jid] = data
    return jobs, problems


def to_arrays(jobs):
    """Flatten to {column: np.array}, plus a job_id column."""
    cols = {c: [] for c in EXPECTED_FIELDS}
    jid_col = []
    for jid in sorted(jobs):
        for row in jobs[jid]:
            jid_col.append(jid)
            for c in EXPECTED_FIELDS:
                cols[c].append(row[c])
    out = {"job_id": np.asarray(jid_col, dtype=float)}
    for c in EXPECTED_FIELDS:
        out[c] = np.asarray([float(v) if v not in ("", "nan", "NaN") else np.nan
                             for v in cols[c]], dtype=float)
    return out


# ------------------------------------------------------------------ report sections

def report_inventory(jobs, problems, expect_trials):
    print("=" * 78)
    print("1. INVENTORY")
    print("=" * 78)
    ids = sorted(jobs)
    if not ids:
        # Every file was rejected. Almost always the header guard doing its job -- pointing this
        # at a batch with a different fitted-statistic set -- so say so instead of an IndexError.
        print(f"  files parsed        : 0  <-- NOTHING READ")
        print(f"\n  {len(problems)} file(s) rejected. First few:")
        for pr in problems[:5]:
            print(f"    - {pr}")
        if len(problems) > 5:
            print(f"    ... and {len(problems) - 5} more")
        raise SystemExit(
            "\nNo usable rows. If the files are from a batch with a different statistic set, that "
            "is CORRECT and deliberate: the header match is exact so batches cannot be pooled. "
            "Point --raw-dir at a single batch and set COMPUTE_FC to match it (batches 1 and 2: "
            "COMPUTE_FC=0; batch 3 onward: the default).")
    counts = {j: len(jobs[j]) for j in ids}
    total = sum(counts.values())
    print(f"  files parsed        : {len(ids)}")
    print(f"  job id range        : {ids[0]} .. {ids[-1]}")
    print(f"  data rows total     : {total}")
    print(f"  rows/job expected   : {expect_trials}")

    missing = [j for j in range(ids[0], ids[-1] + 1) if j not in counts]
    short = sorted(j for j in ids if counts[j] < expect_trials)
    over = sorted(j for j in ids if counts[j] > expect_trials)

    hist = {}
    for n in counts.values():
        hist[n] = hist.get(n, 0) + 1
    print(f"  rows/job histogram  : " +
          ", ".join(f"{n} rows x{hist[n]} jobs" for n in sorted(hist)))

    lost = len(missing) * expect_trials + sum(expect_trials - counts[j] for j in short)
    ideal = (ids[-1] - ids[0] + 1) * expect_trials
    print(f"  trials lost         : {lost} of {ideal} ({100.0 * lost / ideal:.2f}%)")

    if missing:
        print(f"\n  !! {len(missing)} job id(s) ABSENT -- no file at all: {missing}")
        print("     A whole job died (OOM kills the process outright) or its transfer failed.")
        print("     These are INVISIBLE to the `pop` analysis below: no rows means no recorded")
        print("     parameters, so a high-`pop` OOM cannot be distinguished from a random")
        print("     eviction. Check the HTCondor log for these ids before concluding.")
    if short:
        print(f"\n  !! {len(short)} job(s) SHORT of {expect_trials} rows: "
              f"{[(j, counts[j]) for j in short]}")
        print("     A failed trial writes no row and the job continues, so these are per-trial")
        print("     failures, not evictions. See section 2 for whether they track `pop`.")
    if over:
        print(f"\n  !! {len(over)} job(s) with MORE than {expect_trials} rows: "
              f"{[(j, counts[j]) for j in over]} -- a re-run appended to an existing file.")
    if not missing and not short and not over:
        print(f"\n  OK: every job in range wrote exactly {expect_trials} rows.")

    if problems:
        print(f"\n  PARSE PROBLEMS ({len(problems)}):")
        for p in problems[:40]:
            print(f"    - {p}")
        if len(problems) > 40:
            print(f"    ... and {len(problems) - 40} more")
    return counts, missing, short


def report_failures(A, jobs, counts, short, expect_trials):
    print()
    print("=" * 78)
    print("2. DID FAILURES TRACK `pop`?  (the 3.1 memory signature)")
    print("=" * 78)
    if not short:
        print("  No short jobs -- no per-trial failures to attribute. Nothing to test.")
        print("  (Absent jobs, if any, remain untestable here -- see section 1.)")
        return
    # Compare the pop distribution of rows from complete vs short jobs. A per-trial failure
    # concentrated at high pop leaves the SURVIVING rows of those jobs skewed low.
    jid = A["job_id"]
    pop = A["pop"]
    short_set = set(short)
    m_short = np.array([j in short_set for j in jid])
    if m_short.sum() == 0:
        print("  Short jobs contributed no rows at all.")
        return
    print(f"  rows from complete jobs: {int((~m_short).sum())}   "
          f"median pop = {np.median(pop[~m_short]):.0f}")
    print(f"  rows from short jobs   : {int(m_short.sum())}   "
          f"median pop = {np.median(pop[m_short]):.0f}")
    rho, p = spearman(np.array([float(counts[j]) for j in sorted(counts)]),
                      np.array([np.median([float(r["pop"]) for r in jobs[j]]) if jobs[j] else np.nan
                                for j in sorted(counts)]))
    print(f"  spearman(rows written, job median pop) = {rho:+.3f}  p={p:.3g} {stars(p)}")
    print("  A strong NEGATIVE rho means big draws failed -> the 3.1 extrapolation is wrong and")
    print("  the pool is biased toward small POPMULT. Re-size request_memory before batch 2.")


def report_coverage(A):
    print()
    print("=" * 78)
    print("3. PRIOR COVERAGE")
    print("=" * 78)
    pop = A["pop"]
    lo, hi = PRIOR_POP
    n = len(pop)
    print(f"  pop ~ U({lo:.0f}, {hi:.0f}) | n={n}  min={pop.min():.0f}  "
          f"max={pop.max():.0f}  median={np.median(pop):.0f}")
    edges = np.linspace(lo, hi, 11)
    cnt, _ = np.histogram(pop, bins=edges)
    exp = n / 10.0
    print(f"  deciles of the prior (expected {exp:.1f} each):")
    for k in range(10):
        z = (cnt[k] - exp) / math.sqrt(exp)
        bar = "#" * int(round(40.0 * cnt[k] / max(cnt.max(), 1)))
        flag = "  <-- DEFICIT" if z < -3 else ""
        print(f"    {edges[k]:7.0f}-{edges[k+1]:7.0f} {cnt[k]:5d}  z={z:+5.2f} {bar}{flag}")
    print("  A deficit in the TOP decile is the memory signature: draws near the ceiling died.")
    print("  Note this can only show PER-TRIAL failures -- a job lost whole leaves no row here.")

    print()
    for p_ in ["total_migration", "m", "mutation_rate"]:
        v = A[p_]
        print(f"  {p_:16s} min={v.min():.4g}  median={np.median(v):.4g}  max={v.max():.4g}")
    nc = A["numClusters"]
    vals, cts = np.unique(nc[np.isfinite(nc)], return_counts=True)
    print(f"  {'numClusters':16s} " +
          ", ".join(f"{int(v)} (={int(v) * CLUSTER_MULT} demes): {c}" for v, c in zip(vals, cts)))


def report_statistics(A):
    print()
    print("=" * 78)
    print("4. PER-STATISTIC SCALE vs THE 7.3 NOISE FLOOR")
    print("=" * 78)
    print("  sigma = 1.4826*MAD across the batch -- the value abc_standardize.py freezes.")
    print("  floor = run-to-run mean|diff| at identical parameters (7.9.10C: POPMULT=5000, Q=100).")
    print("  signal frac = 1 - (floor/sigma)^2 : the share of the batch spread that is NOT noise.")
    print()
    print(f"  {'statistic':12s} {'median':>10s} {'sigma':>10s} {'floor':>10s} "
          f"{'floor/sig':>10s} {'sig.frac':>9s}  note")
    rows = {}
    for s in LOSSES:
        v = A[s]
        sig = robust_sigma(v)
        floor = NOISE_FLOOR[s]
        note = ""
        if s in NEI_SCALED:
            floor *= NEI_SCALED[s]
            note = f"floor SCALED x{NEI_SCALED[s]} (Nei->Hudson, ASSUMED)"
        frac = 1.0 - (floor / sig) ** 2 if np.isfinite(sig) and sig > 0 else np.nan
        rows[s] = {"sigma": sig, "floor": floor, "frac": frac}
        print(f"  {s:12s} {np.median(v):10.6f} {sig:10.6f} {floor:10.6f} "
              f"{floor / sig:10.3f} {frac:9.3f}  {note}")
    print()
    print("  Read this as: two statistics with equal sigma contribute equally to D after")
    print("  standardization, no matter how much of that sigma is noise.")
    return rows


def report_information(A):
    print()
    print("=" * 78)
    print("5. DOES EACH STATISTIC CARRY PARAMETER INFORMATION?  (spearman rho, p)")
    print("=" * 78)
    print("  The decisive column is `pop` -- 7.2.1 put essentially the whole inference on it.")
    print(f"  {'statistic':12s} " + " ".join(f"{p:>18s}" for p in PARAMS))
    for s in LOSSES:
        cells = []
        for p_ in PARAMS:
            rho, p = spearman(A[s], A[p_])
            cells.append(f"{rho:+.3f}{stars(p):>4s}".rjust(18))
        print(f"  {s:12s} " + " ".join(cells))
    print("  *** p<0.001  ** p<0.01  * p<0.05")

    print()
    print("=" * 78)
    print("6. ARE THE LOSSES REDUNDANT?  (7.2 double-counting)")
    print("=" * 78)
    print("  pi and F_st are strongly correlated in the OBSERVED data (r = -0.72 in 2015,")
    print("  -0.92 in 2023). This is the across-prior version -- measured, not inferred.")
    print(f"  {'':12s} " + " ".join(f"{s:>12s}" for s in LOSSES))
    for a in LOSSES:
        cells = []
        for b in LOSSES:
            if a == b:
                cells.append(f"{'--':>12s}")
            else:
                rho, _ = spearman(A[a], A[b])
                cells.append(f"{rho:+12.3f}")
        print(f"  {a:12s} " + " ".join(cells))


def _zrank(v):
    r = _rank(v)
    return (r - r.mean()) / r.std()


def report_decomposition(A):
    """Rank-space variance decomposition of each loss onto the parameters.

    Section 4's "signal fraction" (1 - (floor/sigma)^2) is NOT the right weighting input, and
    this section is why. It only separates batch spread from REPLICATE noise -- it counts
    variance driven by the mu nuisance draw as signal. mu is a nuisance dimension deliberately
    (TODO 1a): it is kept free to absorb the calibration's own uncertainty, and only theta=4Nmu
    is ever reported. Variance a statistic derives from mu is not information about demography;
    weighting on it puts the mu draw into D.
    """
    print()
    print("=" * 78)
    print("7. VARIANCE DECOMPOSITION -- what actually drives each loss")
    print("=" * 78)
    print("  Rank-space multiple regression of each loss on all five parameters.")
    print("  R2_tot = share of batch spread the parameters explain at all; the remainder is")
    print("  replicate noise plus nonlinearity. Columns are UNIQUE R2 (what dropping that")
    print("  parameter costs), so they do not sum to R2_tot when parameters are correlated.")
    print()
    n = len(A["pop"])
    # A parameter that was FIXED for this batch has zero rank variance, so _zrank divides by 0
    # and the design matrix goes singular. Drop it rather than crash: mutation_rate became a
    # constant on 2026-09-09 (ABCAnalysisNoRedis.py), so batch 3 onward has four free parameters
    # and pre-2026-09-09 batches still have five. Report which, so a SILENTLY fixed parameter
    # (a bug) is as visible as a deliberately fixed one.
    params = [p for p in PARAMS if float(np.std(_rank(A[p]))) > 0]
    fixed = [p for p in PARAMS if p not in params]
    if fixed:
        print("  FIXED in this batch (zero variance, excluded from the regression): " +
              ", ".join(f"{p}={A[p][0]:.6g}" for p in fixed))
        print()
    X = np.column_stack([np.ones(n)] + [_zrank(A[p]) for p in params])
    hdr = f"  {'loss':12s} {'R2_tot':>7s} " + " ".join(f"{p[:10]:>11s}" for p in params)
    print(hdr)
    print("  " + "-" * (len(hdr) - 2))

    out = {}
    for s in LOSSES:
        y = _zrank(A[s])
        sst = float(np.sum((y - y.mean()) ** 2))
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        r2 = 1.0 - float(np.sum((y - X @ beta) ** 2)) / sst
        uniq = {}
        for k, p_ in enumerate(params):
            cols = [0] + [j + 1 for j in range(len(params)) if j != k]
            Xr = X[:, cols]
            b2, *_ = np.linalg.lstsq(Xr, y, rcond=None)
            uniq[p_] = r2 - (1.0 - float(np.sum((y - Xr @ b2) ** 2)) / sst)
        demog = sum(max(0.0, uniq[p_]) for p_ in params if p_ != "mutation_rate")
        out[s] = {"r2": r2, "uniq": uniq, "demographic": demog,
                  "nuisance": max(0.0, uniq.get("mutation_rate", 0.0))}
        print(f"  {s:12s} {r2:7.3f} " + " ".join(f"{uniq[p_]:11.3f}" for p_ in params))

    print()
    print(f"  {'loss':12s} {'demographic':>12s} {'mu-nuisance':>12s} {'unexplained':>12s}")
    for s in LOSSES:
        d = out[s]
        print(f"  {s:12s} {d['demographic']:12.4f} {d['nuisance']:12.4f} {1 - d['r2']:12.3f}")
    print()
    print("  'demographic' = unique R2 of pop + total_migration + m + numClusters. THIS is the")
    print("  share of a statistic's spread that carries information the pass is trying to infer.")
    return out


def report_gradient(A, param="pop", edges=None, label=None):
    """Median loss by `param` bin -- does the fitted set actually resolve the parameter, and does its
    preference run into the ceiling? TODO 4 asks whether the N marginal escapes the prior; a
    gradient still falling in the top bin is the warning sign, since 6.7 already had to raise
    the ceiling once for exactly this reason. Defaults to `pop` over PRIOR_POP deciles; the
    per-arm report also runs it on refound_k over log-spaced bins (TODO: the K ceiling)."""
    if edges is None:
        edges = np.linspace(*PRIOR_POP, 11)
    nb = len(edges) - 1
    print()
    print("=" * 78)
    print(label or f"8. LOSS GRADIENT IN `{param}`  (median per bin, raw units)")
    print("=" * 78)
    idx = np.clip(np.digitize(A[param], edges) - 1, 0, nb - 1)
    print(f"  {param + ' bin':>17s} {'n':>5s} " + " ".join(f"{s[:10]:>11s}" for s in LOSSES))
    meds = {s: [] for s in LOSSES}
    counts = []
    for k in range(nb):
        m = idx == k
        counts.append(int(m.sum()))
        for s in LOSSES:
            meds[s].append(float(np.median(A[s][m])) if m.any() else np.nan)
        row = " ".join(f"{meds[s][-1]:11.6f}" for s in LOSSES)
        print(f"  {edges[k]:7.4g}-{edges[k+1]:7.4g} {int(m.sum()):5d} {row}")
    print()
    print("  Bin medians carry their own error: SE(median) ~ 1.2533*sigma/sqrt(n). Differences")
    print("  smaller than that are not a turning point, however suggestive the ordering looks.")
    for s in FITTED:
        v = np.asarray(meds[s])
        # per-bin SE, since log-spaced K bins are not equally filled
        ses = np.array([1.2533 * scale_sigma(A[s][idx == k]) / math.sqrt(max(counts[k], 1))
                        for k in range(nb)])
        # nan-aware: an empty bin (small batches) has a NaN median, and np.argmin
        # returns the first NaN's index -- reporting the empty bin as the minimum.
        best = int(np.nanargmin(v))
        se = float(ses[best])
        flat = [k + 1 for k in range(nb) if v[k] - np.nanmin(v) < se]
        print(f"  {s:10s} min at bin {best + 1} ({edges[best]:.4g}-{edges[best+1]:.4g}), "
              f"SE(median)~{se:.6f}")
        print(f"  {'':10s} bins within 1 SE of the minimum: {flat}")
        drop = v[-2] - v[-1]
        se2 = math.hypot(ses[-1], ses[-2])
        tail = "FALLING at the ceiling -- prior may still truncate" if drop > se2 else                "flat/rising at the ceiling -- no evidence the prior truncates"
        print(f"  {'':10s} top bin: {tail}  (last step {-drop:+.6f}, SE {se2:.6f})")
    print("  A minimum in the top bin with the curve STILL FALLING means the prior is truncating")
    print("  the marginal -- the failure 6.7 caught at POPMULT_MAX=12000. A flat tail instead")
    print("  means the ceiling is adequate but the marginal is broad, not sharply peaked.")


def scale_sigma(v):
    s = robust_sigma(v)
    return s if np.isfinite(s) else float(np.nanstd(v))


def report_recommendation(scale_rows, decomp, A):
    print()
    print("=" * 78)
    print("9. SUGGESTED WEIGHTS for abc_standardize.py")
    print("=" * 78)
    print("  Rule: weight each fitted statistic by the share of its batch spread that is")
    print("  DEMOGRAPHIC signal (5b), not merely non-noise (4). The two disagree whenever a")
    print("  statistic loads on the mu nuisance draw, which is exactly pi's situation.")
    print()
    dem = {s: decomp[s]["demographic"] for s in FITTED}
    tot = sum(dem.values())
    print(f"  FITTED_STATS = {FITTED}")
    if tot <= 0:
        print("  !! No fitted statistic carries demographic signal. Do not run the pass on this.")
        return
    print("  WEIGHTS = {")
    for s in FITTED:
        print(f"      {s!r}: {dem[s] / tot:.3f},        # demographic R2 {dem[s]:.4f}, "
              f"sigma {scale_rows[s]['sigma']:.6f}")
    print("  }")
    print()
    naive = {s: max(0.0, scale_rows[s]["frac"]) for s in FITTED}
    ntot = sum(naive.values())
    print("  For contrast, the two weightings this batch rules out:")
    print(f"    equal weights            : " +
          "  ".join(f"{s}={1.0 / len(FITTED):.3f}" for s in FITTED))
    if ntot > 0:
        print(f"    noise-floor rule only (4): " +
              "  ".join(f"{s}={naive[s] / ntot:.3f}" for s in FITTED))
    print("  In batches 1-2 both over-weighted pi because its spread was mostly the mu draw. mu is")
    print("  FIXED from batch 3, so compare the three rows rather than assuming that still holds.")
    print()
    print("  The floors in section 4 are one parameter point (7.9.10C). They do not enter this")
    print("  rule -- these weights come from section 7, which needs no floor at all. Use the floor")
    print("  as a VETO only (7.4.1): a fitted statistic whose floor/sigma nears 1 should be dropped.")


# ------------------------------------------------------------------ per-arm (TODO 9.6 step 4)

# refound_k ~ loguniform(10, 400) floored (ABCAnalysisNoRedis REFOUND_*). Log-spaced so each bin
# holds about the same prior mass.
K_EDGES = np.geomspace(10.0, 400.0, 9)


def subset(A, mask):
    return {c: v[mask] for c, v in A.items()}


def report_arm(A, name):
    """Sections 3-9 on ONE re-founding arm. The pooled report mixes two model structures, and
    refound_k's rank ties every OFF row at the bottom, so its K column is mostly an ON/OFF
    indicator. Within an arm that confound is gone: OFF has K fixed (the decomposition drops it)
    and ON has K spread log-uniformly, so its unique R2 is a real K effect.

    CAVEAT carried into every per-arm number: the NOISE_FLOOR constants were measured under
    persistent demes at POPMULT 5000. The re-founding floors (7.9.12H, K=40/100 at POPMULT 2000)
    are in out/fc_loss_floor_refound_k*.jsonl and are NOT used here, so section 4's floor/sigma
    for the ON arm is indicative only. Weights come from section 7 anyway."""
    print()
    print("#" * 78)
    print(f"#  ARM: {name}   ({len(A['pop'])} trials)")
    print("#" * 78)
    report_coverage(A)
    scale_rows = report_statistics(A)
    report_information(A)
    decomp = report_decomposition(A)
    report_gradient(A)
    if np.std(A["refound_k"]) > 0:
        report_gradient(A, "refound_k", K_EDGES,
                        label="8b. LOSS GRADIENT IN `refound_k`  (median per log-spaced bin)")
    report_recommendation(scale_rows, decomp, A)
    return decomp


# ------------------------------------------------------------------ main

def write_concat(A, out_path):
    n = len(A["job_id"])
    fields = ["job_id"] + EXPECTED_FIELDS

    # Refuse to overwrite a pooled file from a DIFFERENT batch. --out defaults to
    # ../out/abc_results.csv, which is batch 1's pooled result, so collecting a new batch and
    # forgetting --out would destroy it in one command. The header identifies the layout.
    if out_path.exists() and out_path.stat().st_size > 0:
        with open(out_path, newline="", encoding="utf-8") as fh:
            existing = next(csv.reader(fh), [])
        if existing and existing != fields:
            raise SystemExit(
                f"{out_path} already holds a pooled batch with a DIFFERENT column layout:\n"
                f"  existing: {existing}\n  writing : {fields}\n"
                f"Overwriting it would destroy that batch's results, and the two must not be "
                f"pooled anyway. Pass --out with a new path (e.g. ../out/batch2/abc_results_pilot.csv).")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(fields)
        for i in range(n):
            w.writerow([int(A["job_id"][i]), int(A["iteration"][i])] +
                       [repr(float(A[c][i])) for c in EXPECTED_FIELDS[1:]])
    print(f"\nWrote {n} rows + header -> {out_path}")
    print(f"  Columns: job_id (recovered from filename) + the {len(EXPECTED_FIELDS)} written by "
          f"ABCAnalysisNoRedis.py.")
    print(f"  Point abc_standardize.py::RESULTS_CSV at {out_path}; it ignores the extra column.")


def main():
    p = argparse.ArgumentParser()
    # Defaults point at BATCH 3 (the F_c pilot, 2026-09-12). Older batches need both paths passed
    # explicitly AND COMPUTE_FC=0 -- write_concat refuses to overwrite a different layout anyway.
    # Batch 3 itself now needs --pre-refound (it predates the refound_k/refound_m columns).
    p.add_argument("--raw-dir", default="../out/batch3_raw")
    # NOT ../out/abc_results.csv -- that is each CHTC job's own write path, and a tracked
    # file there is cloned into every job and appended to (CLAUDE.md 7.6.0).
    p.add_argument("--out", default="../out/batch3/abc_results.csv")
    p.add_argument("--prefix", default="abc_results_")
    p.add_argument("--expect-trials", type=int, default=5)
    p.add_argument("--no-write", action="store_true", help="report only; write nothing")
    p.add_argument("--pre-refound", action="store_true",
                   help="read a batch from before the re-founding toggle (batch 3 and earlier)")
    p.add_argument("--pre-stfst", action="store_true",
                   help="read a batch from before stfst_loss (batches 6 and 7, 16 columns)")
    p.add_argument("--by-arm", action="store_true",
                   help="run sections 3-9 separately on the re-founding ON and OFF arms "
                        "instead of pooled (TODO 9.6 step 4)")
    args = p.parse_args()

    global EXPECTED_FIELDS, PARAMS
    if args.pre_refound and args.pre_stfst:
        raise SystemExit("--pre-refound already implies no stfst_loss; pass one of the two.")
    if args.pre_refound:
        EXPECTED_FIELDS = PRE_REFOUND_FIELDS
        PARAMS = [c for c in PARAMS if c in EXPECTED_FIELDS]
    elif args.pre_stfst:
        EXPECTED_FIELDS = PRE_STFST_FIELDS
    if args.pre_refound or args.pre_stfst:
        # in place: every report section reads these module-level lists
        LOSSES.remove("stfst_loss")
        if "stfst_loss" in FITTED:
            FITTED.remove("stfst_loss")

    raw_dir = Path(args.raw_dir)
    out_path = Path(args.out)

    jobs, problems = load_jobs(raw_dir, args.prefix)
    counts, missing, short = report_inventory(jobs, problems, args.expect_trials)
    A = to_arrays(jobs)
    if "refound_k" in A:
        on = A["refound_k"] >= 0
        print()
        print(f"  RE-FOUNDING ARMS: {int(on.sum())} ON, {int((~on).sum())} OFF (refound_k = -1).")
        if on.any() and (~on).any():
            if not args.by_arm:
                print("  !! The sections below POOL BOTH ARMS. They are different model structures, so read")
                print("  !! them as a first look only: refound_k's rank puts every OFF trial tied at the")
                print("  !! bottom, so its column acts as an ON/OFF indicator plus K. Use --by-arm.")
    report_failures(A, jobs, counts, short, args.expect_trials)
    if args.by_arm:
        if "refound_k" not in A:
            raise SystemExit("--by-arm needs the refound_k column; this batch predates the toggle.")
        on = A["refound_k"] >= 0
        for name, mask in (("RE-FOUNDING ON (refound_k >= 1)", on),
                           ("RE-FOUNDING OFF (persistent demes, refound_k = -1)", ~on)):
            if mask.sum() < 20:
                print(f"\n  {name}: only {int(mask.sum())} trials -- skipped.")
                continue
            report_arm(subset(A, mask), name)
    else:
        report_coverage(A)
        scale_rows = report_statistics(A)
        report_information(A)
        decomp = report_decomposition(A)
        report_gradient(A)
        report_recommendation(scale_rows, decomp, A)

    if args.no_write:
        print("\n--no-write: nothing written.")
    else:
        if out_path.exists():
            print(f"\n!! {out_path} already exists -- OVERWRITING. TODO 0: never pool results "
                  f"across the 07-28/07-29 fitted-set change or the 6.7 F_st fix.")
        write_concat(A, out_path)


if __name__ == "__main__":
    main()
