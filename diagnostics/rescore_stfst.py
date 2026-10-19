"""Add stfst_loss to a batch that predates it, from the per-pair files its trials kept.

stfst_loss became a fitted loss on 2026-10-18 (CLAUDE.md 7.9.14B). Batch 7 ran a revision that
already wrote data/Output_Data/spatiotemporal_fst.csv and copied it into every trial's detail
folder, but had no stfst_loss column. This reads each job's 16-column abc_results_<job>.csv,
scores every row with ABC._stfst_loss -- the production function, against the production target
-- from detailed_sim_results_<job>/run<iteration+1>/spatiotemporal_fst.csv, and writes the
17-column file (ABC.CSV_FIELDNAMES) to --out-dir under the same name, so collect_batch.py reads it
without --pre-stfst. Every other column is copied unchanged. Batches 3 and 6 kept no per-pair file
and cannot be re-scored this way.

Raises on a missing detail file or a header that is not exactly the 16-column layout. Writes only
under --out-dir; never touches the raw batch.

Usage (from diagnostics/):
    python rescore_stfst.py --raw-dir ../out/batch7 --out-dir ../out/batch7_stfst
"""
import argparse
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "Python_Code"))
import ABCAnalysisNoRedis as ABC   # noqa: E402
import stfst_common as stc         # noqa: E402

OLD_FIELDS = [f for f in ABC.CSV_FIELDNAMES if f != "stfst_loss"]


def main(a):
    if "stfst_loss" not in ABC.CSV_FIELDNAMES or ABC.CSV_FIELDNAMES[-1] != "stfst_loss":
        raise SystemExit("ABC.CSV_FIELDNAMES has no trailing stfst_loss -- wrong code revision")
    raw, out = Path(a.raw_dir), Path(a.out_dir)
    if out.resolve() == raw.resolve():
        raise SystemExit("--out-dir must differ from --raw-dir")
    out.mkdir(parents=True, exist_ok=True)
    obs = ABC.getObservedData()["stfst"]
    paths = sorted(raw.glob("abc_results_*.csv"))
    if not paths:
        raise SystemExit(f"no abc_results_*.csv under {raw}")
    n_rows = 0
    for path in paths:
        job = path.stem[len("abc_results_"):]
        with open(path, newline="", encoding="utf-8") as f:
            rows = [r for r in csv.reader(f) if r and any(c.strip() for c in r)]
        if not rows or rows[0] != OLD_FIELDS:
            raise SystemExit(f"{path.name}: header is not the 16-column pre-stfst layout")
        with open(out / path.name, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(ABC.CSV_FIELDNAMES)
            for r in rows[1:]:
                if r == OLD_FIELDS:
                    raise SystemExit(f"{path.name}: repeated header row -- fix the raw file first")
                d = dict(zip(OLD_FIELDS, r))
                pairs = raw / f"detailed_sim_results_{job}" / f"run{int(d['iteration']) + 1}" / ABC.STFST_SIM.name
                if not pairs.exists():
                    raise FileNotFoundError(pairs)
                w.writerow(r + [repr(ABC._stfst_loss(obs, stc.read_pairs(pairs)))])
                n_rows += 1
    print(f"{len(paths)} job files, {n_rows} rows -> {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    main(ap.parse_args())
