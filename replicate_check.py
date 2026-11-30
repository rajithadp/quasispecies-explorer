"""How reproducible are variant calls between the two replicate libraries of each specimen?

Example
  python replicate_check.py --runs rvtn_103001.tsv --dir rvtn --out rvtn_rep --merged-dir rvtn_merged

--runs is a table with one row per run (columns run_accession, specimen, replicate by default; change with --run-column,
--specimen-column, --replicate-column). The iVar tables are read from <dir>/<run>.variants.tsv.
Prints how many calls of each frequency, and of each change type, are found again in the other replicate. Writes
<out>_by_bin.tsv, <out>_by_class.tsv, <out>_specimens.tsv, <out>_calls.tsv and <out>.png. With --merged-dir it also writes,
for every specimen, an iVar-style table <specimen>.variants.tsv with only the variants called in BOTH replicates
(frequency = their mean), which the other tools (track_variants.py, variant_groups.py, ...) can read.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

from quasigraph.replicates import (merge_replicates, pair_observations, pairs_from_table, plot_reproduction,
                                   reproduction_by_bin, reproduction_by_class, specimen_summary, to_ivar_text)
from quasigraph.sites import read_ivar_variants


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", required=True)
    ap.add_argument("--dir", required=True, help="folder with <run>.variants.tsv files")
    ap.add_argument("--run-column", default="run_accession")
    ap.add_argument("--specimen-column", default="specimen")
    ap.add_argument("--replicate-column", default="replicate")
    ap.add_argument("--min-freq", type=float, default=0.01)
    ap.add_argument("--min-depth", type=int, default=200)
    ap.add_argument("--max-low-freq", type=float, default=0.05, help="upper limit of the 'low-frequency' class table (default 0.05)")
    ap.add_argument("--merged-dir", help="write per-specimen tables with the variants found in both replicates")
    ap.add_argument("--out", default="replicates")
    args = ap.parse_args(argv)
    try:
        runs = pd.read_csv(args.runs, sep="\t", dtype=str)
        for c in (args.run_column, args.specimen_column, args.replicate_column):
            if c not in runs.columns:
                raise ValueError(f"the runs table has no '{c}' column (columns: {', '.join(runs.columns)})")
        pairs, skipped = pairs_from_table(runs, args.run_column, args.specimen_column, args.replicate_column)
        if not pairs:
            raise ValueError("no specimen has exactly two replicate runs")
        tables, obs = {}, []
        for sp, (r1, r2, l1, l2) in pairs.items():
            for r in (r1, r2):
                f = Path(args.dir) / f"{r}.variants.tsv"
                if not f.exists():
                    raise ValueError(f"missing {f}")
                tables[r] = read_ivar_variants(f.read_text())
            obs += pair_observations(tables[r1], tables[r2], sp, args.min_freq, args.min_depth, (l1, l2))
        obs = pd.DataFrame(obs, columns=["specimen", "source", "position", "ref", "alt", "freq", "depth", "is_indel", "oxidative",
                                         "reproduced", "freq_other"])
        labels = sorted({v[2] for v in pairs.values()} | {v[3] for v in pairs.values()})
    except (ValueError, OSError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 2
    by_bin = reproduction_by_bin(obs)
    by_class = reproduction_by_class(obs, args.min_freq, args.max_low_freq)
    summary = specimen_summary(obs, tuple(labels[:2]) if len(labels) == 2 else ("A", "B"))
    fmt = lambda t: t.assign(rate=t["rate"].map("{:.0%}".format), ci_low=t["ci_low"].map("{:.0%}".format),
                             ci_high=t["ci_high"].map("{:.0%}".format))
    print(f"{len(pairs)} specimens with two replicates" + (f" ({len(skipped)} skipped: {', '.join(skipped)})" if skipped else "")
          + f"; calls need frequency >= {100 * args.min_freq:g}% and depth >= {args.min_depth}\n")
    print("Share of single-base calls found again in the other replicate, by frequency:")
    print(fmt(by_bin).to_string(index=False))
    print(f"\nLow-frequency calls ({100 * args.min_freq:g}% to {100 * args.max_low_freq:g}%) by type of change:")
    print(fmt(by_class).to_string(index=False))
    print("\nPer specimen (calls / of which found in the other replicate):")
    print(summary.to_string(index=False))
    obs.to_csv(f"{args.out}_calls.tsv", sep="\t", index=False)
    by_bin.to_csv(f"{args.out}_by_bin.tsv", sep="\t", index=False)
    by_class.to_csv(f"{args.out}_by_class.tsv", sep="\t", index=False)
    summary.to_csv(f"{args.out}_specimens.tsv", sep="\t", index=False)
    plot_reproduction(by_bin, by_class).savefig(f"{args.out}.png", dpi=150)
    msg = f"\nwrote {args.out}_by_bin.tsv, {args.out}_by_class.tsv, {args.out}_specimens.tsv, {args.out}_calls.tsv and {args.out}.png"
    if args.merged_dir:
        Path(args.merged_dir).mkdir(parents=True, exist_ok=True)
        for sp, (r1, r2, _, _) in pairs.items():
            (Path(args.merged_dir) / f"{sp}.variants.tsv").write_text(
                to_ivar_text(merge_replicates(tables[r1], tables[r2], args.min_freq, args.min_depth)))
        msg += f"\nwrote {len(pairs)} merged tables to {args.merged_dir}"
    print(msg)
    print("Reproduction is evidence of a real variant, not proof: damage before library preparation reproduces too, and a "
          "variant missing from the other replicate may sit where that replicate was poorly covered.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
