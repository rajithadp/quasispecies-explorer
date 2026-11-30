"""Follow variants over time in samples from one patient.

Example
  python track_variants.py --variants kemp/*.variants.tsv --metadata kemp_runs.tsv \\
      --ref MN908947.3.fasta --gff MN908947.3.gff3 --min-range 0.3 --out kemp_traj

Samples are ordered by their collection date (metadata column --date-column, matched on --id-column). Prints the
single-base variants whose frequency changes by at least --min-range, with gene and amino-acid change, and lists
insertions/deletions with the same range separately (they are not annotated or drawn). Writes <out>.tsv (frequency of
every variant in every sample, in date order), <out>_dynamic.tsv and <out>.png. A variant "not called" in a sample is
below --min-freq or the position was poorly covered; the tables cannot tell which. G>T / C>A changes are flagged,
not removed.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

from quasigraph.compare import run_id_from_path
from quasigraph.pipeline_utils import read_first_fasta_sequence
from quasigraph.sites import read_ivar_variants
from quasigraph.trajectory import frequency_matrix, order_samples, plot_trajectories, shallow_mask, summarize_trajectories


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variants", nargs="+", required=True, help="iVar variants tables, one per sample")
    ap.add_argument("--metadata", required=True, help="tab-separated table with sample ids and collection dates")
    ap.add_argument("--id-column", default="run_accession")
    ap.add_argument("--date-column", default="collection_date")
    ap.add_argument("--ref", help="reference FASTA (needed with --gff)")
    ap.add_argument("--gff", help="GFF3 to label each change with gene and amino-acid effect")
    ap.add_argument("--min-freq", type=float, default=0.02)
    ap.add_argument("--min-depth", type=int, default=100)
    ap.add_argument("--min-range", type=float, default=0.3, help="smallest frequency change to report (default 0.3)")
    ap.add_argument("--max-lines", type=int, default=12, help="most variants to draw (default 12)")
    ap.add_argument("--out", default="traj")
    args = ap.parse_args(argv)
    try:
        ann = None
        if args.gff:
            if not args.ref:
                raise ValueError("--gff needs --ref")
            from quasigraph.annotation import Annotator, parse_gff
            cds = parse_gff(Path(args.gff).read_text())
            if not cds:
                raise ValueError(f"no CDS features found in {args.gff}")
            ann = Annotator(cds, read_first_fasta_sequence(Path(args.ref).read_text()))
        meta = pd.read_csv(args.metadata, sep="\t", dtype=str)
        for c in (args.id_column, args.date_column):
            if c not in meta.columns:
                raise ValueError(f"metadata has no '{c}' column (columns: {', '.join(meta.columns)})")
        dates = dict(zip(meta[args.id_column], meta[args.date_column]))
        tables = {}
        for p in args.variants:
            name = run_id_from_path(p)
            if name in tables:
                raise ValueError(f"two variants tables give the sample name {name}")
            tables[name] = read_ivar_variants(Path(p).read_text())
        info = order_samples(tables, dates)
    except (ValueError, OSError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 2
    order = list(info["sample"])
    matrix = frequency_matrix(tables, order, args.min_freq, args.min_depth)
    shallow = shallow_mask(tables, matrix, order, args.min_freq, args.min_depth)
    dyn = summarize_trajectories(matrix, info, ann, args.min_range, shallow)
    imat = frequency_matrix(tables, order, args.min_freq, args.min_depth, indels=True)
    ind = summarize_trajectories(imat, info, None, args.min_range, shallow_mask(tables, imat, order, args.min_freq, args.min_depth))

    print(f"{len(order)} samples, day 0 = {info['date'].iloc[0].date()}, last day {int(info['day'].iloc[-1])}")
    print(info.assign(date=info["date"].dt.date).to_string(index=False))
    print(f"\n{len(dyn)} single-base variants change by >= {args.min_range:.0%} (called at >= {args.min_freq:.0%}, depth >= {args.min_depth}):\n")
    if len(dyn):
        show = dyn.drop(columns=["short"]).assign(max_freq=lambda d: d["max_freq"].map("{:.0%}".format),
                                                  range=lambda d: d["range"].map("{:.0%}".format))
        print(show.to_string(index=False))
    if len(ind):
        print(f"\n{len(ind)} insertions/deletions with the same range (not annotated or drawn):")
        print(ind[["position", "ref", "alt", "max_freq", "n_called", "first_day", "last_day", "peak_day"]]
              .assign(max_freq=lambda d: d["max_freq"].map("{:.0%}".format)).to_string(index=False))
    matrix.to_csv(f"{args.out}.tsv", sep="\t", index=False)
    dyn.drop(columns=["short"]).to_csv(f"{args.out}_dynamic.tsv", sep="\t", index=False)
    if len(dyn):
        plot_trajectories(matrix, info, dyn, args.max_lines, shallow).savefig(f"{args.out}.png", dpi=150)
        print(f"\nwrote {args.out}.tsv, {args.out}_dynamic.tsv and {args.out}.png")
    else:
        print(f"\nwrote {args.out}.tsv and {args.out}_dynamic.tsv (nothing to draw)")
    print("'Not called' means below the frequency threshold or not listed; a variant listed at too low depth is 'too shallow' and counts as unknown, not 0%. G>T / C>A changes (ox) are flagged, not removed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
