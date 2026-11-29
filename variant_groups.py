"""Find groups of variants that rise and fall together across samples (candidate haplotypes).

Example
  python variant_groups.py --variants kemp/*.variants.tsv --metadata kemp_runs.tsv \\
      --ref MN908947.3.fasta --gff MN908947.3.gff3 --out kemp_groups

Variants (single-base changes and insertions/deletions) with a frequency range of at least --min-range are grouped by the
correlation of their frequency profiles across samples (complete linkage: every pair in a group correlates at >=
--min-corr). This is correlation across samples, not linkage seen on reads: use linkage_check.py for nearby sites.
Samples are put in date order for display only; the grouping does not use the dates. A variant "not called" counts as 0, except that a
sample where the variant is listed at a depth below --min-depth is left out for that variant (unknown, not absent).
Writes <out>_groups.tsv, <out>_profiles.tsv and <out>.png.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

from quasigraph.compare import run_id_from_path
from quasigraph.covariation import plot_group_profiles, variant_groups
from quasigraph.pipeline_utils import read_first_fasta_sequence
from quasigraph.sites import read_ivar_variants
from quasigraph.trajectory import frequency_matrix, order_samples, shallow_mask


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variants", nargs="+", required=True)
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--id-column", default="run_accession")
    ap.add_argument("--date-column", default="collection_date")
    ap.add_argument("--ref")
    ap.add_argument("--gff")
    ap.add_argument("--min-freq", type=float, default=0.02)
    ap.add_argument("--min-depth", type=int, default=100)
    ap.add_argument("--min-range", type=float, default=0.3)
    ap.add_argument("--min-corr", type=float, default=0.95)
    ap.add_argument("--min-called", type=int, default=3, help="fewest samples a variant must be called in (default 3)")
    ap.add_argument("--min-overlap", type=int, default=5, help="fewest samples two variants must share to be compared (default 5)")
    ap.add_argument("--out", default="groups")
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
        order = list(info["sample"])
        matrix = pd.concat([frequency_matrix(tables, order, args.min_freq, args.min_depth),
                            frequency_matrix(tables, order, args.min_freq, args.min_depth, indels=True)], ignore_index=True)
        shallow = shallow_mask(tables, matrix, order, args.min_freq, args.min_depth)
        members, profiles = variant_groups(matrix, info, ann, args.min_range, args.min_corr, args.min_called, shallow, args.min_overlap)
    except (ValueError, OSError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 2
    n_groups = members["group"].nunique()
    multi = members[members["group_size"] > 1]
    print(f"{len(order)} samples; {len(members)} variants vary by >= {args.min_range:.0%} and are called in >= {args.min_called} samples; "
          f"{n_groups} groups at correlation >= {args.min_corr} ({multi['group'].nunique()} with more than one variant)\n")
    for g, d in multi.groupby("group", sort=False):
        print(f"{g}: {len(d)} variants")
        print(d[["position", "ref", "alt", "annotation", "ox", "n_called"]].to_string(index=False))
        print()
    single = members[members["group_size"] == 1]
    if len(single):
        print(f"{len(single)} variants did not group with any other (listed in the file).")
    show = (100 * profiles.loc[multi["group"].unique()]).round(0).astype("Int64") if len(multi) else profiles
    if len(multi):
        print("\nMean frequency (%) of each multi-variant group, samples in date order:")
        print(show.T.assign(day=info.set_index("sample")["day"]).to_string())
    members.to_csv(f"{args.out}_groups.tsv", sep="\t", index=False)
    profiles.to_csv(f"{args.out}_profiles.tsv", sep="\t")
    if len(profiles):
        plot_group_profiles(profiles, info, members).savefig(f"{args.out}.png", dpi=150)
    print(f"\nwrote {args.out}_groups.tsv, {args.out}_profiles.tsv and {args.out}.png")
    print("Groups come from correlation across samples, not from reads. 'Not called' counts as 0; samples where a variant was listed at too low a depth are left out for that variant.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
