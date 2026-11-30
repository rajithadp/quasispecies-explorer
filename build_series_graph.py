"""One variation graph for all samples of one person (a time series), with the frequency of every allele in every sample.

Example
  python build_series_graph.py --variants rvtn_merged50/*.variants.tsv --metadata rvtn_specimens.tsv \\
      --id-column specimen --date-column date --ref MN908947.3.fasta --gff MN908947.3.gff3 --out series

Writes <out>.gfa (GFA 1.0): one bubble per position that is variable in any sample, allele segments tagged with FS (the
frequency in each sample, in date order; '.' = listed only at too low depth, i.e. unknown), a path per sample, and
(with >= 3 samples) gr = the group of changes whose frequencies move together (see variant_groups.py).
Reads of 150-250 bases cannot link distant sites: the graph shows which alleles move together over time, not which
sit on one genome.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

from quasigraph.compare import run_id_from_path
from quasigraph.pipeline_utils import read_first_fasta_sequence
from quasigraph.series_graph import build_series_graph, series_to_gfa
from quasigraph.sites import read_ivar_variants
from quasigraph.trajectory import frequency_matrix, order_samples, shallow_mask


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variants", nargs="+", required=True, help="iVar variants tables, one per sample")
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--id-column", default="run_accession")
    ap.add_argument("--date-column", default="collection_date")
    ap.add_argument("--ref", required=True, help="reference FASTA")
    ap.add_argument("--gff", help="GFF3 to label each alternative allele with gene and amino-acid effect")
    ap.add_argument("--min-freq", type=float, default=0.02)
    ap.add_argument("--min-depth", type=int, default=100)
    ap.add_argument("--min-range", type=float, default=0.3, help="groups use variants whose frequency changes by at least this")
    ap.add_argument("--min-corr", type=float, default=0.95)
    ap.add_argument("--html", action="store_true", help="also write <out>.html, an interactive page (day slider, click an allele)")
    ap.add_argument("--out", default="series")
    args = ap.parse_args(argv)
    try:
        ref = read_first_fasta_sequence(Path(args.ref).read_text())
        region = Path(args.ref).read_text().split("\n", 1)[0][1:].split()[0]
        ann = None
        if args.gff:
            from quasigraph.annotation import Annotator, parse_gff
            cds = parse_gff(Path(args.gff).read_text())
            if not cds:
                raise ValueError(f"no CDS features found in {args.gff}")
            ann = Annotator(cds, ref)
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
        groups = {}
        if len(order) >= 3:
            from quasigraph.covariation import variant_groups
            m = frequency_matrix(tables, order, args.min_freq, args.min_depth)
            members, _ = variant_groups(m, info, ann, args.min_range, args.min_corr,
                                        shallow=shallow_mask(tables, m, order, args.min_freq, args.min_depth))
            groups = {int(r.position): r.group for r in members.itertuples() if r.group_size >= 2}
        sg = build_series_graph(ref, tables, info, args.min_freq, args.min_depth, region, groups)
        if ann is not None:
            from quasigraph.graph_annotation import annotate_graph
            annotate_graph(sg.graph, ann)
    except (ValueError, OSError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 2
    Path(f"{args.out}.gfa").write_text(series_to_gfa(sg))
    st = sg.graph.stats()
    print(f"{len(order)} samples, {st['bubbles']} variable positions ({st['nodes']} nodes, {st['edges']} edges)")
    print(f"skipped: {sg.skipped}")
    if groups:
        sizes = pd.Series(list(groups.values())).value_counts()
        print("groups of changes that move together (>= 2 variants): " + ", ".join(f"{g}: {n}" for g, n in sizes.items()))
    unk = {s: p for s, p in sg.unknown.items() if p}
    if unk:
        print("positions taken as unknown (listed only at depth < min depth): "
              + "; ".join(f"{s}: {len(p)}" for s, p in unk.items()))
    msg = f"wrote {args.out}.gfa"
    if args.html:
        from quasigraph.series_graph_html import series_to_html
        Path(f"{args.out}.html").write_text(series_to_html(sg, f"{region} series graph"))
        msg += f" and {args.out}.html"
    print(msg)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
