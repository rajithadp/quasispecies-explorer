"""One variation graph for a series of samples from the same person.

Model (same backbone and bubbles as variant_graph.py)
  * Backbone: the reference, cut at every position that is variable in ANY sample (an alternative allele called at
    >= min_freq with depth >= min_depth).
  * Bubble: the reference allele plus every alternative allele called in any sample.
  * Each allele node carries its frequency in EVERY sample, in the order of the samples (by date). A sample in
    which the position is listed only at depth < min_depth is UNKNOWN at that position (None), not 0%. A position
    that is not listed counts as the reference allele at 100%: iVar lists only variants, so a poorly covered
    position that is not listed cannot be told apart from an absent variant.
  * Paths: 'reference', and one path per sample that follows that sample's major allele at every bubble. At an
    unknown position the path takes the allele with the highest mean frequency over the samples where it is known,
    and the position is listed in the path's `unknown` list.
What the graph does not say: reads of 150-250 bases cannot link sites that are further apart, so the graph says which
alleles move together over time (optional group labels, from covariation.py), not which sit on one genome.
Only single-base substitutions are represented; indels are skipped.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import pandas as pd

from .variant_graph import VariantGraph, VNode, _OXIDATIVE


@dataclass
class SeriesGraph:
    graph: VariantGraph                                  # nodes, edges, columns, paths (reference + one per sample)
    info: pd.DataFrame                                   # sample, date, day (in order)
    freqs: dict = field(default_factory=dict)            # node id -> list (one per sample, None = unknown)
    unknown: dict = field(default_factory=dict)          # sample -> positions taken as unknown
    groups: dict = field(default_factory=dict)           # position -> label (optional)
    skipped: dict = field(default_factory=dict)

    @property
    def samples(self) -> list:
        return list(self.info["sample"])

    def path_name(self, sample: str) -> str:
        return f"sample_{sample}"


def build_series_graph(reference: str, tables: dict, info: pd.DataFrame, min_freq: float = 0.02, min_depth: int = 100,
                       region: str = "ref", groups: dict | None = None) -> SeriesGraph:
    """tables: sample -> iVar table (read_ivar_variants); info: order_samples(...) output (sample, date, day)."""
    ref = reference.upper()
    samples = list(info["sample"])
    skipped = {"indels": 0, "reference_mismatch": 0, "other_base": 0}
    called: dict = {}                    # (sample, pos) -> {alt: freq}, depth >= min_depth
    shallow: set = set()                 # (sample, pos) listed at freq >= min_freq but depth < min_depth
    for s in samples:
        for row in tables[s].itertuples():
            if row.is_indel or len(row.ref) != 1 or len(row.alt) != 1:
                skipped["indels"] += 1
                continue
            pos = int(row.position)
            if pos < 1 or pos > len(ref) or ref[pos - 1] != row.ref.upper():
                skipped["reference_mismatch"] += 1
                continue
            if row.alt.upper() not in "ACGT":
                skipped["other_base"] += 1
                continue
            if row.freq < min_freq:
                continue
            if row.depth < min_depth:
                shallow.add((s, pos))
                continue
            d = called.setdefault((s, pos), {})
            d[row.alt.upper()] = max(float(row.freq), d.get(row.alt.upper(), 0.0))
    alts: dict = {}
    for (s, pos), d in called.items():
        alts.setdefault(pos, set()).update(d)
    vg = VariantGraph(reference=ref, region=region)
    vg.skipped = skipped
    sg = SeriesGraph(vg, info.reset_index(drop=True), groups=dict(groups or {}), skipped=skipped)

    prev: list = []
    cursor = 1

    def connect(col):
        for u in prev:
            for v in col:
                vg.edges.append((u, v))

    def add_backbone(a, b):
        nonlocal prev
        if b < a:
            return
        n = VNode(f"b{a}_{b}", "backbone", a, b, ref[a - 1:b])
        vg.nodes[n.id] = n
        vg.columns.append([n.id])
        connect([n.id])
        prev = [n.id]

    for pos in sorted(alts):
        add_backbone(cursor, pos - 1)
        bases = [ref[pos - 1]] + sorted(alts[pos])
        per_sample = []
        for s in samples:
            if (s, pos) not in called and (s, pos) in shallow:
                per_sample.append(None)
            else:
                d = called.get((s, pos), {})
                per_sample.append({b: (d.get(b, 0.0) if b != ref[pos - 1] else max(0.0, 1.0 - sum(d.values()))) for b in bases})
        col = []
        for b in bases:
            fr = [None if ps is None else ps[b] for ps in per_sample]
            known = [f for f in fr if f is not None]
            n = VNode(f"a{pos}{b}", "allele", pos, pos, b, max(known) if known else None, None, b == ref[pos - 1])
            vg.nodes[n.id] = n
            sg.freqs[n.id] = fr
            col.append(n.id)
        majors = {i: max(range(len(bases)), key=lambda k: (per_sample[i][bases[k]], k > 0)) for i in range(len(samples))
                  if per_sample[i] is not None}
        for k, nid in enumerate(col):
            vg.nodes[nid].role = "major" if any(m == k for m in majors.values()) else "minor"
        vg.columns.append(col)
        connect(col)
        prev = col
        cursor = pos + 1
    add_backbone(cursor, len(ref))

    vg.paths["reference"] = [c[0] for c in vg.columns]
    for i, s in enumerate(samples):
        walk, unk = [], []
        for col in vg.columns:
            if vg.nodes[col[0]].kind == "backbone":
                walk.append(col[0])
                continue
            fr = [sg.freqs[n][i] for n in col]
            if fr[0] is None:
                unk.append(vg.nodes[col[0]].start)
                means = []
                for n in col:
                    known = [f for f in sg.freqs[n] if f is not None]
                    means.append(sum(known) / len(known) if known else 0.0)
                k = max(range(len(col)), key=lambda j: (means[j], j > 0))
            else:
                k = max(range(len(col)), key=lambda j: (fr[j], j > 0))
            walk.append(col[k])
        vg.paths[sg.path_name(s)] = walk
        sg.unknown[s] = unk
    return sg


def series_to_gfa(sg: SeriesGraph) -> str:
    """GFA 1.0. Header: SM samples in order, DY their day numbers. Allele segments: FR highest frequency in any sample,
    FS frequency per sample (comma-separated, '.' = unknown), rl, mr, ox, an as in variant_graph.to_gfa, gr = group of
    changes that move together. Paths: reference and sample_<id> with dt (date), dy (day), uk (unknown positions)."""
    vg = sg.graph
    lines = [f"H\tVN:Z:1.0\tSM:Z:{','.join(sg.samples)}\tDY:Z:{','.join(str(int(d)) for d in sg.info['day'])}"]
    for n in vg.nodes.values():
        tags = f"SN:Z:{vg.region}\tSO:i:{n.start - 1}\tLN:i:{len(n.seq)}"
        if n.kind == "allele":
            fs = ",".join("." if f is None else f"{f:.4f}" for f in sg.freqs[n.id])
            fr = 0.0 if n.freq is None else n.freq
            tags += f"\tFR:f:{fr:.6f}\tFS:Z:{fs}\trl:Z:{n.role}\tmr:i:{int(bool(n.matches_reference))}"
            if not n.matches_reference and (vg.reference[n.start - 1], n.seq) in _OXIDATIVE:
                tags += "\tox:i:1"
            if n.annotation:
                tags += f"\tan:Z:{n.annotation}"
            if not n.matches_reference and n.start in sg.groups:
                tags += f"\tgr:Z:{sg.groups[n.start]}"
        lines.append(f"S\t{n.id}\t{n.seq}\t{tags}")
    for u, v in vg.edges:
        lines.append(f"L\t{u}\t+\t{v}\t+\t0M")
    lines.append(f"P\treference\t{','.join(n + '+' for n in vg.paths['reference'])}\t*")
    for i, s in enumerate(sg.samples):
        walk = vg.paths[sg.path_name(s)]
        r = sg.info.iloc[i]
        tag = f"\tdt:Z:{pd.Timestamp(r['date']).date()}\tdy:i:{int(r['day'])}"
        if sg.unknown[s]:
            tag += "\tuk:Z:" + ",".join(map(str, sg.unknown[s]))
        lines.append(f"P\t{sg.path_name(s)}\t{','.join(n + '+' for n in walk)}\t*{tag}")
    return "\n".join(lines) + "\n"
