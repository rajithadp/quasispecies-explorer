"""Follow variants over time in samples from one patient.

Input is one iVar variants table per sample plus a collection date per sample. The result is a matrix of variant
frequencies in date order, and a summary of the variants whose frequency changes by at least a chosen amount.

Definitions
  called          a PASS row with frequency >= min_freq at depth >= min_depth
  not called      no such row in that sample's table: the variant is below min_freq OR the position was not covered
                  well. iVar lists only variants, so these two cannot be told apart from the table alone.
  range           highest called frequency minus the lowest, where a sample in which the variant is not called counts
                  as 0 (so a variant seen in only some samples has range = its maximum)
  day             days since the earliest sample date
Variants that are G>T or C>A are flagged (ox), never removed: that class is prone to library-preparation artifacts but
also includes real mutations (see compare.py).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .annotation import Annotator
from .compare import OXIDATIVE_CLASSES
from .graph_annotation import _label


def order_samples(names, dates: dict) -> pd.DataFrame:
    """Samples sorted by collection date (ties by name) with their day number since the first sample."""
    names = list(names)
    missing = [n for n in names if n not in dates or dates[n] is None or str(dates[n]).strip() in ("", "nan")]
    if missing:
        raise ValueError(f"no collection date for: {', '.join(missing)}")
    try:
        parsed = {n: pd.Timestamp(str(dates[n]).strip()) for n in names}
    except (ValueError, TypeError) as e:
        raise ValueError(f"could not read a collection date: {e}") from e
    df = pd.DataFrame({"sample": names, "date": [parsed[n] for n in names]})
    df = df.sort_values(["date", "sample"], kind="stable").reset_index(drop=True)
    df["day"] = (df["date"] - df["date"].iloc[0]).dt.days.astype(int)
    return df


def frequency_matrix(tables: dict, order: list, min_freq: float = 0.02, min_depth: int = 100,
                     indels: bool = False) -> pd.DataFrame:
    """Rows: (position, ref, alt). Columns: the samples in `order`. Values: frequency, NaN where not called.
    indels=False keeps single-base substitutions; indels=True keeps only insertions and deletions."""
    cells: dict = {}
    for s in order:
        v = tables[s]
        v = v[(v["freq"] >= min_freq) & (v["depth"] >= min_depth) & (v["is_indel"] == indels)]
        for r in v.itertuples():
            key = (int(r.position), r.ref, r.alt)
            cells.setdefault(key, {})[s] = max(float(r.freq), cells.get(key, {}).get(s, 0.0))
    rows = [{"position": k[0], "ref": k[1], "alt": k[2], **{s: c.get(s, float("nan")) for s in order}}
            for k, c in sorted(cells.items())]
    return pd.DataFrame(rows, columns=["position", "ref", "alt"] + list(order))


def shallow_mask(tables: dict, matrix: pd.DataFrame, order: list, min_freq: float = 0.02, min_depth: int = 100) -> pd.DataFrame:
    """True where a variant of `matrix` is listed in a sample at frequency >= min_freq but at depth < min_depth.

    Such a cell is "seen, but too shallow to trust" (for example an amplicon that dropped out): it is not the same as
    "absent". frequency_matrix leaves it NaN like an absent variant; this mask tells the two apart.
    """
    shallow: dict = {}
    for s in order:
        v = tables[s]
        v = v[(v["freq"] >= min_freq) & (v["depth"] < min_depth)]
        for r in v.itertuples():
            shallow.setdefault((int(r.position), r.ref, r.alt), set()).add(s)
    rows = [[s in shallow.get((int(r["position"]), r["ref"], r["alt"]), ()) for s in order] for r in matrix.to_dict("records")]
    return pd.DataFrame(rows, columns=order, index=matrix.index, dtype=bool)


def summarize_trajectories(matrix: pd.DataFrame, info: pd.DataFrame, annotator: Annotator | None = None,
                           min_range: float = 0.3, shallow: pd.DataFrame | None = None) -> pd.DataFrame:
    """One row per variant whose range is at least min_range, ordered by first day seen, then position.

    `shallow` (from shallow_mask) marks samples where the variant is listed but too shallow to trust. Those are unknown,
    not absent: they do not count as 0% when the range is worked out."""
    days = dict(zip(info["sample"], info["day"]))
    samples = list(info["sample"])
    rows = []
    for i, row in enumerate(matrix.to_dict("records")):
        freqs = pd.Series({s: row[s] for s in samples}, dtype=float)
        called = freqs.dropna()
        if called.empty:
            continue
        n_unknown = 0 if shallow is None else int(shallow.iloc[i][samples].astype(bool).sum())
        lowest = 0.0 if len(called) + n_unknown < len(freqs) else float(called.min())
        rng = float(called.max()) - lowest
        if rng < min_range:
            continue
        pos, ref, alt = int(row["position"]), row["ref"], row["alt"]
        label = short = ""
        if annotator is not None:
            hits = annotator.annotate(pos, ref, alt) if len(alt) == 1 and len(ref) == 1 else []
            label = " | ".join(_label(h) for h in hits)
            h0 = hits[0] if hits else None
            short = "" if h0 is None else (f"{h0['gene']} {h0['aa_change']}" if h0["aa_change"] else (h0["gene"] or h0["effect"]))
        rows.append({"position": pos, "ref": ref, "alt": alt, "annotation": label, "short": short,
                     "max_freq": float(called.max()), "range": rng, "n_called": int(len(called)),
                     "first_day": int(min(days[s] for s in called.index)), "last_day": int(max(days[s] for s in called.index)),
                     "peak_day": int(days[called.idxmax()]), "ox": (ref, alt) in OXIDATIVE_CLASSES})
    cols = ["position", "ref", "alt", "annotation", "short", "max_freq", "range", "n_called", "first_day", "last_day",
            "peak_day", "ox"]
    out = pd.DataFrame(rows, columns=cols)
    return out.sort_values(["first_day", "position"], kind="stable").reset_index(drop=True)


def plot_trajectories(matrix: pd.DataFrame, info: pd.DataFrame, summary: pd.DataFrame, max_lines: int = 12,
                      shallow: pd.DataFrame | None = None):
    """Frequency against day for the variants in `summary` (the `max_lines` with the largest range).
    Filled markers: called. Open markers: not called, drawn at 0. Grey crosses at the bottom: listed but too shallow to
    say (unknown, not drawn as 0, and the line is broken there)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    top = summary.sort_values("range", ascending=False, kind="stable").head(max_lines)
    samples, days = list(info["sample"]), list(info["day"])
    key = matrix.set_index(["position", "ref", "alt"])
    fig, ax = plt.subplots(figsize=(10, 5.2))
    cmap = plt.get_cmap("tab10")
    where = {(int(p), ref, alt): j for j, (p, ref, alt) in enumerate(zip(matrix["position"], matrix["ref"], matrix["alt"]))}
    for i, r in enumerate(top.itertuples(index=False)):
        y = key.loc[(r.position, r.ref, r.alt), samples].astype(float)
        c = cmap(i % 10)
        label = f"{r.position}{r.ref}>{r.alt}" + (f" {r.short}" if r.short else "") + (" (G>T/C>A)" if r.ox else "")
        unk = np.zeros(len(samples), dtype=bool)
        if shallow is not None:
            unk = shallow.iloc[where[(int(r.position), r.ref, r.alt)]][samples].to_numpy(dtype=bool)
        line = (100 * y.fillna(0)).to_numpy(dtype=float).copy()
        line[unk] = np.nan
        ax.plot(days, line, color=c, lw=1.4, label=label, marker=None, ls="-" if i < 10 else "--")
        called = y.notna().to_numpy()
        absent = ~called & ~unk
        ax.scatter([d for d, k in zip(days, called) if k], [100 * v for v, k in zip(y, called) if k], color=[c], s=22, zorder=3)
        ax.scatter([d for d, k in zip(days, absent) if k], [0] * int(absent.sum()), facecolors="none", edgecolors=[c], s=22, zorder=3)
        if unk.any():
            ax.scatter([d for d, k in zip(days, unk) if k], [-1.5] * int(unk.sum()), marker="x", color="grey", s=20, zorder=3)
    ax.set_xlabel("days since the first sample")
    ax.set_ylabel("variant frequency (%)")
    ax.set_ylim(-3, 103)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=8,
              title="filled: called; open: not called;\ncross: listed but too shallow")
    fig.tight_layout()
    return fig
