"""Groups of variants that rise and fall together across samples: candidate haplotypes.

Two variants on the same haplotype have the same frequency profile across samples (up to noise), whatever the order or
dates of the samples. Variants are grouped by the Pearson correlation of their frequency profiles, using complete
linkage: a group holds only variants that ALL correlate with each other at >= min_corr.

What this is and is not
  * It reaches variants far apart on the genome, which read pairs cannot link.
  * It is correlation across samples, not physical linkage on a read. Two haplotypes whose frequencies happen to move
    together look like one group, and it needs samples in which the proportions differ.
  * A variant "not called" in a sample counts as 0 (below the frequency threshold, or no variant listed there). A
    sample where the variant IS listed but at too low a depth is left out of the comparison for that variant instead
    (it is unknown, not absent); correlations use the samples both variants have, and need at least min_overlap of them.
  * A position with no variant listed and poor coverage still counts as 0: the iVar tables do not say which.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd

from .annotation import Annotator
from .compare import OXIDATIVE_CLASSES
from .graph_annotation import _label


def complete_linkage_groups(profiles: np.ndarray, min_corr: float, min_overlap: int = 3) -> list:
    """Row indices grouped so that every pair inside a group has correlation >= min_corr (greedy complete linkage).
    NaN entries are skipped pairwise; a pair sharing fewer than min_overlap samples, or with a constant profile,
    counts as uncorrelated."""
    n = len(profiles)
    if n == 0:
        return []
    if n == 1:
        return [[0]]
    corr = pd.DataFrame(np.asarray(profiles, dtype=float).T).corr(min_periods=min_overlap).to_numpy()
    corr = np.nan_to_num(corr, nan=-1.0)
    clusters = [[i] for i in range(n)]
    while len(clusters) > 1:
        best, pair = -2.0, None
        for a in range(len(clusters)):
            for b in range(a + 1, len(clusters)):
                worst = min(corr[i, j] for i in clusters[a] for j in clusters[b])
                if worst > best:
                    best, pair = worst, (a, b)
        if best < min_corr:
            break
        a, b = pair
        clusters[a] = clusters[a] + clusters[b]
        del clusters[b]
    return clusters


def variant_groups(matrix: pd.DataFrame, info: pd.DataFrame, annotator: Annotator | None = None,
                   min_range: float = 0.3, min_corr: float = 0.95, min_called: int = 3,
                   shallow: pd.DataFrame | None = None, min_overlap: int = 5):
    """Returns (members, profiles).

    members:  one row per grouped variant: group, position, ref, alt, annotation, ox, n_called, group_size
    profiles: one row per group, one column per sample (date order): mean frequency of the group's variants
    Only variants with range >= min_range (counting not-called as 0) and called in >= min_called samples are used.
    `shallow` (see trajectory.shallow_mask, same rows and columns as `matrix`) marks cells to leave out as unknown.
    Groups are numbered G1, G2, ... by size (largest first), ties by lowest position. Single variants stay as groups
    of size 1 and are listed too.
    """
    samples = list(info["sample"])
    if len(samples) < 3:
        raise ValueError("at least 3 samples are needed to compare frequency profiles")
    rows = []
    for i, r in enumerate(matrix.to_dict("records")):
        f = np.array([r[s] for s in samples], dtype=float)
        called = ~np.isnan(f)
        f = np.where(called, f, 0.0)
        if called.sum() < min_called or f.max() - f.min() < min_range:
            continue
        if shallow is not None:
            f = np.where(shallow.iloc[i][samples].to_numpy(dtype=bool) & ~called, np.nan, f)
        rows.append((r, f, int(called.sum())))
    if not rows:
        return (pd.DataFrame(columns=["group", "position", "ref", "alt", "annotation", "ox", "n_called", "group_size"]),
                pd.DataFrame(columns=samples))
    groups = complete_linkage_groups(np.array([f for _, f, _ in rows]), min_corr, min(min_overlap, len(samples)))
    groups.sort(key=lambda g: (-len(g), min(int(rows[i][0]["position"]) for i in g)))
    members, profiles = [], {}
    for k, g in enumerate(groups, 1):
        name = f"G{k}"
        with np.errstate(all="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore")
            profiles[name] = np.nanmean([rows[i][1] for i in g], axis=0)
        for i in sorted(g, key=lambda i: int(rows[i][0]["position"])):
            r, _, n = rows[i]
            pos, ref, alt = int(r["position"]), r["ref"], r["alt"]
            label = ""
            if annotator is not None and len(ref) == 1 and len(alt) == 1:
                label = " | ".join(_label(h) for h in annotator.annotate(pos, ref, alt))
            members.append({"group": name, "position": pos, "ref": ref, "alt": alt, "annotation": label,
                            "ox": (ref, alt) in OXIDATIVE_CLASSES, "n_called": n, "group_size": len(g)})
    return pd.DataFrame(members), pd.DataFrame.from_dict(profiles, orient="index", columns=samples)


def plot_group_profiles(profiles: pd.DataFrame, info: pd.DataFrame, members: pd.DataFrame, max_groups: int = 8):
    """Mean frequency of each group in each sample (samples in date order, equally spaced; no lines between them)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    top = [g for g in profiles.index if (members["group"] == g).sum() > 1][:max_groups] or list(profiles.index)[:max_groups]
    fig, ax = plt.subplots(figsize=(10, 4.6))
    cmap = plt.get_cmap("tab10")
    x = np.arange(len(info))
    for i, g in enumerate(top):
        ax.scatter(x, 100 * profiles.loc[g].to_numpy(), color=[cmap(i % 10)], s=34, zorder=3,
                   label=f"{g} ({int((members['group'] == g).sum())} variants)", marker="os^Dv<>p*h"[i % 10])
    ax.set_xticks(x)
    ax.set_xticklabels([f"{d}" for d in info["day"]], rotation=90, fontsize=8)
    ax.set_xlabel("samples in date order (label: day since the first sample); spacing is equal, not to scale")
    ax.set_ylabel("mean frequency of the group (%)")
    ax.set_ylim(-3, 103)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=8)
    fig.tight_layout()
    return fig
