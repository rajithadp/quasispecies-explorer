"""Replicate libraries of the same specimen as an empirical error model.

If a specimen was sequenced twice from the same RNA (separate library preparations), a real variant should be found in
both, while noise and library-preparation damage often are not. For every variant called in one replicate, ask whether
the other replicate also lists it; the share that do is the reproduction rate, tabulated by frequency and by change type.

Definitions
  called       a PASS iVar row with frequency >= min_freq at depth >= min_depth
  reproduced   the same (position, ref, alt) is listed in the OTHER replicate at frequency >= min_freq (any depth)
Limits
  * iVar lists only variants, so a variant missing from the other replicate counts as not reproduced even if that
    position was poorly covered there. A high min_depth keeps this rare; it cannot be excluded.
  * The two libraries share the specimen, the RNA extraction and often the reverse transcription: a damage or error that
    arises before library preparation would reproduce. Reproduction is evidence for a real variant, not proof.
  * Each variant seen in both replicates is counted once from each side.
"""
from __future__ import annotations

from bisect import bisect_right
from math import sqrt

import pandas as pd

from .compare import OXIDATIVE_CLASSES

BIN_EDGES = (0.01, 0.02, 0.05, 0.10, 0.20, 0.50, 1.0001)
IVAR_HEADER = "REGION\tPOS\tREF\tALT\tREF_DP\tREF_RV\tREF_QUAL\tALT_DP\tALT_RV\tALT_QUAL\tALT_FREQ\tTOTAL_DP\tPVAL\tPASS\n"


def bin_labels(edges=BIN_EDGES) -> list:
    pct = lambda x: f"{100 * x:g}"
    return [f"{pct(lo)}-{pct(min(hi, 1.0))}%" for lo, hi in zip(edges[:-1], edges[1:])]


def call_set(variants: pd.DataFrame, min_freq: float, min_depth: int) -> dict:
    v = variants[(variants["freq"] >= min_freq) & (variants["depth"] >= min_depth)]
    return {(int(r.position), r.ref, r.alt): (float(r.freq), int(r.depth)) for r in v.itertuples()}


def listed_set(variants: pd.DataFrame, min_freq: float) -> dict:
    v = variants[variants["freq"] >= min_freq]
    return {(int(r.position), r.ref, r.alt): float(r.freq) for r in v.itertuples()}


def pair_observations(a: pd.DataFrame, b: pd.DataFrame, specimen: str, min_freq: float = 0.01, min_depth: int = 200,
                      labels=("A", "B")) -> list:
    """One row per variant called in either replicate, seen from the replicate that called it."""
    rows = []
    for (src, other), (sv, ov) in (((labels[0], labels[1]), (a, b)), ((labels[1], labels[0]), (b, a))):
        listed = listed_set(ov, min_freq)
        for (pos, ref, alt), (freq, depth) in sorted(call_set(sv, min_freq, min_depth).items()):
            indel = alt.startswith(("+", "-"))
            rows.append({"specimen": specimen, "source": src, "position": pos, "ref": ref, "alt": alt, "freq": freq,
                         "depth": depth, "is_indel": indel, "oxidative": (not indel) and (ref, alt) in OXIDATIVE_CLASSES,
                         "reproduced": (pos, ref, alt) in listed, "freq_other": listed.get((pos, ref, alt), float("nan"))})
    return rows


def wilson(k: int, n: int, z: float = 1.96):
    """95% Wilson score interval for k successes in n trials (NaN, NaN when n = 0)."""
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    half = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, centre - half), min(1.0, centre + half)


def _rate_row(label: str, g: pd.DataFrame) -> dict:
    n, k = int(len(g)), int(g["reproduced"].astype(bool).sum())
    lo, hi = wilson(k, n)
    return {"group": label, "n_called": n, "n_reproduced": k, "rate": k / n if n else float("nan"), "ci_low": lo, "ci_high": hi}


def reproduction_by_bin(obs: pd.DataFrame, edges=BIN_EDGES) -> pd.DataFrame:
    """Reproduction rate by frequency bin (lower edge inclusive), single-base changes only."""
    snv = obs[~obs["is_indel"].astype(bool)]
    labels = bin_labels(edges)
    idx = [bisect_right(edges, f) - 1 for f in snv["freq"]]
    rows = []
    for i, lab in enumerate(labels):
        in_bin = pd.Series([j == i for j in idx], index=snv.index, dtype=bool)      # a plain empty list would select columns
        rows.append({"bin": lab, **_rate_row(lab, snv[in_bin])})
    return pd.DataFrame(rows).drop(columns="group")


def reproduction_by_class(obs: pd.DataFrame, min_freq: float = 0.01, max_freq: float = 0.05) -> pd.DataFrame:
    """Reproduction rate of low-frequency calls (min_freq <= freq < max_freq) for G>T / C>A, other substitutions, indels."""
    low = obs[(obs["freq"] >= min_freq) & (obs["freq"] < max_freq)]
    ox, indel = low["oxidative"].astype(bool), low["is_indel"].astype(bool)
    groups = {"G>T or C>A": low[ox], "other substitutions": low[(~ox) & (~indel)], "insertions/deletions": low[indel]}
    return pd.DataFrame([{"class": k, **{c: v for c, v in _rate_row(k, g).items() if c != "group"}} for k, g in groups.items()])


def specimen_summary(obs: pd.DataFrame, labels=("A", "B")) -> pd.DataFrame:
    rows = []
    for sp, g in obs.groupby("specimen", sort=True):
        r = {"specimen": sp}
        for lab in labels:
            s = g[g["source"] == lab]
            r[f"called_{lab}"] = int(len(s))
            r[f"reproduced_{lab}"] = int(s["reproduced"].astype(bool).sum())
        rows.append(r)
    return pd.DataFrame(rows, columns=["specimen"] + [f"{k}_{lab}" for lab in labels for k in ("called", "reproduced")])


def pairs_from_table(runs: pd.DataFrame, run_col: str, specimen_col: str, replicate_col: str):
    """({specimen: (run_1, run_2, label_1, label_2)}, [specimens that do not have exactly two replicates])."""
    pairs, skipped = {}, []
    for sp, g in runs.groupby(specimen_col, sort=True):
        g = g.sort_values(replicate_col)
        if len(g) != 2 or g[replicate_col].nunique() != 2:
            skipped.append(str(sp))
            continue
        pairs[str(sp)] = (g[run_col].iloc[0], g[run_col].iloc[1], str(g[replicate_col].iloc[0]), str(g[replicate_col].iloc[1]))
    return pairs, skipped


def merge_replicates(a: pd.DataFrame, b: pd.DataFrame, min_freq: float = 0.01, min_depth: int = 200) -> pd.DataFrame:
    """Variants called in BOTH replicates: frequency = mean of the two, depth = the smaller of the two."""
    ca, cb = call_set(a, min_freq, min_depth), call_set(b, min_freq, min_depth)
    rows = [{"position": k[0], "ref": k[1], "alt": k[2], "freq": (ca[k][0] + cb[k][0]) / 2, "depth": min(ca[k][1], cb[k][1])}
            for k in sorted(set(ca) & set(cb))]
    df = pd.DataFrame(rows, columns=["position", "ref", "alt", "freq", "depth"])
    df["is_indel"] = df["alt"].str.startswith(("+", "-"))
    return df


def to_ivar_text(df: pd.DataFrame, region: str = "merged") -> str:
    """A merged table as iVar-style text, so that read_ivar_variants and the other tools can read it."""
    out = IVAR_HEADER
    for r in df.itertuples():
        alt_dp = int(round(r.freq * r.depth))
        out += f"{region}\t{r.position}\t{r.ref}\t{r.alt}\t{r.depth - alt_dp}\t0\t0\t{alt_dp}\t0\t0\t{r.freq:.6f}\t{r.depth}\t0\tTRUE\n"
    return out


def plot_reproduction(by_bin: pd.DataFrame, by_class: pd.DataFrame | None = None):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2 if by_class is not None else 1, figsize=(10.5 if by_class is not None else 6, 4.2))
    axes = [axes] if by_class is None else list(axes)

    def bars(ax, labels, tab, title):
        x = range(len(labels))
        rate = 100 * tab["rate"].fillna(0)
        err = [(100 * (tab["rate"] - tab["ci_low"])).fillna(0).clip(lower=0), (100 * (tab["ci_high"] - tab["rate"])).fillna(0).clip(lower=0)]
        ax.bar(x, rate, color="#3b6ea5", yerr=err, capsize=3)
        ax.set_xticks(list(x))
        ax.set_xticklabels([f"{lab}\nn={n}" for lab, n in zip(labels, tab["n_called"])], fontsize=8)
        ax.set_ylim(0, 105)
        ax.set_ylabel("reproduced in the other replicate (%)")
        ax.set_title(title, fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)

    bars(axes[0], list(by_bin["bin"]), by_bin, "by variant frequency (95% intervals)")
    if by_class is not None:
        bars(axes[1], list(by_class["class"]), by_class, "low-frequency calls (1-5%) by change type")
    fig.tight_layout()
    return fig
