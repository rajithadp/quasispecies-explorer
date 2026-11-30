import math

import pandas as pd
import pytest

import replicate_check
from quasigraph import read_ivar_variants
from quasigraph.replicates import (BIN_EDGES, bin_labels, call_set, listed_set, merge_replicates, pair_observations,
                                   pairs_from_table, plot_reproduction, reproduction_by_bin, reproduction_by_class,
                                   specimen_summary, to_ivar_text, wilson)

HEADER = "REGION\tPOS\tREF\tALT\tREF_DP\tREF_RV\tREF_QUAL\tALT_DP\tALT_RV\tALT_QUAL\tALT_FREQ\tTOTAL_DP\tPVAL\tPASS\n"


def table(*rows):
    return HEADER + "".join(f"r\t{p}\t{r}\t{a}\t0\t0\t0\t0\t0\t0\t{f}\t{d}\t0\tTRUE\n" for p, r, a, f, d in rows)


def tab(*rows):
    return read_ivar_variants(table(*rows))


def test_bin_labels():
    assert bin_labels() == ["1-2%", "2-5%", "5-10%", "10-20%", "20-50%", "50-100%"]


def test_call_set_and_listed_set_boundaries():
    v = tab((1, "A", "G", 0.01, 200), (2, "A", "G", 0.0099, 500), (3, "A", "G", 0.5, 199), (4, "C", "T", 0.3, 5000))
    assert set(call_set(v, 0.01, 200)) == {(1, "A", "G"), (4, "C", "T")}                 # both limits inclusive
    assert call_set(v, 0.01, 200)[(1, "A", "G")] == (0.01, 200)
    assert set(listed_set(v, 0.01)) == {(1, "A", "G"), (3, "A", "G"), (4, "C", "T")}     # listed ignores depth


def test_pair_observations_reproduction_both_directions_and_flags():
    a = tab((10, "G", "T", 0.03, 1000), (20, "A", "G", 0.2, 1000), (30, "C", "A", 0.015, 1000), (40, "T", "+AG", 0.1, 1000))
    b = tab((20, "A", "G", 0.18, 1000), (30, "C", "A", 0.01, 50), (50, "A", "C", 0.4, 1000), (40, "T", "+AG", 0.12, 1000))
    obs = pd.DataFrame(pair_observations(a, b, "SP"))
    ra = obs[obs["source"] == "A"].set_index("position")
    rb = obs[obs["source"] == "B"].set_index("position")
    assert list(ra.index) == [10, 20, 30, 40] and list(rb.index) == [20, 40, 50]          # 30 in B has depth 50: not "called" from B
    assert list(ra["reproduced"]) == [False, True, True, True]                              # 30: listed in B at depth 50 still counts
    assert list(rb["reproduced"]) == [True, True, False]
    assert ra.loc[20, "freq_other"] == 0.18 and math.isnan(ra.loc[10, "freq_other"])
    assert list(ra["oxidative"]) == [True, False, True, False]                              # G>T, A>G, C>A, indel
    assert list(ra["is_indel"]) == [False, False, False, True]
    assert set(obs["specimen"]) == {"SP"}


def test_pair_observations_labels_and_other_below_min_freq_is_not_reproduced():
    a = tab((10, "A", "G", 0.5, 1000))
    b = tab((10, "A", "G", 0.0099, 1000))
    obs = pd.DataFrame(pair_observations(a, b, "SP", labels=("X", "Y")))
    assert list(obs["source"]) == ["X"] and list(obs["reproduced"]) == [False]


def test_wilson_interval():
    assert all(math.isnan(x) for x in wilson(0, 0))
    lo, hi = wilson(10, 10)
    assert hi == 1.0 and lo == pytest.approx(0.7225, abs=1e-3)
    lo, hi = wilson(0, 10)
    assert lo == 0.0 and hi == pytest.approx(0.2775, abs=1e-3)
    lo, hi = wilson(5, 10)
    assert lo == pytest.approx(0.2366, abs=1e-3) and hi == pytest.approx(0.7634, abs=1e-3)


def _obs(rows):
    return pd.DataFrame([{"specimen": "S", "source": "A", "position": i, "ref": r, "alt": a, "freq": f, "depth": 1000,
                          "is_indel": a.startswith(("+", "-")), "oxidative": (r, a) in {("G", "T"), ("C", "A")},
                          "reproduced": rep, "freq_other": float("nan")} for i, (r, a, f, rep) in enumerate(rows)])


def test_reproduction_by_bin_edges_are_lower_inclusive_and_indels_excluded():
    obs = _obs([("A", "G", 0.01, False), ("A", "G", 0.0199, True), ("A", "G", 0.02, True), ("A", "G", 0.0499, False),
                ("A", "G", 0.05, True), ("A", "G", 0.2, True), ("A", "G", 0.5, True), ("A", "G", 1.0, True),
                ("A", "+AG", 0.03, True)])
    t = reproduction_by_bin(obs).set_index("bin")
    assert list(t["n_called"]) == [2, 2, 1, 0, 1, 2] and list(t["n_reproduced"]) == [1, 1, 1, 0, 1, 2]
    assert t.loc["1-2%", "rate"] == 0.5 and math.isnan(t.loc["10-20%", "rate"]) and t.loc["50-100%", "rate"] == 1.0
    assert t.loc["50-100%", "ci_high"] == 1.0 and 0 < t.loc["1-2%", "ci_low"] < 0.5 < t.loc["1-2%", "ci_high"] < 1


def test_reproduction_by_class_splits_artifact_class_and_limits_frequency():
    obs = _obs([("G", "T", 0.02, False), ("C", "A", 0.03, False), ("G", "T", 0.04, True),
                ("A", "G", 0.02, True), ("C", "T", 0.04, True), ("A", "G", 0.03, False),
                ("T", "+AG", 0.02, True), ("G", "T", 0.05, True), ("A", "G", 0.0099, True)])
    t = reproduction_by_class(obs, 0.01, 0.05).set_index("class")
    assert (t.loc["G>T or C>A", "n_called"], t.loc["G>T or C>A", "n_reproduced"]) == (3, 1)    # 0.05 itself is out
    assert (t.loc["other substitutions", "n_called"], t.loc["other substitutions", "n_reproduced"]) == (3, 2)
    assert (t.loc["insertions/deletions", "n_called"], t.loc["insertions/deletions", "n_reproduced"]) == (1, 1)
    t2 = reproduction_by_class(obs, 0.0, 0.06).set_index("class")                                 # the 0.0099 call is now in
    assert t2.loc["other substitutions", "n_called"] == 4 and t2.loc["G>T or C>A", "n_called"] == 4


def test_specimen_summary_counts_per_replicate():
    o = pd.DataFrame(pair_observations(tab((1, "A", "G", 0.5, 500), (2, "A", "G", 0.5, 500)), tab((1, "A", "G", 0.5, 500)), "SP"))
    s = specimen_summary(o).iloc[0]
    assert (s["called_A"], s["reproduced_A"], s["called_B"], s["reproduced_B"]) == (2, 1, 1, 1)


def test_pairs_from_table_skips_specimens_without_two_distinct_replicates():
    runs = pd.DataFrame({"run": ["r1", "r2", "r3", "r4", "r5", "r6", "r7"], "sp": ["s1", "s1", "s2", "s3", "s3", "s4", "s4"],
                         "rep": ["B", "A", "A", "A", "A", "A", "B"]})
    pairs, skipped = pairs_from_table(runs, "run", "sp", "rep")
    assert pairs == {"s1": ("r2", "r1", "A", "B"), "s4": ("r6", "r7", "A", "B")}
    assert skipped == ["s2", "s3"]


def test_merge_replicates_keeps_only_variants_called_in_both_with_mean_frequency_and_min_depth():
    a = tab((10, "A", "G", 0.2, 1000), (20, "A", "G", 0.3, 1000), (30, "A", "G", 0.4, 100), (40, "T", "+AG", 0.1, 800))
    b = tab((10, "A", "G", 0.4, 600), (20, "A", "G", 0.0099, 1000), (30, "A", "G", 0.4, 1000), (40, "T", "+AG", 0.3, 900))
    m = merge_replicates(a, b, 0.01, 200).set_index("position")
    assert list(m.index) == [10, 40]
    assert m.loc[10, "freq"] == pytest.approx(0.3) and m.loc[10, "depth"] == 600
    assert m.loc[40, "freq"] == pytest.approx(0.2) and bool(m.loc[40, "is_indel"]) and not bool(m.loc[10, "is_indel"])


def test_to_ivar_text_round_trips_through_the_reader():
    m = merge_replicates(tab((10, "A", "G", 0.2, 1000), (40, "T", "+AG", 0.1, 800)), tab((10, "A", "G", 0.4, 600), (40, "T", "+AG", 0.3, 900)))
    back = read_ivar_variants(to_ivar_text(m))
    assert list(back["position"]) == [10, 40] and list(back["alt"]) == ["G", "+AG"]
    assert back["freq"].tolist() == pytest.approx([0.3, 0.2]) and list(back["depth"]) == [600, 800]
    assert list(back["is_indel"]) == [False, True]


def test_plot_reproduction_draws_bars_with_counts():
    obs = _obs([("A", "G", 0.02, True), ("A", "G", 0.03, False), ("G", "T", 0.02, False), ("A", "G", 0.3, True)])
    fig = plot_reproduction(reproduction_by_bin(obs), reproduction_by_class(obs))
    ax = fig.axes[0]
    assert len(ax.patches) == len(BIN_EDGES) - 1 and [t.get_text() for t in ax.get_xticklabels()][1] == "2-5%\nn=3"
    assert len(fig.axes[1].patches) == 3
    assert len(plot_reproduction(reproduction_by_bin(obs)).axes) == 1


def _write(tmp_path, runs=None):
    (tmp_path / "v").mkdir(exist_ok=True)
    data = {"R1": [(10, "G", "T", 0.03, 1000), (20, "A", "G", 0.5, 1000)], "R2": [(20, "A", "G", 0.48, 1000)],
            "R3": [(10, "A", "G", 0.2, 1000)], "R4": [(10, "A", "G", 0.25, 1000)]}
    for r, rows in data.items():
        (tmp_path / "v" / f"{r}.variants.tsv").write_text(table(*rows))
    (tmp_path / "runs.tsv").write_text(runs or "run_accession\tspecimen\treplicate\nR1\tS1\tA\nR2\tS1\tB\nR3\tS2\tB\nR4\tS2\tA\nR9\tS3\tA\n")
    return ["--runs", str(tmp_path / "runs.tsv"), "--dir", str(tmp_path / "v"), "--out", str(tmp_path / "o")]


def test_cli_end_to_end_with_merged_output(tmp_path, capsys):
    base = _write(tmp_path) + ["--merged-dir", str(tmp_path / "m")]
    assert replicate_check.main(base) == 0
    out = capsys.readouterr().out
    assert "2 specimens with two replicates (1 skipped: S3)" in out and "wrote 2 merged tables" in out
    calls = pd.read_csv(tmp_path / "o_calls.tsv", sep="\t")
    assert len(calls) == 5 and calls["reproduced"].sum() == 4                       # S1: 10 not reproduced; 20 twice; S2: 10 twice
    s = pd.read_csv(tmp_path / "o_specimens.tsv", sep="\t")
    assert list(s["specimen"]) == ["S1", "S2"] and list(s["called_A"]) == [2, 1]
    merged = read_ivar_variants((tmp_path / "m" / "S1.variants.tsv").read_text())
    assert list(merged["position"]) == [20] and merged["freq"].iloc[0] == pytest.approx(0.49)
    assert (tmp_path / "o.png").stat().st_size > 1000 and (tmp_path / "o_by_bin.tsv").exists() and (tmp_path / "o_by_class.tsv").exists()


def test_cli_thresholds_reach_the_calls(tmp_path, capsys):
    base = _write(tmp_path)
    assert replicate_check.main(base + ["--min-freq", "0.4"]) == 0
    capsys.readouterr()
    assert len(pd.read_csv(tmp_path / "o_calls.tsv", sep="\t")) == 2                # only the two 0.5 / 0.48 calls of S1
    assert replicate_check.main(base + ["--min-depth", "1001"]) == 0
    capsys.readouterr()
    assert len(pd.read_csv(tmp_path / "o_calls.tsv", sep="\t")) == 0
    assert replicate_check.main(base + ["--max-low-freq", "0.025"]) == 0
    assert "(1% to 2.5%)" in capsys.readouterr().out
    by_class = pd.read_csv(tmp_path / "o_by_class.tsv", sep="\t").set_index("class")
    assert by_class.loc["G>T or C>A", "n_called"] == 0                             # the 3% call is now above the limit


def test_cli_errors(tmp_path, capsys):
    base = _write(tmp_path)
    assert replicate_check.main(base[:1] + ["x.tsv"] + base[2:]) == 2
    capsys.readouterr()
    (tmp_path / "bad.tsv").write_text("run\tsp\nR1\tS1\n")
    assert replicate_check.main(["--runs", str(tmp_path / "bad.tsv")] + base[2:]) == 2 and "no 'run_accession' column" in capsys.readouterr().err
    (tmp_path / "one.tsv").write_text("run_accession\tspecimen\treplicate\nR1\tS1\tA\n")
    assert replicate_check.main(["--runs", str(tmp_path / "one.tsv")] + base[2:]) == 2 and "no specimen has exactly two" in capsys.readouterr().err
    (tmp_path / "gone.tsv").write_text("run_accession\tspecimen\treplicate\nR1\tS1\tA\nR8\tS1\tB\n")
    assert replicate_check.main(["--runs", str(tmp_path / "gone.tsv")] + base[2:]) == 2 and "missing" in capsys.readouterr().err
    assert replicate_check.main(base + ["--specimen-column", "who"]) == 2 and "no 'who' column" in capsys.readouterr().err


def test_no_calls_at_all_gives_empty_but_well_formed_tables():
    empty = pd.DataFrame(pair_observations(tab(), tab(), "SP"), columns=["specimen", "source", "position", "ref", "alt", "freq", "depth",
                                                                    "is_indel", "oxidative", "reproduced", "freq_other"])
    b = reproduction_by_bin(empty)
    assert list(b["n_called"]) == [0] * 6 and b["rate"].isna().all()
    c = reproduction_by_class(empty)
    assert list(c["n_called"]) == [0, 0, 0] and c["rate"].isna().all()
    s = specimen_summary(empty)
    assert s.empty and list(s.columns) == ["specimen", "called_A", "reproduced_A", "called_B", "reproduced_B"]
    plot_reproduction(b, c)


def test_class_table_lower_limit_is_inclusive():
    obs = _obs([("A", "G", 0.01, True), ("A", "G", 0.0099, True), ("G", "T", 0.01, False)])
    t = reproduction_by_class(obs, 0.01, 0.05).set_index("class")
    assert t.loc["other substitutions", "n_called"] == 1 and t.loc["G>T or C>A", "n_called"] == 1


def test_ivar_text_reports_reference_and_alternative_depths():
    m = merge_replicates(tab((10, "A", "G", 0.25, 1000)), tab((10, "A", "G", 0.25, 1000)))
    fields = to_ivar_text(m).strip().split("\n")[1].split("\t")
    assert fields[4] == "750" and fields[7] == "250" and fields[10] == "0.250000" and fields[11] == "1000" and fields[13] == "TRUE"


def test_cli_thresholds_reach_the_merged_tables(tmp_path, capsys):
    base = _write(tmp_path) + ["--merged-dir", str(tmp_path / "m")]
    assert replicate_check.main(base + ["--min-freq", "0.49"]) == 0                  # R2 has 0.48: the variant is no longer called in both
    capsys.readouterr()
    assert read_ivar_variants((tmp_path / "m" / "S1.variants.tsv").read_text()).empty
    assert replicate_check.main(base + ["--min-depth", "1001"]) == 0
    capsys.readouterr()
    assert read_ivar_variants((tmp_path / "m" / "S1.variants.tsv").read_text()).empty
    assert replicate_check.main(base) == 0
    capsys.readouterr()
    assert not read_ivar_variants((tmp_path / "m" / "S1.variants.tsv").read_text()).empty


def test_plot_survives_rate_one_rounding():
    # at 100% reproduction the Wilson upper bound can come out a hair below the rate in floating point
    import pandas as pd
    from quasigraph.replicates import plot_reproduction, wilson
    lo, hi = wilson(1053, 1053)
    tab = pd.DataFrame({"bin": ["50-100%"], "n_called": [1053], "rate": [1.0], "ci_low": [lo], "ci_high": [hi]})
    fig = plot_reproduction(tab, None)
    import matplotlib.pyplot as plt
    plt.close(fig)
