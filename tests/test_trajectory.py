import math

import pandas as pd
import pytest

import track_variants
from quasigraph import read_ivar_variants
from quasigraph.annotation import Annotator, Cds
from quasigraph.trajectory import frequency_matrix, order_samples, plot_trajectories, summarize_trajectories

HEADER = "REGION\tPOS\tREF\tALT\tREF_DP\tREF_RV\tREF_QUAL\tALT_DP\tALT_RV\tALT_QUAL\tALT_FREQ\tTOTAL_DP\tPVAL\tPASS\n"


def table(*rows):
    return HEADER + "".join(f"r\t{p}\t{r}\t{a}\t0\t0\t0\t0\t0\t0\t{f}\t{d}\t0\tTRUE\n" for p, r, a, f, d in rows)


def tabs(**samples):
    return {k: read_ivar_variants(table(*v)) for k, v in samples.items()}


def test_order_samples_sorts_by_date_then_name_and_counts_days():
    info = order_samples(["B", "A", "C"], {"A": "2020-05-10", "B": "2020-05-01", "C": "2020-05-10"})
    assert list(info["sample"]) == ["B", "A", "C"] and list(info["day"]) == [0, 9, 9]


def test_order_samples_rejects_missing_and_unreadable_dates():
    with pytest.raises(ValueError, match="no collection date for: B"):
        order_samples(["A", "B"], {"A": "2020-05-01"})
    with pytest.raises(ValueError, match="no collection date for: A"):
        order_samples(["A"], {"A": ""})
    with pytest.raises(ValueError, match="no collection date for: A"):
        order_samples(["A"], {"A": float("nan")})
    with pytest.raises(ValueError, match="could not read"):
        order_samples(["A"], {"A": "not a date"})


def test_frequency_matrix_thresholds_are_inclusive_and_absent_is_nan():
    t = tabs(S1=[(10, "A", "G", 0.02, 100), (20, "A", "G", 0.019, 500), (30, "A", "G", 0.5, 99), (40, "A", "+AG", 0.5, 500)],
             S2=[(10, "A", "G", 0.6, 500)])
    m = frequency_matrix(t, ["S1", "S2"])
    assert list(m["position"]) == [10] and m.loc[0, "S1"] == 0.02 and m.loc[0, "S2"] == 0.6
    m2 = frequency_matrix(t, ["S1", "S2"], min_freq=0.01, min_depth=99)
    assert list(m2["position"]) == [10, 20, 30]
    assert math.isnan(m2.set_index("position").loc[20, "S2"])
    mi = frequency_matrix(t, ["S1", "S2"], indels=True)
    assert list(mi["position"]) == [40] and list(mi["alt"]) == ["+AG"]


def test_summary_range_counts_uncalled_as_zero_and_orders_by_first_day():
    t = tabs(S1=[(30, "A", "G", 0.9, 500), (50, "C", "T", 0.25, 500), (70, "G", "T", 0.4, 500)],
             S2=[(30, "A", "G", 0.7, 500), (50, "C", "T", 0.3, 500), (60, "A", "C", 0.35, 500)],
             S3=[(30, "A", "G", 0.5, 500), (50, "C", "T", 0.3, 500), (60, "A", "C", 0.35, 500)])
    info = order_samples(t, {"S1": "2020-01-01", "S2": "2020-01-03", "S3": "2020-01-05"})
    s = summarize_trajectories(frequency_matrix(t, list(info["sample"])), info, None, min_range=0.3)
    r = s.set_index("position")
    assert list(s["position"]) == [30, 70, 60]                       # by first day, then position; 50 has range 0.05: out
    assert r.loc[30, "range"] == pytest.approx(0.4) and r.loc[30, "n_called"] == 3 and r.loc[30, "peak_day"] == 0
    assert r.loc[60, "range"] == pytest.approx(0.35) and r.loc[60, "first_day"] == 2 and r.loc[60, "last_day"] == 4
    assert r.loc[70, "range"] == pytest.approx(0.4) and r.loc[70, "last_day"] == 0
    assert r.loc[70, "ox"] and not r.loc[30, "ox"]                   # G>T flagged, A>G not


def test_summary_min_range_is_inclusive():
    t = tabs(S1=[(30, "A", "G", 0.5, 500)], S2=[(30, "A", "G", 0.25, 500)])
    info = order_samples(t, {"S1": "2020-01-01", "S2": "2020-01-02"})
    m = frequency_matrix(t, ["S1", "S2"])
    assert len(summarize_trajectories(m, info, None, min_range=0.25)) == 1
    assert len(summarize_trajectories(m, info, None, min_range=0.2500001)) == 0


def test_summary_annotates_and_skips_nothing_called():
    ref = "CCC" + "ATGGATTGG"
    ann = Annotator([Cds("c", "A", "", "+", ((4, 12),))], ref)
    t = tabs(S1=[(7, "G", "T", 0.8, 500)], S2=[(7, "G", "T", 0.1, 500)])
    info = order_samples(t, {"S1": "2020-01-01", "S2": "2020-01-02"})
    s = summarize_trajectories(frequency_matrix(t, ["S1", "S2"]), info, ann, 0.3)
    assert s.loc[0, "annotation"] == "A:D2Y:missense" and s.loc[0, "short"] == "A D2Y"
    empty = pd.DataFrame(columns=["position", "ref", "alt", "S1", "S2"])
    assert summarize_trajectories(empty, info, ann, 0.0).empty


def test_plot_draws_the_largest_ranges_first_and_limits_lines():
    t = tabs(S1=[(30, "A", "G", 0.9, 500), (60, "A", "C", 0.4, 500), (90, "C", "T", 0.6, 500)],
             S2=[(30, "A", "G", 0.1, 500), (60, "A", "C", 0.5, 500), (90, "C", "T", 0.1, 500)])
    info = order_samples(t, {"S1": "2020-01-01", "S2": "2020-01-02"})
    m = frequency_matrix(t, ["S1", "S2"])
    s = summarize_trajectories(m, info, None, 0.0)
    ax = plot_trajectories(m, info, s, max_lines=2).axes[0]
    labels = [x.get_text() for x in ax.get_legend().get_texts()]
    assert labels == ["30A>G", "90C>T"]                               # ranges 0.8, 0.5; the 0.1 range is dropped
    assert [round(float(v)) for v in ax.lines[0].get_ydata()] == [90, 10]


def _write_study(tmp_path):
    ref = "CCC" + "ATGGATTGG"
    (tmp_path / "ref.fa").write_text(">chrT\n" + ref + "\n")
    (tmp_path / "a.gff3").write_text("##gff-version 3\nchrT\tx\tCDS\t4\t12\t.\t+\t0\tID=c;gene=A\n")
    (tmp_path / "S1.variants.tsv").write_text(table((7, "G", "T", 0.1, 500)))
    (tmp_path / "S2.variants.tsv").write_text(table((7, "G", "T", 0.9, 500), (9, "A", "+AG", 0.5, 500)))
    (tmp_path / "m.tsv").write_text("run_accession\tcollection_date\nS2\t2020-02-01\nS1\t2020-01-01\n")
    return ["--variants", str(tmp_path / "S2.variants.tsv"), str(tmp_path / "S1.variants.tsv"),
            "--metadata", str(tmp_path / "m.tsv"), "--out", str(tmp_path / "o")]


def test_cli_end_to_end(tmp_path, capsys):
    base = _write_study(tmp_path)
    ref = ["--ref", str(tmp_path / "ref.fa"), "--gff", str(tmp_path / "a.gff3")]
    assert track_variants.main(base + ref) == 0
    out = capsys.readouterr().out
    assert "2 samples, day 0 = 2020-01-01, last day 31" in out
    assert "A:D2Y:missense" in out and "1 insertions/deletions" in out
    assert (tmp_path / "o.png").stat().st_size > 1000
    m = pd.read_csv(tmp_path / "o.tsv", sep="\t")
    assert list(m.columns) == ["position", "ref", "alt", "S1", "S2"]       # date order, not the command-line order
    d = pd.read_csv(tmp_path / "o_dynamic.tsv", sep="\t")
    assert list(d["position"]) == [7] and d.loc[0, "range"] == pytest.approx(0.8)
    assert track_variants.main(base + ["--min-range", "0.9"]) == 0
    assert "0 single-base variants" in capsys.readouterr().out


def test_cli_errors(tmp_path, capsys):
    base = _write_study(tmp_path)
    assert track_variants.main(base + ["--gff", str(tmp_path / "a.gff3")]) == 2
    assert "--gff needs --ref" in capsys.readouterr().err
    (tmp_path / "m2.tsv").write_text("run_accession\tcollection_date\nS1\t2020-01-01\n")
    bad = base[:4] + [str(tmp_path / "m2.tsv")] + base[5:]
    assert track_variants.main(bad) == 2 and "no collection date for: S2" in capsys.readouterr().err
    assert track_variants.main(base + ["--date-column", "when"]) == 2 and "no 'when' column" in capsys.readouterr().err
    (tmp_path / "e.gff3").write_text("##gff-version 3\n")
    assert track_variants.main(base + ["--ref", str(tmp_path / "ref.fa"), "--gff", str(tmp_path / "e.gff3")]) == 2
    assert "no CDS" in capsys.readouterr().err
    (tmp_path / "x").mkdir()
    (tmp_path / "x" / "S1.variants.tsv").write_text(table((7, "G", "T", 0.9, 500)))
    dup = ["--variants", str(tmp_path / "S1.variants.tsv"), str(tmp_path / "x" / "S1.variants.tsv"), "--metadata", str(tmp_path / "m.tsv")]
    assert track_variants.main(dup) == 2 and "two variants tables" in capsys.readouterr().err


def test_cli_min_depth_and_min_freq_reach_both_matrices(tmp_path, capsys):
    base = _write_study(tmp_path)
    assert track_variants.main(base + ["--min-depth", "1000"]) == 0
    out = capsys.readouterr().out
    assert "0 single-base variants" in out and "insertions/deletions" not in out
    assert track_variants.main(base + ["--min-freq", "0.95"]) == 0
    out = capsys.readouterr().out
    assert "0 single-base variants" in out and "insertions/deletions" not in out
    assert track_variants.main(base + ["--min-freq", "0.5"]) == 0          # the indel (0.5) still passes at exactly 0.5
    assert "1 insertions/deletions" in capsys.readouterr().out


def test_plot_uses_dashed_lines_after_the_tenth():
    rows1 = [(10 * (i + 1), "A", "G", 0.9, 500) for i in range(12)]
    rows2 = [(10 * (i + 1), "A", "G", 0.1, 500) for i in range(12)]
    t = tabs(S1=rows1, S2=rows2)
    info = order_samples(t, {"S1": "2020-01-01", "S2": "2020-01-02"})
    m = frequency_matrix(t, ["S1", "S2"])
    ax = plot_trajectories(m, info, summarize_trajectories(m, info, None, 0.0), max_lines=12).axes[0]
    styles = [ln.get_linestyle() for ln in ax.lines]
    assert styles[:10] == ["-"] * 10 and styles[10:] == ["--", "--"]
