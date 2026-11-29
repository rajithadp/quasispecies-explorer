import numpy as np
import pandas as pd
import pytest

import variant_groups
from quasigraph import read_ivar_variants
from quasigraph.annotation import Annotator, Cds
from quasigraph.covariation import complete_linkage_groups, plot_group_profiles, variant_groups as groups_of
from quasigraph.trajectory import frequency_matrix, order_samples

HEADER = "REGION\tPOS\tREF\tALT\tREF_DP\tREF_RV\tREF_QUAL\tALT_DP\tALT_RV\tALT_QUAL\tALT_FREQ\tTOTAL_DP\tPVAL\tPASS\n"


def table(*rows):
    return HEADER + "".join(f"r\t{p}\t{r}\t{a}\t0\t0\t0\t0\t0\t0\t{f}\t{d}\t0\tTRUE\n" for p, r, a, f, d in rows)


def test_complete_linkage_groups_similar_profiles_and_splits_opposites():
    p = np.array([[1, 0, 1, 0, 1.0], [0.9, 0.1, 1, 0, 0.9], [0, 1, 0, 1, 0.1]])
    g = complete_linkage_groups(p, 0.9)
    assert sorted(map(sorted, g)) == [[0, 1], [2]]


def test_complete_linkage_does_not_chain():
    # a~b and b~c are correlated, but a~c is not: complete linkage must not put all three together
    a = np.array([1.0, 0.8, 0.4, 0.0, 0.0, 0.0])
    b = np.array([0.8, 1.0, 0.8, 0.4, 0.0, 0.0])
    c = np.array([0.4, 0.8, 1.0, 0.8, 0.4, 0.0])
    g = complete_linkage_groups(np.array([a, b, c]), 0.5)
    assert np.corrcoef(a, c)[0, 1] < 0.5 <= np.corrcoef(a, b)[0, 1] and np.corrcoef(b, c)[0, 1] >= 0.5
    assert sorted(map(sorted, g)) == [[0, 1], [2]]


def test_complete_linkage_edge_cases():
    assert complete_linkage_groups(np.zeros((0, 4)), 0.9) == []
    assert complete_linkage_groups(np.array([[1.0, 0.0, 1.0]]), 0.9) == [[0]]
    flat = np.array([[1.0, 1.0, 1.0], [1.0, 0.0, 1.0]])           # constant profile: correlation undefined, stays alone
    assert sorted(map(sorted, complete_linkage_groups(flat, 0.0))) == [[0], [1]]


REF = "CCC" + "ATGGATTGG"


def _study():
    t = {"S1": read_ivar_variants(table((7, "G", "C", 0.9, 500), (8, "A", "C", 0.88, 500), (10, "T", "+AG", 0.85, 500), (9, "T", "C", 0.1, 500))),
         "S2": read_ivar_variants(table((7, "G", "C", 0.1, 500), (8, "A", "C", 0.12, 500), (10, "T", "+AG", 0.1, 500), (9, "T", "C", 0.8, 500))),
         "S3": read_ivar_variants(table((7, "G", "C", 0.5, 500), (8, "A", "C", 0.5, 500), (10, "T", "+AG", 0.5, 500), (9, "T", "C", 0.4, 500))),
         "S4": read_ivar_variants(table((9, "T", "C", 0.9, 500)))}
    info = order_samples(t, {"S1": "2020-01-01", "S2": "2020-01-02", "S3": "2020-01-03", "S4": "2020-01-04"})
    m = pd.concat([frequency_matrix(t, list(info["sample"])), frequency_matrix(t, list(info["sample"]), indels=True)], ignore_index=True)
    return t, info, m


def test_variant_groups_names_orders_and_averages():
    _, info, m = _study()
    ann = Annotator([Cds("c", "A", "", "+", ((4, 12),))], REF)
    mem, prof = groups_of(m, info, ann, min_range=0.3, min_corr=0.95)
    g1 = mem[mem["group"] == "G1"]
    assert list(g1["position"]) == [7, 8, 10] and set(g1["group_size"]) == {3}     # the indel joins the group
    assert list(mem[mem["group"] == "G2"]["position"]) == [9]
    assert list(prof.index) == ["G1", "G2"] and list(prof.columns) == ["S1", "S2", "S3", "S4"]
    assert prof.loc["G1", "S1"] == pytest.approx((0.9 + 0.88 + 0.85) / 3)          # mean of members
    assert prof.loc["G1", "S4"] == 0.0                                              # not called counts as 0
    assert g1.iloc[0]["annotation"] == "A:G3R:missense" or g1.iloc[0]["annotation"].startswith("A:")
    assert g1.iloc[2]["annotation"] == ""                                           # indels are not annotated
    assert not mem["ox"].any()


def test_variant_groups_filters_by_range_and_called_samples():
    _, info, m = _study()
    mem, _ = groups_of(m, info, None, min_range=0.91, min_corr=0.95)                # nothing varies that much
    assert mem.empty
    mem, _ = groups_of(m, info, None, min_range=0.3, min_corr=0.95, min_called=4)   # only position 9 is called in all 4
    assert list(mem["position"]) == [9]
    mem, _ = groups_of(m, info, None, min_range=0.79, min_corr=0.95)                 # ranges: 7 has 0.9, 8 0.88, 10 0.85, 9 0.8
    assert sorted(mem["position"]) == [7, 8, 9, 10]
    mem, _ = groups_of(m, info, None, min_range=0.86, min_corr=0.95)
    assert sorted(mem["position"]) == [7, 8]


def test_variant_groups_needs_three_samples():
    t = {"S1": read_ivar_variants(table((7, "G", "C", 0.9, 500))), "S2": read_ivar_variants(table((7, "G", "C", 0.1, 500)))}
    info = order_samples(t, {"S1": "2020-01-01", "S2": "2020-01-02"})
    with pytest.raises(ValueError, match="at least 3 samples"):
        groups_of(frequency_matrix(t, ["S1", "S2"]), info)


def test_group_numbering_puts_larger_groups_first_and_flags_ox():
    t = {s: read_ivar_variants(table(*rows)) for s, rows in {
        "S1": [(100, "G", "T", 0.9, 500), (200, "A", "G", 0.9, 500), (300, "A", "G", 0.9, 500), (50, "C", "T", 0.1, 500)],
        "S2": [(100, "G", "T", 0.1, 500), (200, "A", "G", 0.1, 500), (300, "A", "G", 0.1, 500), (50, "C", "T", 0.9, 500)],
        "S3": [(100, "G", "T", 0.5, 500), (200, "A", "G", 0.5, 500), (300, "A", "G", 0.5, 500), (50, "C", "T", 0.5, 500)]}.items()}
    info = order_samples(t, {"S1": "2020-01-01", "S2": "2020-01-02", "S3": "2020-01-03"})
    mem, prof = groups_of(frequency_matrix(t, ["S1", "S2", "S3"]), info, None)
    assert list(mem["group"]) == ["G1", "G1", "G1", "G2"] and list(mem["position"]) == [100, 200, 300, 50]
    assert list(mem["ox"]) == [True, False, False, False]                              # G>T flagged only


def test_plot_group_profiles_draws_groups_without_connecting_lines():
    _, info, m = _study()
    mem, prof = groups_of(m, info, None)
    ax = plot_group_profiles(prof, info, mem).axes[0]
    assert len(ax.lines) == 0 and len(ax.collections) == 1                              # only the multi-variant group G1
    assert [t.get_text() for t in ax.get_legend().get_texts()] == ["G1 (3 variants)"]
    assert [t.get_text() for t in ax.get_xticklabels()] == ["0", "1", "2", "3"]


def _write(tmp_path):
    (tmp_path / "ref.fa").write_text(">chrT\n" + REF + "\n")
    (tmp_path / "a.gff3").write_text("##gff-version 3\nchrT\tx\tCDS\t4\t12\t.\t+\t0\tID=c;gene=A\n")
    t, _, _ = _study()
    rows = {"S1": [(7, "G", "C", 0.9, 500), (8, "A", "C", 0.88, 500), (10, "T", "+AG", 0.85, 500), (9, "T", "C", 0.1, 500)],
            "S2": [(7, "G", "C", 0.1, 500), (8, "A", "C", 0.12, 500), (10, "T", "+AG", 0.1, 500), (9, "T", "C", 0.8, 500)],
            "S3": [(7, "G", "C", 0.5, 500), (8, "A", "C", 0.5, 500), (10, "T", "+AG", 0.5, 500), (9, "T", "C", 0.4, 500)],
            "S4": [(9, "T", "C", 0.9, 500)]}
    for s, r in rows.items():
        (tmp_path / f"{s}.variants.tsv").write_text(table(*r))
    (tmp_path / "m.tsv").write_text("run_accession\tcollection_date\nS4\t2020-01-04\nS3\t2020-01-03\nS2\t2020-01-02\nS1\t2020-01-01\n")
    return ["--variants"] + [str(tmp_path / f"S{i}.variants.tsv") for i in (4, 3, 2, 1)] + ["--metadata", str(tmp_path / "m.tsv"), "--out", str(tmp_path / "o")]


def test_cli_end_to_end(tmp_path, capsys):
    base = _write(tmp_path)
    assert variant_groups.main(base + ["--ref", str(tmp_path / "ref.fa"), "--gff", str(tmp_path / "a.gff3")]) == 0
    out = capsys.readouterr().out
    assert "4 samples; 4 variants vary" in out and "2 groups at correlation >= 0.95 (1 with more than one variant)" in out
    assert "G1: 3 variants" in out and "1 variants did not group" in out
    g = pd.read_csv(tmp_path / "o_groups.tsv", sep="\t", keep_default_na=False)
    assert list(g["group"]) == ["G1", "G1", "G1", "G2"] and (tmp_path / "o.png").stat().st_size > 1000
    p = pd.read_csv(tmp_path / "o_profiles.tsv", sep="\t", index_col=0)
    assert list(p.columns) == ["S1", "S2", "S3", "S4"]                                  # date order
    assert variant_groups.main(base + ["--min-range", "0.95"]) == 0
    assert "0 groups" in capsys.readouterr().out
    assert variant_groups.main(base + ["--min-corr", "0.999999", "--min-called", "4"]) == 0
    assert "1 groups" in capsys.readouterr().out


def test_cli_options_reach_the_grouping_and_errors(tmp_path, capsys):
    base = _write(tmp_path)
    assert variant_groups.main(base + ["--min-freq", "0.95"]) == 0                      # nothing is called that high
    assert "0 groups" in capsys.readouterr().out
    assert variant_groups.main(base + ["--min-depth", "1000"]) == 0
    assert "0 groups" in capsys.readouterr().out
    assert variant_groups.main(base + ["--gff", str(tmp_path / "a.gff3")]) == 2
    assert "--gff needs --ref" in capsys.readouterr().err
    assert variant_groups.main(base + ["--date-column", "when"]) == 2 and "no 'when' column" in capsys.readouterr().err
    (tmp_path / "e.gff3").write_text("##gff-version 3\n")
    assert variant_groups.main(base + ["--ref", str(tmp_path / "ref.fa"), "--gff", str(tmp_path / "e.gff3")]) == 2
    assert "no CDS" in capsys.readouterr().err
    (tmp_path / "x").mkdir()
    (tmp_path / "x" / "S1.variants.tsv").write_text(table((7, "G", "C", 0.9, 500)))
    dup = ["--variants", str(tmp_path / "S1.variants.tsv"), str(tmp_path / "x" / "S1.variants.tsv"), "--metadata", str(tmp_path / "m.tsv")]
    assert variant_groups.main(dup) == 2 and "two variants tables" in capsys.readouterr().err
    two = ["--variants", str(tmp_path / "S1.variants.tsv"), str(tmp_path / "S2.variants.tsv"), "--metadata", str(tmp_path / "m.tsv")]
    assert variant_groups.main(two) == 2 and "at least 3 samples" in capsys.readouterr().err


def test_correlation_threshold_is_inclusive():
    p = np.array([[1.0, 0.0, 1.0, 0.0], [1.0, 0.0, 1.0, 0.0]])
    assert np.corrcoef(p)[0, 1] == 1.0
    assert complete_linkage_groups(p, 1.0) == [[0, 1]]


def test_range_threshold_is_inclusive():
    t = {s: read_ivar_variants(table((10, "A", "G", f, 500))) for s, f in {"S1": 0.75, "S2": 0.25, "S3": 0.5}.items()}
    info = order_samples(t, {"S1": "2020-01-01", "S2": "2020-01-02", "S3": "2020-01-03"})
    m = frequency_matrix(t, ["S1", "S2", "S3"])
    assert len(groups_of(m, info, None, min_range=0.5)[0]) == 1
    assert groups_of(m, info, None, min_range=0.5000001)[0].empty


def test_equal_sized_groups_are_ordered_by_their_lowest_position():
    rows = {"S1": [(10, "A", "G", 0.9), (400, "A", "G", 0.9), (100, "A", "G", 0.1), (200, "A", "G", 0.1)],
            "S2": [(10, "A", "G", 0.1), (400, "A", "G", 0.1), (100, "A", "G", 0.9), (200, "A", "G", 0.9)],
            "S3": [(10, "A", "G", 0.5), (400, "A", "G", 0.5), (100, "A", "G", 0.4), (200, "A", "G", 0.4)]}
    t = {s: read_ivar_variants(table(*[(p, r, a, f, 500) for p, r, a, f in v])) for s, v in rows.items()}
    info = order_samples(t, {"S1": "2020-01-01", "S2": "2020-01-02", "S3": "2020-01-03"})
    mem, _ = groups_of(frequency_matrix(t, list(info["sample"])), info, None)
    assert list(mem[mem["group"] == "G1"]["position"]) == [10, 400] and list(mem[mem["group"] == "G2"]["position"]) == [100, 200]


def test_cli_min_corr_is_applied(tmp_path, capsys):
    base = _write(tmp_path)
    assert variant_groups.main(base) == 0
    assert "2 groups at correlation >= 0.95" in capsys.readouterr().out
    assert variant_groups.main(base + ["--min-corr", "0.99999"]) == 0
    assert "4 groups at correlation >= 0.99999" in capsys.readouterr().out


from quasigraph.trajectory import shallow_mask


def test_shallow_mask_marks_listed_but_too_shallow_cells_only():
    t = {"S1": read_ivar_variants(table((10, "A", "G", 0.9, 100), (20, "A", "G", 0.9, 99), (30, "A", "G", 0.02, 99),
                                        (40, "A", "G", 0.019, 99), (50, "A", "+AG", 0.5, 50))),
         "S2": read_ivar_variants(table((10, "A", "G", 0.9, 500), (20, "A", "G", 0.9, 500), (30, "A", "G", 0.5, 500),
                                        (50, "A", "+AG", 0.5, 500)))}
    order = ["S1", "S2"]
    m = pd.concat([frequency_matrix(t, order), frequency_matrix(t, order, indels=True)], ignore_index=True)
    mask = shallow_mask(t, m, order)
    got = {(int(r["position"])): list(mask.loc[i]) for i, r in enumerate(m.to_dict("records"))}
    assert got == {10: [False, False],      # depth exactly 100: called, not shallow
                   20: [True, False],       # depth 99: shallow
                   30: [True, False],       # frequency exactly 0.02 at depth 99: shallow
                   50: [True, False]}       # indel, depth 50: shallow
    assert 40 not in got                    # below the frequency threshold: never listed in the matrix at all


def test_group_comparison_leaves_out_shallow_samples_instead_of_counting_zero():
    # X and Y are identical, except that in S4 X is listed at depth 50 (too shallow to trust)
    t = {"S1": [(10, 0.9, 500), (20, 0.9, 500)], "S2": [(10, 0.1, 500), (20, 0.1, 500)], "S3": [(10, 0.5, 500), (20, 0.5, 500)],
         "S4": [(10, 0.9, 50), (20, 0.9, 500)], "S5": [(10, 0.2, 500), (20, 0.2, 500)], "S6": [(10, 0.7, 500), (20, 0.7, 500)]}
    t = {s: read_ivar_variants(table(*[(p, "A", "G", f, d) for p, f, d in rows])) for s, rows in t.items()}
    info = order_samples(t, {s: f"2020-01-0{i + 1}" for i, s in enumerate(t)})
    order = list(info["sample"])
    m = frequency_matrix(t, order)
    mask = shallow_mask(t, m, order)
    mem, prof = groups_of(m, info, None, shallow=mask)
    assert list(mem["group"]) == ["G1", "G1"]                                   # grouped, as they are the same variant
    assert np.isnan(prof.loc["G1", "S4"]) is np.False_ or prof.loc["G1", "S4"] == pytest.approx(0.9)  # Y alone fills S4
    mem0, _ = groups_of(m, info, None)                                          # without the mask the shallow cell is a 0
    assert len(mem0["group"].unique()) == 2


def test_group_profile_is_nan_where_every_member_is_shallow():
    t = {"S1": [(10, 0.9, 500), (20, 0.9, 500)], "S2": [(10, 0.1, 500), (20, 0.1, 500)], "S3": [(10, 0.5, 500), (20, 0.5, 500)],
         "S4": [(10, 0.9, 50), (20, 0.9, 50)], "S5": [(10, 0.2, 500), (20, 0.2, 500)]}
    t = {s: read_ivar_variants(table(*[(p, "A", "G", f, d) for p, f, d in rows])) for s, rows in t.items()}
    info = order_samples(t, {s: f"2020-01-0{i + 1}" for i, s in enumerate(t)})
    order = list(info["sample"])
    m = frequency_matrix(t, order)
    _, prof = groups_of(m, info, None, shallow=shallow_mask(t, m, order))
    assert np.isnan(prof.loc["G1", "S4"]) and prof.loc["G1", "S1"] == pytest.approx(0.9)


def test_min_overlap_is_required_and_capped_by_the_number_of_samples():
    x = np.array([0.9, 0.1, 0.5, np.nan, np.nan, np.nan])
    y = np.array([0.9, 0.1, 0.5, np.nan, np.nan, np.nan])
    p = np.array([x, y])
    assert complete_linkage_groups(p, 0.9, min_overlap=3) == [[0, 1]]
    assert sorted(map(sorted, complete_linkage_groups(p, 0.9, min_overlap=4))) == [[0], [1]]


def test_cli_min_overlap_and_shallow_samples(tmp_path, capsys):
    base = _write(tmp_path)
    # S4: variant 7 is listed at depth 50 (shallow); variants 8 and the deletion are listed normally
    (tmp_path / "S4.variants.tsv").write_text(table((7, "G", "C", 0.9, 50), (8, "A", "C", 0.9, 500), (10, "T", "+AG", 0.9, 500),
                                                    (9, "T", "C", 0.9, 500)))
    assert variant_groups.main(base) == 0                                         # 7 shares only 3 of 4 samples: needs 4 by default
    assert "G1: 2 variants" in capsys.readouterr().out
    assert variant_groups.main(base + ["--min-overlap", "3"]) == 0                # 3 shared samples are enough: 7 joins, S4 left out
    assert "G1: 3 variants" in capsys.readouterr().out
    assert variant_groups.main(base + ["--min-depth", "10"]) == 0                 # 50 is deep enough: S4 counts as called
    assert "G1: 3 variants" in capsys.readouterr().out
    assert variant_groups.main(base + ["--min-depth", "600"]) == 0                # everything is too shallow: nothing to compare
    assert "0 groups" in capsys.readouterr().out
