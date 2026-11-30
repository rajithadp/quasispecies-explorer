import pandas as pd
import pytest

from quasigraph import read_ivar_variants
from quasigraph.series_graph import build_series_graph, series_to_gfa
from quasigraph.trajectory import order_samples

HEADER = "REGION\tPOS\tREF\tALT\tREF_DP\tREF_RV\tREF_QUAL\tALT_DP\tALT_RV\tALT_QUAL\tALT_FREQ\tTOTAL_DP\tPVAL\tPASS\n"
REF = "ACGTACGTACGTACGTACGT"          # 20 bases


def table(*rows):
    return HEADER + "".join(f"r\t{p}\t{r}\t{a}\t0\t0\t0\t0\t0\t0\t{f}\t{d}\t0\tTRUE\n" for p, r, a, f, d in rows)


def build(samples, dates, **kw):
    tables = {k: read_ivar_variants(table(*v)) for k, v in samples.items()}
    info = order_samples(list(tables), dates)
    return build_series_graph(REF, tables, info, **kw)


S = {"S1": [(5, "A", "G", 0.9, 500), (9, "A", "T", 0.3, 500)],
     "S2": [(5, "A", "G", 0.5, 500), (9, "A", "T", 0.2, 50), (13, "A", "C", 0.1, 500)],      # 9 is shallow in S2
     "S3": [(5, "A", "G", 0.1, 500), (13, "A", "C", 0.6, 500)]}
D = {"S1": "2020-01-01", "S2": "2020-01-03", "S3": "2020-01-04"}


def test_bubbles_are_the_union_of_variable_sites_and_the_backbone_is_the_reference():
    sg = build(S, D)
    vg = sg.graph
    bub = [c for c in vg.columns if vg.nodes[c[0]].kind == "allele"]
    assert [vg.nodes[c[0]].start for c in bub] == [5, 9, 13]
    assert [[vg.nodes[n].seq for n in c] for c in bub] == [["A", "G"], ["A", "T"], ["A", "C"]]
    assert vg.paths["reference"] == [c[0] for c in vg.columns]
    assert "".join(vg.nodes[n].seq for n in vg.paths["reference"]) == REF


def test_frequencies_per_sample_unknown_is_none_and_unlisted_is_reference():
    sg = build(S, D)
    f = sg.freqs
    assert f["a5G"] == [0.9, 0.5, 0.1] and f["a5A"] == pytest.approx([0.1, 0.5, 0.9])
    assert f["a9T"] == [0.3, None, 0.0]                       # shallow in S2: unknown; not listed in S3: 0
    assert f["a9A"][1] is None and f["a9A"][2] == 1.0
    assert f["a13C"] == [0.0, 0.1, 0.6]
    assert sg.graph.nodes["a9T"].freq == 0.3                  # highest frequency over the samples where it is known


def test_sample_paths_follow_the_major_allele_and_mark_unknown_positions():
    sg = build(S, D)
    vg = sg.graph
    p = lambda s: [n for n in vg.paths[sg.path_name(s)] if vg.nodes[n].kind == "allele"]
    assert p("S1") == ["a5G", "a9A", "a13A"]
    assert p("S2") == ["a5G", "a9A", "a13A"]                  # 5: tie 0.5/0.5 goes to the alternative; 9 is unknown
    assert p("S3") == ["a5A", "a9A", "a13C"]
    assert sg.unknown == {"S1": [], "S2": [9], "S3": []}
    for s in sg.samples:
        walk = vg.paths[sg.path_name(s)]
        assert len(walk) == len(vg.columns)
        assert all(n in vg.columns[i] for i, n in enumerate(walk))


def test_unknown_position_takes_the_allele_most_frequent_where_known():
    t = {"S1": [(9, "A", "T", 0.9, 500)], "S2": [(9, "A", "T", 0.9, 500)], "S3": [(9, "A", "T", 0.5, 50)]}
    sg = build(t, {"S1": "2020-01-01", "S2": "2020-01-02", "S3": "2020-01-03"})
    col = [i for i, c in enumerate(sg.graph.columns) if "a9T" in c][0]
    assert sg.graph.paths["sample_S3"][col] == "a9T"
    assert sg.unknown["S3"] == [9]


def test_thresholds_and_indels_and_reference_mismatch_are_skipped():
    sg = build({"S1": [(5, "A", "G", 0.01, 500), (9, "A", "T", 0.5, 500), (13, "C", "T", 0.5, 500), (7, "G", "+AG", 0.5, 500)],
                "S2": [(9, "A", "T", 0.5, 500)]}, {"S1": "2020-01-01", "S2": "2020-01-02"})
    assert [sg.graph.nodes[c[0]].start for c in sg.graph.columns if sg.graph.nodes[c[0]].kind == "allele"] == [9]
    assert sg.skipped["indels"] == 1 and sg.skipped["reference_mismatch"] == 1


def test_gfa_header_tags_and_paths():
    sg = build(S, D)
    sg.groups = {5: "G1", 13: "G1"}
    lines = series_to_gfa(sg).splitlines()
    assert lines[0] == "H\tVN:Z:1.0\tSM:Z:S1,S2,S3\tDY:Z:0,2,3"
    seg = {l.split("\t")[1]: l for l in lines if l.startswith("S\t")}
    assert "FS:Z:0.9000,0.5000,0.1000" in seg["a5G"] and "gr:Z:G1" in seg["a5G"] and "gr:Z:" not in seg["a9T"]
    assert "FS:Z:0.3000,.,0.0000" in seg["a9T"]
    paths = {l.split("\t")[1]: l for l in lines if l.startswith("P\t")}
    assert set(paths) == {"reference", "sample_S1", "sample_S2", "sample_S3"}
    assert "dt:Z:2020-01-03\tdy:i:2\tuk:Z:9" in paths["sample_S2"] and "uk:Z" not in paths["sample_S1"]
    ids = {l.split("\t")[1] for l in lines if l.startswith("S\t")}
    for l in lines:
        if l.startswith("L\t"):
            f = l.split("\t")
            assert f[1] in ids and f[3] in ids


def test_a_g_to_t_allele_is_flagged():
    sg = build({"S1": [(2, "C", "A", 0.4, 500)], "S2": [(2, "C", "A", 0.2, 500)]}, {"S1": "2020-01-01", "S2": "2020-01-02"})
    seg = [l for l in series_to_gfa(sg).splitlines() if l.startswith("S\ta2A")][0]
    assert "ox:i:1" in seg


def test_cli_end_to_end_and_errors(tmp_path, capsys):
    import build_series_graph
    (tmp_path / "ref.fa").write_text(">chrT\n" + REF + "\n")
    (tmp_path / "m.tsv").write_text("sample\tdate\nS1\t2020-01-01\nS2\t2020-01-03\nS3\t2020-01-04\n")
    files = []
    for k, v in S.items():
        (tmp_path / f"{k}.variants.tsv").write_text(table(*v))
        files.append(str(tmp_path / f"{k}.variants.tsv"))
    base = ["--variants", *files, "--metadata", str(tmp_path / "m.tsv"), "--id-column", "sample", "--date-column", "date",
            "--ref", str(tmp_path / "ref.fa"), "--out", str(tmp_path / "o")]
    assert build_series_graph.main(base) == 0
    out = capsys.readouterr().out
    assert "3 samples, 3 variable positions" in out and "S2: 1" in out
    assert (tmp_path / "o.gfa").read_text().startswith("H\tVN:Z:1.0\tSM:Z:S1,S2,S3")
    assert build_series_graph.main(base[:base.index("--id-column")] + ["--ref", str(tmp_path / "ref.fa")]) == 2   # no 'run_accession'
    assert "metadata has no 'run_accession' column" in capsys.readouterr().err


def test_roles_major_in_any_sample_and_a_tie_goes_to_the_alternative():
    sg = build(S, D)
    n = sg.graph.nodes
    assert n["a5G"].role == "major" and n["a5A"].role == "major"      # major in S1, S2 (tie) and S3
    assert n["a9T"].role == "minor" and n["a9A"].role == "major"
    tie = build({"S1": [(5, "A", "G", 0.5, 500)], "S2": [(5, "A", "G", 0.5, 500)]}, {"S1": "2020-01-01", "S2": "2020-01-02"})
    assert tie.graph.nodes["a5G"].role == "major" and tie.graph.nodes["a5A"].role == "minor"


def test_html_data_and_script_safety(tmp_path):
    import json, re
    from quasigraph.series_graph_html import series_data, series_to_html
    sg = build(S, D)
    sg.groups = {5: "G1"}
    sg.graph.nodes["a5G"].annotation = "S:</script><b>x"
    d = series_data(sg)
    assert d["samples"] == ["S1", "S2", "S3"] and d["days"] == [0, 2, 3] and d["dates"][1] == "2020-01-03"
    b = {x["pos"]: x for x in d["bubbles"]}
    assert list(b) == [5, 9, 13] and b[5]["group"] == "G1" and b[9]["group"] == ""
    assert [a["base"] for a in b[9]["alleles"]] == ["A", "T"] and b[9]["alleles"][1]["freqs"] == [0.3, None, 0.0]
    assert b[5]["chosen"] == [1, 1, 0] and d["unknown"]["S2"] == [9]
    page = series_to_html(sg, "T <x>")
    assert page.count("</script>") == 1                        # the annotation cannot close the script early
    assert "<title>T &lt;x&gt;</title>" in page
    blob = re.search(r"const D=(.*?);\nconst NS", page, re.S).group(1)
    assert json.loads(blob.replace("<\\/", "</"))["region"] == "ref"


def test_cli_writes_html(tmp_path):
    import build_series_graph
    (tmp_path / "ref.fa").write_text(">chrT\n" + REF + "\n")
    (tmp_path / "m.tsv").write_text("sample\tdate\nS1\t2020-01-01\nS2\t2020-01-03\nS3\t2020-01-04\n")
    files = []
    for k, v in S.items():
        (tmp_path / f"{k}.variants.tsv").write_text(table(*v))
        files.append(str(tmp_path / f"{k}.variants.tsv"))
    assert build_series_graph.main(["--variants", *files, "--metadata", str(tmp_path / "m.tsv"), "--id-column", "sample",
                                    "--date-column", "date", "--ref", str(tmp_path / "ref.fa"), "--html", "--out", str(tmp_path / "o")]) == 0
    assert "const D=" in (tmp_path / "o.html").read_text()
