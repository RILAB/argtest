import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import tskit

import argtest_common as mc
import mutload_summary as ms
import split_individual_beds as sib
import trim_samples as tsamp


def make_simple_ts():
    tables = tskit.TableCollection(sequence_length=10)
    tables.individuals.metadata_schema = tskit.MetadataSchema.permissive_json()
    pop = tables.populations.add_row()
    ind0 = tables.individuals.add_row(metadata={"id": "A"})
    ind1 = tables.individuals.add_row(metadata={"id": "B"})
    n0 = tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=0, individual=ind0, population=pop)
    n1 = tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=0, individual=ind1, population=pop)
    anc = tables.nodes.add_row(time=1, population=pop)
    tables.edges.add_row(left=0, right=10, parent=anc, child=n0)
    tables.edges.add_row(left=0, right=10, parent=anc, child=n1)
    s1 = tables.sites.add_row(position=1, ancestral_state="0")
    s7 = tables.sites.add_row(position=7, ancestral_state="0")
    tables.mutations.add_row(site=s1, node=n0, derived_state="1")
    tables.mutations.add_row(site=s7, node=n1, derived_state="1")
    tables.sort()
    return tables.tree_sequence()


def make_ts_no_mutations(n_samples=2, length=10):
    tables = tskit.TableCollection(sequence_length=length)
    tables.individuals.metadata_schema = tskit.MetadataSchema.permissive_json()
    pop = tables.populations.add_row()
    inds = [tables.individuals.add_row(metadata={"id": f"I{i}"}) for i in range(n_samples)]
    samples = [
        tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=0, individual=inds[i], population=pop)
        for i in range(n_samples)
    ]
    anc = tables.nodes.add_row(time=1, population=pop)
    for s in samples:
        tables.edges.add_row(left=0, right=length, parent=anc, child=s)
    tables.sort()
    return tables.tree_sequence()


def make_ts_many_individuals(n=100, length=10):
    tables = tskit.TableCollection(sequence_length=length)
    tables.individuals.metadata_schema = tskit.MetadataSchema.permissive_json()
    pop = tables.populations.add_row()
    inds = [tables.individuals.add_row(metadata={"id": f"I{i}"}) for i in range(n)]
    samples = [
        tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=0, individual=inds[i], population=pop)
        for i in range(n)
    ]
    anc = tables.nodes.add_row(time=1, population=pop)
    for s in samples:
        tables.edges.add_row(left=0, right=length, parent=anc, child=s)
    s1 = tables.sites.add_row(position=1, ancestral_state="0")
    tables.mutations.add_row(site=s1, node=samples[0], derived_state="1")
    tables.sort()
    return tables.tree_sequence()


def make_lineage_ts():
    tables = tskit.TableCollection(sequence_length=10)
    tables.individuals.metadata_schema = tskit.MetadataSchema.permissive_json()
    pop = tables.populations.add_row()
    names = ["L1_A", "L1_B", "L2_A", "L2_B"]
    inds = [tables.individuals.add_row(metadata={"id": name}) for name in names]
    samples = [
        tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=0, individual=inds[i], population=pop)
        for i in range(len(inds))
    ]
    anc = tables.nodes.add_row(time=1, population=pop)
    for s in samples:
        tables.edges.add_row(left=0, right=10, parent=anc, child=s)
    for pos, sample_idx in [(1, 0), (2, 0), (3, 1), (4, 2), (4.5, 3), (6, 1), (7, 1), (8, 0), (8.5, 2), (9, 3)]:
        site = tables.sites.add_row(position=pos, ancestral_state="0")
        tables.mutations.add_row(site=site, node=samples[sample_idx], derived_state="1")
    tables.sort()
    return tables.tree_sequence()


def make_stacked_mutation_ts():
    """3 haploid individuals A, B, C (nodes 0, 1, 2).

    Tree over [0, 10): root 4 -> (n0, node 3), node 3 -> (n1, n2).
    Site at 1: private mutation on n0 (A).
    Site at 7: 0->1 on node 3 (shared by B and C), then a back mutation 1->0
    on n2, whose parent is the node-3 mutation.
    """
    tables = tskit.TableCollection(sequence_length=10)
    tables.individuals.metadata_schema = tskit.MetadataSchema.permissive_json()
    pop = tables.populations.add_row()
    inds = [tables.individuals.add_row(metadata={"id": name}) for name in "ABC"]
    n0, n1, n2 = (
        tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=0, individual=i, population=pop)
        for i in inds
    )
    mid = tables.nodes.add_row(time=1, population=pop)
    root = tables.nodes.add_row(time=2, population=pop)
    tables.edges.add_row(left=0, right=10, parent=mid, child=n1)
    tables.edges.add_row(left=0, right=10, parent=mid, child=n2)
    tables.edges.add_row(left=0, right=10, parent=root, child=n0)
    tables.edges.add_row(left=0, right=10, parent=root, child=mid)
    s1 = tables.sites.add_row(position=1, ancestral_state="0")
    tables.mutations.add_row(site=s1, node=n0, derived_state="1")
    s7 = tables.sites.add_row(position=7, ancestral_state="0")
    m_mid = tables.mutations.add_row(site=s7, node=mid, derived_state="1", time=1.5)
    tables.mutations.add_row(site=s7, node=n2, derived_state="0", parent=m_mid, time=0.5)
    tables.sort()
    tables.build_index()
    tables.compute_mutation_parents()
    return tables.tree_sequence()


@pytest.fixture
def summary_root(tmp_path, monkeypatch):
    """Redirect mutload_summary's repo-root results/ and logs/ into tmp_path.

    ``ms.main`` derives its output dirs from ``Path(__file__).parent.parent``,
    so pointing ``__file__`` at ``tmp_path/scripts/...`` keeps the tests from
    writing into (or cleaning) the real repo's results/ and logs/.
    """
    monkeypatch.setattr(ms, "load_ts", lambda path: tskit.load(path))
    monkeypatch.setattr(ms, "__file__", str(tmp_path / "scripts" / "mutload_summary.py"))
    return tmp_path


def _run_summary(monkeypatch, root, ts, out, **overrides):
    ts_path = root / f"{Path(out).stem}.trees"
    ts.dump(ts_path)
    monkeypatch.setattr(ms, "parse_args", lambda: _ms_args(ts_path, out=out, **overrides))
    ms.main()
    return (root / "results" / out).read_text()


def test_windowing_sanity():
    ts = make_simple_ts()
    windows = np.array([0, 5, 10], dtype=float)
    load = mc.mutational_load(ts, windows=windows)
    names = mc.sample_names(ts)
    load, unique = mc.aggregate_by_individual(load, names)
    assert unique == ["A", "B"]
    assert load.shape == (2, 2)
    # First window has site at 1 on A, second window has site at 7 on B
    assert load[0, 0] == 1
    assert load[0, 1] == 0
    assert load[1, 0] == 0
    assert load[1, 1] == 1


def test_trim_samples_single_pass_removes_target_node_mutations():
    ts = make_simple_ts()
    intervals = {"A": {"starts": [0.0], "ends": [5.0]}}

    trimmed, summary = tsamp.trim_samples_single_pass(ts, intervals)

    assert summary["names_removed"] == {"A"}
    assert trimmed.sites_position.tolist() == [7.0]


def test_trim_samples_resolves_node_names_for_samples_without_individuals():
    named = make_stacked_mutation_ts()
    tables = named.dump_tables()
    nodes = tables.nodes
    nodes.set_columns(
        flags=nodes.flags,
        time=nodes.time,
        population=nodes.population,
        individual=np.full(nodes.num_rows, tskit.NULL, dtype=np.int32),
        metadata=nodes.metadata,
        metadata_offset=nodes.metadata_offset,
    )
    tables.individuals.clear()
    ts = tables.tree_sequence()
    assert mc.sample_names(ts) == ["node0", "node1", "node2"]

    intervals = {"node0": {"starts": [0.0], "ends": [5.0]}}
    trimmed, summary = tsamp.trim_samples_single_pass(ts, intervals)

    assert summary["names_removed"] == {"node0"}
    assert summary["unmatched_names"] == []
    # node0 is isolated inside the removed interval and attached outside it;
    # node1 and node2 keep their shared parent throughout.
    inside = trimmed.at(2.0)
    assert inside.parent(0) == tskit.NULL and inside.num_children(0) == 0
    assert trimmed.at(7.0).parent(0) != tskit.NULL
    for pos in (2.0, 7.0):
        tree = trimmed.at(pos)
        assert tree.parent(1) == tree.parent(2) != tskit.NULL

    # Same result as trimming the equivalent named individual "A".
    by_name, _ = tsamp.trim_samples_single_pass(
        named, {"A": {"starts": [0.0], "ends": [5.0]}}
    )
    assert trimmed.tables.edges == by_name.tables.edges
    assert trimmed.sites_position.tolist() == by_name.sites_position.tolist()
    assert (
        next(trimmed.variants()).genotypes.tolist()
        == next(by_name.variants()).genotypes.tolist()
    )


def test_trim_samples_single_pass_reports_unmatched_names():
    ts = make_stacked_mutation_ts()
    intervals = {
        "A": {"starts": [0.0], "ends": [5.0]},
        "2": {"starts": [0.0], "ends": [10.0]},
    }

    _, summary = tsamp.trim_samples_single_pass(ts, intervals)

    assert summary["names_removed"] == {"A"}
    assert summary["unmatched_names"] == ["2"]
    assert summary["available_names"] == ["A", "B", "C"]


def test_trim_samples_cli_errors_on_unmatched_individuals(tmp_path):
    ts_path = tmp_path / "in.trees"
    make_stacked_mutation_ts().dump(str(ts_path))
    out = tmp_path / "out.trees"
    script = Path(tsamp.__file__)

    def run(*extra):
        return subprocess.run(
            [sys.executable, str(script), str(ts_path), "--out", str(out), *extra],
            capture_output=True,
            text=True,
        )

    bad = run("--individuals", "A,NOPE")
    assert bad.returncode != 0
    assert "NOPE" in bad.stderr and "Nothing was written" in bad.stderr
    assert not out.exists()

    good = run("--individuals", "A")
    assert good.returncode == 0, good.stderr
    assert out.exists()


def test_trim_samples_single_pass_preserves_structure():
    ts = make_stacked_mutation_ts()
    intervals = {"A": {"starts": [0.0], "ends": [5.0]}}

    trimmed, summary = tsamp.trim_samples_single_pass(ts, intervals)

    assert summary == {
        "names_removed": {"A"},
        "intervals_applied": 1,
        "sample_nodes_removed": 1,
        "unmatched_names": [],
        "available_names": ["A", "B", "C"],
    }
    # Sample ids, order and names survive simplify.
    assert trimmed.samples().tolist() == [0, 1, 2]
    assert mc.sample_names(trimmed) == ["A", "B", "C"]

    # A is isolated inside the removed interval and attached outside it.
    inside = trimmed.at(2.0)
    assert inside.parent(0) == tskit.NULL and inside.num_children(0) == 0
    outside = trimmed.at(7.0)
    assert outside.parent(0) != tskit.NULL
    # B and C keep their shared parent throughout.
    for pos in (2.0, 7.0):
        tree = trimmed.at(pos)
        assert tree.parent(1) == tree.parent(2) != tskit.NULL

    # A's private site inside the interval is gone; the stacked site remains.
    assert trimmed.sites_position.tolist() == [7.0]
    site = trimmed.site(0)
    assert [m.derived_state for m in site.mutations] == ["1", "0"]
    shared, back = site.mutations
    assert back.parent == shared.id
    assert shared.parent == tskit.NULL
    assert next(trimmed.variants()).genotypes.tolist() == [0, 1, 0]

    # Mutation parents are consistent with the trimmed topology.
    recomputed = trimmed.dump_tables()
    recomputed.compute_mutation_parents()
    assert recomputed.mutations.parent.tolist() == trimmed.tables.mutations.parent.tolist()


def test_build_snp_windows_single_variant_per_window():
    ts = make_simple_ts()
    windows = ms.build_snp_windows(ts, 1)
    assert windows.tolist() == [0.0, 7.0, 10.0]


def test_build_snp_windows_groups_variants():
    ts = make_simple_ts()
    windows = ms.build_snp_windows(ts, 2)
    assert windows.tolist() == [0.0, 10.0]


def test_build_snp_windows_no_mutations():
    ts = make_ts_no_mutations()
    windows = ms.build_snp_windows(ts, 5)
    assert windows.tolist() == [0.0, 10.0]


def test_outside_band_is_elementwise_against_expected():
    # Each cell is compared to its own expectation, high and low.
    load = np.array([[12, 5, 1], [2, 2, 2]], dtype=float)
    expected = np.array([[5, 5, 5], [2, 2, 4]], dtype=float)
    mask = mc.outside_band(load, expected, 0.5)
    assert mask.tolist() == [[True, False, True], [False, False, False]]


def test_outside_band_edges_are_not_flagged():
    # Band is [2.5, 7.5]; values exactly on either edge stay inside.
    expected = np.array([5.0, 5.0, 5.0, 5.0])
    load = np.array([2.5, 7.5, 2.4, 7.6])
    assert mc.outside_band(load, expected, 0.5).tolist() == [False, False, True, True]


def test_zero_expected_flags_observed_positive_load():
    # A zero simulated expectation still participates in outlier calling:
    # observed zero is fine, but observed-positive load is high relative to zero.
    load = np.array([[3, 0]], dtype=float)
    expected = np.array([[0, 0]], dtype=float)
    assert mc.outside_band(load, expected, 0.5).tolist() == [[True, False]]


def test_load_chart_html_contains_bar_chars():
    load = np.array([0.5, 1.0])
    result = ms.load_chart_html(load, ["A", "B"], "Test")
    assert "█" in result
    assert "Test" in result


def test_load_chart_html_marks_outliers_red():
    load = np.array([0.5, 1.0])
    outlier_mask = np.array([True, False])
    result = ms.load_chart_html(load, ["A", "B"], "Test", outlier_mask=outlier_mask)
    lines = result.splitlines()
    row_a = next(ln for ln in lines if ">A<" in ln)
    row_b = next(ln for ln in lines if ">B<" in ln)
    # The flagged individual's whole row is red; the other row is not.
    assert "#d62728" in row_a and "#444444" not in row_a
    assert "#444444" in row_b and "#d62728" not in row_b


def test_summarize_lineage_flags_groups_prefixes():
    rows = ms.summarize_lineage_flags(
        ["L1_A", "L1_B", "L2_A"],
        [True, False, True],
    )
    # Sorted by flagged count desc, then by lineage name asc.
    assert rows == [("L1", 2, 1), ("L2", 1, 1)]


def _ms_args(ts_path, **overrides):
    base = {
        "ts": str(ts_path),
        "window_size": 5.0,
        "snp_window": None,
        "cutoff": 0.5,
        "mutation_rate": 1.0,
        "random_seed": 1,
        "out": "out.html",
        "name_substring_to_remove": "_anchorwave",
    }
    base.update(overrides)
    return type("A", (), base)()


def _patch_constant_expected(monkeypatch, value):
    # Force a deterministic per-individual expected so threshold outcomes are
    # independent of msprime's RNG.
    def _fake(ts, windows, names, mutation_rate, seed):
        n_ind = len({n for n in names})
        n_win = len(windows) - 1
        return np.full((n_win, n_ind), value, dtype=float)
    monkeypatch.setattr(ms, "simulate_expected_load", _fake)


def test_outputs_written(summary_root, monkeypatch):
    _patch_constant_expected(monkeypatch, 3.0)
    html = _run_summary(monkeypatch, summary_root, make_simple_ts(), "out.html")

    assert (summary_root / "logs" / "out.log").exists()
    # Two windows × two individuals = 4 (window, individual) pairs.
    # Per-window expected = 3, band = [1.5, 4.5]. Observed per cell is 1 or 0,
    # all below 1.5, so all 4 pairs are flagged for trimming.
    assert "4 of 4 (window, individual) pairs flagged for trimming" in html
    # With everything pruned, residual obs and exp are zero for each individual
    # → residual flag never fires.
    assert "All 2 individuals within the cutoff band after pruning" in html
    assert "Outlier cutoff: 0.500 of sim expectation" in html
    # Lineage table shows flagged + total per lineage. No residual flags.
    assert "<td>A</td><td>0</td><td>1</td>" in html
    assert "<td>B</td><td>0</td><td>1</td>" in html


def test_outputs_written_with_lineage_table(summary_root, monkeypatch):
    # Window 0 (pos 0-5): L1_A=2, L1_B=1, L2_A=1, L2_B=1.
    # Window 1 (pos 5-10): L1_A=1, L1_B=2, L2_A=1, L2_B=1.
    # Per-window expected = 0.75, band = [0.375, 1.125]. L1_A's 2 in W0 and
    # L1_B's 2 in W1 are above the band → those pairs flag. After pruning,
    # residuals lie inside the cutoff band by construction.
    _patch_constant_expected(monkeypatch, 0.75)
    html = _run_summary(monkeypatch, summary_root, make_lineage_ts(), "lineage.html")
    assert "Flagged individuals by lineage" in html
    assert "2 of 8 (window, individual) pairs flagged for trimming" in html
    assert "All 4 individuals within the cutoff band after pruning" in html
    # Residual flag never fires here → all lineage flagged counts are 0.
    assert "<td>L1</td><td>0</td><td>2</td>" in html
    assert "<td>L2</td><td>0</td><td>2</td>" in html


def test_summary_writes_only_report_and_log(summary_root, monkeypatch):
    # mutload_summary is report-only: it must not emit a trimmed tree sequence.
    _patch_constant_expected(monkeypatch, 3.0)
    _run_summary(monkeypatch, summary_root, make_simple_ts(), "out.html")
    assert sorted(p.name for p in (summary_root / "results").iterdir()) == ["out.html"]
    assert sorted(p.name for p in (summary_root / "logs").iterdir()) == ["out.log"]


def test_no_mutations_outliers_empty(summary_root, monkeypatch):
    # Zero observed and zero expected everywhere: nothing is outside the band.
    _patch_constant_expected(monkeypatch, 0.0)
    html = _run_summary(monkeypatch, summary_root, make_ts_no_mutations(), "nomut.html")
    assert "0 of 4 (window, individual) pairs flagged for trimming" in html
    assert "All 2 individuals within the cutoff band after pruning" in html


def test_single_sample_ts():
    ts = make_ts_no_mutations(n_samples=1, length=10)
    windows = np.array([0, 10], dtype=float)
    load = mc.mutational_load(ts, windows=windows)
    names = mc.sample_names(ts)
    load, unique = mc.aggregate_by_individual(load, names)
    assert unique == ["I0"]
    assert load.tolist() == [[0]]


def test_overlapping_bed_with_commas(tmp_path):
    bed = tmp_path / "x.bed"
    bed.write_text("chr1\t1\t4\tA,B\nchr1\t3\t5\tB,C\n")
    remove = mc.load_remove_intervals([bed])
    assert remove == {
        "A": {"starts": [1.0], "ends": [4.0]},
        # Overlapping spans are kept separate here; merging happens in trim.
        "B": {"starts": [1.0, 3.0], "ends": [4.0, 5.0]},
        "C": {"starts": [3.0], "ends": [5.0]},
    }


def test_many_individuals_shapes():
    ts = make_ts_many_individuals(n=100, length=10)
    windows = np.array([0, 10], dtype=float)
    load = mc.mutational_load(ts, windows=windows)
    names = mc.sample_names(ts)
    load, unique = mc.aggregate_by_individual(load, names)
    assert unique == [f"I{i}" for i in range(100)]
    assert load.shape == (1, 100)
    # Only I0 carries a mutation.
    assert load[0, 0] == 1 and load[0, 1:].sum() == 0


def test_relative_bed_paths(tmp_path, monkeypatch):
    bed = tmp_path / "rel.bed"
    bed.write_text("chr1\t1\t3\tA\n")
    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        remove = mc.load_remove_intervals([Path("rel.bed")])
        assert remove == {"A": {"starts": [1.0], "ends": [3.0]}}
    finally:
        os.chdir(cwd)


def test_output_overwrite(summary_root, monkeypatch):
    _patch_constant_expected(monkeypatch, 3.0)
    first = _run_summary(monkeypatch, summary_root, make_simple_ts(), "overwrite.html")
    out = summary_root / "results" / "overwrite.html"
    ms.main()
    second = out.read_text()
    assert first == second


def test_outputs_written_with_snp_windows(summary_root, monkeypatch):
    _patch_constant_expected(monkeypatch, 3.0)
    html = _run_summary(
        monkeypatch, summary_root, make_simple_ts(), "snp_out.html",
        window_size=None, snp_window=1,
    )
    # One SNP per window -> windows [0, 7) and [7, 10): 2 windows x 2 individuals,
    # each observed 0 or 1 against a band of [1.5, 4.5], so all 4 flag.
    assert "4 of 4 (window, individual) pairs flagged for trimming" in html


def test_remove_bed_parsing(tmp_path):
    bed = tmp_path / "x.bed"
    bed.write_text("chr1\t1\t3\tA,B\nchr1\t5\t6\tC\n")
    remove = mc.load_remove_intervals([bed])
    assert set(remove.keys()) == {"A", "B", "C"}
    assert remove["A"]["starts"] == [1.0]
    assert remove["B"]["starts"] == [1.0]
    assert remove["C"]["starts"] == [5.0]


def test_remove_bed_parsing_skips_track_and_browser_lines(tmp_path):
    bed = tmp_path / "x.bed"
    bed.write_text('track name="x"\nbrowser position chr1:1-10\nchr1\t1\t3\tA\n')
    assert mc.load_remove_intervals([bed]) == {"A": {"starts": [1.0], "ends": [3.0]}}



def test_bed_dir_files_lists_visible_bed_files_only(tmp_path):
    for name in ["B.bed", "A.bed", "._A.bed", "notes.txt", "C.bed.gz"]:
        (tmp_path / name).write_text("chr1\t0\t1\n")
    (tmp_path / "sub.bed").mkdir()
    assert [p.name for p in sib.bed_dir_files(tmp_path)] == ["A.bed", "B.bed"]


def test_split_beds_routes_rows_to_their_chromosome(tmp_path):
    beds = tmp_path / "beds"
    beds.mkdir()
    # Filename stem is the sample ID when column 4 is absent.
    (beds / "A.bed").write_text("chr1\t0\t2\nchr2\t4\t6\nchr1\t8\t9\n")
    # Column 4 names override the stem; bare-numeric names alias chr1/chr2;
    # large integer coordinates must survive without float formatting.
    (beds / "shared.bed").write_text("1\t3\t4\tB,C\n2\t0\t123456789\tB\n")
    # Only on a chromosome outside the run.
    (beds / "D.bed").write_text("scaf9\t0\t10\n")
    out = tmp_path / "out"

    rows, unmatched = sib.split_beds(
        sib.bed_dir_files(beds), ["amaranth.chr1", "chr2", "chr3"], out
    )

    assert rows == {"amaranth.chr1": 3, "chr2": 2, "chr3": 0}
    assert unmatched == ["scaf9"]
    assert (out / "chr3.bed").read_text() == ""
    assert (out / "chr2.bed").read_text() == "chr2\t4\t6\tA\nchr2\t0\t123456789\tB\n"
    # The per-chrom file is a valid --remove BED with explicit sample IDs.
    assert mc.load_remove_intervals([out / "amaranth.chr1.bed"]) == {
        "A": {"starts": [0.0, 8.0], "ends": [2.0, 9.0]},
        "B": {"starts": [3.0], "ends": [4.0]},
        "C": {"starts": [3.0], "ends": [4.0]},
    }


def test_split_beds_truncates_stale_output(tmp_path):
    beds = tmp_path / "beds"
    beds.mkdir()
    (beds / "A.bed").write_text("chr1\t0\t2\n")
    out = tmp_path / "out"
    out.mkdir()
    (out / "chr1.bed").write_text("chr1\t5\t6\tSTALE\n")
    sib.split_beds(sib.bed_dir_files(beds), ["chr1"], out)
    assert (out / "chr1.bed").read_text() == "chr1\t0\t2\tA\n"


def test_split_beds_rejects_ambiguous_chrom_names(tmp_path):
    bed = tmp_path / "A.bed"
    bed.write_text("1\t0\t2\nchr_1\t4\t6\n")
    with pytest.raises(ValueError, match="more than one entry"):
        sib.split_beds([bed], ["chr1"], tmp_path / "out")


def test_split_individual_beds_cli_fails_when_no_chrom_matches(tmp_path):
    beds = tmp_path / "beds"
    beds.mkdir()
    (beds / "A.bed").write_text("LG01\t0\t2\n")
    res = subprocess.run(
        [sys.executable, sib.__file__, "--bed-dir", str(beds),
         "--chroms", "chr1", "chr2", "--out-dir", str(tmp_path / "out")],
        capture_output=True, text=True,
    )
    assert res.returncode != 0
    assert "no BED chromosome matches a pipeline chromosome" in res.stderr
    assert "BED chromosomes: LG01" in res.stderr


def test_trim_samples_unions_overlapping_intervals_from_both_sources(tmp_path):
    """Regression: a step-3 outlier BED and a trim_bed_dir BED that overlap on
    the same individual are unioned, not one overriding the other."""
    ts_path = tmp_path / "in.trees"
    make_stacked_mutation_ts().dump(str(ts_path))
    out = tmp_path / "out.trees"
    # Outliers: A over [0, 4). Individual BED (split form): A over [2, 8),
    # overlapping the outlier interval, plus C over [6, 8).
    outliers = tmp_path / "outliers.bed"
    outliers.write_text("chr1\t0\t4\tA\n")
    beds = tmp_path / "beds"
    beds.mkdir()
    (beds / "A.bed").write_text("chr1\t2\t8\n")
    (beds / "C.bed").write_text("chr1\t6\t8\n")
    split = tmp_path / "split"
    sib.split_beds(sib.bed_dir_files(beds), ["chr1"], split)

    res = subprocess.run(
        [sys.executable, tsamp.__file__, str(ts_path), "--out", str(out),
         "--remove", str(outliers), "--remove", str(split / "chr1.bed")],
        capture_output=True, text=True,
    )
    assert res.returncode == 0, res.stderr

    trimmed = tskit.load(str(out))
    # A is detached over the union [0, 8) and only there.
    for x in (0.5, 3, 5, 7.5):
        assert trimmed.at(x).parent(0) == tskit.NULL, x
    assert trimmed.at(9).parent(0) != tskit.NULL
    # C detached over [6, 8) only; B untouched.
    assert trimmed.at(7).parent(2) == tskit.NULL
    assert trimmed.at(5).parent(2) != tskit.NULL
    # B is untouched (over [6, 8) it is the only lineage left, so it has no
    # parent there; its allele at 7 is checked below).
    assert all(trimmed.at(x).parent(1) != tskit.NULL for x in (1, 5, 9))
    # A's private site at 1 (inside the outlier part only) is gone, and the
    # B/C site at 7 keeps B's derived allele.
    pos = trimmed.sites_position.tolist()
    assert 1.0 not in pos
    assert trimmed.genotype_matrix()[pos.index(7.0), 1] == 1
