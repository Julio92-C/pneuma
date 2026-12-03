"""Tests for validation/lib: the v0.4.0 validation runner's metrics, verdicts and pre-flight input check."""
import importlib.util
import sys
from pathlib import Path

import pytest

LIB = Path(__file__).resolve().parents[2] / "validation" / "lib"


def load(name):
    spec = importlib.util.spec_from_file_location(name, LIB / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


metrics = load("context_metrics")
verify = load("verify")
check_inputs = load("check_inputs")


def write_tsv(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\t".join(header) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))


HIT_COLS = ["sample", "database", "gene", "read_context", "contig_context", "final_context", "context_source",
            "context_conflict", "intrinsic_variant", "weak_vote"]


@pytest.fixture
def results(tmp_path):
    """A small results folder: 4 CARD hits, 1 PlasmidFinder hit, 2 plasmid units, group summary, manifest, MultiQC."""
    r = tmp_path / "results_v040"
    write_tsv(r / "context" / "hit_context.tsv", HIT_COLS, [
        ["S1", "card", "tet(L)", "plasmid", "plasmid", "plasmid", "contig", "no", "no", "no"],
        ["S1", "card", "rpoB2", "chromosome", "no_contig_match", "chromosome", "read", "no", "yes", "NA"],
        ["S2", "card", "vanA", "unresolved", "chromosome", "chromosome", "contig", "no", "no", "yes"],
        ["S2", "card", "sul1", "plasmid", "chromosome", "chromosome", "contig", "yes", "no", "no"],
        ["S2", "plasmidfinder", "rep27", "plasmid", "plasmid", "plasmid", "contig", "no", "no", "no"],
    ])
    write_tsv(r / "context" / "reads" / "loci_reads_card.tsv", ["sample", "category"],
              [["S1", "plasmid"], ["S1", "unresolved"], ["S2", "unresolved"], ["S2", "chromosome"]])
    write_tsv(r / "context" / "reads" / "loci_reads_card_score_only.tsv", ["sample", "category"],
              [["S1", "plasmid"], ["S1", "plasmid"], ["S2", "unresolved"], ["S2", "chromosome"]])
    write_tsv(r / "context" / "plasmid_drafts" / "circular_plasmid_candidates.tsv", ["contig", "repeat"], [["c1", "no"], ["c2", "yes"]])
    write_tsv(r / "mobilome" / "plasmid_units.tsv", ["unit", "n_samples", "replicons", "ARGs"], [
        ["PU001", "16", "rep27_2_repA(pSGG1)", "tet(L);tet(O/W/32/O)"],
        ["PU002", "3", "rep27_2_repA(pSGG1)", "sul1;qacEdelta1"],
    ])
    write_tsv(r / "context" / "summary" / "arg_context_by_group.tsv",
              ["group_by", "group", "database", "category", "pooled_fraction", "n_samples"], [
                  ["type", "Surface", "card", "plasmid", "0.4412", "30"],
                  ["type", "Air", "card", "unresolved", "0.93", "31"],
                  ["ward", "B", "card", "plasmid", "0.2", "10"],
              ])
    write_tsv(r / "pipeline_info" / "database_manifest.tsv", ["name", "version"], [["genomad_db", "1.9"], ["kraken2_db", "x"]])
    (r / "multiqc").mkdir(parents=True)
    (r / "multiqc" / "multiqc_report.html").write_text("<div id='mqc-section-genomic_context_card'></div>")
    return r


# ---- context_metrics ----

def test_static_metrics(results):
    res = metrics.Results(results)
    assert res.value("card.final.plasmid_pct") == pytest.approx(25.0)
    assert res.value("card.final.chromosome_pct") == pytest.approx(75.0)
    assert res.value("card.on_contig_pct") == pytest.approx(75.0)
    assert res.value("read_plasmid_pct.evidence_rule") == pytest.approx(25.0)
    assert res.value("read_plasmid_pct.score_only") == pytest.approx(50.0)
    assert res.value("read_contig_conflict_pct") == pytest.approx(100 / 3)   # 3 resolved on both (any db), 1 conflict
    assert res.value("replicon_called_chromosome") == 0
    assert res.value("intrinsic_variant_called_plasmid") == 0
    assert res.value("weak_vote_pct") == pytest.approx(25.0)               # 1 of 4 hits on a contig
    assert res.value("circular_drafts") == 2
    assert res.value("manifest.genomad_db_rows") == 1
    assert res.value("multiqc.context_section") == 1


def test_read_plasmid_pct_per_database(results):
    # replicon reads are plasmid by the evidence rule; the pooled number mixes them in, the per-database one does not
    write_tsv(results / "context" / "reads" / "loci_reads_plasmidfinder.tsv", ["category"], [["plasmid"]] * 4)
    write_tsv(results / "context" / "reads" / "loci_reads_plasmidfinder_score_only.tsv", ["category"], [["plasmid"]] * 4)
    res = metrics.Results(results)
    assert res.value("read_plasmid_pct.card.evidence_rule") == pytest.approx(25.0)
    assert res.value("read_plasmid_pct.card.score_only") == pytest.approx(50.0)
    assert res.value("read_plasmid_pct.plasmidfinder.evidence_rule") == pytest.approx(100.0)
    assert res.value("read_plasmid_pct.evidence_rule") == pytest.approx(62.5)          # pooled: 5 of 8
    assert res.value("read_plasmid_pct.vfdb.evidence_rule") == 0.0                    # no file: no hits


def test_query_metrics(results):
    res = metrics.Results(results)
    assert res.value("never_plasmid[tet(L)]") == 1
    assert res.value("never_plasmid[rpoB]") == 0
    assert res.value("unit_samples[replicons~rep27;ARGs~tet(L)]") == 16
    assert res.value("unit_samples[ARGs~sul1;ARGs~qacEdelta1]") == 3
    assert res.value("unit_samples[ARGs~blaKPC]") == 0
    assert res.value("samples_with_gene[vanA]") == 1
    assert res.value("group[type=Surface].card.plasmid_pct") == pytest.approx(44.12)


def test_unknown_metric_names_the_known_ones(results):
    with pytest.raises(KeyError, match="card.final.plasmid_pct"):
        metrics.Results(results).value("card.final.plasmids")


def test_missing_group_lists_available_groups(results):
    with pytest.raises(KeyError, match="type=Air"):
        metrics.Results(results).value("group[type=surface].card.plasmid_pct")


def test_no_results_folder_is_explained(tmp_path):
    with pytest.raises(FileNotFoundError, match="hit_context.tsv"):
        metrics.Results(tmp_path / "nothing")


# ---- verify ----

def expect_file(tmp_path, lines):
    p = tmp_path / "cohort.expect"
    p.write_text("metric\top\tvalue\ttol\ton_fail\tnote\n" + "\n".join(lines) + "\n")
    return p


def test_verdicts(results, tmp_path):
    exp = verify.load_expectations(expect_file(tmp_path, [
        "card.final.plasmid_pct\tapprox\t29\t5\tFAIL\tprototype 29%",         # 25 within 29 +- 5
        "card.final.chromosome_pct\tapprox\t13\t5\tKNOWN\tchromosome gap",     # 75: out of range, known
        "replicon_called_chromosome\teq\t0\t\tFAIL\tnegative control",
        "unit_samples[replicons~rep27;ARGs~tet(L)]\tmin\t10\t\tFAIL\tPU001",
        "read_contig_conflict_pct\tmax\t5\t\tFAIL\tread vs contig",           # 50 > 5
        "card.final.plasmids\teq\t0\t\tFAIL\ttypo in the metric name",
    ]))
    rows = verify.evaluate(exp, metrics.Results(results))
    status = {r["metric"]: r["status"] for r in rows}
    assert status == {
        "card.final.plasmid_pct": "PASS",
        "card.final.chromosome_pct": "KNOWN",
        "replicon_called_chromosome": "PASS",
        "unit_samples[replicons~rep27;ARGs~tet(L)]": "PASS",
        "read_contig_conflict_pct": "FAIL",
        "card.final.plasmids": "ERROR",
    }
    by = {r["metric"]: r for r in rows}
    assert by["card.final.plasmid_pct"]["expected"] == "29 +- 5"
    assert by["read_contig_conflict_pct"]["expected"] == "<= 5"
    assert by["read_contig_conflict_pct"]["observed"] == "33.3"
    assert "card.final.plasmid_pct" in by["card.final.plasmids"]["observed"]   # the error names valid metrics


def test_log_metric(results, tmp_path):
    log = tmp_path / "job.o1"
    log.write_text("WARN: Medaka model mismatch\nok\nWARN: something else\n")
    exp = verify.load_expectations(expect_file(tmp_path, [
        "log_lines[Medaka.*(WARN|warn)|WARN.*Medaka]\teq\t0\t\tFAIL\tR9.4.1 model",
        "log_lines[configuration problem]\teq\t0\t\tFAIL\tFlye on thin samples",
    ]))
    rows = verify.evaluate(exp, metrics.Results(results), log_path=log)
    assert [r["status"] for r in rows] == ["FAIL", "PASS"]


def test_log_metric_ignores_the_verify_report_appended_to_the_log(results, tmp_path):
    # the job runs verify at the end with --log on its own .o file, so a later verify reads its own earlier table,
    # whose notes quote the pattern ("... never \"configuration problem\"")
    log = tmp_path / "job.o2"
    log.write_text("Flye produced no output (few reads)\n"
                   "validation: lung (Lung cohort, v0.4.0) | scripts 2fa3e25 | pipeline 805b74e | 2026-11-30 02:26:55\n"
                   "PASS   log_lines[configuration problem]  expected = 0  observed 0  "
                   "thin samples: Flye says \"produced no output\", never \"configuration problem\"\n"
                   "summary: 9 PASS, 2 FAIL\n")
    exp = verify.load_expectations(expect_file(tmp_path, ["log_lines[configuration problem]\teq\t0\t\tFAIL\tFlye"]))
    assert verify.evaluate(exp, metrics.Results(results), log_path=log)[0]["status"] == "PASS"


def test_log_metric_without_log_is_skipped(results, tmp_path):
    exp = verify.load_expectations(expect_file(tmp_path, ["log_lines[WARN]\teq\t0\t\tFAIL\tx"]))
    assert verify.evaluate(exp, metrics.Results(results))[0]["status"] == "SKIP"


def test_exit_code(results, tmp_path):
    good = expect_file(tmp_path, ["circular_drafts\tapprox\t2\t0\tFAIL\tx", "card.final.chromosome_pct\teq\t0\t\tKNOWN\tgap"])
    assert verify.main([str(results), str(good)]) == 0           # KNOWN does not fail the run
    bad = expect_file(tmp_path, ["circular_drafts\teq\t5\t\tFAIL\tx"])
    assert verify.main([str(results), str(bad)]) == 1


@pytest.mark.parametrize("cohort", ["chicken", "hospital", "lung"])
def test_committed_expectations_are_valid(cohort, results, tmp_path):
    """Every row of cohorts/<cohort>.expect loads and names a metric the runner can compute (no typos reach the cluster)."""
    exp = verify.load_expectations(LIB.parent / "cohorts" / f"{cohort}.expect")
    assert exp
    log = tmp_path / "job.o1"
    log.write_text("nothing\n")
    rows = verify.evaluate(exp, metrics.Results(results), log_path=log)
    errors = [r for r in rows if r["status"] == "ERROR" and "no group" not in r["observed"]]
    assert errors == []
    for e in exp:
        float(e["value"])
        if e["op"] == "approx":
            float(e["tol"])


# ---- check_inputs ----

def make_inputs(tmp_path, sheet_rows=None, meta_samples=("A1", "B1")):
    kdb = tmp_path / "k2"
    kdb.mkdir()
    for f in ("hash.k2d", "opts.k2d", "taxo.k2d", "database300mers.kmer_distrib"):
        (kdb / f).write_text("x")
    reads = tmp_path / "reads"
    reads.mkdir()
    (reads / "A1.fastq.gz").write_text("@r\nACGT\n+\n!!!!\n")
    (reads / "B1.fastq.gz").write_text("@r\nACGT\n+\n!!!!\n")
    sheet = tmp_path / "sheet.csv"
    rows = sheet_rows if sheet_rows is not None else [
        ["A1", "R1", "B1", "", str(reads / "A1.fastq.gz"), "false"],
        ["B1", "R1", "B1", "", str(reads / "B1.fastq.gz"), "true"],
    ]
    sheet.write_text("sample,run_id,batch,site,fastq,is_control\n" + "".join(",".join(r) + "\n" for r in rows))
    meta = tmp_path / "meta.csv"
    meta.write_text("sample,sample_type\n" + "".join(f"{s},Exhale\n" for s in meta_samples))
    params = tmp_path / "params.yaml"
    params.write_text(f'input: "{sheet}"\nkraken2_db: "{kdb}"\nbracken_read_length: 300\n'
                      f'meridian_metadata: "{meta}"\nmeridian_group: "sample_type"\n')
    return params, sheet


def test_inputs_ok(tmp_path):
    params, _ = make_inputs(tmp_path)
    problems, info = check_inputs.check(params)
    assert problems == []
    assert any("2 rows" in i for i in info)


def test_outdir_may_not_exist_yet(tmp_path):
    params, _ = make_inputs(tmp_path)
    params.write_text(params.read_text() + f'outdir: "{tmp_path / "results_v040"}"\n')
    assert check_inputs.check(params)[0] == []


def test_missing_fastq_names_row_sample_and_path(tmp_path):
    params, _ = make_inputs(tmp_path, sheet_rows=[["A1", "R8", "B2", "", "/nowhere/A1-EBSP07.fastq.gz", "false"]],
                            meta_samples=("A1",))
    problems, _ = check_inputs.check(params)
    assert len(problems) == 1
    assert "row 1" in problems[0] and "A1 R8" in problems[0] and "/nowhere/A1-EBSP07.fastq.gz" in problems[0]
    assert "expected" in problems[0]


def test_kraken_db_missing_file_says_what_is_expected(tmp_path):
    params, _ = make_inputs(tmp_path)
    (tmp_path / "k2" / "database300mers.kmer_distrib").unlink()
    problems, _ = check_inputs.check(params)
    assert any("database300mers.kmer_distrib" in p and "bracken_read_length" in p for p in problems)


def test_sample_missing_from_metadata(tmp_path):
    params, _ = make_inputs(tmp_path, meta_samples=("A1",))
    problems, _ = check_inputs.check(params)
    assert any("B1" in p and "meridian_metadata" in p for p in problems)


def test_group_column_missing_from_metadata(tmp_path):
    params, _ = make_inputs(tmp_path)
    params.write_text(params.read_text().replace('meridian_group: "sample_type"', 'meridian_group: "type,ward"'))
    problems, _ = check_inputs.check(params)
    assert any("type" in p and "column" in p for p in problems)


def test_metadata_checksum(tmp_path):
    params, _ = make_inputs(tmp_path)
    problems, _ = check_inputs.check(params, metadata_md5="f" * 32)
    assert any("meridian_metadata" in p and "md5" in p and "f" * 32 in p for p in problems)


def test_samplesheet_checksum(tmp_path):
    params, sheet = make_inputs(tmp_path)
    problems, _ = check_inputs.check(params, samplesheet_md5="0" * 32)
    assert any("md5" in p and "0" * 32 in p for p in problems)
    import hashlib
    good = hashlib.md5(sheet.read_bytes()).hexdigest()
    assert check_inputs.check(params, samplesheet_md5=good)[0] == []


# ---- environment_table ----

environment_table = load("environment_table")


def test_environment_table_splits_a_cohort_by_a_metadata_column(results, tmp_path):
    # seqkit stats give the read count and N50 per sample
    for s, n, n50 in (("S1", 100, 4000), ("S2", 300, 2000)):
        write_tsv(results / "preprocess" / "seqkit" / f"{s}.tsv", ["file", "num_seqs", "N50"], [[f"{s}.fastq.gz", n, n50]])
    meta = tmp_path / "meta.csv"
    meta.write_text("sample,type\nS1,Surface\nS2,Air\n")

    rows = environment_table.table(results, "hospital", meta, "type")
    assert [r["environment"] for r in rows] == ["hospital Air", "hospital Surface"]
    air, surface = rows
    assert (surface["samples"], surface["reads"], surface["read_n50_median"]) == (1, 100, 4000)
    assert surface["card_hits"] == 2 and surface["plasmid_pct"] == pytest.approx(50.0)
    assert surface["on_contig_pct"] == pytest.approx(50.0)
    assert surface["read_plasmid_evidence_pct"] == pytest.approx(50.0)
    assert surface["read_plasmid_score_only_pct"] == pytest.approx(100.0)
    assert air["chromosome_pct"] == pytest.approx(100.0) and air["unresolved_pct"] == pytest.approx(0.0)
    assert air["weak_vote_pct"] == pytest.approx(50.0)


def test_environment_table_without_metadata_is_one_row(results):
    rows = environment_table.table(results, "chicken")
    assert len(rows) == 1 and rows[0]["environment"] == "chicken" and rows[0]["card_hits"] == 4
