# Julio92-C/pneuma: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Unreleased

### `Added`

- `pipeline_info/low_depth_samples.tsv`: one row per sample with its read count after host removal, `--min_reads` and the `LOW_DEPTH` flag ([#41](https://github.com/Julio92-C/pneuma/issues/41), [#46](https://github.com/Julio92-C/pneuma/pull/46), @PolishLithuanianCommonwealth).
- Docs: a guide to non-human hosts with `--host_index`, with a chicken RefSeq example ([#40](https://github.com/Julio92-C/pneuma/issues/40), [#45](https://github.com/Julio92-C/pneuma/pull/45), @PolishLithuanianCommonwealth); when to change `--abricate_minid` / `--abricate_mincov` ([#42](https://github.com/Julio92-C/pneuma/issues/42), [#43](https://github.com/Julio92-C/pneuma/pull/43), @Song-d-s).
- README: a Contributors list, and the contributors in `manifest.contributors` of `nextflow.config`.

### `Changed`

- The MERIDIAN image is `ghcr.io/julio92-c/meridian:v1.4.2` (was `v1.4.1`). No reported number changes; the supplementary workbook now always has the cross-domain gene alpha p-value sheet ([meridian#18](https://github.com/Julio92-C/meridian/issues/18)), and `manifest.json` keeps panel subsections ([meridian#24](https://github.com/Julio92-C/meridian/issues/24)). Release notes: <https://github.com/Julio92-C/meridian/releases/tag/v1.4.2>.
- Docs: the Nextflow 26.04 strict-syntax note is now at the top of the README ([#36](https://github.com/Julio92-C/pneuma/issues/36)); the database build is shown as a `-params-file` with real example releases (`kraken_release: '20250402'`, `taxdump_month: '2025-04'`) ([#33](https://github.com/Julio92-C/pneuma/issues/33)); a table separates `--abricate_db` (directory) from `--abricate_dbs` (database names) ([#35](https://github.com/Julio92-C/pneuma/issues/35)); `docs/usage.md` notes that sample, patient and subject IDs made only of digits are refused ([#38](https://github.com/Julio92-C/pneuma/pull/38)).

## v0.4.1 - 2026-12-22

### `Added`

- `validation/`: four public ONT cohorts beside chicken and hospital (`gstt_icu`, `cf_sputum`, `wastewater`, `wetlands`) and `lib/build_ena_samplesheet.py`, which builds a samplesheet from a deposit's ENA filereport with the name, control and subject rules as regex options. These are portability runs: each `.expect` holds the built-in invariants only, and no cohort has been run yet ([#21](https://github.com/Julio92-C/pneuma/pull/21)).

### `Changed`

- The MERIDIAN image is `ghcr.io/julio92-c/meridian:v1.4.1` (was `v1.3.1`, whose image no longer exists: the MERIDIAN repository was re-created on 2026-12-10). This is not only a tag bump: since MERIDIAN v1.4.0 the community stages use clade counts at every rank by default, so diversity, taxonomy and differential-abundance results differ from a v0.4.0 run on the same data ([meridian#2](https://github.com/Julio92-C/meridian/issues/2)) ([#19](https://github.com/Julio92-C/pneuma/issues/19)).

### `Fixed`

- CI: a stuck task in the nf-test job now fails after 15 min with the name of the process, instead of hanging silently until GitHub's 90-min job limit; the Nextflow logs of a failed or cancelled run are uploaded as the `nf-test-logs` artifact ([#18](https://github.com/Julio92-C/pneuma/issues/18)).
- Recentrifuge no longer stops the run on a sample whose Kraken2 per-read file has no classified read (empty, or only unclassified reads): the sample is left out of Recentrifuge and of `meridian/inputs/pneuma.rcf.meridian.csv`, with a warning naming it (and saying so when it is a negative control). The run fails with a clear message only when no sample has a classified read ([#12](https://github.com/Julio92-C/pneuma/issues/12)).
- Recentrifuge 2.1.2 reads the first line of a Kraken file as a format check and does not count it, so every sample lost one read in `contamination/` and a 1-line file stopped the run; that line is now given twice, so every read is counted ([#12](https://github.com/Julio92-C/pneuma/issues/12)).

## v0.4.0 - 2026-12-07

Genomic context of every ARG, VF and replicon hit, local assembly, mobilome, MERIDIAN hand-off table; on by default.

### `Added`

- Samplesheet column `subject` (the host unit samples are grouped by: patient, animal, pen...); `patient` stays as its alias and outputs keep the name `patient`.
- `bin/arg_context.py`, `bin/bin_recovery.py` (prototype, not yet wired into the workflow): genomic context of ARGs (plasmid / chromosomal MGE / chromosome / unresolved) from reads and from community contigs, and community bins with read-vote species and depth/breadth across a subject's samples.
- Genomic context, layer 1 (`GENOMIC_CONTEXT`, on by default; `--genomic_context false` skips it): the reads carrying an ABRicate hit are pooled and classified with geNomad 1.13.0, and every hit is placed as plasmid / chromosomal_mge / chromosome / unresolved (`context/reads/loci_reads_<db>.tsv`). A plasmid call needs plasmid evidence on the read: a hallmark or conjugation gene in geNomad's gene table, or a PlasmidFinder / MOB-suite replicon. Parameters `--context_databases`, `--context_min_flank`, `--context_mge_window`, `--context_plasmid_min`, `--context_chrom_min`, `--genomad_splits`.
- geNomad database in `--build_databases` (`genomad_db/`, `--skip_genomad_download`) and `--db_dir`; `--genomad_db` for an existing one.
- `bin/hit_reads.py`; `bin/arg_context.py` reads plasmid evidence from geNomad's gene table, counts a PlasmidFinder hit on the same read as a replicon, and reports `gc_gene` / `gc_seq` / `gc_delta`.
- Genomic context layer 2 (`--context_local_assembly`, default on): per sample, the reads overlapping the hit reads (`--context_recruit_min_aln`, two rounds) are assembled with Flye `--meta`; ABRicate, geNomad and MOB-suite type the contigs and each read hit is mapped to its contig. Final call per read hit in `context/hit_context_<db>.tsv` (`contig_context`, `final_context`, `context_source`); a contig call replaces the read call only when resolved. CARD protein-variant models are flagged `intrinsic_variant`. A sample whose Flye run fails keeps its read-level calls, and the run logs a warning naming those samples.
- Mobilome branch (`--mobilome`, default on; needs `--mobsuite_db`, and `--medaka_model_path` unless `--polish_plasmids false`): circular hit contigs as plasmid drafts (`context/plasmid_drafts/`), Medaka polishing (a failed sample keeps its unpolished draft, with a warning), MOB-suite typing, ISEScan IS flanks around each ARG with composite-transposon calls (same IS family on both sides within `--context_is_window`, in any orientation; `orientation` column), and plasmid units across samples by MinHash identity (`--plasmid_unit_min_identity`) in `mobilome/`.
- `context/hit_context.tsv`: every read hit of every context database in one table, the MERIDIAN hand-off, with the hit read's Kraken2 taxon and lineage (`--taxdump`; `taxon_level`) and a contig host vote (`contig_taxon`, `contig_vote`, `contig_vote_reads`, `weak_vote`), and `context/summary/` (`arg_context_by_sample.tsv`, `arg_context_by_class.tsv`, `gene_context.tsv`, `taxon_resolution.tsv`, and `arg_context_by_group.tsv` with `--meridian_metadata` / `--meridian_group`), with CARD protein-variant hits counted apart (`n_intrinsic`). `bin/taxon_gene_context.py`; `bin/arg_context_summary.py` now summarises `hit_context.tsv`.
- MultiQC "Genomic context" sections: stacked final-context bars per sample for each context database, the plasmid-evidence rule (plasmid read calls with and without it), and the plasmid units.
- `hit_context_<db>.tsv`: `context_conflict` (a resolved contig call replaced a different resolved read call) and `gc_delta`. Flye's `repeat` flag in the assembly info and the plasmid-draft candidates.
- Module cards for every subworkflow (`docs/images/cards/`, `docs/images/make_module_cards.py`).
- `pipeline_info/database_manifest.tsv` records an explicitly passed `--genomad_db` (path and sha256).

### `Changed`

- `plasmid_units.tsv`: `read_taxa` now names the taxa (`read_taxids` is added with the taxids) and the Flye `repeat` flag is inserted as a column.
- `--meridian_metadata` is opened and its `--meridian_group` columns are checked by the genomic-context summary even with `--skip_meridian`; a missing column fails the run.
- Medaka polishes each sample's full local-assembly contigs before the circular drafts are cut out (a longer Medaka step); the polished full contigs are not published.
- Default runs now need `--mobsuite_db` and `--medaka_model_path`, or `--mobilome false`. `--build_databases` builds both whenever the mobilome is on, also with `--skip_pathogen_download` (`--skip_mobsuite_download` still leaves MOB-suite out).
- A read hit is carried onto its contig base by base along the alignment's CIGAR (minimap2 `-c`), not linearly; reads whose only hits are CARD protein-variant models no longer seed the read recruitment; Medaka polishes the plasmid drafts against all of the sample's contigs and the circles are cut out afterwards.
- On local-assembly contigs a plasmid call needs a replicon (MOB-suite or PlasmidFinder); a contig with a geNomad plasmid score and only relaxase / Mob hallmarks is `unresolved` (`plasmid_no_replicon`) and the hit keeps its read call. In the chicken batch 2 validation such contigs (ICE / IME-like, mostly carrying tet(W)) had raised the CARD plasmid share from 29% to 46% (30.5% when the run's hit table is re-scored with the rule).
- The warning for samples whose Flye or Medaka step produced nothing names the usual cause (too few recruited reads for Flye) instead of presenting it as a configuration problem.
- With `--pathogens`, a database the pathogen module and the mobilome both need is reported once, as a pathogen database.

### `Fixed`

- `--build_databases` with a second `--medaka_model` (e.g. an R9.4.1 model next to the R10.4.1 one) deleted the first: `PREPARE_MEDAKA_MODEL` published its whole `medaka/` folder, which replaced `--db_outdir/medaka`. It now publishes only the model file, so models built before are kept (`tests/database_build.nf.test`).

## v0.3.0 - 2026-11-08

Phase 2: priority-pathogen reconstruction and the pathogen report. Opt-in: `--pathogens` (default `false`) turns it on, so a run without it needs no pathogen database and behaves as in v0.2.x.

### `Added`

- Phase 2, pathogen reconstruction (spec 4.2, 5.5, 5.6): `PATHOGEN_RECONSTRUCTION` / `PATHOGEN_REPORT` with read extraction (KrakenTools `--include-children`), a minimap2 coverage gate (`--gate_min_depth`, `--gate_min_breadth`), Flye (`--flye_mode`, `--flye_meta`) -> Medaka (`--medaka_model`, staged model file), CheckM2, QUAST, skani species confirmation (`ani_min`), mlst, AMRFinderPlus (`--organism` map), ABRicate VFDB + PlasmidFinder on contigs, Bakta and optional MOB-suite (`--run_mobsuite`). Detect-only species report reads and Bracken abundance. Enabled with `--pathogens`.
- Patient-level fallback (amends the spec): optional `patient` samplesheet column; when no sample of a patient passes the gate for a species, its extracted reads are pooled across the patient's non-control samples, re-gated, assembled, and checked for mixed strains (minor-allele sites per kb, `--mixed_*`); `MIXED_STRAINS` status; cohort TSV `level` and `contributing_samples` columns; pooled results shown as `<STATUS> (pooled, patient <id>)` under each contributing sample. No cohort-level pooling.
- `assets/pathogen_panel.csv` (WHO-priority respiratory panel, tiers 1/2/3/D/R, with an optional `amrfinder_organism` column) and `assets/panel_references.tsv` (RefSeq reference genomes of panel species and confusables). `resolve_panel` resolves names to taxids (NCBI synonyms accepted with a warning; unknown names stop the run with suggestions).
- `pathogens/report/pathogen_cohort.tsv` (exactly one status per sample x panel species) and `pathogens/report/html/<sample>.pathogens.html`; MultiQC QUAST, CheckM2 and "Pathogen status per sample" sections. Units lost before the coverage gate show as `LOW_COVERAGE` with a note; MOB-suite writes no file for plasmid-free assemblies.
- `--build_databases` also prepares CheckM2, Bakta (`--bakta_db_type light|full`, default light), AMRFinderPlus, MOB-suite, the Medaka model, a record of the MLST schemes bundled in the mlst container and the panel reference genomes, all in `database_manifest.tsv`; `--db_dir` resolves them. `--skip_pathogen_download`, `--skip_mobsuite_download`.
- Tests: public-data fixture generator (`tests/make_pathogen_fixture.py`: NCBI RefSeq genomes + seeded Badread reads), a committed 120-kb real-tool fixture for CI, contract snippets of real tool outputs, read-only + offline container tests (`tests/pathogen_readonly.config`), and slow real-database tests in `tests/pathogen/` (tag `pathogen_real`, `nf-test.pathogen.config`).

### `Changed`

- Pathogen candidates: `--pathogen_min_est_depth` (default 2.5) skips read extraction for a sample x species whose estimated depth (Kraken2 clade reads x mean read length / panel reference genome size) cannot reach the coverage gate, in the sample or pooled over the patient; reported `LOW_COVERAGE` with the estimate. On a 143-sample cohort the old 10-read floor alone sent ~950 candidates to extraction and gating, most of which failed the gate. `0` restores the old behaviour.

- Validation round on a clinical ONT cohort (`docs/validation.md`):
  - Every assembly is typed (MLST, AMRFinderPlus, ABRicate, Bakta, MOB-suite). One that fails species confirmation keeps its status and is reported under its best skani match (`typed_as`); AMRFinderPlus gets `--organism` only for confirmed genomes.
  - `pathogen_cohort.tsv` gains `confirm_reason`, `typed_as`, `mimag_grade` (MIMAG-like, CheckM2 only) and `size_ratio` (assembly / panel reference). Purity and the read-back check are flags (notes), never gates.
  - New status `NOT_RESOLVED_BY_ANI`: the best hit is a listed close relative within `--pathogen_ani_confusable_delta` (default 0.5) ANI points of the panel species (e.g. *E. coli* / *Shigella*).
  - The read-back check (own reads mapped to the assembly, minor-allele sites per kb) runs for every assembly, not only confirmed patient-level ones.
  - New `pathogens/report/pathogen_genes.tsv`: one row per AMR / VF / replicon hit with its contig and MOB-suite placement (chromosome or plasmid).
  - Panel column `mlst_scheme` pins the MLST scheme per species; `none` marks species without one (previously *H. parainfluenzae* was typed with the *H. influenzae* scheme).
  - Negative controls are detection only (`DETECTED_ONLY` with a note) unless `--pathogen_gate_controls`.
  - `--meridian_random_effect_tests` defaults to `true` and applies only when `--meridian_random_effect` is set; turning it off with a random effect logs a warning.
  - `taxonomy/bracken/bracken_skipped.tsv` lists samples without a Bracken table and why.
  - MultiQC: "Pathogen reconstruction funnel" and "MERIDIAN failed stages" sections.
  - `pipeline_info/database_manifest.tsv` also records path and sha256 of databases passed directly (`--kraken2_db`, `--taxdump`, `--host_index`).

- MERIDIAN v1.3.1 (`--meridian_container`; adds the `shared_fraction`, `taxa_tree` and `daa_tree` stages; v1.3.1 fixes the `shared_fraction` and `network` failures seen on large cohorts), with three new pass-through options: `--meridian_random_effect_tests` (patient-aware permutation tests), `--meridian_control_match_cols` (negative controls matched per sample by run, else batch) and `--meridian_min_sample_reads` (beta-diversity read floor). Defaults keep the v1.1.0 behaviour.

- `TAXONOMY` also emits the per-sample Bracken tables (`bracken_tsv`).
- Re-running `--build_databases` into an existing `--db_outdir` keeps the manifest rows of databases not rebuilt.
- `-profile test` uses `tests/data/pathogen_fixture/taxdump` (a superset of the Phase 1 test taxdump with the panel species).
- Tube map: the planned pathogen lane is now an active line.

### `Removed`

- The site-specific SGE cluster profile. On an HPC cluster use `-profile singularity` and pass the scheduler settings in your own config with `-c`; `docs/usage.md` has an SGE example (per-core memory, Kraken2 at 110 GB).

### `Known issues`

- Pathogen defaults (`--gate_min_depth`, `--gate_min_breadth`, `--flye_meta`, `--mixed_max_het_per_kb`, `--pathogen_min_reads`) are provisional until the Phase 3 spike-in validation.

## v0.2.2 - 2026-10-26

### `Fixed`

- Host removal with a FASTA `--host_index`: the minimap2 index is built once (`HOSTILE_INDEX`) and shared by every sample. Before, hostile built its own `.mmi` (~7.7 GB for GRCh38) in every task's work dir, filling the disk on large cohorts. A `.mmi` is still used as given.

- The run failed at the very end, after MERIDIAN had finished, with `while scanning a simple key ... END_VERSIONS` (SGE/Singularity HPC cluster, v0.2.1). A `"\n"` in the `MERIDIAN_RUN` script became a real newline at column 0, so Nextflow did not strip the script indent and the indented `END_VERSIONS` heredoc terminator was never matched: `versions.yml` was malformed. The R newline escape is now doubled, and the real-MERIDIAN test checks that every `versions.yml` it emits is a valid YAML map.

## v0.2.1 - 2026-10-25

### `Fixed`

- No MERIDIAN HTML report on SGE/Singularity compute nodes: the scheduler sets `TMPDIR` to a node-local path that Singularity does not bind, and Quarto failed with `NotFound: No such file or directory (os error 2): tmpdir`. `MERIDIAN_RUN` now exports `TMPDIR`/`TMP`/`TEMP` to a `.tmp` folder in its task directory. The read-only real-MERIDIAN test (`tests/meridian_readonly.config`) sets an unbound `TMPDIR` to reproduce it.

## v0.2.0 - 2026-10-21

### `Added`

- In-pipeline database mode: `--build_databases --db_outdir <dir>` runs only the new `PREPARE_DATABASES` subworkflow (no `--input`, no analysis). It downloads Kraken2 PlusPF (`--kraken_release`), the NCBI taxdump (`--taxdump_month`), the Hostile `human-t2t-hla` index and the ABRicate `card`, `vfdb` and `plasmidfinder` databases, each in a pinned container, publishes them to `--db_outdir` (copy) and writes `database_manifest.tsv` (`name`, `version`, `path`, `sha256`; fails on an empty sha256 or date). `--skip_kraken_download`, `--skip_taxdump_download`, `--skip_hostile_download` and `--skip_abricate_download` leave a database out.
- `--db_dir <dir>` for analysis runs: fills `--taxdump`, `--host_index`, `--abricate_db`, `--database_manifest` and `--kraken2_db` from a folder built by `--build_databases` (or `bin/prepare_databases.sh`). Explicit parameters still override; the required files are validated with clear errors.
- MultiQC now summarises the whole pipeline in the order QC -> host removal -> taxonomy -> contamination -> functional: NanoStat, SeqKit stats, nanoq, Porechop (with `--run_porechop`), Kraken2 and Bracken sections, plus custom-content tables for Hostile (reads in/out, % host removed), Recentrifuge (`pneuma_controls.rcf.stat.csv`) and ABRicate (hits per sample and database). The General Statistics table gets `Reads after QC`, `% Host removed` and `% Classified` columns. Tables are built by the new `bin/make_mqc_tables.py` (process `MULTIQC_TABLES`, also published to `multiqc/custom_tables/`) with pytest and nf-test coverage.
- `bin/build_database_manifest.py`, modules `PREPARE_KRAKEN2_DB`, `PREPARE_TAXDUMP`, `PREPARE_HOSTILE_INDEX`, `PREPARE_ABRICATE_DB`, `DATABASE_MANIFEST`, with `-stub` blocks; nf-test and pytest coverage; database mode on the metro map.

### `Changed`

- `--meridian_group` accepts a comma-separated list of metadata columns: one MERIDIAN comparison (`MERIDIAN_CONFIG` + `MERIDIAN_RUN`) per column, in parallel, with study id `<study_id>_<column>`, published to `meridian/<column>/` (a single column uses the same layout). Each column is validated (exists, at least 2 distinct non-NA levels among non-control samples) by `MERIDIAN_CONFIG`, which needs only the metadata and runs at the start of the pipeline.
- The MERIDIAN image is the single parameter `--meridian_container` (default `ghcr.io/julio92-c/meridian:v1.1.0`).
- MERIDIAN v1.1.0 stage safety net: a MERIDIAN analysis stage that fails no longer aborts the run; it is listed in `meridian/<column>/Reports/stage_errors.csv` and the report, and PNEUMA logs a Nextflow warning naming the comparison and the failed stages.
- Real-container integration test for a sparse low-biomass case (`tests/data/meridian_fixture/sparse/`): ARG hits only in samples of one group and a single VF gene; both comparisons must produce a report with no failed stages.
- Tube map redrawn: branching lines from the Kraken2 interchange, a three-in/two-out junction before MERIDIAN, MultiQC as its own branch, and filled stops marking the steps reported in MultiQC.
- `MERIDIAN_RUN` works in a writable copy of `/opt/meridian` (renv library symlinked), so the Quarto report and `Rplots.pdf` no longer fail when the image is read-only or the container runs as a non-root user.
- Real-container integration test (`tests/meridian_integration.nf.test`, tag `meridian_real`, synthetic fixture from `tests/make_meridian_fixture.py`), run on demand with `nf-test test tests/meridian_integration.nf.test -c nf-test.meridian.config --tag meridian_real --profile docker,test`.

- `--input` and `--outdir` (and `--kraken2_db`, `--taxdump`, `--host_index`) are no longer `required` in `nextflow_schema.json`; nf-schema cannot express conditional requirements, so `PIPELINE_INITIALISATION` enforces them (all required for analysis unless resolvable from `--db_dir`; `--db_outdir` plus the release parameters for `--build_databases`).
- Docs: `--build_databases` is the primary way to prepare databases; `bin/prepare_databases.sh` stays as a fallback, fetched with `curl` from the release tag (the Nextflow assets path in the old docs was wrong for newer Nextflow).

### `Fixed`

- With several `--meridian_group` columns only the first comparison ran `MERIDIAN_RUN` (the others were configured but never ran): the shared inputs (ABRicate summary, Kraken2/Bracken tables, Recentrifuge CSV) were queue channels holding one item, consumed by the first `(group, config)` tuple. They are now value channels (`.first()`), so `MERIDIAN_RUN` runs once per group. A pipeline-level nf-test (`tests/main.nf.test`, real workflow wiring) asserts one successful `MERIDIAN_RUN` per group and that `meridian/` holds only `inputs/` and the per-group folders.
- No MERIDIAN HTML report under Singularity/Apptainer: Quarto renders `templates/report.qmd` in place inside `/opt/meridian`, which is read-only there, and `run_pipeline.R` still logged "done". `MERIDIAN_RUN` now builds a writable mirror `meridian_rw/` in the task directory (symlinks to every top-level entry of `/opt/meridian`, a real copy of `templates/` and `run_pipeline.R`), points `R_PROFILE_USER` at the mirror's `.Rprofile`, verifies renv still resolves `/opt/meridian/renv/library`, redirects the Quarto/deno XDG caches into the task directory, and exits non-zero when `stages.report` is true but `Reports/pipeline_report.html` is missing. The real-MERIDIAN integration test now runs the container `--read-only` (`tests/meridian_readonly.config`) and asserts the report for each group.
- Hand MERIDIAN only per-sample Recentrifuge triplets (drop EXCLUSIVE/SHARED/Details columns): the raw Recentrifuge 2.1.2 CSV made MERIDIAN's `clean_data` fail with `left_join(): Input columns in x must be unique`. New `RCF_FOR_MERIDIAN` process (`bin/rcf_for_meridian.py`) keeps column 1 plus exactly one `cnt/una/sco` triplet per samplesheet sample (controls included) and writes `meridian/inputs/pneuma.rcf.meridian.csv`; `contamination/pneuma.rcf.data.csv` stays raw.
- Recentrifuge data CSV header (Samples/Stats labels) required by MERIDIAN v1.0.0: Recentrifuge 2.1.2 leaves the first cell of row 1 and row 2 empty; `RECENTRIFUGE` now normalises them with `sed` so that MERIDIAN's `clean_data` step can parse the CSV correctly.
- MERIDIAN renv activation under Singularity: on HPC clusters with unwritable HOME, `$HOME/.cache/R/renv/sandbox` activation failed, falling back to an empty library. `MERIDIAN_RUN` now exports `RENV_CONFIG_SANDBOX_ENABLED=FALSE` and pins the sandbox directory to `$PWD/.renv_root`.
- KrakenTools `kreport2krona` outputs were published to a stray top-level `krakentools/` folder. They are now intermediate (not published); every process in `conf/modules.config` was checked, and the same fix applies to `CAT_FASTQ` (`cat/`) and `UNTAR` (`untar/`, the unpacked Kraken2 database). `PORECHOP_ABI` now publishes only its log, to `preprocess/porechop_abi/`. An nf-test asserts the published top-level folders.
- Per-sample `functional/<sample>_abricate.csv` repeated the header once per database; it now has a single header (`summary_reportClean.csv` is unchanged).
- NanoPlot wrote an identically named `NanoStats.txt` for every sample, so MultiQC saw only one sample; the files are now named `<sample>.NanoStats.txt`. nanoq runs with `-vv` so that its report is parseable by MultiQC.
- `hostile fetch` no longer exists in Hostile 2.0.2 (the pinned version); `bin/prepare_databases.sh` now calls `hostile index fetch --name human-t2t-hla --minimap2`.

### `Known issues`

- Nextflow 26.04 (strict syntax by default) passes command-line values as strings, so boolean and numeric flags fail schema validation; use `-params-file` or `NXF_SYNTAX_PARSER=v1` (documented in README and `docs/usage.md`).
- ABRicate's `vfdb` download (`www.mgc.ac.cn`) was returning HTTP 500 / timing out on 2026-10-13 when tested; `--build_databases` fails at the ABRicate step until the host recovers (the same applies to `prepare_databases.sh`).

## v0.1.1 - 2026-10-13

### `Added`

- MultiQC station on the pipeline metro map.
- README "Help & version" section, HPC profile and Singularity cache guidance, description of the `test` profile data.

### `Fixed`

- `Unrecognized config option 'validation.*'` warnings on Nextflow 26.04: bumped `nf-schema` from 2.5.1 to 2.6.1.
- `RECENTRIFUGE` version command used an invalid `\.` escape in a Groovy string, which made the module fail to compile on Nextflow 25.10.4 (the declared minimum).

### `Dependencies`

- `nf-schema` 2.5.1 -> 2.6.1.

## v0.1.0 - 2026-10-12

v0.1.0 — Phase 1 core: preprocess, taxonomy, contamination, functional reads, MERIDIAN hand-off

Initial release of Julio92-C/pneuma, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- Preprocess: run pooling, optional Porechop_ABI, nanoq, NanoPlot, seqkit stats, Hostile host removal, `LOW_DEPTH` flag.
- Taxonomy: Kraken2, Bracken, KrakenTools report combination, Krona.
- Contamination: Recentrifuge (plain and control mode).
- Functional reads: ABRicate (`card`, `vfdb`, `plasmidfinder`) on Kraken-tagged reads.
- MERIDIAN hand-off (config generation and containerised run).
- `docker`, `singularity` and `test` profiles, plus a site-specific SGE cluster profile (since removed); `bin/prepare_databases.sh`.

### `Fixed`

### `Dependencies`

### `Deprecated`
