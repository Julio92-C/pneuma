# Julio92-C/pneuma: Output

## Introduction

This document describes the output produced by PNEUMA. All paths are relative to the results directory given with `--outdir`. Directory names are fixed by `publishDir` rules in [`conf/modules.config`](../conf/modules.config); the rule applying to every other process is `<outdir>/<first word of the process name, lower-case>`.

Per-sample file names start with the sample name from the samplesheet (`SAMPLE-01` below is a placeholder). Reads from several runs of the same sample are pooled before analysis, so there is one set of per-sample outputs per `sample`.

## Pipeline overview

- [`preprocess/`](#preprocess): read QC, host removal
- [`taxonomy/`](#taxonomy): Kraken2, Bracken, combined reports, Krona
- [`contamination/`](#contamination): Recentrifuge
- [`functional/`](#functional): ABRicate on taxid-tagged reads
- [`context/`](#genomic-context): genomic context of every ABRicate hit (on by default, `--genomic_context`); mobilome in [`mobilome/`](#genomic-context)
- [`pathogens/`](#pathogens): priority-pathogen reconstruction and the pathogen report (opt-in, `--pathogens`)
- [`meridian/`](#meridian): MERIDIAN config and results
- [`multiqc/`](#multiqc): one report for all stages
- [`pipeline_info/`](#pipeline-information)

Module cards for each subworkflow: [docs/images/cards/](images/cards/).

### Preprocess

<details markdown="1">
<summary>Output files</summary>

- `preprocess/nanoq/`
  - `<sample>.nanoq.stats`: read-length and quality summary from nanoq (published `*.stats` only; also parsed by MultiQC).
- `preprocess/clean_reads/`
  - `<sample>.hostile.fastq.gz`: reads after host removal with Hostile; these feed the taxonomy stage.
  - `<sample>.hostile.json`: Hostile run log (JSON).
- `preprocess/nanoplot/<sample>/`: NanoPlot HTML report, plots and summary text files (`<sample>.NanoStats.txt` is parsed by MultiQC).
- `preprocess/seqkit/`: `seqkit stats -T -a` tables.
- `preprocess/porechop_abi/<sample>.porechop_abi.log`: adapter-trimming log, only with `--run_porechop`.

</details>

Reads are optionally adapter-trimmed (`porechop_abi`, `--run_porechop`), filtered with nanoq (`--nanoq_min_length`, `--nanoq_min_qscore`) and depleted of host reads with Hostile. A sample with fewer than `--min_reads` reads after host removal is flagged `LOW_DEPTH` in the log, recorded in `pipeline_info/low_depth_samples.tsv` alongside all other samples, and skipped by Bracken. Pooled reads (`cat`), adapter-trimmed reads and the unpacked Kraken2 database are intermediate and not published.

### Taxonomy

<details markdown="1">
<summary>Output files</summary>

- `taxonomy/kraken2/`
  - `<sample>.report.txt`: Kraken2 report.
  - `<sample>.classifiedreads.txt`: per-read Kraken2 assignments (also used by Recentrifuge).
- `taxonomy/bracken/`: Bracken abundance tables and Bracken-style reports per sample (`-l`, `-t`, `-r` from `--bracken_level`, `--bracken_threshold`, `--bracken_read_length`).
- `taxonomy/`
  - `kraken2_combined_reports.txt`: KrakenTools-combined Kraken2 reports for all samples, arranged for MERIDIAN.
  - `bracken_arranged.csv`: combined Bracken table arranged for MERIDIAN.
- `taxonomy/krona/`: interactive Krona HTML charts. The KrakenTools `kreport2krona` text files that feed Krona are intermediate and not published.

</details>

Classification uses the Kraken2 PlusPF index (`--kraken2_db`, `--kraken2_confidence`); the NCBI taxdump (`--taxdump`) supplies lineages.

### Contamination

<details markdown="1">
<summary>Output files</summary>

- `contamination/`
  - `pneuma.rcf.data.csv`: Recentrifuge per-taxon table across samples.
  - `pneuma.rcf.html`: interactive Recentrifuge report (plain mode).
  - `pneuma_controls.rcf.*`: control-mode report, written only when the samplesheet marks negative controls (`is_control = true`).

A sample whose Kraken2 per-read file has no classified read (no reads left after host removal, or
only unclassified reads) is left out of Recentrifuge, and out of the MERIDIAN copy of its table, with
a warning in the run log. When that sample is a negative control, its taxa are not subtracted.

</details>

### Functional

<details markdown="1">
<summary>Output files</summary>

- `functional/`
  - `<sample>_abricate.csv`: ABRicate hits for the Kraken-tagged reads of one sample, searched against the databases in `--abricate_dbs` (default `card,vfdb,plasmidfinder`) at `--abricate_minid` / `--abricate_mincov` (default 80 / 80). One header line, then one row per hit; the `DATABASE` column tells the databases apart. A sample without hits has the header only.
  - `summary_reportClean.csv`: hits of all samples merged into one table.

</details>

The tagged read FASTA files that feed ABRicate are intermediate and not published.

### Genomic context

<details markdown="1">
<summary>Output files</summary>

- `context/reads/`
  - `loci_reads_<db>.tsv` (one per database in `--context_databases`): one row per ABRicate hit, with its call.
    - `sample`, `route` (`reads`), `seq` (`<sample>__<read id>`), `seq_len`, `gene`, `drug_class`, `start`, `end`.
    - `category`: `plasmid`, `chromosomal_mge`, `chromosome` or `unresolved`.
    - `reason`: the evidence behind the call (`genomad`, `genomad+mobsuite`, `mobsuite`, `provirus`, `mge_genes_nearby`) or why it is unresolved (`short_flank`, `plasmid_score_only`, `plasmid_no_replicon` (contigs only: plasmid score and hallmarks but no replicon), `low_scores`, `no_scores`, `conflict_mob_plasmid_genomad_chromosome`).
    - `plasmid_score`, `chromosome_score`, `virus_score`: geNomad scores of the read.
    - `in_provirus`, `mge_genes` (integrase / transposase genes within `--context_mge_window`), `mob_molecule`, `mob_detail` (replicons on the read).
    - `gc_gene`, `gc_seq`, `gc_delta`: GC content of the gene, of the read and their difference (a horizontal-transfer signal).
  - `loci_reads_<db>_score_only.tsv`: the same calls from geNomad scores alone (no plasmid-evidence rule), for comparison.
  - `genomad/hit_reads_*.tsv`: geNomad's aggregated scores, virus and plasmid summaries and gene table for the pooled hit reads.
- `context/hit_context_<db>.tsv` (one per database in `--context_databases`; local assembly): one row per read hit, with the final call.
  - `sample`, `seq`, `database`, `gene`, `drug_class`, `read_len`, `start`, `end`.
  - `read_context`, `read_reason`: the read-level call and its evidence (same values as `category` / `reason` above).
  - `contig`, `contig_len`, `contig_gene`, `contig_context`, `contig_reason`: the contig the read maps to (same sample only), the matching gene on it and the contig's call. Only read alignments with identity (matches / alignment block length) >= 80% are used; the gene is carried onto the contig through the one of those that covers it best. A contig hit of the same gene matches within 500 bp of that position; a hit of a different gene only when it overlaps it. Among matching hits, the same gene wins, then the largest overlap, then a resolved call. `contig_context` is `no_contig_match` when no alignment of >= 80% identity covers the gene or no contig hit matches. The gene is carried onto the contig base by base along the alignment's CIGAR.
  - `final_context`: `plasmid`, `chromosomal_mge`, `chromosome` or `unresolved`. The contig call replaces the read call only when it is resolved.
  - `context_source`: where `final_context` comes from (`read` or `contig`).
  - `context_conflict`: `yes` when a resolved contig call replaced a different resolved read call (the read and contig disagreed).
  - `intrinsic_variant`: `yes` for CARD protein-variant models (ABRicate finds the gene but cannot check the resistance mutation), otherwise `no`. Reads whose only hits are CARD protein-variant models are not local-assembly seeds, so they are usually not mapped to the contigs and keep their read call (`contig_context = no_contig_match`); filter on `intrinsic_variant`.
  - `gc_delta`: from the read call (gene GC minus read GC).
- `context/hit_context.tsv`: every read hit of every context database in one table (the MERIDIAN hand-off): the columns of `hit_context_<db>.tsv` with `element` (`AMR`, `VFs`, `MGEs`) after `database`, then
  - `kraken_taxid`, `kraken_rank`, `kraken_name`, `species`, `genus`, `family`, `phylum`: the hit read's Kraken2 taxon and its lineage (`--taxdump`);
  - `taxon_level`: the most specific of `species`, `genus`, `family`, `above_family`, or `unclassified`;
  - `contig_taxon`, `contig_vote`, `contig_vote_reads`: the host vote of the hit reads on the hit's contig (each read votes once, for its species or genus); `weak_vote`: `yes` when the share is below 0.5, fewer than 2 reads voted or two taxa tie for the most votes, `no`, or `NA` for a hit not on a contig. With `--context_local_assembly false` the table is built from the read calls: `contig_context` is `no_contig_match`, `weak_vote` is `NA`, and `contig`, `contig_len`, `contig_gene`, `contig_reason` and the other vote columns are empty.
- `context/summary/`
  - `arg_context_by_sample.tsv`: `sample`, `database`, `category`, `n_hits`, `fraction`, `n_intrinsic`, `intrinsic_share` (CARD protein-variant hits among them).
  - `arg_context_by_class.tsv`: CARD hits per drug class (a multi-class gene counts in each class), same columns without `sample` / `database`.
  - `arg_context_by_group.tsv` (with `--meridian_metadata` and `--meridian_group`): `group_by`, `group`, `database`, `category`, `n_samples`, `n_hits`, `pooled_fraction`, `mean_sample_fraction`, `n_intrinsic`.
  - `gene_context.tsv`: per database and gene, `n_hits`, `n_samples`, hits per category, `n_intrinsic`.
  - `taxon_resolution.tsv`: per element and final context, the share of hits whose read is named to species, genus, family, only above family, or unclassified.
- `context/local_assembly/`
  - `recruitment/<sample>.r1.recruit.tsv`, `<sample>.r2.recruit.tsv`: `sample`, `round`, `recruited`, `total_reads` for each recruitment round.
  - `contigs/`: the Flye `--meta` contigs of each sample (`<sample>.contigs.fa`, `<sample>.assembly_info.tsv` with columns `sample`, `contig`, `length`, `coverage`, `circular`, `repeat` (Flye's repeat flag)).
  - `all_contigs.fa`, `contig_hits.tsv`: the pooled contigs and the ABRicate hits on them.
  - `genomad/*.tsv`: geNomad scores, virus and plasmid summaries and gene table of the contigs that carry a hit.
  - `mobsuite/hit_contigs.mobtyper.txt`: MOB-suite typing of those contigs.
  - `loci_contigs_<db>.tsv`, `loci_contigs_<db>_score_only.tsv`: the contig calls (same columns as `loci_reads_<db>.tsv`).
- `context/plasmid_drafts/` (mobilome)
  - `circular_plasmid_candidates.tsv`: circular contigs with a hit, one row each: `contig`, `sample`, `length`, `coverage`, `repeat`, `reads`, `plasmid_score`, `chromosome_score`, `hallmarks`, `conjugation`, `replicons`, `mob_rep`, `relaxase`, `mpf`, `mobility`, `ARGs`, `VFs`, `read_taxa`. `reads` counts the recruited reads whose best alignment is on the contig.
  - `circular_plasmid_candidates.fa`: the sequences of those drafts (unpolished), with `sample`, `length`, `replicons` and `ARGs` in the header.
  - `per_sample/<sample>.circles.fa`: the same drafts split by sample (the Medaka input).
  - `polished/<sample>.circles.polished.fasta`: the drafts cut out of the sample's contigs after Medaka polished all of them (when `--polish_plasmids`; a sample whose polishing failed keeps its unpolished draft).
- `mobilome/`
  - `plasmid_units.tsv`: one row per plasmid unit (drafts from any sample with MinHash identity >= `--plasmid_unit_min_identity`): `unit`, `n_samples`, `samples`, `n_contigs`, `representative`, `length`, `repeat` (`yes` when Flye flagged any member contig), the union of `replicons`, `mob_rep`, `relaxase`, `mpf`, then `mobility`, `ARGs`, `VFs`, `IS_families`, `read_taxa` (the top three Kraken2 taxa of the hit reads on the drafts, by name), `read_taxids` (the same with taxids), `mean_rpm`: recruited reads (best alignment on the draft) per million clean reads, summed over a sample's drafts in the unit and averaged over the samples that have a draft in it. Units are built from the unpolished drafts (`circular_plasmid_candidates.fa`), not the Medaka-polished ones.
  - `plasmid_unit_members.tsv`: one row per draft in a unit: `unit`, `contig`, `sample`, `length`, `coverage`, `repeat`, `reads`, `rpm` (that draft's reads per million clean reads of its sample).
  - `is_flanks.tsv`: one row per CARD hit on a contig: `sample`, `contig`, `gene`, `start`, `end`, `strand`, then `left_is` / `left_family` / `left_strand` / `left_distance` and the same four for `right_`, `composite_transposon` (`yes` when the same IS family flanks the gene on both sides within `--context_is_window`, in any orientation) and `orientation` (`inverted`, `direct` or `unknown`; empty when not composite).
  - `isescan/hit_contigs.isescan.tsv`: ISEScan's IS table for the hit contigs (header only when it found none).

</details>

### Pathogens

Only produced with `--pathogens` (pathogen reconstruction is opt-in).

<details markdown="1">
<summary>Output files</summary>

- `pathogens/panel/panel_resolved.tsv`: the panel with taxids (+ descendants), matched name class, confusable accessions.
- `pathogens/pathogen_candidates.tsv`: per sample × panel species: Kraken2 clade reads, Bracken estimate, decision (`low_depth`, `detect`, `not_detected`, `below_min_reads`, `extract`). `pathogens/pathogen_samples.tsv`: per-sample read totals and unclassified %.
- `pathogens/gate/<unit>.coverage.txt`, `<unit>.gate.tsv`: samtools coverage of the unit's reads on the panel reference; mean depth, breadth, pass.
- `pathogens/assemblies/<unit>.fasta`: Medaka-polished Flye assembly; `assemblies/flye/` Flye logs.
- `pathogens/qc/checkm2/pathogens_checkm2_report.tsv`, `pathogens/qc/quast/`: one CheckM2 and one QUAST run over all assemblies.
- `pathogens/species/<unit>.skani.tsv`, `<unit>.species.tsv`: ANI against the panel reference and its confusables, and the confirmation verdict.
- `pathogens/mixed_strain/<unit>.mixed.tsv`: minor-allele sites per kb of patient-level (pooled) assemblies.
- `pathogens/typing/{mlst,amrfinderplus,abricate,mobsuite}/`, `pathogens/annotation/bakta/<unit>/`: typing and annotation of confirmed assemblies. MOB-suite writes no file for an assembly without plasmids.
- `pathogens/report/pathogen_cohort.tsv`: one row per sample × panel species (`level=sample`, exactly one status each) plus one row per pooled patient × species (`level=patient`, with `contributing_samples`).
- `pathogens/report/html/<sample>.pathogens.html`: per-sample report (Tier 1–3, detect-only, Tier R, patient-level section).

</details>

A *unit* is `<sample>.<Species_name>` (sample level) or `patient-<patient>.<Species_name>` (pooled).
Statuses: `NOT_DETECTED`, `DETECTED_ONLY` (detect tier), `LOW_DEPTH` (sample), `LOW_COVERAGE`,
`ASSEMBLY_FAILED`, `SPECIES_NOT_CONFIRMED`, `MIXED_STRAINS` (patient level only), `TYPED`, `PARTIAL`, `NO_SCHEME`.
Units lost before the coverage gate (for example too few extracted reads) show as `LOW_COVERAGE` with a note.
Gene columns come from the assembly (`gene_source = contig`) when there is a typed assembly, or from
ABRicate on the Kraken2-tagged reads of the species clade (`read-level`) for `LOW_COVERAGE` / `ASSEMBLY_FAILED`.
`SPECIES_NOT_CONFIRMED` rows list no genes. MGE = plasmid replicons (PlasmidFinder) and, with
`--run_mobsuite`, MOB-suite replicon types. Extracted and pooled reads, BAM files and pileups are
intermediate and not published.

### MERIDIAN

<details markdown="1">
<summary>Output files</summary>

- `meridian/inputs/pneuma.rcf.meridian.csv`: the Recentrifuge table trimmed for MERIDIAN (shared by all comparisons).
- `meridian/<group>/`: one directory per column listed in `--meridian_group` (a single column gives a single directory)
  - `config.yaml`: the MERIDIAN configuration generated from `assets/meridian_config.template.yaml` (study id `<--meridian_study_id>_<group>`).
  - `Datasets/`: tables produced by MERIDIAN.
  - `Figures/`: figures produced by MERIDIAN.
  - `Reports/`: the MERIDIAN HTML report.

</details>

Only produced when `--skip_meridian` is not set. See the [MERIDIAN repository](https://github.com/Julio92-C/meridian) for how to read these files.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.
  - `custom_tables/`: the `*_mqc.tsv` custom-content tables built by PNEUMA (see below), in case you want them outside the report.

</details>

[MultiQC](http://multiqc.info) summarises the whole run, not only read QC. Sections follow the pipeline flow:

| Order | Section | Source | Contents |
| --- | --- | --- | --- |
| 1 | General Statistics | all stages | one row per sample; PNEUMA adds `Reads after QC` (reads left after nanoq and Hostile, i.e. the input to taxonomy), `% Host removed` and `% Classified` (Kraken2) |
| 2 | NanoStat | NanoPlot `<sample>.NanoStats.txt` | read counts, N50, quality, length and quality distributions of the host-free reads |
| 3 | SeqKit stats | `preprocess/seqkit/` | sequence counts and length/quality statistics of the host-free reads |
| 4 | Porechop | `porechop_abi` logs | adapter trimming; only with `--run_porechop` |
| 5 | nanoq | `preprocess/nanoq/` | read-length and quality summary and distributions after filtering |
| 6 | Hostile host removal | `*.hostile.json` (custom table) | reads in, reads out, host reads, `% Host removed` per sample (MultiQC has no Hostile module) |
| 7 | Kraken2 | Kraken2 reports | classified/unclassified reads and top taxa |
| 8 | Bracken | Bracken reports | top taxa after re-estimation (the plot title says Kraken2 because Bracken writes the same report format) |
| 9 | Recentrifuge | `pneuma_controls.rcf.stat.csv` (custom table) | per-sample read and score statistics of the control-mode run; only when the samplesheet marks negative controls |
| 10 | ABRicate hits | `*_abricate.csv` (custom table) | hits per sample for `card`, `vfdb` and `plasmidfinder`, total hits and distinct genes; samples without hits show zeros |
| 11 | Genomic context: `<db>`, plasmid-evidence rule, Plasmid units | `context/hit_context.tsv`, `loci_reads_<db>*.tsv`, `mobilome/plasmid_units.tsv` (custom tables) | stacked bars of the final context per sample for each context database; plasmid read calls from geNomad scores alone vs with the evidence rule; one row per plasmid unit. Only when there are hits |
| 12 | Pathogen reconstruction: QUAST, CheckM2, Pathogen status | `pathogens/qc/` and `pathogen_cohort.tsv` (custom table) | QUAST and CheckM2 sections plus the "Pathogen status per sample" table (counts per status, typed species, pooled results); only with `--pathogens`. QUAST and CheckM2 appear once there are assemblies |
| 13 | Software versions, workflow summary, methods | pipeline | versions of every tool and the parameters of the run |

The custom tables are written by [`bin/make_mqc_tables.py`](../bin/make_mqc_tables.py) (process `MULTIQC_TABLES`) and the section order is set in [`assets/multiqc_config.yml`](../assets/multiqc_config.yml).

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow, each suffixed with the launch timestamp (`<timestamp>` is `yyyy-MM-dd_HH-mm-ss`, from `params.trace_report_suffix`): `execution_report_<timestamp>.html`, `execution_timeline_<timestamp>.html`, `execution_trace_<timestamp>.txt` and `pipeline_dag_<timestamp>.html`.
  - `params_<timestamp>.json`: the parameters of the run, written by the nf-core completion step.
  - `pneuma_software_mqc_versions.yml`: software versions of every process.
  - `low_depth_samples.tsv`: one row per sample (`sample`, `reads_after_host_removal`, `min_reads`, `low_depth` as `true`/`false`) recording host-depleted read depth against `--min_reads` across all samples.
  - `database_manifest.tsv`: name, version, path and sha256 of each reference database (only when `--database_manifest` is given or `--db_dir` contains one). With `--build_databases` the manifest and the databases are written to `--db_outdir` instead.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt`; present only if `--email` / `--email_on_fail` is used.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) generates reports useful for troubleshooting: launch commands, run times and resource usage.
