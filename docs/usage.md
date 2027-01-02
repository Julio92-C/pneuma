# PNEUMA usage

## 1. Build the databases (once)

The primary route is the pipeline's own database mode. `--build_databases` together with
`--db_outdir` runs only the `PREPARE_DATABASES` subworkflow: no samplesheet is read and no analysis
is run. Write the parameters to a file, `db.yaml`:

    # db.yaml: example releases; take the newest PlusPF date from the Kraken2 index list
    build_databases: true
    db_outdir: /scratch/pneuma_db
    kraken_release: '20250402'   # Kraken2 PlusPF index of 2 April 2025
    taxdump_month: '2025-04'     # NCBI taxdump of the same month

then run it, pinning `-r <tag>` for reproducibility:

    nextflow run Julio92-C/pneuma -r v0.4.1 -profile <docker|singularity> -params-file db.yaml

Quote both release values so YAML keeps them as text. A parameters file is used because on Nextflow
26.04 `--build_databases` given on the command line fails schema validation (see
[Command-line flags on Nextflow 26.04](#command-line-flags-on-nextflow-2604)).

It downloads the pinned Kraken2 PlusPF index (`--kraken_release`, see
<https://benlangmead.github.io/aws-indexes/k2>) and NCBI taxdump (`--taxdump_month`, match the
Kraken2 release month), fetches the Hostile `human-t2t-hla` index, and downloads **current**
ABRicate databases (`card`, `vfdb`, `plasmidfinder`) with `abricate-get_db` inside the same ABRicate
container image the pipeline uses (`quay.io/biocontainers/abricate:1.0.1--ha8f3691_1`), so database
formats match. The databases bundled in that image are dated 2021-Mar-27 and are used only when no
ABRicate directory is supplied. Every download runs in a pinned container (Hostile
`2.0.2--pyhdfd78af_0`, ABRicate `1.0.1--ha8f3691_1`, Python `3.9--1` for the Kraken2/taxdump
downloads and the manifest), so the profile must provide Docker, Singularity or Apptainer.

Results are copied (`publishDir` mode `copy`) into `--db_outdir`:

    <db_outdir>/
      kraken2_pluspf_<YYYYMMDD>/      hash.k2d, opts.k2d, taxo.k2d (+ Bracken kmer_distrib files if shipped)
      taxdump_<YYYY-MM>/              nodes.dmp, names.dmp
      hostile/                        human-t2t-hla.mmi (+ the .fa.gz it was built from)
      abricate/                       card/, vfdb/, plasmidfinder/ (with BLAST indexes)
      genomad_db/                     geNomad database (genomad download-database; version.txt)
      database_manifest.tsv

`database_manifest.tsv` has the columns `name`, `version`, `path`, `sha256`, one row per database;
for ABRicate the version is the database date and the sha256 is that of its `sequences` file, for
Kraken2 and the taxdump the sha256 is that of the downloaded archive, and for Hostile that of the
`.mmi`. The run fails if any sha256 or date is empty. The Kraken2 tarball is deleted after extraction
(its checksum stays in the manifest).

Skip a database you already have with `--skip_kraken_download`, `--skip_taxdump_download`,
`--skip_hostile_download`, `--skip_abricate_download` or `--skip_genomad_download`; skipped databases are not downloaded and have
no manifest row. `--kraken_release` / `--taxdump_month` are only required for databases that are not
skipped. The download processes request little memory and a long time limit (`process_single`,
`process_low_memory`, `process_long`, with retries); the Hostile step builds a minimap2 index and uses
`process_low` (12 GB).

### Using the databases

    nextflow run Julio92-C/pneuma -r v0.4.1 -profile <docker|singularity> \
      --input samplesheet.csv --outdir results --db_dir /scratch/pneuma_db ...

`--db_dir` fills `--kraken2_db`, `--taxdump`, `--host_index`, `--abricate_db`, `--genomad_db` and
`--database_manifest` from that folder, using `database_manifest.tsv` (versions) and the layout
above. Parameters you pass explicitly override it, for example `--kraken2_db /path/to/existing/db`
or `--host_index my_host.fasta`. The required files are checked at start-up (`hash.k2d`, `opts.k2d`,
`taxo.k2d`; `nodes.dmp`, `names.dmp`; the `.mmi`; a `sequences` file for every database in
`--abricate_dbs`) and a clear error lists what is missing. `--kraken2_db`, `--taxdump` and
`--host_index` are required only when they cannot be resolved from `--db_dir`.

### Pathogen databases and `--pathogens`

Pathogen reconstruction is opt-in: `--pathogens` defaults to `false`. A run without it needs none of the
pathogen-reconstruction databases below, except two used by the mobilome branch (on by default, see
[Mobilome](#mobilome)): `--mobsuite_db` and `--medaka_model_path`. `--build_databases` builds the Medaka model unless
`--skip_pathogen_download` is given and either `--mobilome false` or `--polish_plasmids false` is set, and MOB-suite unless
`--skip_mobsuite_download` is given, or `--skip_pathogen_download` with `--mobilome false`; otherwise pass them,
or run with `--mobilome false` (or `--polish_plasmids false` to drop only the Medaka model). With `--pathogens` the analysis run needs the
Phase 2 databases: `--checkm2_db`, `--bakta_db`, `--amrfinderplus_db`, `--medaka_model_path` and
`--panel_references_dir` (plus `--mobsuite_db` with `--run_mobsuite`). `--build_databases` builds them (CheckM2, Bakta
`--bakta_db_type light|full`, AMRFinderPlus, the Medaka model, an MLST scheme record, the panel
reference genomes and, unless `--skip_mobsuite_download`, MOB-suite) and `--db_dir` fills them. Use
`--skip_pathogen_download` to leave the pathogen databases out of a database build (with the mobilome on, MOB-suite, unless `--skip_mobsuite_download`, and the Medaka model, unless `--polish_plasmids false`, are still built). With `--pathogens` and a
missing database the run stops with "--checkm2_db is required for pathogen reconstruction ...". `--pathogen_panel` and
`--panel_references` default to the files bundled in `assets/`.

### Fallback: `bin/prepare_databases.sh`

The same download as a stand-alone script, for systems where you would rather not run Nextflow for
it. Fetch it from the release tag you use (the Nextflow assets path is not stable: newer Nextflow
keeps per-commit clones under `~/.nextflow/assets/.repos/<org>/<repo>/clones/<sha>/`):

    curl -fsSL -o prepare_databases.sh https://raw.githubusercontent.com/Julio92-C/pneuma/v0.4.1/bin/prepare_databases.sh
    bash prepare_databases.sh --outdir /scratch/pneuma_db --kraken-release 20250402 --taxdump-month 2025-04

It writes the same layout and `database_manifest.tsv` (so `--db_dir /scratch/pneuma_db` works for
its output too), prints the five `--param` lines, and needs singularity (or apptainer, or docker) on
the node. Use `--dry-run` to print the commands only; `prepare_databases.sh --help` lists all options
(`--skip-kraken`, `--skip-taxdump`, `--skip-hostile`, `--skip-abricate`). From a development clone use
`bin/prepare_databases.sh` directly.

On an HPC cluster use a scratch filesystem: home quotas are usually too small for the Kraken2 index.

### Command-line flags on Nextflow 26.04

Nextflow 26.04 enables the strict (v2) syntax parser by default, which passes command-line values as
strings, so boolean and numeric flags (`--build_databases`, `--skip_meridian`,
`--bracken_read_length 100`) fail schema validation with "Value is [string] but should be [boolean]".
This affects every flag of the pipeline, not only the database mode. Until the pipeline declares
typed parameters, either put such parameters in a `-params-file` (YAML/JSON keeps their types) or set
`NXF_SYNTAX_PARSER=v1` for the run. Nextflow 25.10 is not affected.

### Sizes and memory

| Database | Download | Disk after setup | Needed at run time |
| --- | --- | --- | --- |
| Kraken2 PlusPF | 85 GB (`.tar.gz`) | 110 GB (+ 85 GB tarball, deletable once extracted) | about 110 GB RAM |
| NCBI taxdump | 70 MB | under 1 GB | negligible |
| Hostile `human-t2t-hla` | 1 GB | a few GB | a few GB |
| ABRicate (3 DBs) | tens of MB | under 1 GB | negligible |
| geNomad | about 1.4 GB | a few GB | runs in 16 GB with `--genomad_splits 8` |

Sizes are approximate (Kraken2 figures from the Kraken2 index list for PlusPF, others from the
download URLs). Kraken2 loads the whole index into RAM, so it needs about the index size; on a
cluster request about 110 GB for `KRAKEN2_KRAKEN2` (see the example config in section 3), which matches PlusPF. Budget about 250 GB
of free disk while the databases are built (Nextflow's work directory holds the extracted
Kraken2 index and the published copy goes to `--db_outdir`; remove the work directory afterwards).

### HPC job script for the download (SGE example)

The build needs little CPU or RAM but a lot of time and disk. Example (adjust the time, `-wd` and the
dates). Nextflow runs the processes on the node with Singularity, so keep the work directory on scratch:

    #!/bin/bash -l
    #$ -N pneuma_db
    #$ -l h_rt=24:00:00
    #$ -l mem=8G
    #$ -pe smp 2
    #$ -wd /scratch/pneuma_db_logs
    module load java   # or whatever provides Java and Nextflow on your system
    export NXF_SINGULARITY_CACHEDIR=/scratch/singularity_cache
    nextflow run Julio92-C/pneuma -r v0.4.1 -profile singularity \
      -work-dir /scratch/pneuma_db_work \
      -params-file db.yaml     # the file shown at the top of this section

With a scheduler config (`-c`, section 3) the download processes are submitted as separate jobs
instead; run them on the node as above when compute nodes have no outbound internet and run Nextflow
inside `tmux` or `screen` on a login node (so it survives a dropped connection), or use the fallback
script there.

### Reusing an existing database

`--kraken2_db` takes a directory containing `hash.k2d`, `opts.k2d` and `taxo.k2d`. Bracken also
needs `database<READLEN>mers.kmer_distrib` in that directory, where `<READLEN>` matches
`--bracken_read_length` (default `300`); if your database only has other read lengths, set
`--bracken_read_length` to one of them (or build the file with `bracken-build`).

To fetch only the databases you do not have, skip the others. Skipped databases are not
downloaded and are left out of `database_manifest.tsv`; pass your own path for them. For example,
with an existing Kraken2 database:

    nextflow run Julio92-C/pneuma -r v0.4.1 -profile <docker|singularity> \
      --build_databases --db_outdir /scratch/pneuma_db --skip_kraken_download --taxdump_month <YYYY-MM>
    # then, in analysis runs: --db_dir /scratch/pneuma_db --kraken2_db /path/to/existing/kraken2_db

(The manifest then lacks a Kraken2 row; add one by hand with the `name`, `version`, `path`,
`sha256` columns if you want it recorded.) The fallback script has the matching `--skip-kraken`,
`--skip-taxdump`, `--skip-hostile` and `--skip-abricate` switches.

### Non-human hosts

By default, `--build_databases` fetches Hostile's `human-t2t-hla` index. To deplete reads from an
animal or other non-human host, pass `--host_index` pointing to the host reference genome FASTA
(plain `.fa`/`.fasta`/`.fna` or gzip-compressed `.fna.gz`/`.fa.gz`, or a pre-built `.mmi` index).
When `--host_index` is a FASTA rather than a `.mmi` file, PNEUMA runs `HOSTILE_INDEX` once at run
time to build the minimap2 index and shares that `.mmi` across every sample in the run, recording
the supplied file's path and SHA-256 in `pipeline_info/database_manifest.tsv`.

`--db_dir <db_dir>` still resolves all remaining databases (`--kraken2_db`, `--taxdump`,
`--abricate_db`, `--genomad_db`, and optional pathogen/mobilome databases) while the explicit
`--host_index` overrides only the human Hostile index. If you only run non-human cohorts, you can
also add `skip_hostile_download: true` to `db.yaml` during `--build_databases`.

Worked example using the chicken (*Gallus gallus*) RefSeq reference from the chicken caecum
validation cohort (`GCF_016699485.2`, assembly `bGalGal1.mat.broiler.GRCg7b`):

    # Download the RefSeq genomic FASTA (.fna.gz) into <host_dir>
    mkdir -p <host_dir>
    curl -fL -o <host_dir>/GCF_016699485.2_bGalGal1.mat.broiler.GRCg7b_genomic.fna.gz \
      https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/016/699/485/GCF_016699485.2_bGalGal1.mat.broiler.GRCg7b/GCF_016699485.2_bGalGal1.mat.broiler.GRCg7b_genomic.fna.gz

    # Run PNEUMA using --db_dir for the microbial databases and --host_index for the chicken genome
    nextflow run Julio92-C/pneuma -r v0.4.1 -profile <docker|singularity> \
      --input <samplesheet.csv> --outdir <outdir> \
      --db_dir <db_dir> \
      --host_index <host_dir>/GCF_016699485.2_bGalGal1.mat.broiler.GRCg7b_genomic.fna.gz \
      --meridian_metadata <metadata.csv> --meridian_group <group_column>

To find a reference genome for another host species, look up the species on
[NCBI Datasets Genome](https://www.ncbi.nlm.nih.gov/datasets/genome/) (prefer the current RefSeq
`GCF_*` reference assembly) and download its `*_genomic.fna.gz` file from the linked NCBI RefSeq FTP
directory or with `datasets download genome accession <GCF_accession> --include genome`.

## 2. Samplesheet

`sample,run_id,batch,site,fastq,is_control,patient` has one row per sample × run. A sample sequenced on
several flow cells gets several rows with the same `sample`, and their reads are concatenated.
`sample` and `patient` must match `^[A-Za-z0-9][A-Za-z0-9-]*$`.

**IDs that are only digits are refused.** The samplesheet check reads a value such as `1005` as a
number, not text, and stops with `Value is [integer] but should be [string]` on every such row, before
any task starts. Give `sample`, `patient` and `subject` at least one letter, for example `ID-1005` or
`P1005`, as the study's metadata already writes them.

`subject` is the general name of this column: the host unit a sample belongs to (a patient, an animal,
a pen, a cage...). A samplesheet may use either `subject` or `patient` (if both are present on a row they
must agree); below, "patient" means either. Outputs keep the name `patient`.

`patient` is optional and may be empty (negative controls, or no patient information). It is used
for one thing only, the **patient-level fallback** of pathogen reconstruction (which is opt-in, see
[Pathogen reconstruction](#pathogen-reconstruction)):

- Each sample × panel species is first reconstructed on its own (`level=sample`).
- For a patient × species where **no** sample passed the coverage gate, PNEUMA pools that species'
  extracted reads from all of the patient's non-control samples (at least 2), gates them again and,
  on a pass, assembles, types and checks them for mixed strains (`level=patient`).
- The pooled result appears under each contributing sample as `TYPED (pooled, patient P07)` (or
  `MIXED_STRAINS (pooled, ...)`, etc.) and in a patient section of the sample's HTML report. It is
  never presented as one sample's genome. Every sample keeps its own status (e.g. `LOW_COVERAGE`).
- There is no cohort-level (cross-patient) pooling.

Without any `patient` values the run logs a note and reconstructs each sample on its own.

## 3. Run

    nextflow run Julio92-C/pneuma -r v0.4.1 -profile <docker|singularity> \
      --input samplesheet.csv --outdir results \
      --db_dir /scratch/pneuma_db \
      --meridian_metadata metadata.csv --meridian_group sample_type --meridian_random_effect ID \
      -resume

With `-profile singularity` Nextflow warns "Singularity cache directory has not been defined" unless
you export `NXF_SINGULARITY_CACHEDIR` (any writable, persistent directory, for example
`/scratch/singularity_cache`) or set `singularity.cacheDir`; do so to avoid repeated image pulls.

### Running on an HPC cluster

Use `-profile singularity` and give Nextflow your scheduler settings in a config file with `-c`
(executor and resources only; pipeline parameters go on the command line or in `-params-file`).
Example for an SGE cluster that requests memory per core; adapt the executor, queue and resource
options to your site:

    // my_cluster.config
    executor {
        name            = 'sge'
        queueSize       = 50
        submitRateLimit = '10 sec'
    }
    process {
        executor       = 'sge'
        penv           = 'smp'
        // memory requested per core: Nextflow adds -pe smp <cpus> and -l h_rt from task.time
        clusterOptions = { "-l mem=${Math.max(1, Math.ceil(task.memory.toGiga() / task.cpus) as int)}G" }
        resourceLimits = [ cpus: 36, memory: 1500.GB, time: 48.h ]
        withName: 'KRAKEN2_KRAKEN2' {
            cpus   = 12
            memory = 110.GB
            time   = 24.h
        }
    }
    singularity.cacheDir = '/scratch/singularity_cache'

    nextflow run Julio92-C/pneuma -r <tag> -profile singularity -c my_cluster.config ...

Check the scheduler headers Nextflow generates on a login node
(`grep '^#\$' work/*/*/.command.run | sort -u`) if `qsub` rejects a resource request.

#### One whole-node job (Slurm example)

Some clusters favour one large job over many small ones, or limit how many jobs a user can queue.
In that case, run the whole pipeline inside a single job with the local executor. The v0.4.0
validation cohorts (34 to 181 samples) ran this way on 36 cores. Two things matter. First, cap
Nextflow at the job's allocation. Second, bind the job's local scratch (`$TMPDIR`) into the
containers, because some tools (e.g. AMRFinderPlus) write there and Singularity/Apptainer does not
mount it by default:

    // node.config
    executor {
        name   = 'local'
        cpus   = 36
        memory = 140.GB          // a little below the job's --mem, to leave room for Nextflow itself
    }
    process {
        executor       = 'local'
        resourceLimits = [ cpus: 36, memory: 140.GB, time: 48.h ]
        withName: 'KRAKEN2_KRAKEN2' { cpus = 8; memory = 32.GB }   // PlusPF-8; the full PlusPF needs ~110 GB
        withName: 'FLYE'            { cpus = 8; memory = { 32.GB * task.attempt }; maxForks = 2 }
    }
    singularity {
        enabled    = true
        autoMounts = true
        runOptions = "-B ${System.getenv('TMPDIR') ?: '/tmp'}"
    }

    #!/bin/bash -l
    #SBATCH --job-name=pneuma
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=36
    #SBATCH --mem=144G
    #SBATCH --time=24:00:00
    #SBATCH --output=pneuma.o%j
    module load apptainer                    # or whatever provides singularity/apptainer on your system
    export NXF_SINGULARITY_CACHEDIR=/scratch/singularity_cache
    export NXF_OPTS='-Xms1g -Xmx4g'
    nextflow run Julio92-C/pneuma -r <tag> -profile singularity -c node.config \
      -params-file params.yaml -work-dir /scratch/pneuma_work -resume

If your site gives local scratch only on request, add the matching option (e.g. `#SBATCH --gres=tmpfs:100G`).
Nextflow needs Java 17 or later. If the system Java is older, point `NXF_JAVA_HOME` at a newer one.
Compute nodes often have no internet, so run `nextflow pull Julio92-C/pneuma -r <tag>` once on a
login node. If the job hits its time limit, resubmit it: `-resume` continues where it stopped.

To compare more than one metadata column, give `--meridian_group` a comma-separated list, for
example `--meridian_group sample_type,Macrolide_prophylaxis`. MERIDIAN then runs once per column, in
parallel, with study id `<--meridian_study_id>_<column>` and results in `results/meridian/<column>/`.
Every listed column must exist in the metadata and have at least 2 distinct non-NA levels among the
non-control samples; otherwise the run stops at the start with an error naming the column.

`--input` and `--outdir` are required for an analysis run; always pin `-r <tag>` for reproducibility. From a development
clone use `nextflow run . -profile ...`.

### ABRicate databases

`--abricate_db <dir>` (default `null`) points at the directory produced by
`--build_databases` (`<db_outdir>/abricate`) or `prepare_databases.sh` (`<outdir>/abricate`), containing `card/`, `vfdb/`, `plasmidfinder/`).
When set (or taken from `--db_dir`), the directory is staged into each `ABRICATE_READS` task and passed as
`abricate --datadir`. When unset, the databases bundled in the container are used.
`--abricate_dbs` (default `card,vfdb,plasmidfinder`) is the comma-separated list of database *names* searched inside that directory.

| Parameter | What it is | Example |
| --- | --- | --- |
| `--abricate_db` | the *directory* holding the ABRicate databases (`<db_outdir>/abricate`, with `card/`, `vfdb/`, `plasmidfinder/`) | `/scratch/pneuma_db/abricate` |
| `--abricate_dbs` | the comma-separated database *names* searched inside that directory | `card,vfdb,plasmidfinder` (default) |

#### Identity and coverage thresholds

`--abricate_minid` and `--abricate_mincov` (both default to `80`) set the minimum percent identity and
minimum percent coverage passed to ABRicate. In the pipeline, the same two parameters are used by
three steps:

- read-level screening (`ABRICATE_READS` in `FUNCTIONAL_READS`),
- genomic-context contig screening (`ABRICATE_CONTIGS` in `GENOMIC_CONTEXT`), and
- pathogen-typing calls (`ABRICATE_VFDB` and `ABRICATE_PLASMIDFINDER` in `conf/modules.config`).

Because read-level screening runs on single ONT reads, the `80` / `80` defaults favour sensitivity over
strictness: stricter cutoffs can drop true hits on lower-accuracy single reads, while looser cutoffs
increase false positives. For stricter reporting (for example, when reviewing AMR or virulence calls),
raise the thresholds in a `-params-file`, which also works on Nextflow 26.04:

```yaml
abricate_minid: 90
abricate_mincov: 90
```

Because the same parameters apply to both read-level and contig-level steps, tightening them also
tightens `ABRICATE_CONTIGS`, `ABRICATE_VFDB`, and `ABRICATE_PLASMIDFINDER`.

### Genomic context

On by default (`--genomic_context true`): every ABRicate hit on a Kraken2-classified read is placed as
`plasmid`, `chromosomal_mge`, `chromosome` or `unresolved`. The reads carrying a hit are pooled and
classified with geNomad 1.13.0 (`GENOMAD_ENDTOEND`), then each hit gets a call (`ARG_CONTEXT`):

- **plasmid**: geNomad plasmid score >= `--context_plasmid_min` (0.7) **and** plasmid evidence on the
  read: a plasmid hallmark or conjugation gene (geNomad gene table) or a replicon (a PlasmidFinder hit on
  the same read, or MOB-suite). A plasmid score without evidence is `unresolved` (`plasmid_score_only`).
- **chromosomal_mge**: inside a provirus, or a chromosome call with an integrase / transposase gene
  within `--context_mge_window` (10 kb).
- **chromosome**: geNomad chromosome score >= `--context_chrom_min` (0.7).
- **unresolved**: everything else, including reads with less than `--context_min_flank` (1 kb) on
  either side of the gene.

It needs the geNomad database: built by `--build_databases` (into `<db_outdir>/genomad_db`), taken from
`--db_dir`, or passed with `--genomad_db`. Without it the run stops at start-up and says so; run with
`--genomic_context false` to skip the analysis. `--context_databases` (default `card,vfdb,plasmidfinder`)
chooses which ABRicate databases' hits are placed; `--genomad_splits` (default 8) lowers geNomad's memory.

#### Local assembly

On by default (`--context_local_assembly true`). A single read often ends before it shows what surrounds a gene,
so per sample the clean reads are mapped (minimap2) to the hit reads and the reads overlapping them by at least
`--context_recruit_min_aln` bp (1000) are recruited; the seeds are the hit reads, except reads whose only hits are CARD protein-variant models (housekeeping genes such as rpoB, which would pull genome reads into the assembly); a second round recruits the reads overlapping those, which walks
out along a plasmid backbone. The recruited reads are assembled with Flye `--meta` (`--flye_mode`, default
`--nano-hq`). ABRicate, geNomad and MOB-suite type the pooled contigs, and the contig call is carried back to each
read hit by mapping the recruited reads to the contigs of the same sample: the result is `final_context` in
`context/hit_context_<db>.tsv`. Only alignments with identity (matches / block length, from base-level minimap2
alignments, `-c`) >= 80% place a read hit on a contig, through the one that covers the gene best, base by base along its CIGAR; there the contig hit of the same gene is taken (within 500 bp), or a
hit of a different gene only when it overlaps the projected gene. On a contig a plasmid call also needs a replicon (MOB-suite, or a PlasmidFinder hit on the contig): relaxase and Mob genes count as plasmid hallmarks for geNomad but are shared with integrative elements (ICEs, IMEs) that the long contigs reach, so a contig with a plasmid score and hallmarks but no replicon is `unresolved` (`plasmid_no_replicon`) and the read call is kept. A contig call replaces the read call only when it is resolved; an `unresolved` contig
call never overrides a resolved read call. Samples without hit reads are skipped. If Flye fails for a sample the run
continues with that sample's read-level calls and logs a warning naming the samples; too few recruited reads is the usual cause (if a sample has many hits, check `--flye_mode` and memory). Turn the whole layer
off with `--context_local_assembly false`.

#### Mobilome

On by default (`--mobilome true`, needs `--context_local_assembly`). Circular contigs that carry a hit are written as
plasmid-draft candidates (`context/plasmid_drafts/`) and polished with Medaka against all of the sample's contigs (so reads of a chromosomal copy of an IS element or gene stay on the chromosome) and cut out again (`--polish_plasmids`, default true;
failed samples keep the unpolished draft, and the run logs one warning naming them and the usual cause: check `--medaka_model_path` and the memory in the task logs).
ISEScan finds insertion sequences on the hit contigs, and `is_flanks.tsv` lists the IS elements within
`--context_is_window` bp (500) of each ARG. A **composite transposon** is called when the same IS family flanks the
ARG on both sides within that window, in any orientation (inverted pairs as in Tn9 / IS1, and direct repeats as for
IS26); the `orientation` column says `inverted`, `direct` or `unknown`. Drafts from different samples are grouped
into plasmid units by MinHash identity >= `--plasmid_unit_min_identity` (0.95; rotation- and strand-invariant).

The mobilome needs `--mobsuite_db` and, unless `--polish_plasmids false`, `--medaka_model_path`; `--build_databases`
builds the Medaka model unless both `--skip_pathogen_download` is given and (`--mobilome false` or `--polish_plasmids false`),
and MOB-suite unless `--skip_mobsuite_download`, or `--skip_pathogen_download` with `--mobilome false`. Without them the run stops at start-up and says so; run
with `--mobilome false` (or `--polish_plasmids false`) to go on without. For R9.4.1 data use `--flye_mode --nano-raw`
and an R9.4.1 `--medaka_model`.

**Upgrading from v0.3.x.** Default runs now need `--mobsuite_db` and `--medaka_model_path`, even without `--pathogens`. Re-run `--build_databases` on the database folder (add `--skip_kraken_download --skip_taxdump_download --skip_hostile_download --skip_abricate_download --skip_pathogen_download` to fetch only geNomad, MOB-suite and the Medaka model), pass existing copies explicitly, or run with `--mobilome false`.

| Parameter | Default | Purpose |
| --- | --- | --- |
| `--context_local_assembly` | `true` | recruit reads around the hit reads and assemble them (layer 2) |
| `--context_recruit_min_aln` | `1000` | bp a read must align to a hit read (round 1) or a recruited read (round 2) |
| `--mobilome` | `true` | plasmid drafts, MOB-suite typing, IS flanks and plasmid units |
| `--polish_plasmids` | `true` | Medaka polishing of the circular drafts |
| `--context_is_window` | `500` | bp from an ARG searched for IS elements |
| `--plasmid_unit_min_identity` | `0.95` | MinHash identity for two drafts to be one plasmid unit |

#### Outputs for analysis and MERIDIAN

`context/hit_context.tsv` holds every read hit of every `--context_databases` database in one table, with its final
call and the read's Kraken2 taxon (taxid from the read, names and lineage from `--taxdump`). For a hit placed on a
contig, the hit reads on that contig vote for a host (their species, or genus): `contig_taxon`, `contig_vote` (share)
and `contig_vote_reads`; `weak_vote` is `yes` when the share is below 0.5, fewer than 2 reads voted or two taxa tie, which is common
for plasmid genes (Kraken2 names the host of a plasmid gene weakly). `context/summary/` gives the shares of each
context per sample, per drug class (CARD) and per gene, with the CARD protein-variant hits counted apart
(`n_intrinsic`), and, when `--meridian_metadata` and `--meridian_group` are set (also with `--skip_meridian`), per
group of each `--meridian_group` column. MERIDIAN (v1.4.1 and later) reads `hit_context.tsv`; it is the hand-off for
MERIDIAN v1.4.0.

### Pathogen reconstruction

Off by default: a run without it skips pathogen reconstruction and needs no CheckM2, Bakta, AMRFinderPlus or panel
reference database (the mobilome, on by default, still needs `--mobsuite_db` and `--medaka_model_path`; see
[Mobilome](#mobilome)). Turn it on with
`--pathogens`:

    nextflow run Julio92-C/pneuma -r v0.4.1 -profile <docker|singularity> \
      --input samplesheet.csv --outdir results --db_dir /scratch/pneuma_db \
      --pathogens -resume

On Nextflow 26.04 the bare flag is passed as the string `true` and schema validation rejects it: put
`pathogens: true` in a `-params-file` or set `NXF_SYNTAX_PARSER=v1` (see [Command-line flags on Nextflow 26.04](#command-line-flags-on-nextflow-2604)).

It needs the pathogen databases, which `--build_databases` downloads by default and `--db_dir` picks
up: `checkm2/`, `bakta/db-light/` (or `--bakta_db_type full`), `amrfinderplus/`,
`medaka/<model>_model_pt.tar.gz`, `mlst/` (record of the schemes bundled in the mlst container),
`panel_references/` and, with `--run_mobsuite`, `mobsuite/` (see
[Pathogen databases and `--pathogens`](#pathogen-databases-and---pathogens)).
To add them to an existing database folder, run only those downloads:

    nextflow run Julio92-C/pneuma -r v0.4.1 -profile <docker|singularity> --build_databases --db_outdir /scratch/pneuma_db \
      --skip_kraken_download --skip_taxdump_download --skip_hostile_download --skip_abricate_download

The existing `database_manifest.tsv` rows are kept. The panel is `assets/pathogen_panel.csv` (species
**names**, resolved against `--taxdump`; renamed species resolve through NCBI synonyms with a
warning, and unknown names stop the run with suggestions). Reference genomes for the panel and its
confusables are listed in `assets/panel_references.tsv`.

**Provisional defaults (revisit after spike-in validation):** `--gate_min_depth 10`,
`--gate_min_breadth 0.5`, `--flye_meta true`, `--mixed_max_het_per_kb 1.0`, `--pathogen_min_reads 10`.

**Expected behaviour on low-biomass data:** with roughly 5k–20k non-host reads per sample, most
sample × species rows are `LOW_COVERAGE`. That is the expected outcome. Reconstruction at sample level
happens only for a dominant pathogen, and the patient-level fallback is what makes reconstruction
possible across repeat samples of a patient. Units that are lost before the gate (for example too few
extracted reads) are reported as `LOW_COVERAGE` with a note. MOB-suite writes no file for an assembly
without plasmids, so a missing `mobsuite/` entry means "no plasmid found".

## 4. Outputs

Each subworkflow has a module card (inputs, tool steps with their defaults and blind spots, outputs) in [docs/images/cards/](images/cards/): [preprocess](images/cards/preprocess.svg), [taxonomy](images/cards/taxonomy.svg), [contamination](images/cards/contamination.svg), [functional](images/cards/functional.svg), [genomic context](images/cards/genomic_context.svg), [mobilome](images/cards/mobilome.svg), [pathogens](images/cards/pathogens.svg), [MERIDIAN](images/cards/meridian.svg).

- `multiqc/` `multiqc_report.html` (QC, host removal, taxonomy, contamination, ABRicate hits, pathogen sections and software versions)
- `preprocess/` nanoq stats, host-free reads, NanoPlot, seqkit stats
- `taxonomy/` Kraken2 reports + per-read assignments, Bracken, `bracken_arranged.csv`, `kraken2_combined_reports.txt`, Krona
- `contamination/` `pneuma.rcf.data.csv`, `pneuma.rcf.html`, `pneuma_controls.rcf.html`
- `functional/` per-sample ABRicate, `summary_reportClean.csv`
- `pathogens/` (only with `--pathogens`) panel resolution, candidates, coverage gate, assemblies, CheckM2/QUAST, skani, typing (mlst, AMRFinderPlus, ABRicate, Bakta, MOB-suite), `report/pathogen_cohort.tsv` and `report/html/<sample>.pathogens.html`
- `meridian/` MERIDIAN Datasets/Figures/Reports
- `pipeline_info/` timestamped Nextflow reports, `pneuma_software_mqc_versions.yml`, `database_manifest.tsv`
