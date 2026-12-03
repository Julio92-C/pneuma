# PNEUMA v0.4.0 validation runs (UCL Myriad-ng)

Runs the v0.4.0 validation cohorts on a Slurm cluster and checks the results against expected values, so each
run is reproducible from a git commit and leaves a record. Not part of the pipeline.

| Cohort | What it tests |
|---|---|
| `chicken` | Accuracy of the genomic-context chain against a hand-checked prototype (public, R10, high biomass). |
| `hospital` | Older chemistry (R9.4.1: `--nano-raw`, R9.4.1 Medaka model); surfaces vs air (public PRJNA1402132). |
| `lung` | Robustness at low biomass and the plasmid-evidence rule (private cohort; inputs stay on the cluster). |

## Set up once (cluster login node)

```bash
cd ~/Scratch && git clone -b validation/v0.4.0 https://github.com/Julio92-C/pneuma.git pneuma_validation
cd pneuma_validation/validation
cp site.conf.example site.conf      # then edit: paths, email (git ignores site.conf)
```

## Each run

```bash
cd ~/Scratch/pneuma_validation && git pull
bash validation/run_validation.sh lung check     # seconds; READY or a list of what is missing and what was expected
bash validation/run_validation.sh lung submit    # check again, then one whole-node Slurm job
bash validation/run_validation.sh lung verify    # PASS / FAIL table (the job also runs it at the end)
bash validation/run_validation.sh lung table     # environment numbers for docs/validation.md (hospital: air and surface)
```

- `check` loads the modules, checks Slurm, Apptainer, Java 17+, Nextflow and Python, writes the run's params file
  (`<run folder>/validation/params_<cohort>.yaml`), checks every input path, database file, FASTQ and metadata
  sample (`lib/check_inputs.py`), and pulls the pipeline revision while the login node has internet. The hospital
  samplesheet is rebuilt first (`lib/build_hospital_samplesheet.py`).
- `submit` refuses when `check` fails or a job of the same name is queued.
- `verify` compares the results with `cohorts/<cohort>.expect` (`lib/verify.py`): `PASS`, `FAIL`, `KNOWN`
  (a documented gap), `SKIP` (no job log), `ERROR` (a metric cannot be computed). The table is written to
  `<run folder>/validation/verify_<cohort>_<date>.txt`.
- Every step appends to `validation/validation_log.tsv` (git-ignored): date, cohort, step, scripts commit
  (`+local-edits` when the validation folder has uncommitted changes), pipeline revision, result.

## Files

- `cohorts/<cohort>.conf`: pipeline revision, resources, cohort parameters (bash).
- `cohorts/<cohort>.expect`: expected values (TSV: metric, op `approx|eq|min|max`, value, tol, on_fail `FAIL|KNOWN`,
  note). Metric names: `python3 lib/context_metrics.py <results folder>` lists them.
- `lib/environment_table.py`: the four-environment comparison (CARD hits, share on a contig, final context, plasmid calls with and without the evidence rule, weak host votes, read N50), aggregate only.
- `lib/job.sh`: the Slurm job (submitted by `run_validation.sh`; local executor, one node).
- `lib/myriad_node.config`: Nextflow config for one 36-core node; mounts the job's `$TMPDIR`.
- `site.conf.example`: site paths; the real `site.conf` is never committed (no private paths or data in git).

Tests: `pytest tests/python/test_validation.py`.
