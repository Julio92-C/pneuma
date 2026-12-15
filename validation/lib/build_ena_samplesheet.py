#!/usr/bin/env python3
"""PNEUMA samplesheet for a public ENA / SRA cohort, from the deposit's run table.

  python3 build_ena_samplesheet.py <run folder> [options]

Reads <run folder>/ena_runs.tsv (an ENA filereport: run_accession and a name column, by default sample_alias,
plus any other columns) and the reads in <run folder>/raw/. Writes <run folder>/pneuma_samplesheet.csv
(sample, run_id, batch, site, fastq, is_control, subject) and lists every run it left out and why.

Unlike build_hospital_samplesheet.py, which encodes one cohort's alias rules, this takes them as options, so
one script serves the ENA cohorts whose names already carry what PNEUMA needs:

  --name-column      run-table column the sample name comes from (default sample_alias)
  --keep REGEX       keep only runs whose name matches (e.g. the GSTT '2hrs' libraries)
  --drop REGEX       drop runs whose name matches (applied after --keep)
  --control REGEX    mark matching runs is_control = true (negative process controls)
  --subject REGEX    capture group 1 of the name is the subject (patient, site, pen...)
  --sample REGEX     capture group 1 of the name is the sample id (default: the whole name)
  --batch-column     run-table column used as the batch (default: none, every run is B1)
  --site-column      run-table column used as the site
  --suffix           read file suffix under raw/ (default .fastq.gz)

Every regex is matched case-insensitively with re.search against the name column, so a plain word works.
Reads are expected at <run folder>/raw/<name><suffix>; a run without one is left out, not guessed.
"""
import argparse
import csv
import os
import re
import sys

COLUMNS = ("sample", "run_id", "batch", "site", "fastq", "is_control", "subject")


def sample_id(name):
    """A samplesheet id: ENA aliases carry spaces and punctuation, PNEUMA sample ids may not.

    A dot becomes an underscore too: it would end up inside output file names, and the deposits' own metadata
    writes these ids with underscores (the wetlands replicate GA1.1 is GA1_1 there).
    """
    return re.sub(r"_+", "_", re.sub(r"[^A-Za-z0-9-]", "_", name)).strip("_")


def compile_opt(pattern):
    return re.compile(pattern, re.IGNORECASE) if pattern else None


def capture(pattern, name, what):
    """Group 1 of pattern in name, or None (with a reason) when it does not match."""
    m = pattern.search(name)
    if not m or not m.groups():
        return None, "%s pattern %r does not capture a group in %r" % (what, pattern.pattern, name)
    return m.group(1), None


def main(argv):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("run_dir")
    p.add_argument("--name-column", default="sample_alias")
    p.add_argument("--keep")
    p.add_argument("--drop")
    p.add_argument("--control")
    p.add_argument("--subject")
    p.add_argument("--sample")
    p.add_argument("--batch-column")
    p.add_argument("--site-column")
    p.add_argument("--suffix", default=".fastq.gz")
    a = p.parse_args(argv)

    table = os.path.join(a.run_dir, "ena_runs.tsv")
    if not os.path.isfile(table):
        print("no %s (expected the ENA filereport: run_accession, %s, ...)" % (table, a.name_column))
        return 1
    keep, drop = compile_opt(a.keep), compile_opt(a.drop)
    control, subject, sample_re = compile_opt(a.control), compile_opt(a.subject), compile_opt(a.sample)

    rows, skipped = [], []
    with open(table, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if a.name_column not in (reader.fieldnames or []):
            print("no column %r in %s (has: %s)" % (a.name_column, table, ", ".join(reader.fieldnames or [])))
            return 1
        for r in reader:
            name, acc = (r.get(a.name_column) or "").strip(), (r.get("run_accession") or "").strip()
            if not name or not acc:
                skipped.append("a row without %s or run_accession" % a.name_column)
                continue
            if keep and not keep.search(name):
                skipped.append("%s (%s): does not match --keep" % (name, acc))
                continue
            if drop and drop.search(name):
                skipped.append("%s (%s): matches --drop" % (name, acc))
                continue
            sample, why = (name, None) if not sample_re else capture(sample_re, name, "--sample")
            if why:
                skipped.append("%s (%s): %s" % (name, acc, why))
                continue
            subj = ""
            if subject:
                subj, why = capture(subject, name, "--subject")
                if why:
                    skipped.append("%s (%s): %s" % (name, acc, why))
                    continue
            fastq = os.path.join(a.run_dir, "raw", name + a.suffix)
            if not os.path.isfile(fastq):
                skipped.append("%s (%s): no read file %s" % (name, acc, fastq))
                continue
            rows.append([sample_id(sample), acc,
                         (r.get(a.batch_column) or "B1").strip() if a.batch_column else "B1",
                         (r.get(a.site_column) or "").strip() if a.site_column else "",
                         fastq, "true" if control and control.search(name) else "false", sample_id(subj)])

    rows.sort()
    out = os.path.join(a.run_dir, "pneuma_samplesheet.csv")
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(COLUMNS)
        w.writerows(rows)
    controls = sum(1 for r in rows if r[5] == "true")
    print("samplesheet: %d runs, %d samples (%d negative control%s) -> %s"
          % (len(rows), len({r[0] for r in rows}), controls, "" if controls == 1 else "s", out))
    for s in skipped:
        print("  left out: " + s)
    return 0 if rows else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
