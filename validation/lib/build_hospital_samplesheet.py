#!/usr/bin/env python3
"""PNEUMA samplesheet for the hospital air and surface cohort (public PRJNA1402132).

  python3 build_hospital_samplesheet.py <run folder> <hospital_metadata.csv>

Reads <run folder>/ena_runs.tsv (run_accession, sample_alias) and the metadata (column 'sample'). SRA aliases map
to the metadata sample ids: surface samples are Sur<n> on SRA (Sur3 -> S3), air samples keep their name (A33).
The reads are <run folder>/raw/<alias>.fastq.gz. Writes <run folder>/pneuma_samplesheet.csv
(sample, run_id, batch, site, fastq, is_control, subject); runs without a raw file or metadata row are listed.
"""
import csv
import os
import sys


def sample_of(alias):
    return "S" + alias[3:] if alias.startswith("Sur") and alias[3:].isdigit() else alias


def main(argv):
    if len(argv) != 2:
        print(__doc__)
        return 2
    run, metadata = argv
    with open(metadata, newline="", encoding="utf-8-sig") as fh:
        meta = {r["sample"]: r for r in csv.DictReader(fh)}
    ena = os.path.join(run, "ena_runs.tsv")
    if not os.path.isfile(ena):
        print("no %s (expected the ENA run table: run_accession, sample_alias, ...)" % ena)
        return 1
    rows, skipped = [], []
    with open(ena, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            alias, acc = r["sample_alias"], r["run_accession"]
            sample = sample_of(alias)
            raw = os.path.join(run, "raw", alias + ".fastq.gz")
            if sample not in meta:
                skipped.append("%s (%s): sample %s not in the metadata" % (alias, acc, sample))
            elif not os.path.isfile(raw):
                skipped.append("%s (%s): no raw file %s" % (alias, acc, raw))
            else:
                rows.append([sample, acc, "B1", meta[sample].get("site", ""), raw, "false", ""])
    rows.sort()
    with open(os.path.join(run, "pneuma_samplesheet.csv"), "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["sample", "run_id", "batch", "site", "fastq", "is_control", "subject"])
        w.writerows(rows)
    print("hospital samplesheet: %d runs, %d samples -> %s" % (len(rows), len({r[0] for r in rows}),
                                                             os.path.join(run, "pneuma_samplesheet.csv")))
    for s in skipped:
        print("  left out: " + s)
    return 0 if rows else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
