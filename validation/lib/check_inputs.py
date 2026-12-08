#!/usr/bin/env python3
"""Pre-flight check of a PNEUMA params file before a run: every input exists, and says what it expected.

  python3 check_inputs.py <params.yaml> [--samplesheet-md5 <md5>]

Checks every absolute path in the params file, the files inside the databases PNEUMA reads (Kraken2 + Bracken
k-mer distribution, taxdump, geNomad, the Medaka model in db_dir), every FASTQ in the samplesheet, that every
sample is in the metadata and the metadata has the group columns, and (optionally) the samplesheet's checksum.
Exit 1 with one line per problem.
"""
import argparse
import csv
import hashlib
import os
import re
import sys

DEFAULT_MEDAKA = "r1041_e82_400bps_bacterial_methylation"
SHEET_COLUMNS = ("sample", "run_id", "batch", "fastq", "is_control")
OUTPUTS = ("outdir",)   # written by the run: need not exist yet


def read_params(path):
    values = {}
    with open(path) as fh:
        for line in fh:
            m = re.match(r'^\s*([A-Za-z0-9_]+)\s*:\s*"?([^"#]*?)"?\s*(#.*)?$', line)
            if m and m.group(2):
                values[m.group(1)] = m.group(2).strip()
    return values


def _need_files(problems, key, folder, files, why):
    for f in files:
        if not os.path.isfile(os.path.join(folder, f)):
            problems.append("params %s: %s has no %s (expected %s)" % (key, folder, f, why))


def check(params_path, samplesheet_md5=None, metadata_md5=None):
    p = read_params(params_path)
    problems, info = [], []
    for key, val in p.items():
        if key in OUTPUTS:
            continue
        if os.path.isabs(val) and not os.path.exists(val):
            problems.append("params %s: %s does not exist (expected an existing %s)" % (
                key, val, "file" if "." in os.path.basename(val) else "path"))

    if os.path.isdir(p.get("kraken2_db", "")):
        rl = p.get("bracken_read_length", "300")
        _need_files(problems, "kraken2_db", p["kraken2_db"], ["hash.k2d", "opts.k2d", "taxo.k2d"], "a Kraken2 database")
        _need_files(problems, "kraken2_db", p["kraken2_db"], ["database%smers.kmer_distrib" % rl],
                    "the Bracken k-mer distribution for bracken_read_length %s" % rl)
    if os.path.isdir(p.get("taxdump", "")):
        _need_files(problems, "taxdump", p["taxdump"], ["nodes.dmp", "names.dmp"], "an NCBI taxdump")
    if os.path.isdir(p.get("genomad_db", "")):
        _need_files(problems, "genomad_db", p["genomad_db"], ["version.txt"], "a geNomad database (--build_databases)")
    if os.path.isdir(p.get("db_dir", "")):
        model = p.get("medaka_model", DEFAULT_MEDAKA)
        _need_files(problems, "db_dir", p["db_dir"], ["medaka/%s_model_pt.tar.gz" % model],
                    "the Medaka model %s for plasmid polishing (--build_databases, or wget it into medaka/)" % model)

    sheet = p.get("input")
    samples = []
    if sheet and os.path.isfile(sheet):
        data = open(sheet, "rb").read()
        md5 = hashlib.md5(data).hexdigest()
        if samplesheet_md5 and md5 != samplesheet_md5:
            problems.append("samplesheet %s: md5 %s, expected %s (not the copy you meant: copy it again)"
                            % (sheet, md5, samplesheet_md5))
        with open(sheet, newline="") as fh:
            rows = list(csv.DictReader(fh))
        cols = rows[0].keys() if rows else []
        missing_cols = [c for c in SHEET_COLUMNS if c not in cols]
        if missing_cols:
            problems.append("samplesheet %s: no column(s) %s (expected %s)" % (sheet, ", ".join(missing_cols), ", ".join(SHEET_COLUMNS)))
        for i, r in enumerate(rows, start=1):
            f = r.get("fastq", "")
            if not f or not os.path.isfile(f) or os.path.getsize(f) == 0:
                problems.append("samplesheet row %d (%s %s): %s %s (expected an existing, non-empty .fastq.gz)" % (
                    i, r.get("sample", "?"), r.get("run_id", ""), f or "(empty path)",
                    "is empty" if f and os.path.isfile(f) else "not found"))
        samples = sorted({r.get("sample", "") for r in rows})
        info.append("samplesheet: %s, %d rows, %d samples, md5 %s" % (sheet, len(rows), len(samples), md5))

    meta = p.get("meridian_metadata")
    if meta and os.path.isfile(meta):
        mmd5 = hashlib.md5(open(meta, "rb").read()).hexdigest()
        if metadata_md5 and mmd5 != metadata_md5:
            problems.append("meridian_metadata %s: md5 %s, expected %s (not the copy you meant: copy it again)"
                            % (meta, mmd5, metadata_md5))
        info.append("metadata: %s, md5 %s" % (meta, mmd5))
        with open(meta, newline="", encoding="utf-8-sig") as fh:
            mrows = list(csv.DictReader(fh))
        mcols = list(mrows[0].keys()) if mrows else []
        for g in filter(None, p.get("meridian_group", "").split(",")):
            if g not in mcols:
                problems.append("meridian_metadata %s: no column %r (meridian_group; columns there: %s)"
                                % (meta, g, ", ".join(mcols)))
        known = {r.get("sample", "") for r in mrows}
        absent = [s for s in samples if s not in known]
        if absent:
            problems.append("meridian_metadata %s: %d samplesheet sample(s) not in its 'sample' column: %s"
                            % (meta, len(absent), ", ".join(absent[:15]) + (" ..." if len(absent) > 15 else "")))
    return problems, info


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("params")
    ap.add_argument("--samplesheet-md5")
    ap.add_argument("--metadata-md5")
    a = ap.parse_args(argv)
    problems, info = check(a.params, a.samplesheet_md5, a.metadata_md5)
    for i in info:
        print(i)
    if problems:
        print("INPUTS NOT READY (%d problem%s):" % (len(problems), "" if len(problems) == 1 else "s"))
        for x in problems[:80]:
            print("  " + x)
        if len(problems) > 80:
            print("  ... and %d more" % (len(problems) - 80))
        return 1
    print("inputs ok: %s" % os.path.basename(a.params))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
