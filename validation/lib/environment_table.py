#!/usr/bin/env python3
"""Four-environment comparison for the v0.4.0 write-up: what share of the CARD context each environment resolves.

One row per environment (a cohort, or a cohort split by a metadata column, e.g. hospital by type): samples, reads,
median read N50 (preprocess/seqkit), CARD hits, share on a contig, final plasmid / chromosomal MGE / chromosome /
unresolved, read-level plasmid calls with the evidence rule and from geNomad scores alone, and weak host votes.
Aggregate numbers only (no sample IDs), so the output can go into docs/validation.md.

  python3 environment_table.py <results folder> <name> [<metadata.csv> <column>]   (rows appended to stdout as TSV)
"""
import csv
import glob
import os
import statistics
import sys

from context_metrics import CATEGORIES, _pct, _tsv

COLUMNS = ["environment", "samples", "reads", "read_n50_median", "card_hits", "on_contig_pct"] + \
          ["%s_pct" % c for c in CATEGORIES] + \
          ["read_plasmid_evidence_pct", "read_plasmid_score_only_pct", "weak_vote_pct"]


def _seqkit(folder):
    stats = {}
    for f in glob.glob(os.path.join(folder, "preprocess", "seqkit", "*.tsv")):
        for r in _tsv(f):
            stats[os.path.basename(f)[:-len(".tsv")]] = (int(r["num_seqs"]), int(float(r["N50"])))
    return stats


def table(folder, name, metadata=None, column=None):
    folder = str(folder)
    hits = [h for h in _tsv(os.path.join(folder, "context", "hit_context.tsv")) if h["database"] == "card"]
    reads = {rule: _tsv(os.path.join(folder, "context", "reads", "loci_reads_card%s.tsv" % suffix))
             for rule, suffix in (("evidence", ""), ("score_only", "_score_only"))}
    seqkit = _seqkit(folder)
    if metadata:
        with open(metadata, newline="") as fh:
            group_of = {r["sample"]: r[column] for r in csv.DictReader(fh)}
        groups = sorted(set(group_of.values()))
    else:
        group_of, groups = None, [None]
    rows = []
    for g in groups:
        keep = (lambda s: True) if g is None else (lambda s, g=g: group_of.get(s) == g)
        h = [x for x in hits if keep(x["sample"])]
        samples = [s for s in seqkit if keep(s)]
        row = {"environment": name if g is None else "%s %s" % (name, g),
               "samples": len(samples),
               "reads": sum(seqkit[s][0] for s in samples),
               "read_n50_median": int(statistics.median(seqkit[s][1] for s in samples)) if samples else 0,
               "card_hits": len(h),
               "on_contig_pct": _pct(sum(x["contig_context"] != "no_contig_match" for x in h), len(h))}
        for c in CATEGORIES:
            row["%s_pct" % c] = _pct(sum(x["final_context"] == c for x in h), len(h))
        for rule in ("evidence", "score_only"):
            r = [x for x in reads[rule] if keep(x["sample"])]
            row["read_plasmid_%s_pct" % rule] = _pct(sum(x["category"] == "plasmid" for x in r), len(r))
        on = [x for x in h if x["weak_vote"] != "NA"]
        row["weak_vote_pct"] = _pct(sum(x["weak_vote"] == "yes" for x in on), len(on))
        rows.append(row)
    return rows


def main(argv):
    if len(argv) not in (2, 4):
        print(__doc__)
        return 2
    w = csv.DictWriter(sys.stdout, COLUMNS, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for row in table(*argv):
        w.writerow({k: "%.1f" % v if isinstance(v, float) else v for k, v in row.items()})
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
