#!/usr/bin/env python3
"""Genomic-context numbers of a finished PNEUMA run, by name (used by verify.py; also prints a report).

Static metrics (see STATIC): e.g. card.final.plasmid_pct, read_plasmid_pct.evidence_rule, circular_drafts.
Query metrics:
  never_plasmid[<gene substring>]                  hits of that gene with final call plasmid
  samples_with_gene[<gene substring>]              samples with at least one hit of that gene
  unit_samples[<field>~<substring>;...]            largest n_samples of a plasmid unit matching every condition
  group[<column>=<value>].<db>.<category>_pct      pooled fraction of a group (context/summary), as a percentage

  python3 context_metrics.py <results folder> [metric ...]
"""
import csv
import glob
import os
import re
import sys

RESOLVED = ("plasmid", "chromosomal_mge", "chromosome")
CATEGORIES = RESOLVED + ("unresolved",)
DATABASES = ("card", "vfdb", "plasmidfinder")


def _tsv(path):
    if not os.path.isfile(path):
        return []
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _pct(a, b):
    return 100.0 * a / b if b else 0.0


class Results:
    def __init__(self, folder):
        self.folder = str(folder)
        hit_file = os.path.join(self.folder, "context", "hit_context.tsv")
        if not os.path.isfile(hit_file):
            raise FileNotFoundError("no %s: the run has not produced results (did it finish? a -preview run "
                                    "executes nothing)" % hit_file)
        self.hits = _tsv(hit_file)
        self.units = _tsv(os.path.join(self.folder, "mobilome", "plasmid_units.tsv"))
        self.groups = _tsv(os.path.join(self.folder, "context", "summary", "arg_context_by_group.tsv"))
        self.static = self._static()

    def _static(self):
        m = {}
        for db in DATABASES:
            rows = [h for h in self.hits if h["database"] == db]
            m["%s.hits" % db] = len(rows)
            for c in CATEGORIES:
                m["%s.final.%s_pct" % (db, c)] = _pct(sum(h["final_context"] == c for h in rows), len(rows))
            m["%s.on_contig_pct" % db] = _pct(sum(h["contig_context"] != "no_contig_match" for h in rows), len(rows))
            m["%s.final_from_contig_pct" % db] = _pct(sum(h["context_source"] == "contig" for h in rows), len(rows))
        # read-level plasmid calls, pooled over the context databases and per database (loci_reads_<db>[_score_only].tsv).
        # Replicon (plasmidfinder) reads are plasmid by the evidence rule, so the pooled number is not comparable with
        # a CARD-only prototype: use read_plasmid_pct.card.* for that.
        for rule, suffix in (("evidence_rule", False), ("score_only", True)):
            per = {db: [0, 0] for db in DATABASES}
            for f in glob.glob(os.path.join(self.folder, "context", "reads", "loci_reads_*.tsv")):
                if f.endswith("_score_only.tsv") != suffix:
                    continue
                db = re.sub(r"_score_only$", "", os.path.basename(f)[len("loci_reads_"):-len(".tsv")])
                rows = _tsv(f)
                c = per.setdefault(db, [0, 0])
                c[0] += len(rows)
                c[1] += sum(r["category"] == "plasmid" for r in rows)
            m["read_plasmid_pct.%s" % rule] = _pct(sum(v[1] for v in per.values()), sum(v[0] for v in per.values()))
            for db, (n, p) in per.items():
                m["read_plasmid_pct.%s.%s" % (db, rule)] = _pct(p, n)
                m["read_hits.%s.%s" % (db, rule)] = n
        both = [h for h in self.hits if h["read_context"] in RESOLVED and h["contig_context"] in RESOLVED]
        m["read_contig_both_resolved"] = len(both)
        m["read_contig_conflict_pct"] = _pct(sum(h["context_conflict"] == "yes" for h in both), len(both))
        m["replicon_called_chromosome"] = sum(h["database"] == "plasmidfinder" and h["final_context"] == "chromosome"
                                              for h in self.hits)
        m["intrinsic_variant_called_plasmid"] = sum(h["intrinsic_variant"] == "yes" and h["final_context"] == "plasmid"
                                                    for h in self.hits)
        on = [h for h in self.hits if h["weak_vote"] != "NA"]
        m["weak_vote_pct"] = _pct(sum(h["weak_vote"] == "yes" for h in on), len(on))
        cands = _tsv(os.path.join(self.folder, "context", "plasmid_drafts", "circular_plasmid_candidates.tsv"))
        m["circular_drafts"] = len(cands)
        m["circular_drafts_flye_repeat"] = sum(c.get("repeat") == "yes" for c in cands)
        m["polished_drafts"] = sum(open(f).read().count(">") for f in
                                   glob.glob(os.path.join(self.folder, "context", "plasmid_drafts", "polished", "*.fasta")))
        m["plasmid_units"] = len(self.units)
        manifest = _tsv(os.path.join(self.folder, "pipeline_info", "database_manifest.tsv"))
        m["manifest.genomad_db_rows"] = sum(r.get("name") == "genomad_db" for r in manifest)
        mqc = os.path.join(self.folder, "multiqc", "multiqc_report.html")
        html = open(mqc, encoding="utf-8").read() if os.path.isfile(mqc) else ""
        m["multiqc.context_section"] = int("mqc-section-genomic_context_card" in html)
        return m

    def value(self, name):
        if name in self.static:
            return self.static[name]
        q = re.fullmatch(r"(\w+)\[(.*)\](.*)", name)
        if q:
            kind, arg, rest = q.groups()
            if kind == "never_plasmid" and not rest:
                return sum(arg in h["gene"] and h["final_context"] == "plasmid" for h in self.hits)
            if kind == "samples_with_gene" and not rest:
                return len({h["sample"] for h in self.hits if arg in h["gene"]})
            if kind == "unit_samples" and not rest:
                conds = [c.split("~", 1) for c in arg.split(";") if c]
                match = [int(u["n_samples"]) for u in self.units
                         if all(sub in u.get(field, "") for field, sub in conds)]
                return max(match) if match else 0
            if kind == "group":
                col, _, val = arg.partition("=")
                g = re.fullmatch(r"\.(\w+)\.(\w+)_pct", rest)
                if g:
                    db, cat = g.groups()
                    for row in self.groups:
                        if (row["group_by"], row["group"], row["database"], row["category"]) == (col, val, db, cat):
                            return 100.0 * float(row["pooled_fraction"])
                    have = sorted({"%s=%s" % (r["group_by"], r["group"]) for r in self.groups})
                    raise KeyError("no group %s=%s (%s %s) in context/summary/arg_context_by_group.tsv; groups there: %s"
                                   % (col, val, db, cat, ", ".join(have) or "none"))
        raise KeyError("unknown metric %r; known: %s; queries: never_plasmid[gene], samples_with_gene[gene], "
                       "unit_samples[field~text;...], group[col=value].<db>.<category>_pct"
                       % (name, ", ".join(sorted(self.static))))


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    res = Results(argv[0])
    for name in argv[1:] or sorted(res.static):
        v = res.value(name)
        print("%-45s %s" % (name, "%.1f" % v if isinstance(v, float) else v))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
