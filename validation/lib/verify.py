#!/usr/bin/env python3
"""Compare a finished run with the expected values of its cohort: one PASS / FAIL line per check.

  python3 verify.py <results folder> <cohorts/NAME.expect> [--log <job .o file>]

<NAME>.expect is a TSV: metric, op, value, tol, on_fail, note.
  op approx: |observed - value| <= tol      op eq: observed == value
  op min:    observed >= value              op max: observed <= value
  on_fail FAIL: a miss fails the validation; KNOWN: a documented gap, reported but not failing.
Metric names: see context_metrics.py; log_lines[<regex>] counts lines of the job log matching the regex.
Status: PASS, FAIL, KNOWN (a miss marked KNOWN), SKIP (log check without --log), ERROR (metric cannot be computed).
Exit 1 when any FAIL or ERROR.
"""
import argparse
import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import context_metrics  # noqa: E402

OPS = {
    "approx": (lambda o, v, t: abs(o - v) <= t, lambda v, t: "%s +- %s" % (v, t)),
    "eq": (lambda o, v, t: o == v, lambda v, t: "= %s" % v),
    "min": (lambda o, v, t: o >= v, lambda v, t: ">= %s" % v),
    "max": (lambda o, v, t: o <= v, lambda v, t: "<= %s" % v),
}


def _num(text):
    f = float(text)
    return int(f) if f.is_integer() and "." not in text else f


def load_expectations(path):
    with open(path, newline="") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["metric"] and not r["metric"].startswith("#")]
    for r in rows:
        if r["op"] not in OPS:
            raise ValueError("%s: unknown op %r for %s (use %s)" % (path, r["op"], r["metric"], ", ".join(OPS)))
        if r["on_fail"] not in ("FAIL", "KNOWN"):
            raise ValueError("%s: on_fail must be FAIL or KNOWN for %s" % (path, r["metric"]))
    return rows


VERIFY_HEADER = re.compile(r"^validation: \S+ \(.*\) \| scripts \S+ \| pipeline \S+ \| ")


def _observe(metric, results, log_path):
    m = re.fullmatch(r"log_lines\[(.*)\]", metric)
    if m:
        if not log_path:
            return None
        rx = re.compile(m.group(1))
        n = 0
        with open(log_path, errors="replace") as fh:
            for line in fh:
                # the job's own verify report is appended to the same .o file (run_validation.sh prints this header);
                # its notes quote the patterns, so only the pipeline part above it is counted
                if VERIFY_HEADER.match(line):
                    break
                n += bool(rx.search(line))
        return n
    return results.value(metric)


def evaluate(expectations, results, log_path=None):
    out = []
    for e in expectations:
        test, show = OPS[e["op"]]
        value = _num(e["value"])
        tol = _num(e["tol"]) if e.get("tol") else 0
        row = {"metric": e["metric"], "expected": show(e["value"], e["tol"]), "note": e.get("note", "")}
        try:
            obs = _observe(e["metric"], results, log_path)
        except KeyError as err:
            row.update(status="ERROR", observed=str(err).strip('"'))
            out.append(row)
            continue
        if obs is None:
            row.update(status="SKIP", observed="no job log given (--log)")
        else:
            ok = test(obs, value, tol)
            row.update(status="PASS" if ok else e["on_fail"], observed="%.1f" % obs if isinstance(obs, float) else str(obs))
        out.append(row)
    return out


def report(rows, header=""):
    lines = [header] if header else []
    width = max(len(r["metric"]) for r in rows) if rows else 10
    for r in rows:
        lines.append("%-5s  %-*s  expected %-12s observed %-10s %s" % (
            r["status"], width, r["metric"], r["expected"], r["observed"], r["note"]))
    counts = {s: sum(r["status"] == s for r in rows) for s in ("PASS", "FAIL", "KNOWN", "SKIP", "ERROR")}
    lines.append("summary: " + ", ".join("%d %s" % (n, s) for s, n in counts.items() if n))
    verdict = "VALIDATION FAILED" if counts["FAIL"] or counts["ERROR"] else "VALIDATION PASSED"
    lines.append(verdict + (" (KNOWN = documented gaps, not failures)" if counts["KNOWN"] else ""))
    return "\n".join(lines)


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results")
    ap.add_argument("expect")
    ap.add_argument("--log")
    a = ap.parse_args(argv)
    try:
        res = context_metrics.Results(a.results)
    except FileNotFoundError as err:
        print("VALIDATION FAILED: %s" % err)
        return 1
    rows = evaluate(load_expectations(a.expect), res, a.log)
    print(report(rows, "results: %s\nexpected: %s%s" % (a.results, a.expect, "\nlog: %s" % a.log if a.log else "")))
    return 1 if any(r["status"] in ("FAIL", "ERROR") for r in rows) else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
