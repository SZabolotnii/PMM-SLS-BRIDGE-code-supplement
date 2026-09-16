#!/usr/bin/env python3
"""Re-derive every table body of the AISM revision from the CSVs and check it is the one typeset.

Usage:  python3 experiments/revision_2026-09/verify_tables.py [path/to/tex/root]

The .tex sources are not part of the code supplement, so a reader running this from the
public repository passes the directory holding `body_aism.tex` and `supplement_aism.tex`.
With no argument the script looks two levels above itself, which is right inside the
manuscript repository.

Why this exists. `tools/coe_audit.py match` resolves 0 of 712 numeric claims in this
manuscript. Its vocabulary rule needs two shared word tokens between the LaTeX context
of a number and the row/column labels of the artifact it is matched against, and the
cells of a dense numeric table row carry no word tokens at all. That is a property of
the matcher on this manuscript, not missing provenance: every table body was generated
from the CSVs in this directory by make_tables.py and pasted into the .tex.

This script closes the loop the matcher cannot. It re-runs make_tables.py and requires
every generated data row to appear in body_aism.tex or supplement_aism.tex with exactly
the same numeric cells. Cells are compared as floats, not as strings, because the paste
padded 0.7 to 0.70 and wrapped some negatives as $-0.14$ — neither changes a number a
reader reads off the table.

Exit 0 = every generated row is typeset with identical cells; 1 = at least one is not.
"""
import os
import re
import subprocess
import sys

EXP = os.path.dirname(os.path.abspath(__file__))
TRACK = os.path.dirname(os.path.dirname(EXP))
TABLES = os.path.join(EXP, "tables_tex")
SOURCES = ["body_aism.tex", "supplement_aism.tex"]

NUM = re.compile(r"-?\d+(?:\.\d+)?")


def cells(row):
    """The ordered numeric cells of one table row, as floats."""
    row = re.sub(r"\\multicolumn\{\d+\}", "", row)
    row = re.sub(r"\\[a-zA-Z]+", " ", row)
    return tuple(float(t) for t in NUM.findall(row))


def source_rows(text):
    out = set()
    for line in text.splitlines():
        if "&" in line or r"\multicolumn" in line:
            c = cells(line)
            if c:
                out.add(c)
    return out


def main():
    rc = subprocess.run([sys.executable, os.path.join(EXP, "make_tables.py")],
                        capture_output=True, text=True)
    if rc.returncode != 0:
        print("make_tables.py failed:\n" + rc.stdout + rc.stderr)
        return 1

    tex_root = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else TRACK
    missing_src = [n for n in SOURCES if not os.path.isfile(os.path.join(tex_root, n))]
    if missing_src:
        print(f"no {', '.join(missing_src)} under {tex_root}.")
        print("The .tex sources are not part of the code supplement; pass the directory "
              "that holds them as the first argument.")
        return 2

    haystack = set()
    for name in SOURCES:
        with open(os.path.join(tex_root, name)) as fh:
            haystack |= source_rows(fh.read())

    total = found = 0
    missing = []
    for fname in sorted(os.listdir(TABLES)):
        if not fname.endswith(".tex"):
            continue
        with open(os.path.join(TABLES, fname)) as fh:
            rows = [ln for ln in fh.read().splitlines() if ln.strip().endswith(r"\\")]
        for row in rows:
            c = cells(row)
            if not c:
                continue
            total += 1
            if c in haystack:
                found += 1
            else:
                missing.append((fname, row.strip()[:110]))

    print(f"table rows re-derived from CSV: {total}; typeset with identical cells: {found}; "
          f"not found: {len(missing)}")
    for fname, row in missing:
        print(f"  MISSING  {fname}: {row}")
    return 0 if not missing else 1


if __name__ == "__main__":
    sys.exit(main())
