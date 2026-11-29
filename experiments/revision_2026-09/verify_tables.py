#!/usr/bin/env python3
"""Re-derive every generated table body of the AISM revision from the CSVs and check it is the
one typeset.

Usage (from the repository root):
  python3 experiments/revision_2026-09/verify_tables.py                 # against expected_tables/
  python3 experiments/revision_2026-09/verify_tables.py <tex root>      # against the .tex sources
  python3 experiments/revision_2026-09/verify_tables.py <tex root> --freeze

Reference. Inside the manuscript repository, pass the directory holding `body_aism.tex` and
`supplement_aism.tex`: every regenerated row must appear there with the same numeric cells.
The public code supplement carries no .tex, so without an argument the rows are compared with
`expected_tables/`, the table bodies frozen from the typeset manuscript at release (written by
`--freeze`, which runs only after a successful check against the .tex). With no argument and no
`expected_tables/`, the script falls back to the .tex two levels up, which is right inside the
manuscript repository.

Coverage. Every table body that make_tables.py generates: main-text Tables 2-7 and the
supplement tables of experiments E1-E5 (full grids, the E3 diagnostics, the pretest table and the
FORGE windows). The per-file row counts are printed so that a table with nothing checked is
visible. Not covered: the Lean map (Table S1), and the pilot tables of the original submission
(Tables S2-S6), whose generator is experiments/pilot_pmm_sls.R and whose CSV is compared
separately (REPRODUCE.md).

Why this exists. `tools/coe_audit.py match` resolves 0 of 712 numeric claims in this
manuscript: its vocabulary rule needs word tokens shared between the LaTeX context of a number
and the labels of the artifact, and dense numeric table rows carry none. Every table body here
was generated from the CSVs by make_tables.py and pasted into the .tex; this script closes that
loop. Cells are compared as floats, not strings, because the paste padded 0.7 to 0.70 and
wrapped some negatives as $-0.14$.

Exit 0 = every generated row is typeset with identical cells; 1 = at least one is not;
2 = no reference found.
"""
import os
import re
import shutil
import subprocess
import sys

EXP = os.path.dirname(os.path.abspath(__file__))
TRACK = os.path.dirname(os.path.dirname(EXP))
TABLES = os.path.join(EXP, "tables_tex")
FIXTURES = os.path.join(EXP, "expected_tables")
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


def reference(args):
    """(label, haystack) for the reference the generated rows are checked against."""
    tex_root = None
    if args:
        tex_root = os.path.abspath(args[0])
    elif not os.path.isdir(FIXTURES):
        tex_root = TRACK
    if tex_root is None:
        names = sorted(f for f in os.listdir(FIXTURES) if f.endswith(".tex"))
        hay = set()
        for name in names:
            with open(os.path.join(FIXTURES, name)) as fh:
                hay |= source_rows(fh.read())
        return f"fixtures {FIXTURES}", hay, None
    missing = [n for n in SOURCES if not os.path.isfile(os.path.join(tex_root, n))]
    if missing:
        return None, None, f"no {', '.join(missing)} under {tex_root}"
    hay = set()
    for name in SOURCES:
        with open(os.path.join(tex_root, name)) as fh:
            hay |= source_rows(fh.read())
    return f".tex sources in {tex_root}", hay, None


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    freeze = "--freeze" in sys.argv
    rc = subprocess.run([sys.executable, os.path.join(EXP, "make_tables.py")],
                        capture_output=True, text=True)
    if rc.returncode != 0:
        print("make_tables.py failed:\n" + rc.stdout + rc.stderr)
        return 1

    label, haystack, err = reference(args)
    if err:
        print(err + ". Pass the directory holding the .tex sources, or restore expected_tables/.")
        return 2
    if freeze and not args:
        print("--freeze needs the .tex root: fixtures are frozen only from the typeset manuscript.")
        return 2

    total = found = 0
    missing, per_file = [], []
    for fname in sorted(os.listdir(TABLES)):
        if not fname.endswith(".tex"):
            continue
        with open(os.path.join(TABLES, fname)) as fh:
            rows = [ln for ln in fh.read().splitlines() if ln.strip().endswith(r"\\")]
        n = 0
        for row in rows:
            c = cells(row)
            if not c:
                continue
            n += 1
            total += 1
            if c in haystack:
                found += 1
            else:
                missing.append((fname, row.strip()[:110]))
        per_file.append(f"{fname}: {n}")

    print(f"reference: {label}")
    print("rows checked per generated table: " + "; ".join(per_file))
    print(f"table rows re-derived from CSV: {total}; typeset with identical cells: {found}; "
          f"not found: {len(missing)}")
    for fname, row in missing:
        print(f"  MISSING  {fname}: {row}")
    if missing:
        return 1
    if freeze:
        if os.path.isdir(FIXTURES):
            shutil.rmtree(FIXTURES)
        shutil.copytree(TABLES, FIXTURES)
        print(f"froze {len(os.listdir(FIXTURES))} table bodies into {FIXTURES}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
