#!/usr/bin/env python3
"""Generate the LaTeX table bodies of the AISM revision from the CSVs in this directory.

Usage:  python3 experiments/revision_2026-09/make_tables.py
Writes one file per table body into experiments/revision_2026-09/tables_tex/ (not versioned);
the bodies are pasted into body_aism.tex (Tables 2-7) and supplement_aism.tex (Tables S7-S13).
Rounding: two decimals via Python format(), so 1.295 prints as 1.29.
"""
import csv, os
from collections import defaultdict

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "tables_tex")
os.makedirs(OUT, exist_ok=True)

def rd(name):
    with open(os.path.join(ROOT, name)) as f:
        return list(csv.DictReader(f))

def f2(x): return f"{float(x):.2f}"
def f3(x): return f"{float(x):.3f}"
def rese(r, se, d=2):
    return f"${float(r):.{d}f}\\,({float(se):.{d}f})$"

LAW = {"chisq3": r"$\chi^2(3)$", "gamma2": r"$\mathrm{Gamma}(2,1)$", "gamma1": r"$\mathrm{Gamma}(1,1)=\mathrm{Exp}$",
       "gamma4": r"$\mathrm{Gamma}(4,1)$", "gamma8": r"$\mathrm{Gamma}(8,1)$", "lnorm05": r"lognormal$(0,0.5)$",
       "unif": r"$\mathrm U(-\sqrt3,\sqrt3)$", "beta22": r"$\mathrm{Beta}(2,2)$", "t10": r"$t_{10}$", "t7": r"$t_7$",
       "t5": r"$t_5$", "gauss": r"$\mathcal N(0,1)$"}
NS1 = ["50", "100", "200", "500", "1000"]

def write(name, lines):
    with open(os.path.join(OUT, name), "w") as f:
        f.write("\n".join(lines) + "\n")
    print(name, len(lines), "rows")

# ---------------- E1 (main Tables 2-3, Supplement S7) ----------------
e1 = rd("e1_gmm3_competitor.csv")
E1 = defaultdict(dict)
for r in e1:
    E1[(r["err"], r["n"])][r["est"]] = r

# Population constants are printed from their closed forms, not from the 4e6-draw auxiliary
# sample the experiment scripts store in their CSVs (round-2 revision, Reviewer 1 minor 1:
# Exp gamma_6 116.7 vs 120, t_7 1/g_3 1.05 vs 26/25). Source: ../revision_2026-11/analytic_constants.py.
AN = {}
with open(os.path.join(ROOT, "..", "revision_2026-11", "analytic_constants.csv")) as f:
    for r in csv.DictReader(f): AN[r["err"]] = r

def exact(row, law):
    """Overwrite the sample-estimated constants of a result row by the exact ones."""
    for k in ("gamma3", "gamma4", "gamma6", "inv_g2", "inv_g3"):
        if k in row and AN[law][k] != "":
            row[k] = AN[law][k]
    return row

for (err, n), ests in E1.items():
    for r in ests.values(): exact(r, err)

def e1_asym():
    out = []
    for err in ["chisq3", "gamma2"]:
        a = E1[(err, "50")]["ols"]
        out.append(f"\\multicolumn{{8}}{{@{{}}l}}{{{LAW[err]}: $1/g_2={f2(a['inv_g2'])}$, $1/g_3={f2(a['inv_g3'])}$}}\\\\")
        for n in NS1:
            c = E1[(err, n)]
            g = lambda k: rese(c[k]["RE"], c[k]["se_RE"])
            out.append(f" & {n} & {g('pmm2')} & {g('sls')} & {g('gmm2')} & {g('pmm3')} & {g('gmm3')} & {f3(c['ols']['cor_pmm3_gmm3'])} \\\\")
        if err != "gamma2": out.append(r"\midrule")
    return out

def e1_sym():
    out = []
    for n in NS1:
        c = E1[("unif", n)]
        g = lambda k: rese(c[k]["RE"], c[k]["se_RE"])
        out.append(f"{n} & {g('pmm2')} & {g('sls')} & {g('gmm2')} & {g('pmm3')} & {g('gmm3')} & {f3(c['ols']['cor_pmm3_gmm3'])} \\\\")
    return out

def e1_full():
    out = []
    for err in ["chisq3", "gamma2", "unif", "gauss"]:
        out.append(LAW[err] + f" ($1/g_2={f2(E1[(err,'50')]['ols']['inv_g2'])}$, $1/g_3={f2(E1[(err,'50')]['ols']['inv_g3'])}$)")
        for n in NS1:
            c = E1[(err, n)]
            g = lambda k: rese(c[k]["RE"], c[k]["se_RE"])
            d = c["ols"]
            out.append(f" & {n} & {g('pmm2')} & {g('sls')} & {g('gmm2')} & {g('pmm3')} & {g('pmm3_sym_estem')} & {g('gmm3')} & {f3(d['cor_pmm3_gmm3'])} & ${float(d['diff_pmm3_gmm3']):.4f}\\,({float(d['se_diff']):.4f})$ \\\\")
        if err != "gauss": out.append(r"\midrule")
    return out

write("E1_ASYM.tex", e1_asym()); write("E1_SYM.tex", e1_sym()); write("S_E1_FULL.tex", e1_full())

# ---------------- E2 (main Table 4, Supplement S8-S9) ----------------
e2 = rd("e2_feasible_sweep.csv")
E2 = defaultdict(dict)
for r in e2: E2[r["err"]][r["n"]] = exact(r, r["err"])
LAWS2 = ["gamma1", "gamma2", "gamma4", "gamma8", "lnorm05", "unif", "beta22", "t10", "t7", "t5", "gauss"]

# t_5 has no sixth moment, so it has no population gamma_6 and no population 1/g_3.
# The sweep script still writes a number in those columns (it evaluates the finite
# formula on a truncated sixth moment); printing it would contradict the text, which
# says the constant does not exist. Print an em dash and let the caption say why.
NO_G6 = {"t5"}

def g6(a, law, fmt):
    return "---" if law in NO_G6 else fmt(a)


def g6_pair(a, law):
    """`gamma_6` and `1/g_3` as they appear in the S8-S9 law header."""
    if law in NO_G6:
        return r"\infty", r"$1/g_3$ undefined"
    return f"{float(a['gamma6']):.1f}", f"$1/g_3={f2(a['inv_g3'])}$"

def e2_main():
    out = []
    for law in LAWS2:
        d = E2[law]; a = d["50"]
        cells = " & ".join(rese(d[n]["RE_pmm3"], d[n]["se_pmm3"]) for n in ["50", "200", "1000", "2000"])
        inv_g3 = g6(a["inv_g3"], law, f2)
        out.append(f"{LAW[law]} & {f2(a['inv_g2'])} & {rese(d['2000']['RE_pmm2'], d['2000']['se_pmm2'])} & {inv_g3} & {cells} & {float(d['200']['sd_g6hat']):.0f} \\\\")
    return out

def e2_full():
    out = []
    for law in LAWS2:
        d = E2[law]; a = d["50"]
        g6_txt, inv_g3 = g6_pair(a, law)
        out.append(f"\\multicolumn{{6}}{{@{{}}l}}{{{LAW[law]} ($\\gamma_3={f2(a['gamma3'])}$, $\\gamma_4={f2(a['gamma4'])}$, $\\gamma_6={g6_txt}$; $1/g_2={f2(a['inv_g2'])}$, {inv_g3})}}\\\\")
        for n in ["50", "100", "200", "500", "1000", "2000"]:
            r = d[n]
            out.append(f" & {n} & {rese(r['RE_pmm2'], r['se_pmm2'])} & {f2(r['RE_pmm2_estem'])} & {rese(r['RE_pmm3'], r['se_pmm3'])} & {float(r['sd_g6hat']):.1f} \\\\")
        if law != "gauss": out.append(r"\midrule")
    return out

write("E2.tex", e2_main()); write("S_E2_FULL.tex", e2_full())

# ---------------- E3 (main Table 5, Supplement S10) ----------------
e3 = rd("e3_m6_shrinkage_selection.csv")
E3 = defaultdict(dict)
for r in e3: E3[(r["err"], r["n"])][r["est"]] = r

# p3 of the pretest on the same M = 1000 replications as the MSE (round-2 revision, Reviewer 1
# Comment 7), recorded by ../revision_2026-11/e3b_shrink_diagnostics.R; E3's own frac_select_S3
# came from a separate 300-replication pass.
E3S = {}
with open(os.path.join(ROOT, "..", "revision_2026-11", "e3b_select.csv")) as f:
    for r in csv.DictReader(f): E3S[(r["err"], r["n"])] = r

def e3_main():
    out = []
    for err in ["chisq3", "gamma2", "unif", "gauss"]:
        out.append(f"\\multicolumn{{8}}{{@{{}}l}}{{{LAW[err]}}}\\\\")
        for n in NS1:
            c = E3[(err, n)]; s = E3S[(err, n)]
            assert f2(s["RE_select"]) == f2(c["pmm_select"]["RE"]) and int(float(s["M_sel"])) == 1000
            g = lambda k: rese(c[k]["RE"], c[k]["se_RE"])
            out.append(f" & {n} & {g('pmm2')} & {g('pmm3')} & {g('pmm3_oracle_h')} & {g('pmm3_ridge_m6')} & {g('pmm_select')} & {f3(s['p3'])} \\\\")
        if err != "gauss": out.append(r"\midrule")
    return out

# E3b (round-2 revision, Reviewer 1 Comment 9): diagnostics of the kappa6 shrinkage and its guarded
# version; replays E3 on the same seeds (../revision_2026-11/e3b_shrink_diagnostics.R)
E3B = defaultdict(dict)
with open(os.path.join(ROOT, "..", "revision_2026-11", "e3b_shrink_diagnostics.csv")) as f:
    for r in csv.DictReader(f): E3B[(r["err"], r["n"])][r["est"]] = r

def e3_full():
    out = []
    for err in ["chisq3", "gamma2", "unif", "gauss"]:
        out.append(LAW[err])
        for n in NS1:
            c = E3[(err, n)]; d = E3B[(err, n)]
            g = lambda k: rese(c[k]["RE"], c[k]["se_RE"])
            raw, safe = d["d_shrink"], d["d_shrink_safe"]
            assert raw["same_as_E3"] == "TRUE" and f2(raw["RE"]) == f2(c["pmm3_shrink_m6"]["RE"])
            out.append(f" & {n} & {g('pmm3')} & {g('pmm3_oracle_h')} & {g('pmm3_ridge_scalar')} & {g('pmm3_ridge_m6')}"
                       f" & {rese(raw['RE'], raw['se_RE'])} & {int(float(raw['n_nonPD']))} & {int(float(raw['n_notconv']))}"
                       f" & {rese(safe['RE'], safe['se_RE'])} & {int(float(safe['n_notconv']))}"
                       f" & {float(c['ols']['sd_g6hat']):.1f} \\\\")
        if err != "gauss": out.append(r"\midrule")
    return out

write("E3.tex", e3_main()); write("S_E3_FULL.tex", e3_full())

# ---------------- E4 (main Table 6, Supplement S12) ----------------
s4 = {r["dataset"]: r for r in rd("e4_real_data_summary.csv")}
c4 = defaultdict(dict)
for r in rd("e4_real_data_calibrated.csv"): c4[r["dataset"]][r["n"]] = r

def e4():
    """Rows of main-text Table 6 (datasets in columns), as typeset. Until the round-2 revision
    this wrote comment lines only, so verify_tables.py checked none of its numbers."""
    D = [("cars", "50", 2), ("faithful", "272", 4)]
    S = {ds: s4[ds] for ds, _, _ in D}
    A = {ds: (c4[ds][nd], c4[ds]["1000"]) for ds, nd, _ in D}
    m = lambda x: f"${float(x):.2f}$"
    out = [
        r"residual $\hat\gamma_3$, $\hat\gamma_4$ & " + " & ".join(f"{m(S[ds]['gamma3'])}, {m(S[ds]['gamma4'])}" for ds, _, _ in D) + r"\\",
        r"Breusch--Pagan $p$ & " + " & ".join(m(S[ds]["bp_p"]) for ds, _, _ in D) + r"\\",
        r"estimated $1/\hat g_2$, $1/\hat g_3$ & " + " & ".join(f"{m(S[ds]['inv_g2'])}, {m(S[ds]['inv_g3'])}" for ds, _, _ in D) + r"\\",
    ]
    for k, lab in [("ols", "OLS"), ("pmm2", "PMM$_2$"), ("pmm3", "PMM$_3$"), ("sls", "SLS")]:
        out.append(f"slope, {lab} (SE) & " + " & ".join(rese(S[ds][k], S[ds]["se_" + k], d) for ds, _, d in D) + r"\\")
    for k, lab in [("pmm2", r"PMM$_2$: $n_{\text{data}}$ / $1000$"), ("sls", "SLS"), ("pmm3", "PMM$_3$")]:
        out.append(rf"calibrated $\RE$, {lab} & " + " & ".join(f"{m(A[ds][0]['RE.' + k])} / {m(A[ds][1]['RE.' + k])}" for ds, _, _ in D) + r"\\")
    mx = max(float(r[k]) for r in rd("e4_real_data_calibrated.csv") for k in r if k.startswith("se."))
    out.append(f"% max calibrated-RE bootstrap SE: {mx}")
    return out
write("E4.tex", e4())

# ---------------- E5 (main Table 7, Supplement S13) ----------------
law5 = {r["law"]: r for r in rd("e5_forge_calibrated_law.csv")}
m5 = defaultdict(dict)
for r in rd("e5_forge_calibrated_mc.csv"): m5[(r["law"], r["n"])][r["est"]] = r

def e5():
    out = []
    for law, lab in [("pooled", "pooled"), ("tukey_fenced", "fenced")]:
        L = law5[law]
        out.append(f"{lab} ($n_{{\\text{{law}}}}={L['n']}$)")
        for n in ["100", "250", "1000"]:
            c = m5[(law, n)]
            g = lambda k: rese(c[k]["RE"], c[k]["se_RE"])
            out.append(f" & {n} & {g('pmm2')} & {g('sls')} & {g('pmm3')} & {g('gmm3')} & ${f2(L['inv_g2'])},\\ {f2(L['inv_g3'])}$ \\\\")
        if law == "pooled": out.append(r"\midrule")
    return out
write("E5.tex", e5())

def windows():
    out = []
    for r in rd("e5_forge_calibrated_windows.csv"):
        out.append(f"{r['window_ft'].replace('-', '--')} & {r['rpm']} & {r['n']} & {r['phi1']} & {r['acf1_before']} & {r['acf1_after']} & {r['gamma3']} & {r['gamma4']} & {r['gamma6']} \\\\")
    return out
write("S_WINDOWS.tex", windows())
