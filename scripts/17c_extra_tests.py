#!/usr/bin/env python3
"""Step 17c: the tests reported in the paper that scripts 12 to 17 do not write to a test file.

Run from the dark_proteins folder, after scripts 12 to 17:
    python3 scripts/17c_extra_tests.py

It reads the processed files and reuses the test functions of scripts 12, 15 and 17 (loaded from scripts/),
so every test is computed exactly as in those scripts. Nothing in the other scripts changes.

Tests
  H  Bottom quarter (script 12's data): genes in the bottom quarter of the Jensen score, and of the PubTator
     score, summed to the end of 2017, vs the rest of the 2018 list. Funded share, Fisher exact with a Newcombe
     95% range, Benjamini-Hochberg across the 2 tests. Also prints the genes with a Jensen total below 3.
  I  Institutions (script 13's data): share of IDG R03 awards at institutions outside the top 100 by NIH
     funding, among awards at ranked institutions, vs the share among all new NIH R03s in the same years.
     Exact two-sided binomial test.
  J  Stability (script 14's data): Spearman's rho between each 2018-list gene's yearly average before
     (2013-2017) and after 2018, for each of the 9 measures. Descriptive, no p.
  K  Leave-one-out (script 15's data): the 2021-to-2022 removals' Jensen end level against expected
     (script 15's regression), refitted with each removed gene left out, and with MRGPRX2 and MRGPRX4 both
     left out. Not adjusted (checks of one result).
  G  Matched checks of findings (script 17's output): Benjamini-Hochberg across the 4 checks, which
     script 17 reports unadjusted as a guide.
  L  Label sensitivity (script 17's output): the joint test of findings vs later growth, with the four
     borderline "yes" labels (BORDERLINE below) set to "no". Same permutation as script 17.

Output
    data/processed/analysis/extra_tests.tsv   one row per test, in the columns of Supplementary Table S5
"""
import csv
import importlib.util
import math
import random
from collections import defaultdict
from pathlib import Path

A = Path("data/processed/analysis")
SCORES = Path("data/processed/attention/gene_year_scores.tsv")
OUT = A / "extra_tests.tsv"
MEASURES = ["jensen", "pubtator", "r01", "papers", "grants", "partners", "go", "compounds", "structures"]
NAMES = {"jensen": "Jensen score", "pubtator": "PubTator score", "r01": "R01 grants", "papers": "Focused papers",
         "grants": "NIH grants", "partners": "Small-scale interaction partners",
         "go": "Informative experimental GO terms", "compounds": "Compounds tested", "structures": "PDB structures"}
LOO_CHANGE, LOO_PAIR = "2021->2022", ("MRGPRX2", "MRGPRX4")
# "yes" labels that a second, blind reading of the outcome statements could not confirm (see Table S3):
# GPR88 made radioligands; ADGRF5's finding is expression only; DYRK2's outcome names no mechanism;
# KCNN1's findings are on SK channels in general.
BORDERLINE = ["ADGRF5", "DYRK2", "GPR88", "KCNN1"]
COLS = ["analysis", "comparison", "family", "measure", "test", "n1", "n2", "group1", "group2", "effect",
        "range_95", "p", "p_adj", "adjusted_within"]


def load(name, path):
    if not path.is_file():
        raise SystemExit(f"Missing {path}")
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


s12 = load("s12", Path("scripts/12_state_2017.py"))
s15 = load("s15", Path("scripts/15_list_changes.py"))
s17 = load("s17", Path("scripts/17_outcomes_vs_change.py"))


def read_tsv(path):
    if not path.is_file():
        raise SystemExit(f"Missing {path}; run scripts 12 to 17 first")
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def row(**kw):
    r = {c: "" for c in COLS}
    r.update(kw)
    return r


def fmt_p(p):
    return f"{p:.3g}"


def binom_two_sided(k, n, p0):
    """Exact two-sided binomial p: sum of outcomes no more likely than the observed one."""
    pmf = [math.exp(math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1)
                    + (i * math.log(p0) if i else 0) + ((n - i) * math.log(1 - p0) if n - i else 0))
           for i in range(n + 1)]
    return min(1.0, sum(q for q in pmf if q <= pmf[k] * (1 + 1e-7)))


def spearman(x, y):
    rx, ry = s12.midranks(x), s12.midranks(y)
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    sxy = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    return sxy / math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))


def bottom_quarter(out):
    genes = read_tsv(A / "gene_state_2017.tsv")
    pub = defaultdict(float)
    has_pub = set()
    for r in read_tsv(SCORES):
        if r["pubtator_score"] != "":
            has_pub.add(r["hgnc_id"])
            if int(r["year"]) <= 2017:
                pub[r["hgnc_id"]] += float(r["pubtator_score"])
    scored = {
        "Jensen score": [(float(g["jensen_total_2017"]), g) for g in genes if g["jensen_total_2017"] != ""],
        "PubTator score": [(pub[g["hgnc_id"]], g) for g in genes if g["hgnc_id"] in has_pub],
    }
    tests = []
    for name, vals in scored.items():
        vals.sort(key=lambda t: t[0])
        cut = len(vals) // 4
        bottom, rest = [g for _, g in vals[:cut]], [g for _, g in vals[cut:]]
        a = sum(g["funded_any"] == "1" for g in bottom)
        c = sum(g["funded_any"] == "1" for g in rest)
        lo, hi = s12.newcombe(a, len(bottom), c, len(rest))
        tests.append(dict(measure=f"Funded share, bottom quarter of the {name} to 2017 vs the rest "
                                  f"(cut at {vals[cut - 1][0]:.2f})",
                          n1=len(bottom), n2=len(rest),
                          group1=f"{a}/{len(bottom)} ({100 * a / len(bottom):.0f}%)",
                          group2=f"{c}/{len(rest)} ({100 * c / len(rest):.0f}%)",
                          effect=f"{100 * (a / len(bottom) - c / len(rest)):+.1f} points",
                          range_95=f"{100 * lo:+.1f} to {100 * hi:+.1f}",
                          p=s12.fisher_exact(a, len(bottom) - a, c, len(rest) - c)))
    for t, padj in zip(tests, s12.bh([t["p"] for t in tests])):
        out.append(row(analysis="H. Least-studied genes", comparison="Bottom quarter vs the rest, 2018 list",
                       family="All", test="Fisher exact", adjusted_within="2 bottom-quarter tests",
                       **{**t, "p": fmt_p(t["p"]), "p_adj": fmt_p(padj)}))
        print(f"   {t['measure']}: {t['group1']} vs {t['group2']}  p={t['p']:.3g}  p_adj={padj:.3g}")
    low = [g for _, g in scored["Jensen score"] if _ < 3]
    fund = [g for g in low if g["funded_any"] == "1"]
    print(f"   Jensen total below 3: {len(low)} genes, {len(fund)} funded "
          f"({100 * len(fund) / len(low):.0f}%), {sum(g['funded_round1'] == '1' for g in low)} in round 1: "
          f"{', '.join(sorted(g['gene'] for g in fund))}")


def institutions(out):
    awards = read_tsv(A / "r03_awards_2018genes_who.tsv")
    ref = {r["band"]: float(r["all_new_r03_pct"]) for r in read_tsv(A / "r03_institution_bands_reference.tsv")}
    ranked = [r for r in awards if r["inst_band"] in ("top 25", "26-100", "101+")]
    k, n, p0 = sum(r["inst_band"] == "101+" for r in ranked), len(ranked), ref["101+"] / 100
    p = binom_two_sided(k, n, p0)
    out.append(row(analysis="I. Institutions", comparison="IDG R03 awards vs all new NIH R03s, same years",
                   family="All", measure="Share of awards at institutions outside the top 100 by NIH funding",
                   test="Exact binomial, two-sided", n1=n, group1=f"{k}/{n} ({100 * k / n:.0f}%)",
                   group2=f"{100 * p0:.1f}% of all new R03s",
                   effect=f"{100 * (k / n - p0):+.1f} points", p=fmt_p(p)))
    print(f"   Outside the top 100: {k}/{n} ({100 * k / n:.0f}%) vs {100 * p0:.1f}%  binomial p={p:.3g}")


def stability(out):
    genes = read_tsv(A / "gene_change.tsv")
    for m in MEASURES:
        pts = [g for g in genes if g[f"{m}_before"] != "" and g[f"{m}_after"] != ""]
        rho = spearman([float(g[f"{m}_before"]) for g in pts], [float(g[f"{m}_after"]) for g in pts])
        out.append(row(analysis="J. Stability of rank", comparison="Before (2013-2017) vs after 2018, 2018 list",
                       family="All", measure=NAMES[m], test="Spearman correlation (descriptive)", n1=len(pts),
                       effect=f"rho = {rho:.2f}"))
        print(f"   Spearman {m:10} rho = {rho:.3f} (n = {len(pts)})")


def leave_one_out(out):
    rows = [r for r in read_tsv(A / "list_change_genes.tsv") if r["change"] == LOO_CHANGE]
    if not rows:
        raise SystemExit(f"No {LOO_CHANGE} rows in list_change_genes.tsv")

    def fit(drop):
        use = [r for r in rows if r["jensen_before_window"] != "" and r["gene"] not in drop]
        fams = sorted({r["family"] for r in use})[1:]
        X, y = [], []
        for r in use:
            a, gain = float(r["jensen_before_window"]), float(r["jensen_gain_in_window"])
            X.append([1.0, math.log10(a + 1), 1.0 if r["status"] == "removed" else 0.0]
                     + [1.0 if r["family"] == f else 0.0 for f in fams])
            y.append(math.log10(a + gain + 1))
        beta, se = s15.ols(X, y)
        b, e = beta[2], se[2]
        pct = lambda v: 100 * (10 ** v - 1)
        return (sum(r["status"] == "removed" for r in use), sum(r["status"] == "stayed" for r in use),
                pct(b), pct(b - 1.96 * e), pct(b + 1.96 * e), min(1.0, 2 * s15.norm_sf(abs(b / e))))

    removed = sorted(r["gene"] for r in rows if r["status"] == "removed")
    for label, drop in [("None (all genes)", ())] + [(g, (g,)) for g in removed] + \
                       [(" and ".join(LOO_PAIR), LOO_PAIR)]:
        n1, n2, eff, lo, hi, p = fit(drop)
        out.append(row(analysis="K. Leave-one-out, 2022 removals",
                       comparison=f"Removed vs stayed, {LOO_CHANGE.replace('->', ' to ')}", family="All",
                       measure=f"Jensen end level, allowing for start and family. Left out: {label}",
                       test="Regression on log10 scale", n1=n1, n2=n2, effect=f"Removed {eff:+.1f}% vs expected",
                       range_95=f"{lo:+.1f}% to {hi:+.1f}%", p=fmt_p(p)))
        print(f"   left out {label:22} removed {eff:+5.1f}% ({lo:+.1f} to {hi:+.1f})  p={p:.3g}")


def matched_checks(out):
    tests = read_tsv(A / "outcome_matching_tests.tsv")
    for t, padj in zip(tests, s17.bh([float(t["p_exact_family_level"]) for t in tests])):
        out.append(row(analysis="G. Findings matched to later items", comparison=f"Genes with a {t['finding']} finding",
                       family="All", measure=t["check"][:1].upper() + t["check"][1:],
                       test="Exact Poisson-binomial, observed vs expected", n1=t["n_genes"],
                       effect=f"{t['observed']} genes with a new item vs {t['expected_family_level']} expected "
                              f"({t['expected_family']} from family alone)",
                       p=t["p_exact_family_level"], p_adj=fmt_p(padj), adjusted_within="4 matched checks"))
        print(f"   {t['finding']:28} p={t['p_exact_family_level']}  p_adj={padj:.3g}")


def label_sensitivity(out):
    genes = read_tsv(A / "outcome_vs_change_genes.tsv")
    missing = [g for g in BORDERLINE if g not in {r["gene"] for r in genes}]
    if missing:
        raise SystemExit(f"Borderline genes not among the funded 2018-list genes: {missing}")
    vals = {m: {r["gene"]: float(r[f"{m}_vs_expected"]) for r in genes if r[f"{m}_vs_expected"] != ""}
            for m in MEASURES}

    def joint(flags):
        ps = []
        for m in MEASURES:
            x = [v for g, v in vals[m].items() if flags[g]]
            y = [v for g, v in vals[m].items() if not flags[g]]
            ps.append(s17.p_higher(x, y))
        return sum(ps) / len(ps)

    for label, flip in (("labels as set", ()), ("4 borderline labels set to no", tuple(BORDERLINE))):
        obs = {r["gene"]: r["found_something"].strip().lower() == "yes" and r["gene"] not in flip for r in genes}
        j_obs = joint(obs)
        random.seed(17)
        names, flags = list(obs), list(obs.values())
        hits = 0
        for _ in range(s17.N_PERM):
            random.shuffle(flags)
            hits += abs(joint(dict(zip(names, flags))) - 0.5) >= abs(j_obs - 0.5) - 1e-12
        p = (hits + 1) / (s17.N_PERM + 1)
        n_yes = sum(obs.values())
        out.append(row(analysis="L. Sensitivity of the finding labels",
                       comparison="Finding vs no finding, funded genes on the 2018 list", family="All",
                       measure=f"Joint test of 9 measures, {label}"
                               + (f" ({', '.join(BORDERLINE)})" if flip else ""),
                       test=f"Permutation, {s17.N_PERM:,} label shuffles", n1=n_yes, n2=len(obs) - n_yes,
                       effect=f"mean P(finding higher) = {j_obs:.3f}", p=fmt_p(p)))
        print(f"   joint test, {label:32} {n_yes}/{len(obs) - n_yes}  mean P = {j_obs:.3f}  p = {p:.3g}")


def main():
    out = []
    print("H. Bottom quarter")
    bottom_quarter(out)
    print("I. Institutions")
    institutions(out)
    print("J. Spearman, before vs after")
    stability(out)
    print("K. Leave-one-out, 2022 removals (Jensen)")
    leave_one_out(out)
    print("G. Matched checks, BH across 4")
    matched_checks(out)
    print("L. Label sensitivity")
    label_sensitivity(out)
    with OUT.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    print(f"Saved: {OUT} ({len(out)} rows)")


if __name__ == "__main__":
    main()
