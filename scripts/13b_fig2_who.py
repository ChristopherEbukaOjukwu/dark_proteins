#!/usr/bin/env python3
"""Figure 2: who received the awards. The IDG R03 awards that funded a gene on the 2018 list.

Run from the dark_proteins folder, after script 13:
    python3 scripts/13b_fig2_who.py

One figure, sized for a full page width in LaTeX (7.2 in wide; use \\includegraphics[width=\\textwidth]).
One bar per funding round and one for all rounds; each bar = 100% of that group's awards.
    a  PI status before the R03 (most senior PI on the award, NIH grants as PI)
    b  the PI and the gene before the R03: PI already held an NIH grant naming the gene /
       only another investigator did / no NIH grant named the gene
    c  years from the PI's first NIH grant to the R03, one dot per award; open dots = the R03 was
       the PI's first NIH grant (no earlier grant, so not in the median)
    d  the institution's rank by total NIH funding in the R03's first fiscal year (top 25 / 26-100 /
       outside the top 100), among awards at ranked institutions, with a last bar for all new NIH
       R03s in the same years (weighted to the IDG years)
Titles and explanations go in the LaTeX caption, not in the image.

Inputs  data/processed/analysis/r03_awards_2018genes_who.tsv         (script 13)
        data/processed/analysis/r03_institution_bands_reference.tsv  (script 13, with the ExPORTER files)
Outputs (results/figures/)
    fig2_who.pdf   vector, for LaTeX/Overleaf
    fig2_who.png   600 dpi, to view
"""
import csv
import random
import statistics
from pathlib import Path

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    raise SystemExit("matplotlib is needed: pip install matplotlib")

IN = Path("data/processed/analysis/r03_awards_2018genes_who.tsv")
REF = Path("data/processed/analysis/r03_institution_bands_reference.tsv")
OUT = Path("results/figures")
NAME = "fig2_who"
INK, INK2, GRID, SURFACE = "#1f1f1e", "#5f5e5a", "#e6e5e0", "#ffffff"
# ordered categories -> one hue, dark = most (seniority / closeness to the gene)
STATUS = [("R01-equivalent", "#1f3a5f"), ("Other research grant", "#4f7196"), ("Training only", "#93abc4"),
          ("None as PI", "#d5dee8")]
STATUS_KEY = {"R01-equivalent": "R01-equivalent", "other research": "Other research grant",
              "training only": "Training only", "none as PI": "None as PI"}
GENE = [("PI already funded on it", "#0f5257"), ("Only another investigator", "#5e9e98"),
        ("No NIH grant named it", "#d3e6e3")]
BANDS = [("Top 25", "#4b2e63"), ("26 to 100", "#8a6aa6"), ("Outside top 100", "#d8cbe4")]
BAND_KEY = {"top 25": "Top 25", "26-100": "26 to 100", "101+": "Outside top 100"}
DOT = "#4f7196"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7, "axes.titlesize": 7.5, "axes.labelsize": 7,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
    "pdf.fonttype": 42, "ps.fonttype": 42,              # embed fonts as TrueType (journals ask for this)
    "axes.linewidth": 0.6, "savefig.dpi": 600,
})


def read_tsv(path):
    if not path.is_file():
        raise SystemExit(f"Missing {path}; run scripts/13_who_answered.py first")
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def gene_cat(r):
    if int(r["pi_prior_gene_grants"] or 0) > 0:
        return GENE[0][0]
    if int(r["gene_prior_grants_any_pi"] or 0) > 0:
        return GENE[1][0]
    return GENE[2][0]


def style(ax):
    ax.set_facecolor(SURFACE)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(colors=INK2, length=0, pad=2)
    ax.set_axisbelow(True)


def title(ax, s, text, rows=1):
    ax.set_title(f"{s}  {text}", loc="left", color=INK, fontweight="bold", pad=6 + 9.5 * rows)


def legend(ax, handles, labels, ncol):
    ax.legend(handles, labels, loc="lower left", bbox_to_anchor=(-0.01, 1.0), ncol=ncol, frameon=False,
              labelcolor=INK, borderaxespad=0.15, handlelength=1.0, handletextpad=0.4, columnspacing=0.9)


def stacked_pct(ax, s, text, labels, pcts, cats, ypos=None, ncol=2):
    rows = -(-len(cats) // ncol)
    """Horizontal 100% bars. pcts[i] = list of % per category (same order as cats)."""
    style(ax)
    ypos = ypos or list(range(len(labels)))
    for y, row in zip(ypos, pcts):
        left = 0
        for (name, color), w in zip(cats, row):
            if w <= 0:
                continue
            ax.barh(y, w, left=left, height=0.66, color=color, edgecolor=SURFACE, linewidth=0.8, zorder=2)
            if w >= 10:
                dark = color in (cats[0][1], cats[1][1])
                ax.text(left + w / 2, y, f"{w:.0f}%", ha="center", va="center", fontsize=6,
                        color="white" if dark else INK)
            left += w
    ax.set_yticks(ypos)
    ax.set_yticklabels(labels, color=INK)
    ax.set_ylim(max(ypos) + 0.6, min(ypos) - 0.6)
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xticklabels(["0", "25", "50", "75", "100%"])
    ax.grid(axis="x", color=GRID, linewidth=0.5)
    title(ax, s, text, rows)
    legend(ax, [plt.Rectangle((0, 0), 1, 1, color=c) for _, c in cats], [n for n, _ in cats], ncol)


def shares(groups, cats, catfun):
    return [[100 * sum(catfun(r) == name for r in rows) / len(rows) for name, _ in cats] for _, rows in groups]


def main():
    rows = read_tsv(IN)
    rounds = sorted({r["round"] for r in rows})
    groups = [(f"All ({len(rows)})", rows)] + \
             [(f"{y} ({sum(r['round'] == y for r in rows)})", [r for r in rows if r["round"] == y]) for y in rounds]

    fig, ax4 = plt.subplots(2, 2, figsize=(7.2, 5.6), facecolor=SURFACE)
    stacked_pct(ax4[0, 0], "a", "Investigator's NIH record before the R03", [g for g, _ in groups],
                shares(groups, STATUS, lambda r: STATUS_KEY.get(r["pi_status"], r["pi_status"])), STATUS, ncol=2)
    stacked_pct(ax4[0, 1], "b", "The investigator and the gene before the R03", [g for g, _ in groups],
                shares(groups, GENE, gene_cat), GENE, ncol=2)

    # c: years from first NIH grant, one dot per award
    ax = ax4[1, 0]
    style(ax)
    random.seed(3)
    for y, (lab, grp) in enumerate(groups):
        yrs = [int(r["years_since_first_nih"]) for r in grp if r["years_since_first_nih"] != ""]
        first = [r for r in grp if r["years_since_first_nih"] == ""]
        ax.scatter(yrs, [y + random.uniform(-0.24, 0.24) for _ in yrs], s=7, color=DOT, alpha=0.8,
                   edgecolor=SURFACE, linewidth=0.25, zorder=2)
        ax.scatter([0] * len(first), [y + random.uniform(-0.24, 0.24) for _ in first], s=7,
                   facecolor="none", edgecolor=DOT, linewidth=0.6, zorder=2)
        if yrs:
            m = statistics.median(yrs)
            ax.plot([m, m], [y - 0.36, y + 0.36], color=INK, linewidth=1.3, zorder=3, solid_capstyle="round")
    ax.set_yticks(range(len(groups)))
    ax.set_yticklabels([lab for lab, _ in groups], color=INK)
    ax.set_ylim(len(groups) - 0.4, -0.6)
    ax.grid(axis="x", color=GRID, linewidth=0.5)
    ax.set_xlabel("Years from the investigator's first NIH grant to the R03", color=INK)
    title(ax, "c", "How long the investigator had held NIH grants")
    legend(ax, [plt.Line2D([], [], marker="o", linestyle="", markersize=3.5, color=DOT),
                plt.Line2D([], [], marker="o", linestyle="", markersize=3.5, markerfacecolor="none",
                           markeredgecolor=DOT),
                plt.Line2D([], [], color=INK, linewidth=1.3)],
           ["One award", "R03 was the first NIH grant", "Median"], 3)

    # d: institution's NIH funding rank, among awards at ranked institutions, with all new NIH R03s
    ax = ax4[1, 1]
    ranked = [(f"{lab.split(' ')[0]} ({sum(r['inst_band'] in BAND_KEY for r in grp)})",
               [r for r in grp if r["inst_band"] in BAND_KEY]) for lab, grp in groups]
    if any(g for _, g in ranked) and REF.is_file():
        ref = {BAND_KEY[r["band"]]: float(r["all_new_r03_pct"]) for r in read_tsv(REF) if r["band"] in BAND_KEY}
        pcts = shares(ranked, BANDS, lambda r: BAND_KEY[r["inst_band"]])
        pcts.append([ref.get(b, 0.0) for b, _ in BANDS])
        labels = [lab for lab, _ in ranked] + ["All new\nNIH R03s"]
        ypos = list(range(len(ranked))) + [len(ranked) + 0.5]
        stacked_pct(ax, "d", "Institution's rank by NIH funding", labels, pcts, BANDS, ypos, ncol=3)
        ax.axhline(len(ranked) - 0.25, color=GRID, linewidth=0.8)
    else:
        style(ax)
        ax.text(0.5, 0.5, "No institution ranks: add the ExPORTER files and rerun script 13",
                ha="center", va="center", color=INK2, transform=ax.transAxes)
        ax.set_xticks([])
        ax.set_yticks([])

    fig.tight_layout(w_pad=2.2, h_pad=2.2)
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{NAME}.{ext}", bbox_inches="tight", pad_inches=0.03, facecolor=SURFACE)
    plt.close(fig)

    print(f"Awards: {len(rows)}")
    for (lab, grp), (rlab, rgrp) in zip(groups, ranked):
        st = " ".join(f"{100 * sum(STATUS_KEY.get(r['pi_status']) == n for r in grp) / len(grp):3.0f}%" for n, _ in STATUS)
        gc = " ".join(f"{100 * sum(gene_cat(r) == n for r in grp) / len(grp):3.0f}%" for n, _ in GENE)
        bd = " ".join(f"{100 * sum(BAND_KEY[r['inst_band']] == n for r in rgrp) / len(rgrp):3.0f}%" for n, _ in BANDS) if rgrp else ""
        print(f"   {lab:10} status {st} | gene {gc} | ranked {rlab:10} {bd}")
    print(f"Saved: {OUT / NAME}.pdf / .png")


if __name__ == "__main__":
    main()
