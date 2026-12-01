#!/usr/bin/env python3
"""Figure 1: where each gene on the 2018 list stood at the end of 2017, funded vs unfunded.

The 2018 FOA (RFA-RM-18-021): "IDG-eligible proteins have low Jensen and PubTator Scores and
minimal or no R01s." No cutoffs are given, so "low" is simply what each gene had at this point.

Run from the dark_proteins folder, after script 12:
    python3 scripts/12b_fig1_anchor.py

One figure, sized for a full page width in LaTeX (7.2 in wide; use \\includegraphics[width=\\textwidth]).
Funded = an IDG R03 in any round (2018-2022); unfunded = the rest of the 2018 list.
    a  Jensen score (all years to 2017) vs R01s naming the gene (any year to FY2017)
    b  PubTator score (all years to 2017) vs R01s naming the gene
       one dot per gene; dashed lines = each group's median score; the top genes are named
    c-h  counts to the end of 2017: one row of dots per group (log scale, 0 shown), dark line = median
            focused papers   human + one-to-one animal papers tagging 10 or fewer genes
            NIH grants       any NIH grant naming the gene (gene-specific matches; IDG R03s excluded)
            partners         small-scale (low-throughput) human interaction partners, BioGRID
            GO terms         informative experimental GO terms
            compounds        compounds tested on the protein, ChEMBL (single-protein, valid)
            structures       experimental PDB structures
    i-j  yes/no by the end of 2017: % of each group
            potent compound  any compound reaching IDG's activity cutoff
            disease link     GenCC Moderate-or-stronger link, dated by its earliest paper
Titles and explanations go in the LaTeX caption, not in the image.

Inputs
    data/processed/analysis/gene_state_2017.tsv     (script 12)
    data/processed/attention/gene_year_scores.tsv   (script 04: pubtator_score per year)
Outputs (results/figures/)
    fig1_before_2018.pdf   vector, for LaTeX/Overleaf
    fig1_before_2018.png   600 dpi, to view
"""
import csv
import math
import random
import statistics
from pathlib import Path

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec
    from matplotlib.ticker import MaxNLocator, NullLocator
except ImportError:
    raise SystemExit("matplotlib is needed: pip install matplotlib")

STATE = Path("data/processed/analysis/gene_state_2017.tsv")
SCORES = Path("data/processed/attention/gene_year_scores.tsv")
OUT = Path("results/figures")
NAME = "fig1_before_2018"
END = 2017
FUNDED, UNFUNDED = "#008300", "#d55181"                  # green, magenta (colour-blind checked)
INK, INK2, GRID, SURFACE = "#1f1f1e", "#5f5e5a", "#e6e5e0", "#ffffff"
N_LABEL = 3                                              # name the top genes on each axis
R01_TICKS = [0, 1, 2, 5, 10, 20, 50]
SCORES_SHOWN = (("jensen", "Jensen score (all years to 2017)"), ("pubtator", "PubTator score (all years to 2017)"))
COUNTS = [("papers_le10_total_2017", "Focused papers"),
          ("grants_total_2017", "NIH grants"),
          ("partners_small_2017", "Interaction partners"),
          ("go_terms_2017", "GO terms"),
          ("compounds_2017", "Compounds tested"),
          ("structures_2017", "PDB structures")]
YESNO = [("potent_by_2017", "Potent compound"),
         ("disease_modplus_paper_by_2017", "Disease link")]

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7, "axes.titlesize": 7.5, "axes.labelsize": 7,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 7,
    "pdf.fonttype": 42, "ps.fonttype": 42,              # embed fonts as TrueType (journals ask for this)
    "axes.linewidth": 0.6, "savefig.dpi": 600,
})


def read_tsv(path):
    if not path.is_file():
        raise SystemExit(f"Missing {path}")
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def ypos(n):
    """R01 count -> vertical position (log2(n + 1): 0, 1, 2 ... stay readable, 20 doesn't dominate)."""
    return math.log2(n + 1)


def load():
    genes = read_tsv(STATE)
    ids = {g["hgnc_id"] for g in genes}
    pub, has_pub = {}, set()
    for r in read_tsv(SCORES):
        if r["hgnc_id"] in ids and int(r["year"]) <= END and r["pubtator_score"] != "":
            has_pub.add(r["hgnc_id"])
            pub[r["hgnc_id"]] = pub.get(r["hgnc_id"], 0.0) + float(r["pubtator_score"])
    rows = []
    random.seed(7)
    for g in genes:
        h = g["hgnc_id"]
        n = int(g["r01_total_2017"] or 0)
        rows.append({"gene": g["gene"], "r01": n, "funded": g["funded_any"] == "1",
                     "jensen": float(g["jensen_total_2017"]) if g["jensen_total_2017"] != "" else None,
                     "pubtator": pub[h] if h in has_pub else None,
                     "y": ypos(n) + random.uniform(-0.17, 0.17)})
    return genes, rows


def style(ax):
    ax.set_facecolor(SURFACE)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK2, length=0, pad=2)
    ax.grid(color=GRID, linewidth=0.5)
    ax.set_axisbelow(True)


def letter(ax, s, title, sub=None):
    nl = sub.count("\n") if sub else -1
    ax.set_title(f"{s}  {title}", loc="left", color=INK, fontweight="bold", pad=4 + 8 * (nl + 1))
    if sub:
        t = ax.text(0, 1.015, sub, transform=ax.transAxes, fontsize=6.3, color=INK2, va="bottom")
        t.set_in_layout(False)


def name_genes(ax, pts, key, top):
    """Name the top genes on this score and on R01s; labels pushed apart so they don't overlap."""
    named, seen = [], set()
    for r in sorted(pts, key=lambda r: -r[key])[:N_LABEL] + sorted(pts, key=lambda r: -r["r01"])[:N_LABEL]:
        if r["gene"] not in seen:
            seen.add(r["gene"])
            named.append({"r": r, "lx": math.log10(r[key] + 1), "ty": r["y"] + 0.5})
    named.sort(key=lambda d: d["ty"])
    for i, d in enumerate(named):
        for e in named[:i]:
            if abs(d["lx"] - e["lx"]) < 0.55 and d["ty"] - e["ty"] < 0.42:
                d["ty"] = e["ty"] + 0.42
    right = math.log10(top + 1) * 0.66
    for d in named:
        r = d["r"]
        ax.annotate(r["gene"], (r[key], r["y"]), xytext=(r[key], d["ty"]), fontsize=5.8, color=INK,
                    ha="right" if d["lx"] > right else "left", va="center",
                    arrowprops=dict(arrowstyle="-", color=INK2, linewidth=0.4, shrinkA=0, shrinkB=1.5))


def scatter_panels(axes, rows):
    top_r01 = max(r["r01"] for r in rows)
    for ax, (key, xlabel), s in zip(axes, SCORES_SHOWN, "ab"):
        style(ax)
        pts = [r for r in rows if r[key] is not None]
        top, low = max(r[key] for r in pts), min(r[key] for r in pts)
        groups = [([r for r in pts if not r["funded"]], UNFUNDED), ([r for r in pts if r["funded"]], FUNDED)]
        for grp, color in groups:            # unfunded drawn first, funded on top
            ax.scatter([r[key] for r in grp], [r["y"] for r in grp], s=7, color=color, alpha=0.7,
                       edgecolor=SURFACE, linewidth=0.25, zorder=2)
        ytxt = ypos(top_r01) + 0.75
        order = sorted(reversed(groups), key=lambda g: -statistics.median(r[key] for r in g[0]))
        for k, (grp, color) in enumerate(order):               # higher median labelled right, lower left
            m = statistics.median(r[key] for r in grp)
            ax.axvline(m, color=color, linewidth=0.8, linestyle=(0, (3, 2)), zorder=1)
            ax.text(m, ytxt, f" {m:.1f} " , color=color, fontsize=6, va="top", ha="left" if k == 0 else "right")
        name_genes(ax, pts, key, top)
        ax.set_xscale("symlog", linthresh=1)
        ax.xaxis.set_minor_locator(NullLocator())
        xt = [t for t in (0, 1, 10, 100, 1000, 10000) if t <= top * 1.5]
        ax.set_xticks(xt)
        ax.set_xticklabels([f"{t:,}" for t in xt])
        ax.set_xlim(-0.08 if low < 1 else low * 0.6, top * 2.2)
        ax.set_xlabel(xlabel, color=INK)
        name = "Jensen" if key == "jensen" else "PubTator"
        fm = statistics.median(r[key] for r in groups[1][0])
        um = statistics.median(r[key] for r in groups[0][0])
        letter(ax, s, f"{name} score and R01s", f"median {fm:.1f} funded vs {um:.1f} unfunded (dashed lines)")
    yt = [t for t in R01_TICKS if t <= max(top_r01, 2)]
    for ax in axes:
        ax.set_yticks([ypos(t) for t in yt])
        ax.set_ylim(-0.45, ypos(top_r01) + 0.85)
    axes[0].set_yticklabels([str(t) for t in yt])
    axes[1].tick_params(labelleft=False)
    axes[0].set_ylabel("R01s naming the gene (to 2017)", color=INK)


def count_panel(ax, s, col, title, groups, ylabels):
    style(ax)
    vals = [[float(g[col]) for g in grp if g[col] != ""] for _, _, grp in groups]
    meds, zeros = [], []
    for k, ((lab, color, _), v) in enumerate(zip(groups, vals)):
        y0 = 1 - k                      # funded on top
        ax.scatter(v, [y0 + random.uniform(-0.28, 0.28) for _ in v], s=4, color=color, alpha=0.6,
                   edgecolor="none", zorder=2)
        m = statistics.median(v)
        ax.plot([m, m], [y0 - 0.42, y0 + 0.42], color=INK, linewidth=1.3, zorder=3, solid_capstyle="round")
        meds.append(m)
        zeros.append(100 * sum(x == 0 for x in v) / len(v))
    ax.set_xscale("symlog", linthresh=1)
    ax.xaxis.set_minor_locator(NullLocator())
    top = max(max(v) for v in vals)
    xt = [t for t in (0, 1, 3, 10, 30, 100, 300, 1000, 3000, 10000) if t <= top * 1.2]
    if len(xt) > 5:
        xt = [t for t in xt if t in (0, 1, 10, 100, 1000, 10000)]
    if len(xt) > 5:
        xt = [t for t in xt if t in (0, 1, 100, 10000)]
    ax.set_xticks(xt)
    ax.set_xticklabels([f"{t // 1000}k" if t >= 1000 else str(t) for t in xt])
    ax.set_xlim(-0.15, top * 1.8)
    ax.set_ylim(-0.6, 1.6)
    ax.set_yticks([1, 0])
    ax.set_yticklabels(["Funded", "Unfunded"] if ylabels else [], color=INK)
    ax.grid(axis="y", visible=False)
    letter(ax, s, title, f"median {meds[0]:g} vs {meds[1]:g}\nnone {zeros[0]:.0f}% vs {zeros[1]:.0f}%")
    print(f"   {title:36} median {meds[0]:g} vs {meds[1]:g} | none: {zeros[0]:.0f}% vs {zeros[1]:.0f}%")


def yesno_panel(ax, s, col, title, groups):
    style(ax)
    vals = [[float(g[col]) for g in grp if g[col] != ""] for _, _, grp in groups]
    pct = [100 * sum(v) / len(v) for v in vals]
    ax.bar([0, 1], pct, width=0.55, color=[c for _, c, _ in groups], zorder=2)
    for x, p in enumerate(pct):
        ax.text(x, p + 1, f"{p:.0f}%", ha="center", va="bottom", fontsize=6.5, color=INK)
    ax.set_xticks([0, 1])
    ax.set_xticklabels([lab for lab, _, _ in groups], color=INK)
    ax.set_ylim(0, max(pct) * 1.3 + 4)
    ax.set_ylabel("% of genes", color=INK2)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4, integer=True))
    ax.grid(axis="x", visible=False)
    letter(ax, s, title, f"by 2017\n{pct[0]:.0f}% vs {pct[1]:.0f}%")
    print(f"   {title:36} yes: {pct[0]:.0f}% vs {pct[1]:.0f}%")


def main():
    genes, rows = load()
    groups = [("Funded", FUNDED, [g for g in genes if g["funded_any"] == "1"]),
              ("Unfunded", UNFUNDED, [g for g in genes if g["funded_any"] != "1"])]

    fig = plt.figure(figsize=(7.2, 7.9), facecolor=SURFACE)
    gs = GridSpec(3, 4, figure=fig, height_ratios=[2.4, 1, 1], hspace=0.62, wspace=0.28)
    top = [fig.add_subplot(gs[0, 0:2]), fig.add_subplot(gs[0, 2:4])]
    scatter_panels(top, rows)

    random.seed(11)
    print("\nFigure 1, to the end of 2017: funded vs unfunded")
    # rows 2-3: three count panels and one yes/no panel each; letters run left to right, row by row
    cells = [(1, 0, "c"), (1, 1, "d"), (1, 2, "e"), (2, 0, "g"), (2, 1, "h"), (2, 2, "i")]
    for (r, c, s), (col, title) in zip(cells, COUNTS):
        count_panel(fig.add_subplot(gs[r, c]), s, col, title, groups, c == 0)
    for (r, c, s), (col, title) in zip([(1, 3, "f"), (2, 3, "j")], YESNO):
        yesno_panel(fig.add_subplot(gs[r, c]), s, col, title, groups)

    h = [plt.Line2D([], [], marker="o", linestyle="", markersize=4.5, color=c) for _, c, _ in groups]
    fig.legend(h, [f"{lab} ({len(grp)} genes)" for lab, _, grp in groups], loc="upper left",
               bbox_to_anchor=(0.06, 0.975), frameon=False, ncol=2, labelcolor=INK, handletextpad=0.3)
    notes = "; ".join(f"no {key.capitalize() if key == 'jensen' else 'PubTator'} score: "
                      f"{', '.join(sorted(r['gene'] for r in rows if r[key] is None))}"
                      for key, _ in SCORES_SHOWN if any(r[key] is None for r in rows))
    print("\n" + notes)

    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{NAME}.{ext}", bbox_inches="tight", pad_inches=0.03, facecolor=SURFACE)
    plt.close(fig)
    print(f"Saved: {OUT / NAME}.pdf / .png")


if __name__ == "__main__":
    main()
