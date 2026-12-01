#!/usr/bin/env python3
"""Figures 3 and 4: what changed after the 2018 announcement, gene by gene, and when.

Run from the dark_proteins folder, after script 14:
    python3 scripts/14b_fig34_change.py

Both figures are sized for a full page width in LaTeX (7.2 in wide; use \\includegraphics[width=\\textwidth]).
Funded = an IDG R03 in any round (2018-2022); unfunded = the rest of the 2018 list.
Titles and explanations go in the LaTeX caption, not in the image.

Figure 3  one dot per gene on the 2018 list
    a-i  x = yearly average before (2013-2017), y = yearly average after (2019 to the measure's last year);
         both axes log(value + c) so 0 can be shown; dashed diagonal = same pace as before;
         dots are spread very slightly so identical values stay visible.
         Under each title: % of genes that rose (funded vs unfunded), the Benjamini-Hochberg adjusted p
         for funded vs unfunded (script 14), and Spearman's rho between before and after (all genes).
    j    milestones: among genes without one by the end of 2017, % whose first came from 2018 on
Figure 4  each gene against its own past: year 0 = first R03 fiscal year; y = the gene's value that year
          minus its own average over the 5 years before. Funded line = average over funded genes;
          unfunded line = unfunded genes of the same family over the same calendar years. Bands = 95%
          range from resampling genes (script 14).

Inputs  data/processed/analysis/gene_change.tsv, gene_change_tests.tsv, gene_event_time.tsv   (script 14)
Outputs (results/figures/)
    fig3_change.pdf / .png    fig4_timing.pdf / .png   (PDF vector for LaTeX; PNG 600 dpi to view)
"""
import csv
import math
import random
from pathlib import Path

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec
except ImportError:
    raise SystemExit("matplotlib is needed: pip install matplotlib")

IN = Path("data/processed/analysis/gene_change.tsv")
TESTS = Path("data/processed/analysis/gene_change_tests.tsv")
EVENT = Path("data/processed/analysis/gene_event_time.tsv")
OUT = Path("results/figures")
FUNDED, UNFUNDED = "#008300", "#d55181"
INK, INK2, GRID, SURFACE = "#1f1f1e", "#5f5e5a", "#e6e5e0", "#ffffff"
# measure, title, offset c for log(value + c) (as script 14), after-window label
MEASURES = [("jensen", "Jensen score", 0.1, "2019-2025"),
            ("pubtator", "PubTator score", 0.1, "2019-2021"),
            ("r01", "New R01s", 0.05, "FY2019-2026"),
            ("papers", "Focused papers", 0.2, "2019-2025"),
            ("grants", "New NIH grants", 0.05, "FY2019-2026"),
            ("partners", "New partners", 0.05, "2019-2023"),
            ("go", "New GO terms", 0.05, "2019-2024"),
            ("compounds", "New compounds", 0.2, "2019-2024"),
            ("structures", "New PDB structures", 0.05, "2019-2026")]
MILESTONES = [("first_r01", "R01"), ("first_structure", "Structure"), ("first_potent", "Potent\ncompound"),
              ("first_partner", "Interaction\npartner"), ("first_go", "GO term"), ("first_disease", "Disease\nlink")]
TICKS = [0, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000]

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7, "axes.titlesize": 7.5, "axes.labelsize": 6.8,
    "xtick.labelsize": 6.3, "ytick.labelsize": 6.3, "legend.fontsize": 7,
    "pdf.fonttype": 42, "ps.fonttype": 42,              # embed fonts as TrueType (journals ask for this)
    "axes.linewidth": 0.6, "savefig.dpi": 600,
})


def read_tsv(path):
    if not path.is_file():
        raise SystemExit(f"Missing {path}; run scripts/14_what_changed.py first")
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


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
        t = ax.text(0, 1.015, sub, transform=ax.transAxes, fontsize=6, color=INK2, va="bottom")
        t.set_in_layout(False)


def spearman(x, y):
    """Spearman's rho with average ranks for ties."""
    def ranks(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(v):
            j = i
            while j + 1 < len(v) and v[order[j + 1]] == v[order[i]]:
                j += 1
            for k in range(i, j + 1):
                r[order[k]] = (i + j) / 2
            i = j + 1
        return r
    rx, ry = ranks(x), ranks(y)
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    sxy = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    return sxy / math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))


def padj_lookup():
    out = {}
    for t in read_tsv(TESTS):
        if t["comparison"] == "funded vs never":
            out[t["measure"]] = float(t["p_adj"])
    return out


def scatter_panel(ax, s, rows, m, title, c, window, padj, first_col):
    style(ax)
    f = lambda v: math.log10(v + c)
    pts = [r for r in rows if r[f"{m}_before"] != "" and r[f"{m}_after"] != ""]
    top = max(max(float(r[f"{m}_before"]), float(r[f"{m}_after"])) for r in pts)
    lo, hi = f(0) - 0.1, f(top) + 0.12
    ax.plot([f(0), f(top)], [f(0), f(top)], color=INK2, linewidth=0.7, linestyle=(0, (3, 2)), zorder=1)
    for flag, color in (("0", UNFUNDED), ("1", FUNDED)):          # unfunded first, funded on top
        g = [r for r in pts if r["funded_any"] == flag]
        xs = [f(float(r[f"{m}_before"])) + random.uniform(-0.025, 0.025) for r in g]
        ys = [f(float(r[f"{m}_after"])) + random.uniform(-0.025, 0.025) for r in g]
        ax.scatter(xs, ys, s=4, color=color, alpha=0.6, edgecolor="none", zorder=2)
    ticks = [t for t in TICKS if t <= top * 1.3]
    if len(ticks) > 5:
        ticks = [t for t in ticks if t in (0, 0.1, 1, 10, 100, 1000)]
    kept = []                                  # drop ticks too close to the previous one (e.g. 0 and 0.1)
    for t in ticks:
        if not kept or f(t) - f(kept[-1]) >= 0.45:
            kept.append(t)
    lab = [f"{t / 1000:g}k" if t >= 1000 else f"{t:g}" for t in kept]
    ax.set_xticks([f(t) for t in kept])
    ax.set_xticklabels(lab)
    ax.set_yticks([f(t) for t in kept])
    ax.set_yticklabels(lab)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ax.set_xlabel("Before (2013-2017)", color=INK2)
    ax.set_ylabel(f"After ({window})", color=INK2)
    rose = lambda flag: 100 * sum(float(r[f"{m}_change"]) > 0 for r in pts if r["funded_any"] == flag) / \
        sum(r["funded_any"] == flag for r in pts)
    rho = spearman([float(r[f"{m}_before"]) for r in pts], [float(r[f"{m}_after"]) for r in pts])
    letter(ax, s, title, f"rose {rose('1'):.0f}% vs {rose('0'):.0f}%\n"
                         f"adj. p {padj[m]:.2f}, ρ = {rho:.2f}")
    print(f"   {m:11} rose {rose('1'):.0f}% vs {rose('0'):.0f}% | adj. p {padj[m]:.2f} | rho {rho:.3f} (n={len(pts)})")


def milestone_panel(ax, s, rows):
    style(ax)
    ax.grid(axis="x", visible=False)
    x = list(range(len(MILESTONES)))
    wdt = 0.38
    print("\n   Milestones (genes without one by 2017):")
    for k, (flag, color, lab) in enumerate((("1", FUNDED, "funded"), ("0", UNFUNDED, "unfunded"))):
        vals = []
        for m, _ in MILESTONES:
            g = [r for r in rows if r["funded_any"] == flag and r[m] != ""]   # "" = had one by 2017
            vals.append((100 * sum(r[m] == "1" for r in g) / len(g), sum(r[m] == "1" for r in g), len(g)))
        xs = [i + (k - 0.5) * wdt for i in x]
        ax.bar(xs, [v for v, _, _ in vals], width=wdt, color=color, edgecolor=SURFACE, linewidth=0.6, zorder=2)
        for xx, (v, _, _) in zip(xs, vals):
            ax.text(xx, v + 1, f"{v:.0f}%", ha="center", va="bottom", fontsize=6, color=INK)
        print(f"      {lab:9} " + "  ".join(f"{n.split()[0]}: {a}/{b} ({v:.0f}%)"
                                            for (n, _), (v, a, b) in zip(MILESTONES, vals)))
    ax.set_xticks(x)
    ax.set_xticklabels([lab for _, lab in MILESTONES], color=INK)
    ax.set_ylim(0, 45)
    ax.set_yticks([0, 10, 20, 30, 40])
    ax.set_yticklabels(["0", "10", "20", "30", "40%"])
    ax.set_ylabel("% of genes", color=INK2)
    letter(ax, s, "First ever, from 2018 on", "among genes without one by the end of 2017")


def save(fig, name):
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", bbox_inches="tight", pad_inches=0.03, facecolor=SURFACE)
    plt.close(fig)
    print(f"Saved: {OUT / name}.pdf / .png")


def figure3(rows):
    padj = padj_lookup()
    random.seed(5)
    nf = sum(r["funded_any"] == "1" for r in rows)
    print("\nFigure 3")
    fig = plt.figure(figsize=(7.2, 6.6), facecolor=SURFACE)
    gs = GridSpec(3, 4, figure=fig, hspace=0.62, wspace=0.6)
    cells = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 0), (1, 1), (1, 2), (1, 3), (2, 0)]
    for (r, c), (m, title, off, w), s in zip(cells, MEASURES, "abcdefghi"):
        scatter_panel(fig.add_subplot(gs[r, c]), s, rows, m, title, off, w, padj, c == 0)
    milestone_panel(fig.add_subplot(gs[2, 1:]), "j", rows)
    fig.axes[-1].set_position(fig.axes[-1].get_position().translated(0.03, 0).expanded(0.96, 1))
    h = [plt.Line2D([], [], marker="o", linestyle="", markersize=4, color=c) for c in (FUNDED, UNFUNDED)] + \
        [plt.Line2D([], [], color=INK2, linewidth=0.8, linestyle=(0, (3, 2)))]
    fig.legend(h, [f"Funded ({nf} genes)", f"Unfunded ({len(rows) - nf} genes)", "Same pace as before"],
               loc="lower left", bbox_to_anchor=(0.06, 0.94), frameon=False, ncol=3, labelcolor=INK,
               handletextpad=0.3, columnspacing=1.2)
    save(fig, "fig3_change")


def figure4():
    ev = read_tsv(EVENT)
    panels = [("jensen", "Jensen score"), ("pubtator", "PubTator score (to 2021)"), ("r01", "New R01s"),
              ("papers", "Focused papers"), ("grants", "New NIH grants"), ("partners", "New interaction partners"),
              ("go", "New GO terms"), ("compounds", "New compounds tested"), ("structures", "New PDB structures")]
    fig, axes = plt.subplots(3, 3, figsize=(7.2, 6.4), facecolor=SURFACE)
    for ax, (m, title), s in zip(axes.flat, panels, "abcdefghi"):
        style(ax)
        e = [r for r in ev if r["measure"] == m]
        k = [int(r["k"]) for r in e]
        ax.axhline(0, color=INK2, linewidth=0.7, zorder=1)
        nv = [r for r in e if r.get("never_mean_change", "") != ""]
        if nv:
            kn = [int(r["k"]) for r in nv]
            ax.fill_between(kn, [float(r["never_lo95"]) for r in nv], [float(r["never_hi95"]) for r in nv],
                            color=UNFUNDED, alpha=0.13, linewidth=0, zorder=2)
            ax.plot(kn, [float(r["never_mean_change"]) for r in nv], color=UNFUNDED, linewidth=1.2, marker="o",
                    markersize=2.2, zorder=3, label="Unfunded, same family and years")
        ax.fill_between(k, [float(r["lo95"]) for r in e], [float(r["hi95"]) for r in e], color=FUNDED,
                        alpha=0.15, linewidth=0, zorder=2)
        ax.plot(k, [float(r["mean_change"]) for r in e], color=FUNDED, linewidth=1.3, marker="o",
                markersize=2.4, zorder=4, label="Funded")
        ax.set_xlim(-0.15, 5.15)
        ax.set_xticks(range(0, 6))
        ax.set_xticklabels(["0"] + [f"+{x}" for x in range(1, 6)])
        letter(ax, s, title, f"before funding {float(e[0]['mean_baseline']):.2g} a year (= 0)")
    for ax in axes[2]:
        ax.set_xlabel("Years from the start of funding", color=INK)
    for ax in axes[:, 0]:
        ax.set_ylabel("Change from own\npre-funding average", color=INK2)
    h, lab = axes.flat[0].get_legend_handles_labels()
    fig.legend(h[::-1], lab[::-1], loc="lower left", bbox_to_anchor=(0.06, 0.99), frameon=False,
               ncol=2, labelcolor=INK, handletextpad=0.4, columnspacing=1.4)
    fig.tight_layout(h_pad=1.6, w_pad=1.4)
    save(fig, "fig4_timing")


def main():
    rows = read_tsv(IN)
    figure3(rows)
    if EVENT.is_file():
        figure4()
    else:
        print(f"No {EVENT}: rerun script 14 for Figure 4")


if __name__ == "__main__":
    main()
