#!/usr/bin/env python3
"""Figure 6: R03 outcomes and what happened to the gene afterwards.

Run from the dark_proteins folder, after script 17:
    python3 scripts/17b_fig6_outcomes.py

Sized for a full page width in LaTeX (7.2 in wide; use \\includegraphics[width=\\textwidth]).
Titles and explanations go in the LaTeX caption, not in the image.

a-i (one per measure)  did genes whose R03 reported a positive gene-specific finding grow faster?
    One dot per funded gene on the 2018 list (98), two rows: finding reported / no finding reported.
    x = the gene's yearly pace after 2018 against the pace expected for a gene with the same pace before,
        family and first funding round (script 17's regression without the finding; R03-tied items taken out).
        1x = as expected; 2x = twice the expected pace; log scale.
    Dark line = row average on the log scale (geometric mean), the quantity the regression compares.
    Under each title: finding vs no finding, adjusted (% difference, 95% range, Benjamini-Hochberg adjusted p).
    Vertical stripes in count measures (R01s, partners, GO, structures) are genes with the same counts
    before and after (often 0), which get the same expected value.
j   does the kind of finding show up later? Observed genes with any new item (dark) vs expected (grey)
    if the finding made no difference (same family, same starting study level, same calendar years; script 17).
    Under each pair: exact Poisson-binomial p and Benjamini-Hochberg adjusted p across the four checks.
    Genes with items tied directly to their R03 are named.

Inputs (data/processed/analysis, from script 17)
    outcome_vs_change_genes.tsv, outcome_vs_change_tests.tsv, outcome_matching.tsv, outcome_matching_tests.tsv
Outputs (results/figures/)
    fig6_outcomes.pdf   vector, for LaTeX/Overleaf
    fig6_outcomes.png   600 dpi, to view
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
    from matplotlib.ticker import NullLocator
    from matplotlib.transforms import offset_copy
except ImportError:
    raise SystemExit("matplotlib is needed: pip install matplotlib")

A = Path("data/processed/analysis")
OUT = Path("results/figures")
NAME = "fig6_outcomes"
FOUND, NONE = "#7a5195", "#a8a8a8"          # purple, light grey (checked: distinct in normal and colour-blind vision)
OBS, EXP = "#2b2b2a", "#bdbcb6"             # observed, expected
INK, INK2, GRID, SURFACE = "#1f1f1e", "#5f5e5a", "#e6e5e0", "#ffffff"
MEASURES = [("jensen", "Jensen score"), ("pubtator", "PubTator score"), ("r01", "New R01s"),
            ("papers", "Focused papers"), ("grants", "New NIH grants"), ("partners", "New interaction partners"),
            ("go", "New GO terms"), ("compounds", "New compounds tested"), ("structures", "New PDB structures")]
CHECKS = {"structure": "Structure\n→ new PDB entry", "new ligand": "New ligand\n→ new compound",
          "binding partners": "Binding partners\n→ new partner",
          "role / mechanism / location": "Role, mechanism, location\n→ new GO term"}
XT = [(-1.0, "1/10×"), (math.log10(0.25), "1/4×"), (math.log10(0.5), "1/2×"),
      (0.0, "1×"), (math.log10(2), "2×"), (math.log10(4), "4×"), (1.0, "10×")]
XT_SHOWN = {-1.0, 0.0, 1.0}                  # labelled ticks; 1/2x and 2x get unlabelled grid lines

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7, "axes.titlesize": 7.5, "axes.labelsize": 7,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 7,
    "pdf.fonttype": 42, "ps.fonttype": 42,              # embed fonts as TrueType (journals ask for this)
    "axes.linewidth": 0.6, "savefig.dpi": 600,
})


def read_tsv(path):
    if not path.is_file():
        raise SystemExit(f"Missing {path} (run script 17 first)")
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


def under_title(ax, text):
    t = ax.text(0, 1, text, transform=offset_copy(ax.transAxes, fig=ax.figure, y=3, units="points"),
                fontsize=6, color=INK2, va="bottom")
    t.set_in_layout(False)


def fmt_p(v):
    v = float(v)
    return "< 0.001" if v < 0.001 else f"{v:.3f}" if v < 0.01 else f"{v:.2f}"


def bh(ps):
    """Benjamini-Hochberg adjusted p-values, in the input order."""
    m = len(ps)
    order = sorted(range(m), key=lambda i: ps[i])
    adj, prev = [0.0] * m, 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        prev = min(prev, ps[i] * m / rank)
        adj[i] = prev
    return adj


def main():
    genes = read_tsv(A / "outcome_vs_change_genes.tsv")
    tests = {t["measure"]: t for t in read_tsv(A / "outcome_vs_change_tests.tsv")}
    mtests = read_tsv(A / "outcome_matching_tests.tsv")
    mrows = read_tsv(A / "outcome_matching.tsv")
    yes = [g for g in genes if g["found_something"] == "yes"]
    no = [g for g in genes if g["found_something"] != "yes"]

    fig = plt.figure(figsize=(7.2, 7.4), facecolor=SURFACE)
    gs = fig.add_gridspec(4, 3, height_ratios=[1, 1, 1, 1.5], hspace=0.78, wspace=0.12)

    # ------------------------------------------------------------ a-i
    allv = [float(g[f"{m}_vs_expected"]) for g in genes for m, _ in MEASURES if g[f"{m}_vs_expected"] != ""]
    lo, hi = min(allv), max(allv)
    xlim = (min(lo, -0.35) - 0.08, max(hi, 0.35) + 0.08)
    random.seed(8)
    print("a-i: average pace vs expected (geometric mean, x), finding reported vs not")
    for k, (m, name) in enumerate(MEASURES):
        ax = fig.add_subplot(gs[k // 3, k % 3])
        style(ax)
        means = []
        for y0, grp, col in ((1, yes, FOUND), (0, no, NONE)):
            v = [float(g[f"{m}_vs_expected"]) for g in grp if g[f"{m}_vs_expected"] != ""]
            ax.scatter(v, [y0 + random.uniform(-0.26, 0.26) for _ in v], s=5, color=col, alpha=0.85,
                       edgecolor="none", zorder=2)
            md = statistics.fmean(v)
            ax.plot([md, md], [y0 - 0.4, y0 + 0.4], color=INK, linewidth=1.3, zorder=3, solid_capstyle="round")
            means.append(10 ** md)
        ax.axvline(0, color=INK2, linewidth=0.6, linestyle=(0, (3, 2)), zorder=1)
        ax.set_xlim(*xlim)
        ticks = [(p, t) for p, t in XT if xlim[0] <= p <= xlim[1] and any(abs(p - q) < 1e-9 for q in XT_SHOWN)]
        ax.set_xticks([p for p, _ in ticks])
        ax.set_xticklabels([t for _, t in ticks])
        ax.set_xticks([math.log10(0.5), math.log10(2)], minor=True)
        ax.grid(which="minor", axis="x", color=GRID, linewidth=0.4, linestyle=(0, (1, 1)))
        ax.tick_params(which="minor", length=0)
        ax.set_ylim(-0.6, 1.6)
        ax.set_yticks([1, 0])
        if k % 3 == 0:
            ax.set_yticklabels([f"Finding ({len(yes)})", f"No finding ({len(no)})"], color=INK)
        else:
            ax.tick_params(labelleft=False)
        ax.grid(axis="y", visible=False)
        if k // 3 == 2:
            ax.set_xlabel("Yearly pace after 2018 vs expected", color=INK2)
        ax.set_title(f"{'abcdefghi'[k]}  {name}", loc="left", color=INK, fontweight="bold", pad=12)
        t = tests.get(m)
        if t:
            under_title(ax, f"{float(t['yes_vs_expected_pct']):+.0f}% ({float(t['lo95']):+.0f} to "
                            f"{float(t['hi95']):+.0f}), adj. p {fmt_p(t['p_adj'])}")
        print(f"   {name:26} average {means[0]:.2f}x vs {means[1]:.2f}x"
              + (f" | {float(t['yes_vs_expected_pct']):+.1f}%, adj. p {t['p_adj']}" if t else ""))

    # ------------------------------------------------------------ j
    ax = fig.add_subplot(gs[3, :])
    style(ax)
    order = [c for c in CHECKS if any(t["finding"] == c for t in mtests)]
    rows = [next(t for t in mtests if t["finding"] == c) for c in order]
    adj = bh([float(t["p_exact_family_level"]) for t in rows])
    w = 0.34
    top = 0
    print("\nj: observed vs expected (family + level)")
    for i, (c, t, pa) in enumerate(zip(order, rows, adj)):
        obs, exp, n = int(t["observed"]), float(t["expected_family_level"]), int(t["n_genes"])
        ax.bar(i - w / 2, obs, width=w, color=OBS, zorder=2)
        ax.bar(i + w / 2, exp, width=w, color=EXP, zorder=2)
        ax.text(i - w / 2, obs + 0.25, f"{obs} of {n}", ha="center", va="bottom", fontsize=6.3, color=INK)
        ax.text(i + w / 2, exp + 0.25, f"{exp:.1f}", ha="center", va="bottom", fontsize=6.3, color=INK2)
        ax.text(i, -0.27, f"p {fmt_p(t['p_exact_family_level'])}, adj. p {fmt_p(pa)}",
                transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6.3, color=INK2)
        tied = sorted({r["gene"] for r in mrows if r["finding"] == c and r["r03_tied"] not in ("", "0")})
        if tied:
            ax.text(i, -0.39, "linked to the R03: " + ", ".join(tied), transform=ax.get_xaxis_transform(),
                    ha="center", va="top", fontsize=6, color=INK)
        top = max(top, obs, exp)
        print(f"   {c:28} observed {obs} of {n}, expected {exp:.1f}, p {t['p_exact_family_level']}, "
              f"adj. p {pa:.3f}" + (f"; linked: {', '.join(tied)}" if tied else ""))
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([CHECKS[c] for c in order], color=INK)
    ax.set_xlim(-0.6, len(order) - 0.4)
    ax.set_ylim(0, top * 1.25 + 1)
    ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=5, integer=True))
    ax.set_ylabel("Genes with any new record", color=INK2)
    ax.grid(axis="x", visible=False)
    ax.set_title("j  Does the kind of finding show up in databases later?", loc="left", color=INK,
                 fontweight="bold", pad=14)
    h = [plt.Rectangle((0, 0), 1, 1, color=c) for c in (OBS, EXP)]
    ax.legend(h, ["Observed", "Expected if the finding made no difference"], loc="lower left",
              bbox_to_anchor=(-0.01, 1), frameon=False, ncol=2, labelcolor=INK, borderaxespad=0.1,
              handletextpad=0.3, handlelength=1.0)

    h = [plt.Line2D([], [], marker="o", linestyle="", markersize=4, color=c) for c in (FOUND, NONE)] + \
        [plt.Line2D([], [], color=INK, linewidth=1.3), plt.Line2D([], [], color=INK2, linewidth=0.6,
                                                                   linestyle=(0, (3, 2)))]
    fig.legend(h, ["Positive gene-specific finding reported", "No positive finding reported", "Group average",
                   "As expected (1×)"], loc="lower left", bbox_to_anchor=(0.03, 0.935), frameon=False, ncol=4,
               labelcolor=INK, handletextpad=0.3, columnspacing=1.0, handlelength=1.3)

    joint = next((t for k_, t in tests.items() if k_.startswith("JOINT")), None)
    if joint:
        print(f"\nJoint test: mean P(finding higher) = {float(joint['p_yes_higher']):.3f}, p = {joint['p']}")
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{NAME}.{ext}", bbox_inches="tight", pad_inches=0.03, facecolor=SURFACE)
    plt.close(fig)
    print(f"Saved: {OUT / NAME}.pdf / .png")


if __name__ == "__main__":
    main()
