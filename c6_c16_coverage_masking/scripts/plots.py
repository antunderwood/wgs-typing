"""C6 + C16 figures from analyse.py output (kind uf, assembly arm, same-cluster pairs).

Usage: python3 -I plots.py RES_DIR OUT_DIR

fig_shift.png: per species, d_L / d_nat against n_L / n_nat for every same-level pair with d_nat > 0
               at every level, coloured by native d bin. The diagonal is "d falls in proportion to n"
               (constant SNP density); points above it gained differences, points below lost more
               differences than shared sites.
fig_n_by_level.png: median n_L / n_nat by level and species (how much of the comparison survives).
"""
import csv, os, statistics, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SPECIES = [("tb", "M. tuberculosis"), ("kleb", "K. pneumoniae"), ("ecoli", "E. coli"),
           ("saur", "S. aureus"), ("pneu", "S. pneumoniae"), ("campy", "C. jejuni"), ("salm", "Salmonella")]
BINS = [((1, 2), "native d 1 to 2", "#84b9f3"), ((3, 10), "native d 3 to 10", "#257de0"),
        ((11, 10**9), "native d over 10", "#0f4a96")]
CAT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]
TXT2 = "#6b6b6b"


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#c8c8c8")
    ax.tick_params(colors=TXT2, labelsize=8)
    ax.grid(color="#ececec", lw=0.6); ax.set_axisbelow(True)


def main(res, out):
    os.makedirs(out, exist_ok=True)
    rows = [r for r in csv.DictReader(open(f"{res}/pairs.tsv"), delimiter="\t")
            if r["kind"] == "uf" and r["arm"] == "asm" and r["same_cluster"] == "1" and r["d_L"] != "NA"]
    fig, axes = plt.subplots(2, 4, figsize=(13, 6.6), sharex=True, sharey=True)
    for ax, (sp, name) in zip(axes.flat, SPECIES):
        style(ax); ax.plot([0, 1.05], [0, 1.05], color="#9c9c9c", lw=1, ls="--", zorder=1)
        ax.axhline(1, color="#d8d8d8", lw=0.8, zorder=1)
        k = 0
        for (lo, hi), lab, col in BINS:
            pts = [(int(r["n_L"]) / int(r["n_nat"]), int(r["d_L"]) / int(r["d_nat"])) for r in rows
                   if r["species"] == sp and lo <= int(r["d_nat"]) <= hi]
            k += len(pts)
            if pts:
                x, y = zip(*pts)
                ax.scatter(x, [min(v, 2.95) for v in y], s=16, color=col, edgecolor="white", lw=0.5,
                           label=lab, zorder=2)
        ax.set_title(f"{name} ({k} pair-levels)", fontsize=9, color="#222222", loc="left")
        ax.set_xlim(0, 1.05); ax.set_ylim(0, 3)
    axes.flat[-1].axis("off")
    h, l = axes.flat[0].get_legend_handles_labels()
    axes.flat[-1].legend(h, l, loc="center", frameon=False, fontsize=9, title="Pair's distance at native coverage",
                         title_fontsize=9)
    axes.flat[-1].text(0.5, 0.15, "Dashed line: d falls in proportion to n.\nValues above 3 drawn at 3.",
                       ha="center", fontsize=8, color=TXT2, transform=axes.flat[-1].transAxes)
    fig.supxlabel("Shared sites kept, n at level / n at native", fontsize=10, color="#222222")
    fig.supylabel("Distance kept, d at level / d at native", fontsize=10, color="#222222")
    fig.suptitle("Downsampling to 50, 30, 20, 15 and 10-fold: d against n, same-cluster pairs with native d above 0",
                 fontsize=11, x=0.01, ha="left")
    fig.tight_layout(); fig.savefig(f"{out}/fig_shift.png", dpi=200); plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.5, 4.2)); style(ax)
    levels = [50, 30, 20, 15, 10]
    for (sp, name), col in zip(SPECIES, CAT):
        ys = []
        for L in levels:
            v = [int(r["n_L"]) / int(r["n_nat"]) for r in rows if r["species"] == sp and r["level"] == str(L)]
            ys.append(statistics.median(v) if v else float("nan"))
        ax.plot(levels, ys, color=col, lw=2, marker="o", ms=5, label=name)
    ax.invert_xaxis(); ax.set_xticks(levels); ax.set_ylim(0, 1.02)
    ax.set_xlabel("Coverage after downsampling (fold)", fontsize=9, color="#222222")
    ax.set_ylabel("Median n at level / n at native", fontsize=9, color="#222222")
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    ax.set_title("Shared sites surviving the read mask as coverage falls", fontsize=10, loc="left")
    fig.tight_layout(); fig.savefig(f"{out}/fig_n_by_level.png", dpi=200); plt.close(fig)


if __name__ == "__main__":
    main(*sys.argv[1:3])
