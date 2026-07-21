#!/usr/bin/env python3
"""Fig. S2: (a) nifH copy-number histogram, (b) mean nifH copies by phylum.
Panel (b) shows only phyla with N >= MIN_N genomes (smaller phyla, all mean 1.00,
are omitted for reliability); error bars are the 95% CI of the mean."""
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np

MIN_N = 5

df = pd.read_csv("results/nifh_per_genome.csv")
by_phylum_all = pd.read_csv("results/by_phylum.csv")
# 95% confidence interval of the mean (mean +/- 1.96 * SE); SE = SD / sqrt(N).
# Preferred over +/- SD here because the per-genome copy count is right-skewed and floored at 1,
# so a symmetric SD whisker would extend below the biological minimum of 1.
by_phylum_all["se"] = by_phylum_all["std"] / np.sqrt(by_phylum_all["count"])
by_phylum_all["ci95"] = 1.96 * by_phylum_all["se"]
by_phylum = by_phylum_all[by_phylum_all["count"] >= MIN_N].sort_values("mean", ascending=True)
n_omitted_phyla = (by_phylum_all["count"] < MIN_N).sum()
n_omitted_genomes = int(by_phylum_all.loc[by_phylum_all["count"] < MIN_N, "count"].sum())

ACCENT = "#A6472B"     # iron-rust -- nifH / [4Fe-4S] chemistry
ACCENT2 = "#1E6F68"    # cyanobacterial teal -- outlier highlight
INK = "#1B211D"
MUTED = "#5C665F"
LINE = "#D9DAD1"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "text.color": INK, "axes.edgecolor": LINE, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.linewidth": 1.0,
    "svg.fonttype": "none", "pdf.fonttype": 42,
})

fig = plt.figure(figsize=(13.5, 5.2), dpi=300)
gs = fig.add_gridspec(1, 2, width_ratios=[1.05, 1], wspace=0.38)
ax_a = fig.add_subplot(gs[0, 0])
ax_b = fig.add_subplot(gs[0, 1])

# ---------------- Panel A: nifH histogram ----------------
vals = df["nifH_only"].dropna()
n_a = len(vals)
bins = range(0, int(vals.max()) + 2)
counts, _, _ = ax_a.hist(vals, bins=bins, align="left", color=ACCENT, rwidth=0.72,
                         zorder=3, edgecolor=INK, linewidth=0.7)
ymax = counts.max()
ax_a.set_ylim(0, ymax * 1.30)
ax_a.set_title("nifH copies per genome", fontsize=15, color=INK, pad=12, loc="left", fontweight="bold")
ax_a.set_xlabel("nifH copies per genome", fontsize=13)
ax_a.set_ylabel("N genomes", fontsize=13)
ax_a.set_xticks(list(bins)[:-1])
ax_a.spines[["top", "right"]].set_visible(False)
ax_a.grid(axis="y", color=LINE, linewidth=0.8, zorder=0)
ax_a.set_axisbelow(True)
ax_a.yaxis.set_major_formatter(mticker.StrMethodFormatter("{x:,.0f}"))
ax_a.tick_params(labelsize=12)
for i, c in enumerate(counts):
    if c > 0:
        ax_a.text(i, c + ymax * 0.03, f"{int(c):,}", ha="center", va="bottom",
                  fontsize=11, color=MUTED, zorder=5)
mean_v = vals.mean()
ax_a.axvline(mean_v, color=INK, linestyle=(0, (3, 2)), linewidth=1.3, ymin=0, ymax=0.80, zorder=4)
ax_a.text(mean_v + 0.18, ymax * 1.15, f"mean = {mean_v:.2f}", fontsize=12, color=INK, zorder=6,
          va="center", bbox=dict(facecolor="white", edgecolor="none", pad=2.4, alpha=0.92))
ax_a.text(0.985, 0.965, f"N = {n_a:,}", transform=ax_a.transAxes, ha="right", va="top",
          fontsize=11.5, color=MUTED, style="italic")
ax_a.text(-0.16, 1.055, "a", transform=ax_a.transAxes, fontsize=18, fontweight="bold", color=INK)

# ---------------- Panel B: mean nifH copies by phylum (N >= MIN_N) ----------------
y = np.arange(len(by_phylum))
colors = [ACCENT2 if p == "Cyanobacteriota" else ACCENT for p in by_phylum["phylum"]]
alphas = [1.0 if p == "Cyanobacteriota" else 0.78 for p in by_phylum["phylum"]]

ax_b.axvline(1.0, color=MUTED, linestyle=(0, (2, 2)), linewidth=1.2, zorder=1)
bars = ax_b.barh(y, by_phylum["mean"], xerr=by_phylum["ci95"], color=colors,
                 edgecolor=INK, linewidth=0.7,
                 error_kw=dict(ecolor=INK, elinewidth=1.1, capsize=3, capthick=1.1, zorder=4),
                 zorder=3, height=0.62)
for patch, a in zip(bars, alphas):
    patch.set_alpha(a)

ax_b.set_yticks(y)
ax_b.set_yticklabels(list(by_phylum["phylum"]), fontsize=12.5)
for tick, p in zip(ax_b.get_yticklabels(), by_phylum["phylum"]):
    if p == "Cyanobacteriota":
        tick.set_fontweight("bold")
        tick.set_color(ACCENT2)

xmax_data = (by_phylum["mean"] + by_phylum["ci95"]).max()
ax_b.set_xlim(0, xmax_data * 1.42)
ax_b.set_ylim(-0.7, len(by_phylum) - 0.3)
for yi, (mval, cival, nval) in enumerate(zip(by_phylum["mean"], by_phylum["ci95"], by_phylum["count"])):
    ax_b.text(mval + cival + xmax_data * 0.045, yi, f"N = {int(nval):,}",
              va="center", ha="left", fontsize=10.5, color=MUTED, style="italic")

ax_b.set_xticks([0.0, 0.5, 1.0, 1.5, 2.0])
ax_b.set_xticklabels(["0.0", "0.5", "1.0\n(expected)", "1.5", "2.0"])
ax_b.set_xlabel("mean nifH copies per genome", fontsize=13, labelpad=10)
ax_b.set_title("Mean nifH copy number by phylum", fontsize=15, color=INK, pad=12,
               loc="left", fontweight="bold")
ax_b.spines[["top", "right"]].set_visible(False)
ax_b.grid(axis="x", color=LINE, linewidth=0.8, zorder=0)
ax_b.set_axisbelow(True)
ax_b.tick_params(labelsize=12)
ax_b.get_xticklabels()[2].set_color(MUTED)
ax_b.get_xticklabels()[2].set_style("italic")
ax_b.get_xticklabels()[2].set_fontsize(10.5)
ax_b.text(-0.16, 1.055, "b", transform=ax_b.transAxes, fontsize=18, fontweight="bold", color=INK)

fig.subplots_adjust(left=0.06, right=0.98, top=0.86, bottom=0.18, wspace=0.55)
for ext in ("png", "svg", "pdf"):
    fig.savefig(f"results/figures/fig_s2.{ext}", dpi=300, facecolor="white", bbox_inches="tight")
print(f"saved fig_s2 (panel b: {len(by_phylum)} phyla with N>={MIN_N}; "
      f"omitted {n_omitted_phyla} phyla / {n_omitted_genomes} genomes, all mean 1.00)")
