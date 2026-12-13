"""Paper-style figures for the twins-in-pseudo-panel appendix draft (2026-12-13).

Reads output/national_acs_comparison/twins_pseudo_panel_20261211/collected/fs/
and writes two PDFs to the directory given as the first argument.
"""
import sys
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[4]
FS = ROOT / "output/national_acs_comparison/twins_pseudo_panel_20261211/collected/fs"
OUT = Path(sys.argv[1])
plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "savefig.bbox": "tight", "savefig.pad_inches": 0.03})


def gap(d, b, o):
    c = pd.read_csv(FS / f"{d}_{b}" / "rf_curves.csv")
    return c[c.outcome == o].sort_values("event_time")


def panel(ax, c, color, off, label, sc=1.0):
    ax.errorbar(c.event_time + off, c.gap * sc, yerr=1.96 * c.se * sc, fmt="o-", ms=3, lw=1.1, capsize=0, color=color, label=label)
    ax.axhline(0, color="k", lw=0.5); ax.axvline(-0.5, color="grey", lw=0.5, ls=":")
    ax.set_xticks([-5, -2, 0, 3, 5, 10]); ax.set_xlabel("Years relative to first birth")


fig, axes = plt.subplots(1, 3, figsize=(10, 2.9))
for d, col, off, lab in [("B", "#1866b4", -0.08, "Householder, spouse or partner"), ("A", "0.55", 0.08, "All women")]:
    panel(axes[0], gap(d, "all", "n_kids"), col, off, lab)
    panel(axes[1], gap(d, "all", "rooms9"), col, off, lab)
    panel(axes[2], gap(d, "all", "ownership_lw"), col, off, lab, sc=100)
axes[0].set_title("Children living with the mother"); axes[1].set_title("Rooms"); axes[2].set_title("Owner-occupied (pp)")
axes[0].legend(frameon=False, loc="center right", bbox_to_anchor=(1.0, 0.33), fontsize=8)
fig.tight_layout(); fig.savefig(OUT / "twins_pseudo_panel_children_rooms_ownership.pdf"); plt.close(fig)

fig, ax = plt.subplots(1, 1, figsize=(4.6, 2.9))
for b, col, off, lab in [("25_29", "#9dc3e6", -0.12, "25-29"), ("30_34", "#2e75b6", 0.0, "30-34"), ("35_45", "#1f3864", 0.12, "35-45")]:
    panel(ax, gap("B", b, "rooms9"), col, off, f"First birth at {lab}")
ax.set_title("Rooms, by age at first birth"); ax.legend(frameon=False, fontsize=8, loc="upper left")
fig.tight_layout(); fig.savefig(OUT / "twins_pseudo_panel_rooms_by_age.pdf"); plt.close(fig)
print("figures written to", OUT)
