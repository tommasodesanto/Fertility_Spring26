"""Figures and table for twins inside the ACS pseudo-panel (2026-12-11).

Reads output/national_acs_comparison/twins_pseudo_panel_20261211/collected/
(estimates/<D>_{twin,single}/national_event_curves.csv, gap/<D>/twin_gap_*.csv)
and writes two PDFs and a markdown table in the same parent folder.
"""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[4]
OUT = ROOT / "output/national_acs_comparison/twins_pseudo_panel_20261211"
COL = OUT / "collected"
OUTC = [("rooms9", "Rooms (cap 9)", 1.0), ("bedrooms5", "Bedrooms (cap 5)", 1.0), ("ownership_lw", "Owner-occupied (pp)", 100.0)]
SAMPLE = {"A": "all women", "B": "householder, spouse or partner"}


def curves_fig(d):
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6))
    for ax, (o, lab, sc) in zip(axes, OUTC):
        for g, col, lg, off in [("single", "#1f4e79", "First birth: one baby", -0.08), ("twin", "#c0504d", "First birth: twins", 0.08)]:
            c = pd.read_csv(COL / "estimates" / f"{d}_{g}" / "national_event_curves.csv")
            c = c[(c.outcome == o) & (c.specification == "full")].sort_values("event_time")
            ax.errorbar(c.event_time + off, c.estimate * sc, yerr=1.96 * c["std.error"] * sc, fmt="o-", ms=3, lw=1.2, capsize=0, color=col, label=lg)
        ax.axhline(0, color="grey", lw=0.6); ax.axvline(-0.5, color="grey", lw=0.6, ls=":")
        ax.set_title(lab, fontsize=10); ax.set_xlabel("Years relative to first birth"); ax.set_xticks(range(-5, 11))
    axes[0].legend(frameon=False, fontsize=8)
    fig.suptitle(f"ACS pseudo-panel event study by twin vs one-baby first birth, {SAMPLE[d]} (2005-19, women; ref. -2; 95% CI)", fontsize=9)
    fig.tight_layout(); fig.savefig(OUT / f"twins_pseudo_panel_curves_{d}.pdf"); plt.close(fig)


def gap_fig():
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6))
    for ax, (o, lab, sc) in zip(axes, OUTC):
        for d, col, off in [("A", "#1f4e79", -0.08), ("B", "#7f7f7f", 0.08)]:
            c = pd.read_csv(COL / "gap" / d / "twin_gap_curves.csv")
            c = c[c.outcome == o].sort_values("event_time")
            ax.errorbar(c.event_time + off, c.gap * sc, yerr=1.96 * c.se * sc, fmt="o-", ms=3, lw=1.2, capsize=0, color=col, label=SAMPLE[d])
        ax.axhline(0, color="grey", lw=0.6); ax.axvline(-0.5, color="grey", lw=0.6, ls=":")
        ax.set_title(lab, fontsize=10); ax.set_xlabel("Years relative to first birth"); ax.set_xticks(range(-5, 11))
    axes[0].legend(frameon=False, fontsize=8)
    fig.suptitle("Twins minus one-baby first births, ACS pseudo-panel (gap relative to -2; 95% CI, household-clustered)", fontsize=9)
    fig.tight_layout(); fig.savefig(OUT / "twins_pseudo_panel_gap.pdf"); plt.close(fig)


def table():
    rows = []
    for d in ["A", "B"]:
        g = pd.read_csv(COL / "gap" / d / "twin_gap_contrast.csv").set_index("outcome")
        for o, lab, sc in OUTC:
            t = pd.read_csv(COL / "estimates" / f"{d}_twin" / "national_contrasts.csv")
            s = pd.read_csv(COL / "estimates" / f"{d}_single" / "national_contrasts.csv")
            f = lambda x: x[(x.outcome == o) & (x.specification == "full")].iloc[0]
            rows.append({"sample": SAMPLE[d], "outcome": lab,
                         "one baby: +3 minus -1": f"{f(s).estimate*sc:.2f} ({f(s)['std.error']*sc:.2f})",
                         "twins: +3 minus -1": f"{f(t).estimate*sc:.2f} ({f(t)['std.error']*sc:.2f})",
                         "gap, twins minus one baby": f"{g.loc[o].gap*sc:.2f} ({g.loc[o].se*sc:.2f})"})
    t = pd.DataFrame(rows)
    (OUT / "twins_pseudo_panel_table.md").write_text(t.to_markdown(index=False) + "\n")
    t.to_csv(OUT / "twins_pseudo_panel_table.csv", index=False)
    print(t.to_markdown(index=False))


if __name__ == "__main__":
    for d in ["A", "B"]:
        curves_fig(d)
    gap_fig(); table()
