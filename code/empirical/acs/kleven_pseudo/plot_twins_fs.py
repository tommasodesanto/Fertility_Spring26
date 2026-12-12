"""Readout for twins inside the ACS pseudo-panel: first stage, per-child ratios, age splits (2026-12-11).

Reads output/national_acs_comparison/twins_pseudo_panel_20261211/collected/fs/<D>_<band>/
and writes two PDFs and one markdown table next to it.
"""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[4]
OUT = ROOT / "output/national_acs_comparison/twins_pseudo_panel_20261211"
FS = OUT / "collected" / "fs"
SAMPLE = {"A": "all women", "B": "householder, spouse or partner"}
BANDS = [("all", "all ages"), ("25_29", "25-29"), ("30_34", "30-34"), ("35_45", "35-45")]


def rd(d, b, f):
    p = FS / f"{d}_{b}" / f
    return pd.read_csv(p) if p.exists() else None


def fig_children_rooms():
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6))
    panels = [("n_kids", "Children living with mother", 1), ("kids2", "Two or more children (pp)", 100), ("rooms9", "Rooms (cap 9)", 1)]
    for ax, (o, lab, sc) in zip(axes, panels):
        for d, col, off in [("A", "#1f4e79", -0.08), ("B", "#7f7f7f", 0.08)]:
            c = rd(d, "all", "rf_curves.csv")
            if c is None:
                continue
            c = c[c.outcome == o].sort_values("event_time")
            ax.errorbar(c.event_time + off, c.gap * sc, yerr=1.96 * c.se * sc, fmt="o-", ms=3, lw=1.2, capsize=0, color=col, label=SAMPLE[d])
        ax.axhline(0, color="grey", lw=0.6); ax.axvline(-0.5, color="grey", lw=0.6, ls=":")
        ax.set_title(lab, fontsize=10); ax.set_xlabel("Years relative to first birth"); ax.set_xticks(range(-5, 11))
    axes[0].legend(frameon=False, fontsize=8)
    fig.suptitle("Twins minus one-baby first births, ACS pseudo-panel: children and rooms (gap relative to -2; 95% CI)", fontsize=9)
    fig.tight_layout(); fig.savefig(OUT / "twins_children_and_rooms_gap.pdf"); plt.close(fig)


def fig_age():
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6))
    cols = {"25_29": "#9dc3e6", "30_34": "#2e75b6", "35_45": "#1f3864"}
    for ax, d in zip(axes, ["A", "B"]):
        for i, (b, lab) in enumerate(BANDS[1:]):
            c = rd(d, b, "rf_curves.csv")
            if c is None:
                continue
            c = c[c.outcome == "rooms9"].sort_values("event_time")
            ax.errorbar(c.event_time + (i - 1) * 0.1, c.gap, yerr=1.96 * c.se, fmt="o-", ms=3, lw=1.1, capsize=0, color=cols[b], label=f"first birth at {lab}")
        ax.axhline(0, color="grey", lw=0.6); ax.axvline(-0.5, color="grey", lw=0.6, ls=":")
        ax.set_title(f"Rooms gap, {SAMPLE[d]}", fontsize=10); ax.set_xlabel("Years relative to first birth"); ax.set_xticks(range(-5, 11))
    axes[0].legend(frameon=False, fontsize=8)
    fig.suptitle("Twins minus one-baby first births by mother's age at first birth (gap relative to -2; 95% CI)", fontsize=9)
    fig.tight_layout(); fig.savefig(OUT / "twins_rooms_gap_by_age.pdf"); plt.close(fig)


def table():
    rows = []
    for d in ["B", "A"]:
        for b, lab in BANDS:
            c = rd(d, b, "contrasts.csv"); iv = rd(d, b, "iv_by_event.csv"); a = rd(d, b, "anchor_counts.csv")
            if c is None:
                continue
            c = c.set_index("outcome")
            f = lambda k, sc=1, n=2: f"{c.loc[k].gap_p3_m1*sc:.{n}f} ({c.loc[k].se*sc:.{n}f})"
            r3 = iv[(iv.outcome == "rooms9") & (iv.event_time == 3)].iloc[0]
            rows.append({"sample": SAMPLE[d], "age at first birth": lab,
                         "twin anchors": int(a[a.twin == 1].anchors.iloc[0]),
                         "rooms gap +3 vs -1": f("rooms9"), "bedrooms gap": f("bedrooms5"), "ownership gap (pp)": f("ownership_lw", 100, 1),
                         "children gap at +3": f"{r3.pk:.2f} ({r3.spk:.2f})",
                         "2+ children gap at +3 (pp)": f"{c.loc['kids2'].gap_p3_m1*100:.0f}",
                         "rooms per extra child at +3": f"{r3.beta_per_child:.2f} ({r3.se_delta_nocov:.2f})",
                         "rooms per extra child, pooled 2SLS": f("rooms9_2SLS_per_child_pooled_post")})
    t = pd.DataFrame(rows)
    (OUT / "twins_first_stage_table.md").write_text(t.to_markdown(index=False) + "\n")
    t.to_csv(OUT / "twins_first_stage_table.csv", index=False)
    print(t.to_markdown(index=False))
    # children gap by event for the text
    for d in ["B"]:
        c = rd(d, "all", "rf_curves.csv")
        print(c[c.outcome.isin(["n_kids", "kids2", "kids3", "rooms9"])].pivot(index="event_time", columns="outcome", values="gap").round(3).to_string())
        iv = rd(d, "all", "iv_by_event.csv")
        print(iv[iv.outcome == "rooms9"][["event_time", "pk", "beta_per_child", "se_delta_nocov"]].round(3).to_string(index=False))


if __name__ == "__main__":
    fig_children_rooms(); fig_age(); table()
