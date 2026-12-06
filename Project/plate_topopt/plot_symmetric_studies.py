"""Render slide-size figures from symmetric_studies.py CSV outputs."""
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from symmetric_studies import OUT


TEAL, ORANGE, NAVY = "#00756D", "#B85018", "#263955"


def rows(name):
    with (OUT / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def save(fig, name):
    fig.savefig(OUT / name, dpi=180, facecolor="white")
    plt.close(fig)


def plot_history():
    data = rows("optimizer_history.csv")
    it = [int(r["iteration"]) for r in data]
    fig, axes = plt.subplots(3, 1, figsize=(10, 6.5), sharex=True, layout="constrained")
    a, b, c = axes
    a.plot(it, [100*float(r["achieved_filtered_fraction"]) for r in data],
           color=TEAL, lw=4, label="Achieved")
    a.plot(it, [100*float(r["target_material_fraction"]) for r in data],
           color=NAVY, ls="--", lw=1.6, label="Target")
    a.legend(loc="upper right", ncols=2)
    a.set_ylabel("Material (%)")
    b.plot(it, [float(r["weighted_compliance_Nm"]) for r in data], color=TEAL, lw=2.8)
    b.set_ylabel("Compliance\n(N·m)")
    c.plot(it[1:], [float(r["max_design_variable_change"]) for r in data[1:]], color=TEAL, lw=2.6)
    c.axhline(0.01, color=ORANGE, ls="--", label="Stop below 0.01")
    c.legend(loc="upper right")
    c.set_ylabel("Max. design\nchange")
    c.set_xlabel("Completed iteration")
    c.set_xticks([0, 20, 35, 60, 80, it[-1]])
    for ax in axes:
        ax.axvline(35, color=NAVY, ls=":", lw=1.4)
        ax.set(xlim=(0, it[-1]+1), ylim=(0, None))
        ax.grid(axis="y", alpha=.2)
    save(fig, "11_optimizer_history.png")


def plot_mesh():
    data = rows("mesh_change.csv")
    metrics = [("weighted_compliance_Nm", "Weighted compliance"),
               ("equal_largest_pad_mean_mm", "Pad deflection · equal thrust"),
               ("worst_maneuver_largest_pad_mean_mm", "Pad deflection · maneuver"),
               ("equal_electronics_max_abs_mm", "Electronics deflection · equal"),
               ("worst_maneuver_electronics_max_abs_mm", "Electronics deflection · maneuver"),
               ("equal_peak_vM_MPa", "Peak stress · equal thrust"),
               ("worst_maneuver_peak_vM_MPa", "Peak stress · maneuver")]
    fig, ax = plt.subplots(figsize=(11.5, 6.1), layout="constrained")
    y = np.arange(len(metrics))
    for design, offset, color, label in (("solid", -.18, "#8192A5", "Solid plate"),
                                          ("frame", .18, TEAL, "Thresholded frame")):
        change = {r["metric"]: float(r["change_pct"]) for r in data if r["design"] == design}
        bars = ax.barh(y+offset, [change[k] for k, _ in metrics], height=.32, color=color, label=label)
        ax.bar_label(bars, fmt="%.2f%%", fontsize=10, padding=4)
    ax.set_yticks(y, [s for _, s in metrics])
    ax.invert_yaxis()
    ax.set_xlim(0, 19)
    ax.set_xlabel("Increase from 80 × 80 to 160 × 160 (%)")
    ax.legend(loc="upper right")
    ax.grid(axis="x", alpha=.18)
    save(fig, "12_mesh_sensitivity.png")


def plot_derivatives():
    data = rows("derivative_check.csv")
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.3), sharey=True, layout="constrained")
    for ax, metric, title in zip(axes, ("weighted_compliance_Nm", "mean_volume_fraction"),
                                 ("Weighted compliance", "Filtered material fraction")):
        for name, label, color, marker in (
                ("near_electronics", "Near electronics", TEAL, "o"),
                ("interior", "Interior group", ORANGE, "s"),
                ("distributed", "Distributed", NAVY, "^")):
            group = [r for r in data if r["direction"] == name and r["metric"] == metric]
            ax.loglog([float(r["step"]) for r in group], [float(r["rel_error"]) for r in group],
                      color=color, marker=marker, lw=2, label=label)
        ax.axhline(1e-3, color="#444444", ls="--", label="0.1% criterion")
        ax.set_xlim(1.5e-2, 7e-7)
        ax.set_xticks([1e-2, 1e-3, 1e-4, 1e-5, 1e-6])
        ax.axvspan(1e-4, 1e-3, color=TEAL, alpha=.09)
        ax.set_title(title)
        ax.set_xlabel("Perturbation step (log scale)")
        ax.grid(axis="y", alpha=.2)
    axes[0].set_ylabel("Relative error (log scale)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncols=4, frameon=False)
    save(fig, "13_derivative_check.png")


if __name__ == "__main__":
    plt.rcParams.update({"font.size": 13, "axes.spines.right": False, "axes.spines.top": False})
    plot_history()
    plot_mesh()
    plot_derivatives()
