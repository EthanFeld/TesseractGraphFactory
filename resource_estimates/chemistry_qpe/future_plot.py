"""Render the accuracy-budgeted QPE comparison from its saved evidence."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib.pyplot as plt

plt.switch_backend("Agg")
HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "future-demo-results"
LABELS = {
    "declared_ion_interface": "Declared ion interface",
    "herald_0.25x": "Herald probability x0.25",
    "herald_4x": "Herald probability x4",
    "herald_16x": "Herald probability x16",
    "herald_64x": "Herald probability x64",
    "storage_100ms": "100-ms storage lifetime",
    "storage_10000ms": "10-second storage lifetime",
    "future_service_clock_target": "Future service-clock target",
}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--results", type=Path, default=OUTPUT, help="Results directory containing schedule.json"
    )
    output = parser.parse_args(argv).results.resolve()
    evidence = json.loads((output / "schedule.json").read_text(encoding="utf-8"))
    rows = []
    for name, case in evidence["results"].items():
        rows.append(
            {
                "profile": name,
                "herald_probability": case["profile"]["success_probability"],
                "storage_lifetime_seconds": case["profile"]["ttl_ns"] / 1e9,
                "on_demand_days": case["on_demand"]["expected_complete_program_days"],
                "factory_days": case["graph_factory"]["expected_complete_program_days"],
                "time_reduction_percent": 100 * case["quantum_time_saving"]["ratio_of_means"],
                "optical_work_increase_percent": 100
                * case["optical_work_increase"]["ratio_of_means"],
                "allocated_interface_ions": case["graph_factory"][
                    "resident_physical_interface_ions"
                ],
                "full_window_MC_trials": len(case["complete_window_trials"]),
            }
        )
    with (output / "summary.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    ink, muted, green, amber = "#172F3B", "#566971", "#1D8272", "#BF6B2D"
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 11,
            "text.color": ink,
            "axes.labelcolor": ink,
            "xtick.color": muted,
            "ytick.color": ink,
            "svg.fonttype": "none",
            "svg.hashsalt": "tesseract-future-chemistry-v1",
        }
    )
    fig, axes = plt.subplots(1, 2, figsize=(13.6, 6.8), gridspec_kw={"width_ratios": [0.85, 1.5]})
    fig.patch.set_facecolor("#FAFCFC")
    fig.subplots_adjust(left=0.07, right=0.965, top=0.75, bottom=0.23, wspace=0.65)
    fig.text(
        0.05, 0.94, "Chemical-accuracy QPE: the complete experiment", fontsize=22, weight="bold"
    )
    fig.text(
        0.05,
        0.88,
        "LiH | 15-bit recycled-ancilla QPE | median of five shots | 1.6 mHa target",
        fontsize=12,
        color=muted,
    )
    target = evidence["results"]["future_service_clock_target"]
    times = [
        target[route]["expected_complete_program_days"] for route in ("on_demand", "graph_factory")
    ]
    axes[0].bar([0, 1], times, color=[amber, green], width=0.6)
    axes[0].set_xticks([0, 1], ["On-demand", "Factory"])
    axes[0].set_ylabel("Expected quantum execution time (days)")
    axes[0].set_title("Future service-clock target", fontsize=12, weight="bold", pad=15)
    axes[0].set_ylim(0, max(times) * 1.21)
    for x, value in enumerate(times):
        axes[0].text(x, value + 1, f"{value:.2f} d", ha="center", weight="bold", fontsize=13)
    names = list(evidence["results"])
    y = list(range(len(names)))
    savings = [
        100 * evidence["results"][name]["quantum_time_saving"]["ratio_of_means"] for name in names
    ]
    lows = [
        100 * evidence["results"][name]["quantum_time_saving"]["approximate_MC95_interval"][0]
        for name in names
    ]
    highs = [
        100 * evidence["results"][name]["quantum_time_saving"]["approximate_MC95_interval"][1]
        for name in names
    ]
    axes[1].barh(y, savings, color=green, height=0.56)
    axes[1].errorbar(
        savings,
        y,
        xerr=([v - lo for v, lo in zip(savings, lows)], [hi - v for v, hi in zip(savings, highs)]),
        fmt="none",
        color=ink,
        capsize=3,
    )
    axes[1].set_yticks(y, [LABELS[name] for name in names])
    axes[1].invert_yaxis()
    axes[1].set_xlim(0, 60)
    axes[1].set_xlabel("Factory reduction in complete quantum time (%)")
    axes[1].set_title("Full-program sensitivity", fontsize=12, weight="bold", pad=15)
    for row, value in zip(y, savings):
        axes[1].text(
            value + 1, row, f"{value:.1f}%", va="center", fontsize=10, weight="bold", color=green
        )
    for axis in axes:
        axis.set_facecolor("#FAFCFC")
        axis.set_axisbelow(True)
        axis.grid(axis="y" if axis is axes[0] else "x", color="#D9E3E4", linewidth=0.8)
        for spine in axis.spines.values():
            spine.set_visible(False)
        axis.tick_params(length=0, pad=8)
    fig.text(
        0.05,
        0.14,
        "163,835 complete controlled-U calls; 1.646 billion compiled Pauli rotations; 71 allocated interface ions in both routes.",
        fontsize=10,
        color=muted,
    )
    fig.text(
        0.05,
        0.095,
        "Future target: herald probability x16 and service clocks x0.1. Storage lifetime 1 s. Logical encoding/synthesis mapping is a qualification stage.",
        fontsize=9.5,
        color=muted,
    )
    trial_counts = sorted(
        {len(case["complete_window_trials"]) for case in evidence["results"].values()}
    )
    trial_label = (
        str(trial_counts[0]) if len(trial_counts) == 1 else f"{trial_counts[0]}–{trial_counts[-1]}"
    )
    fig.text(
        0.05,
        0.05,
        f"Ideal success 99.629%; allocated nonideal failure 0.5%. Intervals: paired Monte Carlo means from {trial_label} full-oracle trials per profile.",
        fontsize=9.5,
        color=muted,
    )
    fig.savefig(output / "overview.png", dpi=200, facecolor=fig.get_facecolor())
    fig.savefig(output / "overview.svg", facecolor=fig.get_facecolor(), metadata={"Date": None})
    plt.close(fig)
    manifest_path = output / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    root = HERE.parents[1]
    manifest["source_sha256"][Path(__file__).relative_to(root).as_posix()] = hashlib.sha256(
        Path(__file__).read_bytes()
    ).hexdigest()
    for name in ("summary.csv", "overview.png", "overview.svg"):
        manifest["sha256"][name] = hashlib.sha256((output / name).read_bytes()).hexdigest()
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
