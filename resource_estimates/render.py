"""Render the five retained workload estimates from their evidence records.

Run ``python -m resource_estimates.render --results PATH``. The chosen run
receives its figures, input-hashed CSV and a hash-pinned renderer snapshot.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

plt.switch_backend("Agg")

HERE = Path(__file__).resolve().parent
WORKLOADS = (
    ("energy_qaoa", "Energy scheduling · QAOA", "64 variables · one 8-layer sample"),
    ("routing_qaoa", "Route planning · QAOA", "9 cities · one 8-layer sample"),
    ("chemistry_qpe", "Molecular energy · QPE", "LiH · 12 data + 5 phase qubits"),
    ("adapt_vqe", "Molecular energy · ADAPT-VQE", "LiH · complete fixed measurement trace"),
    ("materials_qpe", "Correlated materials · QPE", "4 × 4 Hubbard · 32 data + 5 phase qubits"),
)


def optical_change_interval(trials):
    """Paired delete-one jackknife, matching the latency ratio convention."""
    pairs = [
        (
            trial["on_demand"]["mean_executed_work_including_all_rejects"]["optical_attempts"],
            trial["graph_factory"]["mean_executed_work_including_all_rejects"]["optical_attempts"],
        )
        for trial in trials
    ]
    n = len(pairs)
    direct, factory = map(sum, zip(*pairs))
    estimate = factory / direct - 1
    deleted = [(factory - f) / (direct - d) - 1 for d, f in pairs]
    center = sum(deleted) / n
    error = math.sqrt((n - 1) / n * sum((value - center) ** 2 for value in deleted))
    return estimate, error


def collect(results=HERE):
    rows = []
    for key, label, scope in WORKLOADS:
        source = results / key / "evidence.json"
        evidence = json.loads(source.read_text(encoding="utf-8"))
        comparison = evidence["comparison"]
        direct, factory = (comparison[name] for name in ("on_demand", "graph_factory"))
        assert (
            direct["resident_physical_interface_ions"]
            == factory["resident_physical_interface_ions"]
        )
        saving = comparison["quantum_execution_time_saving"]
        optical, optical_error = optical_change_interval(evidence["complete_timing_trials"])
        rows.append(
            {
                "workload": key,
                "label": label,
                "scope": scope,
                "on_demand_seconds": direct["seconds"]["mean"],
                "factory_seconds": factory["seconds"]["mean"],
                "latency_reduction_percent": 100 * saving["ratio_of_means"],
                "latency_MC95_low_percent": 100 * saving["approximate_MC95_interval"][0],
                "latency_MC95_high_percent": 100 * saving["approximate_MC95_interval"][1],
                "on_demand_optical_attempts": direct["mean_total_executed_work"][
                    "optical_attempts"
                ],
                "factory_optical_attempts": factory["mean_total_executed_work"]["optical_attempts"],
                "optical_attempt_increase_percent": 100 * optical,
                "optical_MC95_low_percent": 100 * (optical - 1.96 * optical_error),
                "optical_MC95_high_percent": 100 * (optical + 1.96 * optical_error),
                "allocated_physical_interface_ions": factory["resident_physical_interface_ions"],
                "source_MC_trials": len(evidence["complete_timing_trials"]),
                "evidence_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
            }
        )
    return rows


def render(results=HERE):
    results = Path(results).resolve()
    manifest_path = results / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    renderer_path = Path(__file__).resolve()
    renderer_bytes = renderer_path.read_bytes()
    rows = collect(results)
    output = results / "figures"
    output.mkdir(exist_ok=True)
    with (output / "summary.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)

    ink, muted, grid = "#172F3B", "#566971", "#D9E3E4"
    green, amber = "#1D8272", "#BF6B2D"
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "text.color": ink,
            "axes.labelcolor": muted,
            "xtick.color": muted,
            "ytick.color": ink,
            "svg.fonttype": "none",
            "svg.hashsalt": "tesseract-selected-five-v1",
        }
    )
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 6.3), sharey=True)
    fig.patch.set_facecolor("#FAFCFC")
    fig.subplots_adjust(left=0.325, right=0.975, top=0.73, bottom=0.23, wspace=0.22)
    fig.text(0.035, 0.94, "Less quantum waiting, more source work", fontsize=21, weight="bold")
    fig.text(
        0.035,
        0.885,
        "Five application circuits on a modular trapped-ion interface",
        fontsize=12,
        color=muted,
    )
    fig.text(
        0.035,
        0.839,
        "Same circuit, task-aware layout and allocated ion space in each comparison",
        fontsize=10.5,
        color=muted,
    )
    y = list(range(len(rows)))
    specifications = (
        (
            "latency_reduction_percent",
            "latency_MC95_low_percent",
            "latency_MC95_high_percent",
            green,
            "a  Quantum latency saved",
            55,
        ),
        (
            "optical_attempt_increase_percent",
            "optical_MC95_low_percent",
            "optical_MC95_high_percent",
            amber,
            "b  Optical attempts added",
            42,
        ),
    )
    for ax, (field, low, high, color, title, limit) in zip(axes, specifications):
        values = [row[field] for row in rows]
        errors = ([row[field] - row[low] for row in rows], [row[high] - row[field] for row in rows])
        ax.set_facecolor("#FAFCFC")
        ax.barh(y, values, height=0.49, color=color, alpha=0.94, zorder=3)
        ax.errorbar(
            values, y, xerr=errors, fmt="none", ecolor=ink, elinewidth=1.05, capsize=3, zorder=4
        )
        for row_y, value, err in zip(y, values, errors[1]):
            ax.text(
                value + err + 1.0,
                row_y,
                f"{value:.1f}%",
                va="center",
                fontsize=10.5,
                weight="bold",
                color=color,
            )
        ax.set_title(title, loc="left", fontsize=12, weight="bold", pad=17)
        ax.set_xlim(0, limit)
        ax.set_xticks(range(0, limit + 1, 10))
        ax.xaxis.set_major_formatter(PercentFormatter(100, decimals=0))
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=grid, linewidth=0.8)
        ax.tick_params(axis="both", length=0, pad=8)
        for spine in ax.spines.values():
            spine.set_visible(False)
    axes[0].set_yticks(y, [f"{row['label']}\n{row['scope']}" for row in rows])
    axes[0].tick_params(axis="y", pad=13, labelsize=10)
    axes[0].invert_yaxis()
    axes[1].tick_params(axis="y", labelleft=False)
    trial_counts = sorted({row["source_MC_trials"] for row in rows})
    trial_label = (
        str(trial_counts[0]) if len(trial_counts) == 1 else f"{trial_counts[0]}–{trial_counts[-1]}"
    )
    adapt_years = next(row["factory_seconds"] for row in rows if row["workload"] == "adapt_vqe") / (
        365.25 * 86400
    )
    fig.text(
        0.035,
        0.14,
        "Factory: four memory slots per link. On-demand: preparation when called. Both begin with empty inventory.",
        fontsize=9.5,
        color=muted,
    )
    fig.text(
        0.035,
        0.103,
        f"Means of {trial_label} seeded source simulations per workload; whiskers show approximate 95% Monte Carlo intervals.",
        fontsize=9.2,
        color=muted,
    )
    fig.text(
        0.035,
        0.066,
        f"QAOA: raw samples. QPE: coarse spectral bins. ADAPT: 341.9 billion state preparations (factory estimate ≈{adapt_years:,.0f} years).",
        fontsize=9.2,
        color=muted,
    )
    fig.text(
        0.035,
        0.03,
        "All executed source attempts and retries counted. Physical-interface estimates; Tesseract logical service is not qualified.",
        fontsize=9.2,
        color=muted,
    )
    fig.savefig(output / "overview.png", dpi=200, facecolor=fig.get_facecolor())
    fig.savefig(output / "overview.svg", facecolor=fig.get_facecolor(), metadata={"Date": None})
    plt.close(fig)
    renderer_snapshot = results / "render.py"
    if renderer_snapshot != renderer_path:
        renderer_snapshot.write_bytes(renderer_bytes)
    hashes = manifest.setdefault("sha256", {})
    hashes["render.py"] = hashlib.sha256(renderer_bytes).hexdigest()
    for name in ("overview.png", "overview.svg", "summary.csv"):
        relative = f"figures/{name}"
        hashes[relative] = hashlib.sha256((results / relative).read_bytes()).hexdigest()
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Rendered five workload estimates in {output}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--results",
        type=Path,
        default=HERE,
        help="Results root containing all five workload receipts",
    )
    render(parser.parse_args(argv).results)


if __name__ == "__main__":
    main()
