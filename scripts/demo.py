"""Export, simulate and independently replay graph factory circuits locally."""

import argparse
import json
from pathlib import Path

from algorithms.h2.factory_programs import constructor
from algorithms.h2.tesseract_graph_program import observed_bad, replay_graph
from algorithms.h2.tesseract_graph_validation import GraphReplay


def run_demo(output):
    output.mkdir(parents=True, exist_ok=False)
    results = {}
    for arm, frame in (("shared_post", 0), ("fault_post", 257)):
        folder = output / arm
        manifest = constructor(arm).export(folder)
        validate = GraphReplay(folder)
        rows = []
        for seed in range(4):
            row = replay_graph(folder, 8000 + seed, ideal=True)
            registers = row["registers"]
            validate.validate(registers)
            if (
                registers.get("accepted") != 1
                or registers.get("graph_frame") != frame
                or observed_bad(manifest, registers) != 0
            ):
                raise RuntimeError(f"Unexpected simulated outcome for {arm}, seed {seed}")
            rows.append(registers)
        (folder / "synthetic-records.json").write_text(
            json.dumps(rows, indent=2) + "\n", encoding="utf-8"
        )
        results[arm] = {"synthetic_records_replayed": len(rows), "expected_frame": frame}
    summary = {"status": "PASS", "scope": "Local ideal simulation", "cases": results}
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    run_demo(parser.parse_args().output)


if __name__ == "__main__":
    main()
