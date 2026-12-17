"""Reproduce the PyropDB diabetic kidney disease case study offline."""

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read(name):
    return json.loads((ROOT / name).read_bytes())


def verify():
    if not __debug__:
        raise SystemExit("Run without -O or PYTHONOPTIMIZE to enable data checks.")
    for path, expected in read("checksums.json").items():
        target = ROOT / path
        if (
            not target.is_file()
            or hashlib.sha256(target.read_bytes()).hexdigest() != expected
        ):
            raise SystemExit(f"Missing or altered input: {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--archive-only",
        action="store_true",
        help="Use the three archived profiles and API results without refitting.",
    )
    parser.add_argument(
        "--plot",
        action="store_true",
        help="Also render Fig. 5. Requires plotting dependencies and Arial.",
    )
    args = parser.parse_args()
    verify()
    steps = ["replay"] if args.archive_only else ["mouse", "replay", "check_local"]
    if args.plot:
        steps.append("plot")
    for step in steps:
        subprocess.run(
            [
                sys.executable,
                "-X",
                "utf8",
                "-B",
                str(ROOT / "scripts" / (step + ".py")),
            ],
            cwd=ROOT,
            check=True,
        )
    summary = read("results/overlap.json")
    assert summary["joint_hits"] == [["GSE185616", "marker"]]
    assert summary["at_least_two"] == 12 and not summary["all_three"]
    assert [len(q) for q in summary["pairs"].values()] == [9, 1, 2]
    assert summary["gene_records"] == 16
    print("Checks passed. See results/ for this run.")


if __name__ == "__main__":
    main()
