"""Optional upstream rebuild of the two human rankings from local GEO files."""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
WORK = HERE / "work"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "folder", type=Path, help="Directory with both original GEO .gz files"
    )
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    dest = WORK / "01_metadata"
    dest.mkdir(parents=True, exist_ok=True)
    for line in (HERE / "input_sha256.txt").read_text(encoding="utf8").splitlines():
        expected, name = line.split()
        src = args.folder / name
        if not src.is_file() or digest(src) != expected:
            raise SystemExit(f"Check the GEO file and its SHA-256 digest: {src}")
        if src.resolve() != (dest / name).resolve():
            shutil.copyfile(src, dest / name)

    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        PYTHONUTF8="1",
    )
    for script in ("01_microarray.py", "02_rnaseq.py", "03_rank.py"):
        subprocess.run(
            [sys.executable, "-X", "utf8", "-B", str(HERE / script)],
            cwd=HERE,
            env=env,
            check=True,
        )
    for ds in ("GSE96804", "GSE199838"):
        saved = ROOT / "archive" / ds
        meta = json.loads((saved / "request_metadata.json").read_bytes())
        profile = WORK / "04_ranked_profiles" / "api_inputs" / f"ranked_{ds}_api.tsv"
        with profile.open(encoding="utf-8-sig") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        values = {r["gene"].strip().upper(): float(r["log2fc"]) for r in rows}
        target = json.loads((saved / "request_payload.json").read_bytes())["data"]
        assert len(values) == len(rows) == len(target)
        assert set(values) == {r["gene"] for r in target}
        diff = max(abs(values[r["gene"]] - r["value"]) for r in target)
        if diff >= 1e-6:
            raise ValueError(
                f"{ds} profile differs from archived input. Maximum |difference| = {diff}"
            )
        exact = digest(profile) == meta["source_profile_sha256"]
        print(
            f"{ds} | {len(values)} rows | maximum |difference| = {diff:.3g} | identical TSV bytes = {exact}"
        )


if __name__ == "__main__":
    main()
