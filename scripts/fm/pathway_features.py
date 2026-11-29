"""Arm P (pathway activity: PROGENy ULM + Hallmark ssGSEA), written to the evaluation contract.

    GEYNIUS_DRIVE=<My Drive> [GEYNIUS_DATA=<data root>] python scripts/fm/pathway_features.py \
        [--datasets tcga cptac metabric ccle]

Cheap (CPU, minutes). Needs `pip install decoupler` the first time only, to fetch the PROGENy and
MSigDB Hallmark networks from OmniPath; they are cached under $GEYNIUS_DATA/raw/networks/.
Output: $GEYNIUS_DATA/features/<dataset>/path.parquet (+ path.json provenance).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from geynius_research.features.baselines import write_path_features  # noqa: E402

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("--datasets", nargs="+", default=["tcga", "cptac", "metabric", "ccle"])
    a = p.parse_args()
    for d, f in write_path_features(a.datasets).items():
        print(f"{d}: {f}")
