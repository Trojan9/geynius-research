"""Re-create every dataset of the FM-vs-flux study from scratch, in one command.

    python scripts/data/fetch_all.py [--keep-raw] [--only tcga cptac metabric depmap gbm]
                                     [--no-drive] [--delete-local-after-drive]

Environment:
    GEYNIUS_DATA   data root (default ./data). On Colab: /content/drive/MyDrive/geynius-research/data
    GEYNIUS_DRIVE  Google Drive root (the folder that contains "geynius-research"). If set, the
                   processed files are copied to $GEYNIUS_DRIVE/geynius-research/data/processed/,
                   sha256-verified, and a manifest is written there and to .../inputs/manifest.json.
                   Never hard-code this path in the repo.

Every step streams or chunks its input (peak RAM about 3 GB) and deletes large raw files after
conversion, unless --keep-raw. Provenance (URL, sha256, date) is appended to docs/data/downloads.json.
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import common  # noqa: E402
import cptac  # noqa: E402
import cptac_gbm  # noqa: E402
import depmap  # noqa: E402
import metabric  # noqa: E402
import tcga  # noqa: E402

STEPS = {
    "tcga": lambda a: tcga.run(keep_raw=a.keep_raw),
    "cptac": lambda a: cptac.run(),
    "metabric": lambda a: metabric.run(keep_raw=a.keep_raw),
    "depmap": lambda a: depmap.run(keep_raw=a.keep_raw),
    "gbm": lambda a: cptac_gbm.run(),
}


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("--only", nargs="+", choices=list(STEPS), default=list(STEPS))
    p.add_argument("--keep-raw", action="store_true", help="keep large raw downloads")
    p.add_argument("--no-drive", action="store_true", help="skip the Google Drive copy")
    p.add_argument("--delete-local-after-drive", action="store_true",
                   help="after a verified Drive copy, delete local processed parquet files")
    a = p.parse_args()
    print(f"data root: {common.DATA}")
    t0 = time.time()
    for name in a.only:
        t = time.time()
        STEPS[name](a)
        print(f"-- {name} finished in {(time.time() - t) / 60:.1f} min\n")
    if not a.no_drive:
        common.copy_to_drive(delete_local_after_verify=a.delete_local_after_drive)
    print(f"all done in {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
