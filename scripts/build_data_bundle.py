"""Package the study's derived data for the Zenodo data deposit (the paper's data DOI).

Reads the study folder (GEYNIUS_DATA, GEYNIUS_RESULTS) and writes a few zip archives, a README and a
SHA-256 manifest into OUT (default: $GEYNIUS_RESULTS/../outputs/zenodo_data). Run it on Colab next to the
data, not on a laptop, because it reads about 1 GB. Standard library only.

    python scripts/build_data_bundle.py [--out DIR]

What goes in: every final feature matrix (fluxes, shuffled-network and other flux controls, both
foundation-model embeddings, pathway scores), solver status files and provenance JSONs, the analysis-ready
clinical tables, the fold assignments, per-fold results, external-validation results, learning curves,
interpretability, flux validation, tables and figure source data.
What stays out: processed expression matrices (rna, met; rebuilt from GDC/cBioPortal/DepMap by the
download scripts) and the per-chunk checkpoint copies of the flux matrices (duplicates of the final files).
"""
from __future__ import annotations

import argparse
import hashlib
import os
import zipfile
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = Path(os.environ.get("GEYNIUS_DATA", ROOT / "data"))
RESULTS = Path(os.environ.get("GEYNIUS_RESULTS", ROOT / "results"))
SKIP_STEMS = {"rna", "met"}

README = """# Derived data: foundation-model embeddings vs mechanistic metabolic fluxes for cancer prognosis

Oluwatimilehin Emmanuel Banjo (ORCID 0009-0002-5521-9942). Built {today}.
Code: https://github.com/Trojan9/geynius-research (software DOI 10.5281/zenodo.24722569).
Licence: CC BY 4.0. The underlying data come from TCGA and CPTAC (GDC open access), METABRIC (cBioPortal)
and CCLE/DepMap; cite those sources as well when reusing these files.

## Archives

| File | Content |
|---|---|
| `features_tcga.zip` | 19 TCGA cohorts: E-Flux pFBA fluxes (`flux`), shuffled-GPR nulls (`flux0_s0`..`s4`), linear-scale bounds (`flux_lin`, A6), no-expression pFBA (`flux_noexpr`), solver status (`*.status.parquet`), BulkFormer-Atlas CLS embeddings (`emb`), BulkRNABert embeddings (`emb2`), PROGENy + Hallmark scores (`path`); provenance in the `.json` files |
| `features_external.zip` | The same feature sets for the CPTAC cohorts and METABRIC |
| `features_ccle.zip` | The same feature sets for CCLE cell lines (flux validation) |
| `clinical.zip` | Analysis-ready clinical tables (endpoint, time, event, age, sex, stage) and the cohort table |
| `results.zip` | Fold assignments (`splits/`), per-fold CV results (`cv/`), external validation (`external/`), learning curves (`learning_curve/`), interpretability (`interpret/`), flux validation (`validation/`), summary tables including `manuscript_numbers.json` (`tables/`), figures with source data (`figures/`) |
| `MANIFEST.sha256` | SHA-256 of every file inside every archive |

Rows are samples (TCGA/CPTAC aliquot barcodes, METABRIC patient IDs, DepMap model IDs); columns are
Human-GEM v2.1.1 reaction IDs, embedding dimensions or pathway names. Failed flux solutions are NaN rows,
with the solver status in the matching `.status.parquet`.

Processed expression matrices are not included: `scripts/data/` and notebook `00_fetch_data` rebuild them
from the public sources. Re-running notebooks 03 to 06 on these files reproduces every table and figure.
"""


def _groups() -> dict[str, list[tuple[Path, str]]]:
    g: dict[str, list[tuple[Path, str]]] = {k: [] for k in
                                            ("features_tcga", "features_external", "features_ccle",
                                             "clinical", "results")}
    feat = DATA / "features"
    for ds in sorted(p for p in feat.iterdir() if p.is_dir()):
        key = {"tcga": "features_tcga", "ccle": "features_ccle"}.get(ds.name, "features_external")
        for f in sorted(ds.iterdir()):
            if f.is_file() and f.name.split(".")[0] not in SKIP_STEMS:
                g[key].append((f, f"{ds.name}/{f.name}"))
    proc = DATA / "processed"
    for f in sorted(proc.glob("*_clinical.parquet")) + [proc / "cohort_table.csv"]:
        if f.exists():
            g["clinical"].append((f, f.name))
    for f in sorted(RESULTS.rglob("*")):
        if f.is_file():
            g["results"].append((f, f.relative_to(RESULTS).as_posix()))
    return g


def _sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(RESULTS.parent / "outputs" / "zenodo_data"))
    out = Path(ap.parse_args().out)
    out.mkdir(parents=True, exist_ok=True)
    manifest = []
    for name, files in _groups().items():
        if not files:
            raise SystemExit(f"{name}: no files found (check GEYNIUS_DATA / GEYNIUS_RESULTS)")
        target = out / f"{name}.zip"
        tmp = target.with_suffix(".zip.part")
        with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as z:
            for src, arc in files:
                z.write(src, arc)
                manifest.append(f"{_sha(src)}  {name}.zip/{arc}")
        tmp.replace(target)
        print(f"{target.name}: {len(files)} files, {target.stat().st_size / 1e6:.1f} MB")
    (out / "MANIFEST.sha256").write_text("\n".join(manifest) + "\n")
    (out / "README.md").write_text(README.format(today=date.today().isoformat()))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
