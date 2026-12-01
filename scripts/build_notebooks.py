"""Generate the modelling-stage Colab notebooks (03-06) from one template.

Run: .venv/bin/python scripts/build_notebooks.py   (writes notebooks/colab/0[3-6]_*.ipynb)
"""
from __future__ import annotations

import json
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "notebooks" / "colab"

SETUP = '''import os, sys
from google.colab import drive
if not os.path.ismount("/content/drive"):
    drive.mount("/content/drive")
ROOT = "/content/drive/MyDrive/geynius-research"
os.environ["GEYNIUS_DRIVE"] = "/content/drive/MyDrive"
os.environ["GEYNIUS_DATA"] = f"{ROOT}/data"
os.environ["GEYNIUS_RESULTS"] = f"{ROOT}/results"
CODE = f"{ROOT}/code"
if not os.path.exists(f"{CODE}/notebooks/colab/_common.py"):
    raise FileNotFoundError("Project code missing in MyDrive/geynius-research/code. Ask the team to sync it.")
sys.path.insert(0, f"{CODE}/notebooks/colab")
import _common
ctx = _common.setup("{name}")
log = ctx.log
if f"{CODE}/src" not in sys.path:
    sys.path.insert(0, f"{CODE}/src")
os.chdir(CODE)   # configs/ paths are relative to the code folder
log.info("code commit %s | cores %s", ctx.git_commit, os.cpu_count())'''

FINISH = '''ctx.finish(summary=SUMMARY)
print("All done. You can close this tab.")'''


def md(text):
    return {"cell_type": "markdown", "metadata": {}, "source": text.strip().splitlines(keepends=True)}


def code(text):
    return {"cell_type": "code", "metadata": {}, "execution_count": None, "outputs": [],
            "source": text.strip().splitlines(keepends=True)}


def notebook(name, intro, cells):
    nb = {"nbformat": 4, "nbformat_minor": 5,
          "metadata": {"colab": {"provenance": []}, "kernelspec": {"name": "python3", "display_name": "Python 3"},
                       "language_info": {"name": "python"}},
          "cells": [md(intro), code(SETUP.replace("{name}", name))] + cells + [code(FINISH)]}
    (OUT / f"{name}.ipynb").write_text(json.dumps(nb, indent=1))


PART_DOC = '''
**Running it faster (optional):** set `PART` in the settings cell to `"A"`, `"B"` or `"C"` and run
the notebook in three browser tabs at once (File → Open in new tab). Each tab does a third of the
cohorts. Leaving `PART = "all"` does everything in one tab. If Colab disconnects, press **Run all**
again: finished pieces are skipped automatically.'''

notebook("03_survival_cv", f'''
# 03 · Survival models: the main comparison (Q1, Q2)

**What this does, in plain English:** for each of the 19 TCGA cancer types it trains survival models
on each set of inputs (clinical only, raw genes, metabolic genes, metabolic fluxes, shuffled-network
fluxes, pathways, foundation-model embeddings, and combinations). It always tests them on patients
the model has not seen, using the same 5×5 cross-validation splits for every input.
Results go to `MyDrive/geynius-research/results/cv/`.

**Before running:** notebooks 00 (data), 01 (embeddings) and 02 (fluxes) must have finished.
**Runtime:** Settings → *Change runtime type* → **CPU** (no GPU needed). This takes several hours, and you can resume it.
{PART_DOC}
''', [
    code('''# ---- settings ----
PART = "all"          # "all", or "A" / "B" / "C" to split across three tabs
RUN_RSF = False       # random survival forest (secondary model, protocol §5); slower: run after the primary
'''),
    code('''# Build clinical tables and raw-RNA feature blocks if they are not there yet (fast, idempotent).
import subprocess
from pathlib import Path
from geynius_research.features.build import build_rna
data = Path(os.environ["GEYNIUS_DATA"])
if not (data / "processed" / "tcga_clinical.parquet").exists():
    subprocess.run([sys.executable, "scripts/build_clinical.py"], check=True)
for ds in ["tcga", "cptac", "metabric"]:
    log.info("rna block: %s", build_rna(ds))
'''),
    code('''# Check every feature block exists before starting (protocol §4: all arms use the same patients).
need = ["rna", "met", "flux", "flux0_s0", "flux0_s1", "flux0_s2", "flux0_s3", "flux0_s4", "path", "emb"]
missing = [f"{ds}/{b}" for ds in ["tcga"] for b in need if not (data / "features" / ds / f"{b}.parquet").exists()]
if missing:
    raise FileNotFoundError(f"Run notebooks 01 and 02 first. Missing: {missing}")
log.info("all TCGA feature blocks present")
'''),
    code('''import pandas as pd, time
from geynius_research.evaluation import runner
clin = pd.read_parquet(data / "processed" / "tcga_clinical.parquet")
cohorts = sorted(clin["cohort"].unique())
parts = {"all": cohorts, "A": cohorts[0::3], "B": cohorts[1::3], "C": cohorts[2::3]}
mine = parts[PART]
log.info("PART %s: %s", PART, mine)
for i, c in enumerate(mine):
    t0 = time.time()
    runner.run_cohort("tcga", c, model="coxnet")
    if RUN_RSF:
        runner.run_cohort("tcga", c, model="rsf")
    runner.clear_cache()
    ctx.update(cohorts_done=i + 1, of=len(mine), last=c, last_minutes=round((time.time() - t0) / 60, 1))
SUMMARY = {"part": PART, "cohorts": mine}
'''),
])

notebook("04_external_and_learning_curves", f'''
# 04 · External validation (Q4) and small-sample learning curves (Q3)

**What this does, in plain English:**
1. **External validation:** trains each model on all patients of a TCGA cancer type, then tests it
   once on a completely separate hospital cohort (CPTAC, plus METABRIC for breast cancer), with no retraining.
2. **Learning curves:** retrains with only 25, 50, 100, 200 or 400 patients to see whether the metabolic
   model helps more when data are scarce.

**Before running:** notebook 03 must have finished (it creates the shared splits).
**Runtime:** CPU. Learning curves are the longest step (many hours, resumable).
{PART_DOC}
''', [
    code('''# ---- settings ----
PART = "all"
RUN_EXTERNAL = True
RUN_LEARNING_CURVES = True
'''),
    code('''import yaml, pandas as pd, time
from pathlib import Path
from geynius_research.evaluation import runner
from geynius_research.features.build import build_rna
data = Path(os.environ["GEYNIUS_DATA"])
ext = yaml.safe_load(open("configs/external.yaml"))
jobs = [("cptac", t) for t in sorted(set(ext["cptac"].values()))] + [("metabric", ext["metabric"])]
clin = pd.read_parquet(data / "processed" / "tcga_clinical.parquet")
cohorts = sorted(clin["cohort"].unique())
idx = {"all": slice(None), "A": slice(0, None, 3), "B": slice(1, None, 3), "C": slice(2, None, 3)}[PART]
if RUN_EXTERNAL:
    for ds in ["cptac", "metabric"]:
        build_rna(ds)
    for ds, tc in jobs[idx]:
        runner.run_external(ds, tc)
        runner.run_external(ds, tc, harmonise=False)   # sensitivity (amendment A5)
        runner.clear_cache()
        ctx.update(external_done=f"{ds}:{tc}")
if RUN_LEARNING_CURVES:
    for i, c in enumerate(cohorts[idx]):
        runner.run_learning_curve("tcga", c)
        runner.clear_cache()
        ctx.update(lc_done=i + 1, last=c)
SUMMARY = {"part": PART}
'''),
])

notebook("05_validation_metabolism", f'''
# 05 · Do predicted fluxes match measured metabolism? (Q5)

**What this does, in plain English:**
1. **Measured metabolites:** for about 900 cancer cell lines whose metabolites were measured in the lab
   (CCLE), it checks whether our predicted metabolic activity tracks the real measurements. The
   comparison covers our model, a shuffled network, metabolic genes alone, and a model with no gene data.
2. **Gene essentiality:** for 60 cell lines it switches off each metabolic gene inside the model, and checks
   whether the genes the model calls essential are the ones that really kill cancer cells in CRISPR screens (DepMap).

**Before running:** notebook 02 must have finished for CCLE.
**Runtime:** CPU. Part 1 takes minutes; part 2 takes a few hours and can resume.
{PART_DOC}
''', [
    code('''# ---- settings ----
PART = "all"
RUN_METABOLITES = True
RUN_ESSENTIALITY = True
'''),
    code('''import pandas as pd
from pathlib import Path
from geynius_flux import load_model, fetch_human_gem
from geynius_research.validation import q5
from geynius_research.validation.metabolites import build_lookup, map_metabolites
MODEL_DIR = f"{ROOT}/data/raw/models/human-gem-v2.1.1"
fetch_human_gem(MODEL_DIR)
model = load_model(f"{MODEL_DIR}/Human-GEM.xml")
data = Path(os.environ["GEYNIUS_DATA"])
SUMMARY = {}
if PART in ("all", "A") and (data / "raw" / "cptac_gbm" / "wang2021_tableS2.xlsx").exists():
    # Tumour metabolome (CPTAC-GBM, Wang 2021 Table S2) -> processed parquet, once; large file, takes a few minutes.
    sys.path.insert(0, f"{CODE}/scripts/data")
    import cptac_gbm
    cptac_gbm.metabolome()
if RUN_METABOLITES and PART in ("all", "A"):
    names = [c for c in pd.read_parquet(data / "processed" / "ccle_metabolomics.parquet").columns if c != "ModelID"]
    mapping = map_metabolites(names, build_lookup(model, f"{MODEL_DIR}/metabolites.tsv"))
    SUMMARY["metabolites"] = q5.run_part_a(model, mapping)
    log.info("metabolites: %s", SUMMARY["metabolites"])
if RUN_ESSENTIALITY:
    sl = {"all": slice(None), "A": slice(0, None, 3), "B": slice(1, None, 3), "C": slice(2, None, 3)}[PART]
    q5.run_part_b(model, part=sl, progress=lambda **k: ctx.update(**k))
    try:
        SUMMARY["essentiality"] = q5.summarise_part_b()
    except Exception as e:  # other PART tabs may still be running
        log.info("essentiality summary not ready yet (%s); it is rebuilt in notebook 06", e)
'''),
])

notebook("06_analysis_and_figures", '''
# 06 · Statistics and figures

**What this does, in plain English:** combines all results, runs the pre-registered statistical tests
(protocol §8), and draws every figure in the house style. Each figure is saved as PDF, SVG and 600 dpi
TIFF/PNG, together with its source data. Output goes to `MyDrive/geynius-research/results/tables/` and `results/figures/`.
**Runtime:** CPU, a few minutes.
''', [
    code('''from pathlib import Path
from geynius_research.analysis import summarise
res = Path(os.environ["GEYNIUS_RESULTS"])
pooled = summarise.write_all(res, res / "tables")
print(pooled[["name", "pooled", "ci_low", "ci_high", "p", "p_holm", "i2"]])
'''),
    code('''# Q6 interpretability (protocol §9): exact linear SHAP of the Cox models with F and E+F, aggregated to
# Human-GEM subsystems. Refits one model per cohort and arm (about 1 h in total, resumable).
RUN_Q6 = True
if RUN_Q6:
    from geynius_flux import load_model
    from geynius_research.analysis import interpret
    gem = load_model(f"{ROOT}/data/raw/models/human-gem-v2.1.1/Human-GEM.xml")
    q6 = interpret.run_q6(gem, progress=lambda **k: ctx.update(**k))
    print(q6[q6["reported"]] if len(q6) else "no Q6 results")
    # Sensitivity: collapse fully coupled reactions (linear pathways share one flux) before enrichment,
    # so a pathway is not counted once per reaction. Reuses the saved SHAP values; no refitting.
    q6c = interpret.run_q6_collapsed(gem, progress=lambda **k: ctx.update(**k))
    print(q6c[q6c["reported"]] if len(q6c) else "no collapsed Q6 results")
'''),
    code('''from geynius_research.analysis import figures
made = figures.make_all(res, res / "figures")
log.info("figures: %s", made)
# Every number the manuscript quotes, in one file (no hand-typed results in the paper).
from geynius_research.analysis import numbers
nums = numbers.write_numbers(res)
log.info("manuscript numbers: %s", list(nums))
SUMMARY = {"figures": [str(m) for m in made], "numbers": str(res / "tables" / "manuscript_numbers.json")}
'''),
])
print("notebooks written")
