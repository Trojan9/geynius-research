# Running the study on Google Colab (founder guide)

Everything runs in **your** Google account, on free Colab, reading from and writing to your Google Drive.
You don't need the laptop for this. The data is already in Drive (`My Drive/geynius-research/data`),
and the code is in `My Drive/geynius-research/code`.

## How to open a notebook
1. Go to drive.google.com → **My Drive → geynius-research → code → notebooks → colab**
2. Right-click a notebook (e.g. `01_embed_bulk_fm.ipynb`) → **Open with → Google Colaboratory**.
   If Colab isn't listed, choose **Connect more apps**, search "Colaboratory" and install it (one-time, free).
3. In Colab, click **Runtime → Change runtime type** and pick the type shown below.
4. Click **Runtime → Run all**. The first time, Colab asks for permission to access your Drive. Allow it.
5. Leave the tab open. If it disconnects, just press **Run all** again: finished work is never redone.

## Order

| Step | Notebook | Runtime type | Time (estimate) | Can run at the same time as |
|---|---|---|---|---|
| 1 | `01_embed_bulk_fm` | **T4 GPU** | 2–3 h | step 2 |
| 2 | `02_fluxes` | CPU | ~1 day in one tab, or ~8–10 h split into 3 tabs (see the PART note below) | step 1 |
| 3 | `03_survival_cv` | CPU | several hours (PART A/B/C) | (after 1 and 2) |
| 4 | `04_external_and_learning_curves` | CPU | many hours (PART A/B/C) | step 5 |
| 5 | `05_validation_metabolism` | CPU | a few hours (PART A/B/C) | step 4 |
| 6 | `06_analysis_and_figures` | CPU | minutes | (after everything) |

(`00_fetch_data` is not needed: the data department already put the data in Drive.)

**PART (splitting a notebook across tabs to finish faster):** open the same notebook in up to 3 tabs.
In the settings cell, set `PART = "A"` in the first tab, `"B"` in the second and `"C"` in the third, then
press Run all in each. If Colab says you have too many sessions, run them one after another instead.

## How you'll know it worked
- The last cell prints **"All done"**.
- `My Drive/geynius-research/logs/` holds a `.status.json` for each notebook, saying `finished` or `failed`.
  The team reads these logs from the laptop, so if something fails, just tell us which notebook it was.
