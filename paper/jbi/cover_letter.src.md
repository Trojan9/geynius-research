---
title: "Cover letter"
---

Professor Mor Peleg  
Editor-in-Chief, *Journal of Biomedical Informatics*

Dear Professor Peleg,

I submit the manuscript "Neither metabolic fluxes nor foundation-model embeddings improve on clinical covariates for cancer prognosis" for consideration as a **Special Communication** in the *Journal of Biomedical Informatics*.

Two kinds of representation are now widely proposed for turning tumour transcriptomes into survival predictions: embeddings from foundation models pretrained on large expression corpora, and patient-specific metabolic fluxes from genome-scale metabolic models. Both are usually evaluated on their own, against weak baselines and without controls. Under a protocol registered before any outcome was modelled, I compared them on the same patients and the same cross-validation folds in {{v:cohorts/n}} TCGA cancer types ({{v:cohorts/patients}} patients), with seven external cohorts, learning curves and validation of the fluxes against measured metabolism and gene essentiality.

The main findings are:

- Adding fluxes to foundation-model embeddings changed the C-index by {{dc:primary/Q1}}, equivalent to zero within a pre-specified margin.
- Fluxes carried no more signal than the metabolic genes they are built from, or than fluxes from networks with shuffled gene–reaction rules.
- No transcriptomic representation improved on age, sex and stage.
- An apparent difference between representations came from the elastic net penalising the clinical covariates, not from biology.

I believe the paper fits the Special Communication category. It applies existing informatics methods to an important clinical prediction problem, and its lessons generalise to anyone who develops or evaluates prediction models from omics data:

- Omics blocks should be compared with a fairly fitted clinical model, with clinical covariates left unpenalised.
- Before a gain is attributed to a mechanistic model, it should be tested against metabolic-gene and shuffled-network controls.

Before submitting, I wrote to you on 2 December 2026 to ask whether the paper would suit the Special Communication category. You advised me to submit it through the official system so that the deputy editors can assess whether its lessons are novel and important enough. I am therefore submitting it as a Special Communication for that assessment.

The study follows the DOME and TRIPOD+AI recommendations. All code is openly available as a versioned release (https://doi.org/10.5281/zenodo.24722569), and all derived data are openly available as a separate deposit (https://doi.org/10.5281/zenodo.24732979).

A preprint of this work is available on Zenodo (https://doi.org/10.5281/zenodo.24745462). The manuscript is not under consideration elsewhere.

Thank you for considering this submission.

Yours sincerely,

Oluwatimilehin Emmanuel Banjo  
Independent researcher  
ORCID: https://orcid.org/0009-0002-5521-9942  
timmybanjo2@gmail.com
