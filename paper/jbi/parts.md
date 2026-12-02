Parts of the Journal of Biomedical Informatics version that differ from the main manuscript.
scripts/make_jbi_source.py splices them into paper/jbi/manuscript_jbi.src.md. Each block starts with "%% name".
Result tokens ({{v:...}} and so on) are filled by scripts/render_manuscript.py as in the main source.

%% yaml
---
title: "Neither metabolic fluxes nor foundation-model embeddings improve on clinical covariates for cancer prognosis"
bibliography: references.bib
link-citations: true
---

%% title page
Oluwatimilehin Emmanuel Banjo^a,\*^

^a^ Independent researcher, United Kingdom

^\*^ Corresponding author. Email: timmybanjo2@gmail.com. ORCID: https://orcid.org/0009-0002-5521-9942

Article type: Special Communication

%% abstract
**Objective:** Transcriptomic foundation models and genome-scale metabolic models offer opposite ways to represent tumour gene expression: data-driven pretraining and mechanistic constraint. We tested whether either improves survival prediction over routine clinical covariates, and whether mechanism adds value once a foundation model is used, on the same patients.

**Methods:** Under a pre-registered protocol, we compared clinical covariates (age, sex and stage), expression, metabolic-gene expression, patient-specific Human-GEM fluxes, fluxes from networks with shuffled gene–reaction rules, pathway activity and foundation-model embeddings, alone and combined. Elastic-net Cox models were fitted on identical repeated cross-validation folds in {{v:cohorts/n}} TCGA cohorts ({{v:cohorts/patients}} patients) and applied to seven external CPTAC and METABRIC cohorts. Learning curves covered small training sets, and predicted fluxes were compared with DepMap gene essentiality and CCLE metabolomics.

**Results:** Adding fluxes to embeddings changed the C-index by {{dc:primary/Q1}}, equivalent to zero within a pre-specified ±0.01 margin. Fluxes performed no better than the metabolic genes they are built from, or than fluxes from shuffled networks. No transcriptomic representation improved on clinical covariates, whether clinical covariates were penalised or not. Fluxes gave no advantage in small training sets or in external cohorts. Predicted fluxes recovered gene essentiality (median AUROC {{v:q5b/median_auroc/auroc_F|.2f}}) but did not track measured metabolite levels.

**Conclusion:** For survival prediction from bulk tumour transcriptomes, neither mechanism nor pretraining adds information beyond routine clinical variables. Omics representations should be compared with a fairly fitted clinical model and, before a gain is attributed to mechanism, with metabolic-gene and shuffled-network controls.

%% keywords
Cancer prognosis; Survival analysis; Foundation models; Genome-scale metabolic models; Flux balance analysis; Benchmarking; Machine learning

%% bridge
Two very different strategies now compete to supply that representation. In data-driven pretraining, foundation models (FMs) learn embeddings from large unlabelled expression corpora. In mechanistic constraint, genome-scale metabolic models (GEMs), whose gene–protein–reaction (GPR) rules link genes to reactions, turn a patient's expression profile into predicted metabolic fluxes. Both have been proposed as better inputs for prognosis than raw gene expression, but they have not been compared on the same patients, and a flux advantage has never been tested against controls that isolate the network (see Related work).

%% significance
| | |
|:----|:---------------|
| **Problem or issue** | Whether pretrained foundation models or mechanistic metabolic models make tumour transcriptomes more useful for cancer survival prediction. |
| **What is already known** | Both have been proposed as better representations than raw expression. Flux-based and embedding-based prognostic models have been reported separately, without shared folds, a fairly fitted clinical baseline or controls that isolate mechanism. |
| **What this paper adds** | A pre-registered head-to-head comparison in {{v:cohorts/n}} cancer types: neither representation adds discrimination beyond age, sex and stage; flux signal equals that of the underlying metabolic genes and of shuffled networks; and apparent differences between omics representations can come from penalising clinical covariates. |
| **Who would benefit** | Developers and evaluators of clinical prediction models built from omics data, and researchers using metabolic models or foundation-model embeddings as features. |

%% credit
Conceptualization, Methodology, Software, Formal analysis, Investigation, Data curation, Visualization, Writing – original draft, Writing – review & editing, Project administration.

%% competing
The author declares no known competing financial interests or personal relationships that could have appeared to influence the work reported in this paper.

%% funding
This research did not receive any specific grant from funding agencies in the public, commercial, or not-for-profit sectors.

%% ai
During the preparation of this work the author used Claude (Anthropic), a large language model, as a coding and writing assistant: to write and debug the analysis code, produce figures and documentation, and draft and edit the manuscript, under the author's direction and within the pre-registered protocol. After using this tool, the author reviewed and edited the content as needed and takes full responsibility for the content of the published article.
