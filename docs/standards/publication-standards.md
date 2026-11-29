# Publication Standards: Computational Biology / Bioinformatics

**Owner:** Publication Standards department, Geynius Research
**Compiled:** 29 November 2026, from the journals' own author pages and the primary papers for each standard. Every claim carries a numbered reference `[n]`. The references are at the end.
**Purpose:** To get our paper through editorial triage and peer review on the first submission at Nature Communications or a specialist computational biology journal.

> **How to use this document.** Work through the Executive Checklist before every submission. Each item points to the section that gives the detail and the source. Where a journal page could not be retrieved in full, the item is marked **VERIFY**. Re-check those items on the live page before submitting, because journal policies change.

---

## 0. Executive checklist (tick before submission)

### A. Scope, framing and claims
- [ ] The paper claims an advance that is *important to specialists in the field* (Nat Commun criterion) [1]. For a Methods paper, it shows a clear advance over the state of the art in a **side-by-side comparison on the same dataset** (Genome Biology) [20]. → §1.1, §2
- [ ] The title is ≤15 words. The abstract is ≤200 words with no references (Nat Commun) [2]. Other journals: Genome Biology abstract ≤100 words, unstructured [20]; PLOS CB abstract ≤300 words plus an Author Summary of 150–200 words [17]. → §1.1, §2
- [ ] The main text is ≤5,000 words, Methods ≤~3,000 words, each figure legend ≤350 words, ~70 references and ≤10 display items (Nat Commun guide values) [2]. → §1.1
- [ ] The paper offers biological interpretation or insight, not just metrics. PLOS CB requires new biological insight for Methods and Software articles [17]. → §4

### B. Data
- [ ] A **Data availability statement** is present, with accession codes or DOIs for every dataset generated *and* analysed [3]. → §1.3
- [ ] Mandatory-deposition data types are deposited **before submission** and accession numbers are in the paper: sequences → GenBank/ENA/DDBJ; reads → SRA/ENA; expression → GEO/ArrayExpress (MIAME-compliant); variants → dbSNP/dbVar/EVA; genotype+phenotype → dbGaP/EGA; proteomics → PRIDE; structures → wwPDB [3]. NARGAB returns non-compliant papers without review [23]. → §1.3, §3.2
- [ ] Datasets are cited formally in the reference list (author, title, repository, identifier; DataCite minimum) [3][13]. → §1.3
- [ ] For controlled-access human data, the statement gives the reason for control, the exact access conditions, the access contact, the response timeframe and any data-use restrictions [3]. → §3.7
- [ ] Source data (the numbers behind every plot) are ready as one sheet or file per figure [2]. → §1.3
- [ ] Data and metadata follow FAIR: a persistent ID, rich metadata, a licence and provenance [27]. → §3.3

### C. Code and software
- [ ] A **Code availability** section sits after Data availability and before References [3].
- [ ] The code is in a public repository (e.g. GitHub) **and** the exact version is archived in a DOI-minting repository (Zenodo, or Code Ocean). That DOI is cited in the reference list [3][13][20][21].
- [ ] The code has an OSI-approved licence. This is mandatory for Genome Biology tools and PLOS CB software [17][20], and encouraged by Nature [3].
- [ ] Code is available to editors and reviewers **at submission**. A Code Ocean capsule is optional at Nat Commun and generates private reviewer links [2][3].
- [ ] The repository includes a README with install and run instructions, tests, test data, worked examples, a pinned environment (lock file or container), fixed random seeds, and **one command to reproduce every figure and table**. This meets the "gold standard" of Heil et al. [28]. Nat Commun asks for "documentation including installation and running instructions, as well as tests, and use examples" [4]. → §1.4, §3.4
- [ ] Software versions and parameters for every third-party tool are reported in Methods [4][8].
- [ ] Trained model weights are deposited (Zenodo or a model zoo) [28].
- [ ] Bioinformatics (OUP) requires the archived version and test data URL in the abstract's availability section [13]. NAR requires software to stay available for ≥5 years [22]. A Bioinformatics Application Note requires ≥2 years [13].

### D. Machine-learning evaluation (the main reason computational papers are rejected)
- [ ] Train, validation and test splits are reported in detail, with numbers per split and class balance. Splits are released [4][24].
- [ ] **No leakage.** Preprocessing, imputation, normalisation, feature selection and oversampling are fit on **training data only**. There are no duplicates or homologs across splits, splits are grouped by patient or donor, and splits are temporal where relevant (Kapoor & Narayanan L1–L3) [26]. → §4.1
- [ ] For sequences, a homology or identity threshold is applied between train and test, and stated (Bioinformatics requirement; DOME) [13][24].
- [ ] Performance is reported on an **independent held-out test set**. Average cross-validation error alone is "insufficient". Leave-one-out-only papers are "editorially rejected" at Bioinformatics [13].
- [ ] There is **external validation** on an independent cohort or dataset where possible. Nat Commun "strongly encourage[s]" this [4].
- [ ] Baselines include **simple interpretable models** (e.g. logistic regression or random forest) **and** published state-of-the-art tools, run on the same data [4][24].
- [ ] An ablation study shows each component's contribution.
- [ ] Metrics have **confidence intervals** (e.g. bootstrap), and the significance of differences between methods is tested [24].
- [ ] Imbalanced data use suitable metrics, such as AUPRC alongside AUROC.
- [ ] A DOME table (Data / Optimization / Model / Evaluation) is filled in as a Supplementary Table [24].
- [ ] For a benchmarking paper, follow Weber et al. 2019's ten principles: neutral method selection, ground-truth or simulated data plus real data, default and tuned parameters, and versions [25]. → §3.5

### E. Statistics (Nature Reporting Summary items) [5]
- [ ] Exact *n* is given per group, with its unit (cells, donors, samples, independent runs).
- [ ] The paper states whether measurements come from distinct samples or are repeated measures.
- [ ] Each test is named, with one- or two-sided stated. Complex tests are described in Methods.
- [ ] Covariates, assumptions, normality checks and **multiple-comparison correction** are stated.
- [ ] Effect sizes, CIs, test statistics and degrees of freedom are reported, with **exact P values**.
- [ ] Every legend states what the **error bars** are (SD, SEM or 95% CI) and what *n* is [2][30].
- [ ] For Bayesian analyses, priors and MCMC settings are given.
- [ ] Sample size, data exclusions, replication, randomisation and blinding are disclosed, even when the answer is negative (Life sciences study design) [5].

### F. Figures (Nature house specs; see §5 for other journals)
- [ ] Width is **89 mm (single column)** or **183 mm (double column)**. Maximum height is **170 mm** [6].
- [ ] Text is **5–7 pt** in **Arial or Helvetica**. Panel labels are **8 pt bold, upright, lowercase a, b, c** [7].
- [ ] Main figures are vector files (**.ai / .eps / .pdf**) with editable text that is not outlined. Fonts are embedded as **TrueType 2 or 42**. In matplotlib, set `rcParams['pdf.fonttype'] = 42` [6][7].
- [ ] Bitmap/photographic images are **≥300 dpi, ideally ≥450 dpi** (450 dpi is the proof maximum). Never upsample [7].
- [ ] Line art that cannot be vector is **1,200 dpi**. Lines are **≥1 pt** [2].
- [ ] Colour mode is **RGB**, not CMYK [7].
- [ ] Axes have lines, ticks and labels with units in parentheses. There are no gridlines, drop shadows, patterns, 3-D effects or coloured text. Histogram y-axes are not truncated [2][7].
- [ ] Colours use a colour-blind-safe palette (Wong/Okabe–Ito). There are **no red/green pairs and no rainbow/jet** maps. Colour maps are perceptually uniform (viridis, cividis, batlow), and every colour map has a colour bar [6][2][29].
- [ ] Figures use scale bars, not magnification, with the length given in the legend [2][7].
- [ ] Extended Data figures are JPEG (preferred), TIFF or EPS, RGB, ≤300 dpi and ≤10 MB [6].
- [ ] Main figure files are ≤50 MB with linked components embedded [6].

### G. Integrity, ethics and declarations
- [ ] Images are minimally processed, adjustments are applied to the whole image, there is no cloning, and splices are marked. Unprocessed originals are retained [9].
- [ ] Human data have ethics approval (committee named), a consent statement, and reporting on sex/gender and race/ethnicity [5]. GDPR Art. 9 lawful basis applies to genetic data [33].
- [ ] An Author contributions statement uses CRediT roles (14 roles, ANSI/NISO Z39.104-2022) [31][14].
- [ ] A Competing interests statement is present, even if the answer is "none" [2].
- [ ] A funding statement is present [2].
- [ ] The corresponding author has an **ORCID** iD. Bioinformatics, BIB, NAR and PLOS CB require it **at submission** [2][10][13][17][22].
- [ ] LLM use is disclosed in Methods. LLMs are not authors and do not generate figures or images [2][11][13].
- [ ] Any preprint is posted on bioRxiv (CC-BY recommended) and disclosed in the cover letter. Related manuscripts under consideration are disclosed [2][32].
- [ ] The Nature **Reporting Summary** is completed (Life sciences) [5].
- [ ] The cover letter states the advance, why it matters, how it was validated and how the work is made available (PLOS CB asks for this explicitly) [17].
- [ ] Suggested reviewers are prepared: NARGAB requires ≥6 suggestions [23].

---

## 1. Nature Communications / Nature Portfolio

### 1.1 Editorial criteria and format
- Nat Commun "publishes high-quality research from all areas of the natural sciences. Papers published by the journal represent important advances of significance to specialists within each field" [1].
- There is a single research format, the **Article**. The suggested limits are: main text ≤**5,000 words** (excluding Abstract, Methods, References and legends); title ≤**15 words**; abstract ≤**200 words** with no references; Methods typically <**3,000 words**; legends ≤**350 words** each; references ~**70**; up to **10 display items**. Papers under 2,000 words get ≤4 display items [2].
- Structure: Introduction, Results (with subheadings), Discussion (no subheadings), Methods [2].
- Format at first submission is flexible: a single Word, LaTeX or PDF file of ≤30 MB [2]. The journal does not accept pre-submission enquiries [2].
- Required declarations: author contributions, competing interests, funding, and the corresponding author's ORCID [2][10].
- A source data file may be requested. It holds the numerical data behind graphs, as one sheet per figure [2].

### 1.2 Reporting Summary (life sciences)
The Reporting Summary is required for life-sciences research articles. It is shown to reviewers and **published with the paper** [3][5]. The April 2023 form [5] has these sections:
- **Statistics.** Confirm each of: exact sample size (n) per group with its unit; distinct vs repeated measures; the test used and whether it is one- or two-sided; covariates; assumptions and corrections (normality, multiple comparisons); central tendency and variation (SD, CI); test statistic, CI, effect size, d.f., and "*P* values as exact values whenever suitable"; Bayesian priors and MCMC settings; level of test in hierarchical designs; effect sizes (Cohen's *d*, Pearson's *r*).
- **Software and code.** Software used for data collection and data analysis. Custom code central to the paper must be available to editors and reviewers.
- **Data.** Accession codes, restrictions, and compliance for clinical or third-party data.
- **Human participants.** Sex and gender, race and ethnicity, population characteristics, recruitment, ethics oversight.
- **Life sciences study design** (disclose "even when the disclosure is negative"). Sample size, data exclusions, replication, randomization, blinding.
- **Specific materials and methods** (e.g. ChIP-seq, cell lines, clinical data, dual-use research of concern).

### 1.3 Data availability policy
- Every paper must have a data availability statement that makes access to the "minimum dataset" needed to "interpret, verify and extend the research" transparent [3].
- Repositories are preferred over large Supplementary files [3].
- The statement must cover both primary data and referenced datasets, with accession codes [3].
- **Controlled access:** the statement gives the reasons, the precise access conditions, the access contact, the response timeframe and any data-use restrictions. Editors may decline a paper if restrictions are "unduly prohibitive" [3].
- **Third-party data:** state the restrictions and the provider. Make the data available to reviewers if requested [3].
- **Data citation:** datasets go in the reference list (author, title, repository, identifier) [3].
- **Mandatory deposition table** [3]:

| Data type | Repository |
|---|---|
| Protein sequences | UniProt |
| DNA/RNA sequences | GenBank, DDBJ, ENA |
| DNA/RNA sequencing data | SRA, NCBI Trace Archive |
| Genetic polymorphisms | dbSNP, dbVar, EVA |
| Linked genotype and phenotype | dbGaP, EGA |
| Macromolecular structure | wwPDB, BMRB, EMDB |
| Gene expression (MIAME-compliant) | GEO, ArrayExpress |
| Proteomics | PRIDE |

### 1.4 Code availability and code peer review
- Previously unreported custom code central to the claims must be available to editors and reviewers on request. Editors may decline a paper if important code is unavailable [3]. Nat Commun requires it **at submission** [2].
- A "**Code availability**" section goes after Data availability and before References [3].
- Best practice is to deposit code in a **DOI-minting repository such as Zenodo or Code Ocean**, cite it, version it, and use an OSI-approved licence [3].
- **Code peer review:** Nature journals peer-review custom code or software that is central to the manuscript. **Code Ocean** is an optional free service that provides a reproducible run, private reviewer links and a public DOI on acceptance [2][3].
- The Nat Commun *Guidance on reproducibility for papers using computational tools* [4] says:
  - *Custom code:* validate results with comparisons against standard approaches. Openly share the code with "installation and running instructions, as well as tests, and use examples".
  - *Existing software:* give versions and input files.
  - *ML / data-driven work:* state the pre-processing steps and biases; report the "train-test-validation splits... in detail"; use an "external independent validation dataset" (strongly encouraged); compare "with simple interpretable models and other benchmark machine learning works".

### 1.5 Figure preparation
See §5 for the consolidated specs [2][6][7].

### 1.6 Image integrity
- Images should be minimally processed. Brightness and contrast changes must apply to the whole image and equally to controls. Cloning or healing tools are unacceptable. Images from different times or places must not be combined without demarcation. Editors may screen images and request unprocessed files [9].
- Gels and blots: mark spliced lanes, run loading controls on the same blot, and submit unprocessed originals [9].
- List acquisition and processing software and settings in Methods [9].

### 1.7 Authorship, AI and identifiers
- Authorship criteria: substantial contribution, approval of the final version, and accountability [11].
- The corresponding author must provide an ORCID iD [10][2].
- LLMs cannot be authors, and LLM use must be documented in Methods [2]. Springer Nature's AI policy is risk-tiered:
  - *Permitted with disclosure:* language polishing and data cleaning.
  - *Permitted with oversight:* analytic suggestions and summaries.
  - *Prohibited:* assigning authorship to AI, creating photorealistic images (deepfakes), and uploading manuscripts to unsecured AI systems [12].

---

## 2. Specialist journals

### 2.1 Bioinformatics (Oxford University Press) [13]
- **Article types:**
  - *Original Paper:* ≤7 pages, about 5,000 words. "Actual biological data must be used"; simulated-only data is accepted only if extremely well justified.
  - *Application Note:* ≤4 pages, about 2,600 words or 2,000 words plus one figure. Covers software, databases or servers; the application name goes in the title; trivial utilities are not accepted.
  - *Review:* 3–8 pages, mostly commissioned.
- About 30% of submissions are accepted. Less significant papers are returned without review.
- **Software requirements:**
  - Provide a self-contained implementation with test data and documentation of all parameters.
  - Keep it freely available at stable URLs without access requests.
  - Archive the version and test data (Zenodo, Figshare, Software Heritage, CRAN, Bioconductor) and put the URL in the abstract's availability section.
  - Application Note software must stay available for ≥2 years.
  - Open source and non-proprietary languages are encouraged, and Code Ocean is encouraged.
- **Web servers:** no login, HTTPS, test data, tutorial, and ≥3 years of maintenance.
- **Machine learning requirements (strict):**
  - Include a dedicated subsection on training data, cross-validation and an **independent test set**.
  - Explain how **homology** is handled so that train and test sets have no near-identical examples.
  - **Leave-one-out is editorially rejected** without special justification.
  - Cross-validation average alone is insufficient.
- **Data:** all underlying data must be public, with a data availability statement and data citations (DataCite). Explain how to reproduce the results and figures.
- **ORCID** is required at submission. **CRediT** roles are selected at submission.
- **LLM policy:** disclose use in the cover letter and in Methods or Acknowledgements. Drafting the paper from prompts is prohibited, and LLMs cannot be authors.
- **Abstract:** the structured *Motivation / Results / Availability and implementation / Contact / Supplementary information* format is long-standing, but the official page could not be fully retrieved. **VERIFY** the current headings and word limit (third-party guides cite ~150 words) [13][34].
- **Accessibility:** follow C4DISC guidelines for figures [13].

### 2.2 Briefings in Bioinformatics (OUP) [10b]
- Peer review is single-anonymised, usually with three reviewers. Time to first decision is about 20 days.
- A data availability statement is required. Data and code go in DOI repositories (Zenodo, Dryad, Figshare, Code Ocean, etc.) and are cited.
- ORCID is required for submitting authors. Conflicts of interest must be disclosed.
- LLM policy is the same as Bioinformatics.
- Disclose related preprints and papers.
- Figures follow C4DISC accessibility guidance.
- **VERIFY** on the live page: article types (Review, Problem Solving Protocol, etc.), word limits, "Key Points" and author-biography requirements. The "Preparing your manuscript" section could not be retrieved.

### 2.3 PLOS Computational Biology [17][18]
- **Length:** no word or figure limits. Abstract ≤**300 words**.
- **Author Summary** is mandatory: **150–200 words**, non-technical, first person, distinct from the abstract.
- **Data:** all data underlying the findings must be fully available, with a Data Availability Statement. "Data not shown" is not accepted.
- **Code is mandatory:** author-generated code must be publicly available without restriction, ideally in a DOI repository, with a licence (OSI encouraged).
- **Methods articles:** "outstanding methods of exceptional importance" that provide new biological insight, with wide adoption or promise of it. Enhancements must bring exceptional new capability. The cover letter must explain the innovation, validation and availability.
- **Software articles:** <3,500 words. The software must be widely adopted or promise to be. Source code must be anonymously downloadable under an OSI licence, with documentation covering build, install, use and test-on-supplied-data. The archive is a supplementary file <100 MB. Reviewers must be able to reproduce the results.
- **Benchmarking articles:** benchmark an active research area; select tools comprehensively or judiciously; exclude the authors' own tools; state training conditions; make input and expected-output datasets freely reusable.
- **Declarations:** CRediT is mandatory (≥1 role per author). The corresponding author needs an ORCID. Competing interests are declared.
- **Reporting guidelines:** MIAME, STARD, STROBE, CONSORT/TREND, PRISMA and ARRIVE where relevant.
- **Figures (PLOS-wide)** [18]: **TIFF or EPS only**, **300–600 dpi**, width **789–2250 px** (6.68–19.05 cm), max height 22.23 cm, **Arial, Times or Symbol at 8–12 pt**, RGB, LZW-compressed TIFF, flattened, <10 MB. Check files with PLOS's NAAS tool.

### 2.4 Genome Biology (BMC / Springer Nature) [20][21]
- **Method article criteria:** "novel methods that are shown to be a clear advance over existing state-of-the-art methods in a side-by-side demonstration".
  - Computational superiority must be shown "using the same dataset".
  - Where possible, benchmark on **synthetic or ground-truth data** and demonstrate utility on **real data**.
  - Biological insight is not required but helps.
- **Abstract:** ≤**100 words**, unstructured, no references. Three to ten keywords.
- **"Very strict open access, open source and open data policy."** In-house scripts go in a public repository or the supplement. Tools need a public repository with an **OSI-compliant licence**, and the manuscript version should be archived with a DOI and cited. Provide private reviewer links to data at submission.
- Third-party data used must also be available as a condition of publication.
- Declarations follow BMC style: ethics approval and consent, availability of data and materials, competing interests, funding, and authors' contributions.

### 2.5 Nucleic Acids Research (NAR) [22]
- **Article types:** standard Research articles, Methods, Critical Reviews/Perspectives, Database (issue) and Web Server (issue). All require "originality, timeliness, significance, and scientific excellence".
- All data and code must be available **at submission**. Repository priority is subject-specific, then generic DOI, then supplement.
- Software must be freely available as executables (Linux, Windows, macOS), source or a web server, for **≥5 years**. Code is deposited in Zenodo or FigShare with a DOI by revision or acceptance. An OSI licence is encouraged.
- Resources must be free without login and maintained ≥5 years at the same URL. ORCID is required at submission.
- **Database issue** [22b]:
  - Length: 4–5 pages for a new database; updates 4–6 pages and ≥18 months after the previous paper.
  - The database must be "substantially better than similar resources".
  - A mandatory graphical abstract: 5:2 aspect ratio, ≥127×50 mm, TIF/EPS/PDF, 300–600 dpi, sans-serif 12–16 pt.
  - Suggest six independent referees.
- **VERIFY** the standard-article abstract limit (third-party guides say ≤200 words) and the figure resolution on the live "Manuscript preparation" page.

### 2.6 NAR Genomics and Bioinformatics (NARGAB) [23]
- Scope: novel methods and/or biological findings, including **re-analysis of public data**. Reproducibility is a "major focus", and standard papers follow the NAR guidelines.
- Data and software must meet **FAIR**. The open-source policy is strict: novel bioinformatics components must be open source.
- Non-compliance with data deposition means the paper is **returned without review**. Data must be deposited **before submission**: ChIP-seq and RNA-seq, raw HTS reads, sequences, structures, proteomics, and software/source code.
- Standards: **ENCODE** (genome-wide), **MIAME** (microarray), **MIQE** (qPCR).
- Software is cited per FORCE11. Authors must suggest **≥6 reviewers**.

---

## 3. Community standards

### 3.1 DOME (supervised ML in biology) [24]
Walsh et al., *Nat Methods* 18, 1122–1127 (2021). DOME came from the ELIXIR ML Focus Group. Address each item in Methods and give a Supplementary DOME table.
- **Data**
  - Provenance, and *N* per class.
  - Split sizes and a separate validation set.
  - **Redundancy between splits:** how independence was enforced, e.g. pairwise identity < X%.
  - Distribution plots for each split.
  - Public release of the data **and the splits**, with a licence.
- **Optimization**
  - Algorithm, and why a new one was chosen.
  - Meta-predictor independence.
  - Encoding.
  - Number of parameters *p*, and how it was chosen.
  - Number of features *f*, and **feature selection on training data only**.
  - How over- and underfitting were ruled out (p ≫ N or f > 100).
  - Regularisation.
  - Release of hyperparameters, schedule and model files.
- **Model**
  - Interpretability.
  - Classification or regression.
  - Execution time per prediction.
  - Software availability (source, container, web server, licence).
- **Evaluation**
  - Method (CV, independent set, experiments).
  - Representative metrics.
  - **Comparison to public methods on benchmark datasets and to simpler baselines.**
  - **Confidence intervals and significance.**
  - Raw evaluation files available.

### 3.2 MIAME / MINSEQE [15][16]
- **MIAME** (Brazma et al., *Nat Genet* 2001) has six elements:
  1. Raw data.
  2. Final processed (normalised) data.
  3. Sample annotation and experimental factors.
  4. Experimental design, including replicate structure.
  5. Array annotation.
  6. Laboratory and data-processing protocols.
- **MINSEQE** (v1.0, 2012; Zenodo 10.5281/zenodo.5706412) has five elements:
  1. Biological system, samples and variables.
  2. Read sequences with quality scores (FASTQ).
  3. Final processed data.
  4. Experiment summary and sample–data relationship table.
  5. Protocols: extraction, library preparation, instrument, alignment, filtering and analysis.
- Nature requires expression data to be MIAME-compliant [3]. Use GEO or ArrayExpress submissions to meet both.

### 3.3 FAIR principles [27]
Wilkinson et al., *Sci Data* 3, 160018 (2016).
- **F1–F4:** a globally unique persistent ID; rich metadata; metadata that include the ID; indexing in a searchable resource.
- **A1–A2:** retrievable by ID over an open, free protocol, with authentication where needed; metadata persist even if the data do not.
- **I1–I3:** a formal shared language; FAIR vocabularies; qualified references.
- **R1:** rich attributes, a clear **licence** (R1.1), **provenance** (R1.2) and **community standards** (R1.3).

### 3.4 Ten Simple Rules and reproducibility tiers
- **Sandve et al. 2013, *PLoS Comput Biol* 9:e1003285 — Ten Simple Rules for Reproducible Computational Research** [19]:
  1. Track how every result was produced.
  2. Avoid manual data manipulation.
  3. Archive exact versions of external programs.
  4. Version-control all scripts.
  5. Record intermediate results in standard formats.
  6. Note random seeds.
  7. Store the raw data behind plots.
  8. Use hierarchical output.
  9. Connect text statements to results.
  10. Give public access to scripts, runs and results.
- **Rougier et al. 2014, *PLoS Comput Biol* 10:e1003833 — Ten Simple Rules for Better Figures** [29b]:
  1. Know your audience.
  2. Identify your message.
  3. Adapt to the medium.
  4. Captions are not optional.
  5. Do not trust the defaults.
  6. Use colour effectively.
  7. Do not mislead.
  8. Avoid chartjunk.
  9. Message trumps beauty.
  10. Get the right tool.
- **Heil et al. 2021, *Nat Methods* 18, 1132–1135 — reproducibility standards for ML in life sciences** [28]:
  - *Bronze:* data, models and code are public, with code archived (e.g. GitHub→Zenodo) and trained weights deposited.
  - *Silver:* bronze, plus a one-command dependency install, documented run order, OS and resources, and deterministic randomness.
  - *Gold:* silver, plus the **entire analysis reproducible with a single command**.
  - **Our target: Gold.**

### 3.5 Benchmarking (Weber et al. 2019, *Genome Biol* 20:125) [25]
The ten principles:
1. Purpose and scope.
2. Method selection.
3. Dataset selection or design (simulated and real).
4. Parameters and software versions.
5. Key quantitative metrics.
6. Secondary measures (runtime, scalability, usability).
7. Interpretation and recommendations.
8. Publication of results.
9. Enabling future extensions.
10. Reproducible-research practice.

Principles 1, 2, 3 and 5 are rated most essential. Avoid the "self-assessment trap" by tuning competitors as fairly as our own method.

### 3.6 Clinical prediction / AI reporting (if any human or clinical prediction is involved)
- **TRIPOD+AI** (Collins et al., *BMJ* 2024;385:e078378): a **27-item** checklist, plus TRIPOD+AI for Abstracts. It covers regression or ML prediction models (development, validation, updating) and **replaces TRIPOD 2015** [35][36].
- **TRIPOD-LLM:** an LLM extension with 19 main items [36].
- **CONSORT-AI** (Liu et al., *Nat Med* 2020;26:1364–1374): 14 new items for RCTs of AI interventions. **SPIRIT-AI** adds 15 items for trial protocols [37].
- Relevant only if we run a trial. Note it for completeness.

### 3.7 Human data ethics: GDPR, dbGaP, EGA
- **GDPR Art. 9(1)** names "genetic data" as a special category. Processing is allowed for scientific research under Art. 9(2)(j) with Art. 89(1) safeguards [33].
  - Document the lawful basis, pseudonymisation and the data management plan.
- **dbGaP (US):** submission needs an **Institutional Certification** signed by the PI and an institutional official, plus IRB review. Users obtain access through a **Data Access Committee** with a Data Use Certification [38].
- **EGA (Europe):** controlled access is governed by the submitter's own Data Access Committee and Data Access Policy. The EGA page was not retrievable. **VERIFY** at ega-archive.org.
- Nature requires linked genotype and phenotype data in such controlled repositories. It also requires the access conditions to be described precisely [3].
- bioRxiv does not allow images that identify individuals, and blurring is not enough. Clinical research belongs on medRxiv [32].

### 3.8 Preprints, ORCID, CRediT, competing interests
- **bioRxiv** [32]:
  - Only complete research articles. Bare software announcements or simple public-data analyses "without detailed methods" are generally not accepted.
  - Screening takes about 72 hours.
  - Licence options run from none to CC0. We recommend CC-BY.
  - Revisions keep the same DOI. Preprints cannot be removed, only withdrawn.
  - Post **before** journal publication.
  - B2J direct transfer is available to more than 249 journals.
  - Nat Commun accepts preprints ("unrefereed web preprints do not compromise novelty") [2].
- **ORCID:** see §0G.
- **CRediT** has 14 roles [31]: Conceptualization, Data curation, Formal analysis, Funding acquisition, Investigation, Methodology, Project administration, Resources, Software, Supervision, Validation, Visualization, Writing – original draft, Writing – review & editing.
- **Competing interests:** a statement is required for all Nat Commun content and published even if none [2].
- **Funding:** in a separate statement, not in the Acknowledgements [2].

---

## 4. Why reviewers reject computational biology papers (and our countermeasure)

| # | Rejection reason | Source | Our countermeasure |
|---|---|---|---|
| 1 | **Data leakage**: preprocessing or feature selection on the full data; duplicates or homologs across splits; non-independent samples (same patient); temporal leakage; illegitimate proxy features | Kapoor & Narayanan's 8 leakage types, found in ≥294 papers across 17 fields [26]; DOME [24]; Bioinformatics homology rule [13] | Pipeline objects fit on train only; grouped or homology-aware splits; a "model info sheet" in the Supplement [26] |
| 2 | **No independent or external validation** (CV only, or LOO only) | Bioinformatics: LOO editorially rejected, CV average insufficient [13]; Nat Commun encourages external validation [4] | Held-out test set frozen before modelling, plus ≥1 external cohort |
| 3 | **Weak or unfair baselines** | Nat Commun: compare with "simple interpretable models" and benchmark ML [4]; DOME [24]; Weber [25] | Logistic regression or random forest, the best published tool, and a naive baseline, all on identical splits with equal tuning budgets |
| 4 | **No ablation**, so the contribution of components is unclear | Standard reviewer expectation, implied by the DOME "Optimization" and "Evaluation" items [24] | Ablation table removing each module or feature group |
| 5 | **No statistics**: no CIs, no significance testing, P values not exact, error bars undefined | Reporting Summary [5]; DOME confidence item [24]; Cumming et al. [30] | Bootstrap CIs, paired tests (e.g. DeLong, Wilcoxon), FDR correction, exact P values, error bars defined in every legend |
| 6 | **No biological validation or interpretation** | PLOS CB: Methods must give new biological insight [17]; Bioinformatics: real biological data required [13]; Genome Biology: show real-data utility [20] | Feature attribution mapped to known biology (enrichment, literature), case studies, and where possible orthogonal or experimental validation |
| 7 | **Code or data unavailable** | Nature may decline [3]; PLOS CB mandatory [17]; NARGAB returns without review [23] | GitHub + Zenodo DOI + Code Ocean capsule at submission; all data deposited before submission |
| 8 | **Synthetic-only evaluation** | Bioinformatics [13]; Genome Biology wants simulated *and* real data [20] | Both |
| 9 | **Incremental advance / insufficient significance** | Nat Commun "important advances" [1]; ~30% acceptance at Bioinformatics with desk returns [13]; PLOS CB "exceptional new capabilities" [17] | Cover letter quantifying the advance; side-by-side comparison on the same data [20] |
| 10 | **Poor documentation or irreproducible software** | Nat Commun reproducibility guidance [4]; PLOS CB Software criteria [17]; Heil et al. [28] | Gold-standard one-command reproduction; tests; continuous integration |

---

## 5. Figures: consolidated specification

### 5.1 Nature Portfolio (our default target) [2][6][7]
| Spec | Value |
|---|---|
| Width | **89 mm** single column; **183 mm** double column |
| Max height | **170 mm** (leaves room for the legend) |
| Font | Sans-serif, **Arial or Helvetica**; Greek in Symbol; amino-acid sequences in Courier, 50 or 100 characters per line |
| Text size | **5 pt minimum, 7 pt maximum** |
| Panel labels | **8 pt, bold, upright, lowercase (a, b, c)** |
| Line weight | Thinnest line **≥1 pt** (Nat Commun guide; note that Nature's own figure guide does not state this) |
| Main figure format | Vector **.ai, .eps or .pdf** (preferred), editable, not outlined. Also accepted: layered PSD, .svg (plain), .ps, PPT→PDF, Excel. **Not accepted for main figures: .jpeg, .tiff, .png** (Nature figure guide) |
| Font embedding | TrueType **2 or 42** (not 3). In matplotlib, set `pdf.fonttype = 42` |
| Raster resolution | ≥**300 dpi**. Supply **≥450 dpi** for the best proof quality. Nat Commun's line-art fallback is **1,200 dpi** |
| Nat Commun bitmap minimum | TIFF ≥300 dpi; single column ≥1,040 px and double column ≥2,080 px wide (the Nat Commun page quotes 88 / 180 mm) |
| Colour | **RGB** (converted to CMYK for print) |
| File size | ≤50 MB for main figures; Extended Data ≤10 MB, JPEG/TIFF/EPS, ≤300 dpi |
| Graph rules | Axis lines and ticks; units in parentheses; no gridlines, patterns, drop shadows, decorative icons or coloured text; y-axes not truncated; white background; no 3-D "skyscraper" histograms |
| Scale bars | Not magnification factors; on a separate editable layer; length stated in the legend |
| Legends | ≤350 words; a title sentence, then panel descriptions; define error bars and *n* |

> **Conflict note.** The Nat Commun author page asks for **TIFF** for photographic images [2]. The Nature figure guide does not accept TIFF for *main* figures and wants vector or layered files [6]. **Rule for us:** build figures as vector PDF, and embed raster parts (micrographs, dense heatmaps) at ≥450 dpi inside the PDF. This meets both.

### 5.2 Other journals
- **PLOS (incl. PLOS CB)** [18]: TIFF or EPS; 300–600 dpi; width 6.68–19.05 cm; max height 22.23 cm; Arial, Times or Symbol at 8–12 pt; RGB; LZW compression; <10 MB. Our Nature-spec 5–7 pt text **is too small for PLOS**, so re-export at 8 pt minimum.
- **NAR Database graphical abstract** [22b]: 5:2 aspect, ≥127×50 mm, 300–600 dpi, sans-serif 12–16 pt.
- **Bioinformatics, BIB, NAR, NARGAB:** follow C4DISC accessibility guidance. **VERIFY** dpi and format on the live pages.

### 5.3 Accessibility and colour [6][2][29][29b]
- Nature asks for an accessible palette such as Wong 2011 (*Nat Methods* 8:441). The **Okabe–Ito / Wong** colours are:

  | Colour | Hex |
  |---|---|
  | Black | `#000000` |
  | Orange | `#E69F00` |
  | Sky blue | `#56B4E9` |
  | Bluish green | `#009E73` |
  | Yellow | `#F0E442` |
  | Blue | `#0072B2` |
  | Vermillion | `#D55E00` |
  | Reddish purple | `#CC79A7` |

- Nature: "Avoiding red/green combinations and **rainbow scales** helps readers with colour blindness". Use keys or keylines rather than describing colours in captions. Text contrast should be **>4.5:1** (the site targets WCAG 2.1 AA) [6].
- Nat Commun asks authors to recolour arbitrary **green–red heatmaps**. For fluorescence, use green/magenta, turquoise/red or yellow/blue [2].
- **Crameri, Shephard & Heron, *Nat Commun* 11:5444 (2020)** [29]:
  - Rainbow and jet maps distort data with uneven gradients. Yellow, the brightest colour, sits mid-scale, and green forms a wide flat band.
  - They are unreadable to people with colour-vision deficiency, which affects about 8% of men and 0.5% of women.
  - Use **perceptually uniform, perceptually ordered** maps: *batlow* and the Scientific colour maps, viridis, magma, cividis, cmocean or CET. These stay readable in greyscale.
  - **Always include a colour bar.**
- **Our rules:**
  - Sequential data: `viridis` or `cividis` (or batlow).
  - Diverging data: `vik` or `RdBu` centred on a meaningful zero.
  - Categorical data: Okabe–Ito, at most 8 colours.
  - Check every figure with a CVD simulator (e.g. Coblis or the Color Oracle tool) before submission.

### 5.4 Matplotlib preset (Nature)
```python
import matplotlib as mpl
mm = 1/25.4
mpl.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,          # editable, embedded TrueType [7]
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica"],
    "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6, "ytick.labelsize": 6,
    "legend.fontsize": 6, "axes.titlesize": 7,       # 5–7 pt [7]
    "axes.linewidth": 0.5, "lines.linewidth": 1.0,   # note: Nat Commun asks thinnest line >= 1 pt [2]
    "axes.grid": False, "savefig.dpi": 450,          # >=450 dpi raster parts [7]
    "axes.prop_cycle": mpl.cycler(color=["#000000","#E69F00","#56B4E9","#009E73",
                                          "#F0E442","#0072B2","#D55E00","#CC79A7"]),
    "image.cmap": "viridis",
})
# figsize=(89*mm, h) or (183*mm, h), h <= 170*mm ; panel labels: fontsize=8, fontweight="bold", lowercase
```
> If Nat Commun's ≥1 pt line rule applies at proof, raise `axes.linewidth` and the tick widths to 1.0.

---

## 6. Pre-submission workflow (owner: Publication Standards)
1. **Freeze the data splits** and record their hashes. Deposit raw data in the controlled or public repositories and obtain accessions.
2. **Lock the environment** (conda-lock, Docker or Apptainer, arm64- and x86-portable). Tag a release, archive it on Zenodo for a DOI, and build a Code Ocean capsule.
3. **Run the full pipeline with one command** on a clean machine (in CI, not locally) and confirm that every number in the paper regenerates.
4. Fill in the **DOME table**, the **leakage model info sheet**, the **Nature Reporting Summary**, and TRIPOD+AI if the work is a clinical prediction model.
5. **Figure QA:** dimensions, fonts, panel labels, colour-blind check, colour bars, error-bar definitions and *n* in legends.
6. **Statistics QA:** exact P values, test names and sidedness, multiple-testing correction, CIs.
7. **Declarations:** CRediT, competing interests, funding, ethics, ORCID, LLM disclosure, data and code availability statements.
8. Post the **bioRxiv preprint** (CC-BY) and submit, disclosing the preprint.
9. **Cover letter:** state the advance, its significance, validation, availability and suggested reviewers.

---

## References
1. Nature Communications — About the journal / Aims & Scope. https://www.nature.com/ncomms/about
2. Nature Communications — How to submit (formatting, figures, declarations, ORCID, Code Ocean, source data). https://www.nature.com/ncomms/submit/how-to-submit ; Article content type (word limits): https://www.nature.com/ncomms/submit/article
3. Nature Portfolio — Reporting standards and availability of data, materials, code and protocols. https://www.nature.com/nature-portfolio/editorial-policies/reporting-standards
4. Nature Communications — Guidance on reproducibility for papers using computational tools (PDF). https://www.nature.com/documents/Computational_tools_reporting_guidelines.pdf
5. Nature Portfolio — Reporting Summary (flat reference copy, April 2023). https://www.nature.com/documents/nr-reporting-summary-flat.pdf
6. Nature Research Figure Guide — Building and exporting figure panels (sizes, formats, accessibility, colour palette). https://research-figure-guide.nature.com/figures/building-and-exporting-figure-panels/
7. Nature Research Figure Guide — Preparing figures: our specifications (fonts, dpi, RGB, export). https://research-figure-guide.nature.com/figures/preparing-figures-our-specifications/
8. Sandve et al. — see [19] (record software versions).
9. Nature Portfolio — Image integrity and standards. https://www.nature.com/nature-portfolio/editorial-policies/image-integrity
10. Nature Portfolio — Authorship (ORCID, contributions). https://www.nature.com/nature-portfolio/editorial-policies/authorship
10b. Briefings in Bioinformatics — Instructions to Authors. https://academic.oup.com/bib/pages/General_Instructions
11. Nature Portfolio — Authorship criteria (as [10]).
12. Nature Portfolio — Artificial Intelligence (AI) editorial policy. https://www.nature.com/nature-portfolio/editorial-policies/ai
13. Bioinformatics (OUP) — Author guidelines. https://academic.oup.com/bioinformatics/pages/author-guidelines
14. Bioinformatics — CRediT taxonomy at submission (as [13]).
15. FGED — MIAME. https://www.fged.org/projects/miame/ ; Brazma A. et al. Nat Genet 29, 365–371 (2001). https://www.nature.com/articles/ng1201-365
16. FGED — MINSEQE. https://www.fged.org/projects/minseqe/ ; specification https://zenodo.org/record/5706412
17. PLOS Computational Biology — Submission guidelines (Author Summary, Methods/Software/Benchmarking, data and code policy). https://journals.plos.org/ploscompbiol/s/submission-guidelines
18. PLOS — Figures (specifications). https://journals.plos.org/plosone/s/figures
19. Sandve GK, Nekrutenko A, Taylor J, Hovig E. Ten Simple Rules for Reproducible Computational Research. PLoS Comput Biol 9(10): e1003285 (2013). https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1003285
20. Genome Biology — Preparing your manuscript: Method. https://genomebiology.biomedcentral.com/submission-guidelines/preparing-your-manuscript/method
21. Genome Biology — About (GitHub + Zenodo requirement). https://genomebiology.biomedcentral.com/about
22. Nucleic Acids Research — Author guidelines / General instructions. https://academic.oup.com/nar/pages/general_instructions ; https://academic.oup.com/nar/pages/author-guidelines
22b. Nucleic Acids Research — Submitting to the Database Issue. https://academic.oup.com/nar/pages/ms_prep_database
23. NAR Genomics and Bioinformatics — General instructions. https://academic.oup.com/nargab/pages/general_instructions
24. Walsh I. et al. DOME: recommendations for supervised machine learning validation in biology. Nat Methods 18, 1122–1127 (2021). https://www.nature.com/articles/s41592-021-01205-4
25. Weber LM et al. Essential guidelines for computational method benchmarking. Genome Biol 20, 125 (2019). https://pmc.ncbi.nlm.nih.gov/articles/PMC6584985/
26. Kapoor S, Narayanan A. Leakage and the reproducibility crisis in machine-learning-based science. Patterns 4, 100804 (2023). https://pmc.ncbi.nlm.nih.gov/articles/PMC10499856/
27. Wilkinson MD et al. The FAIR Guiding Principles for scientific data management and stewardship. Sci Data 3, 160018 (2016). https://www.nature.com/articles/sdata201618
28. Heil BJ et al. Reproducibility standards for machine learning in the life sciences. Nat Methods 18, 1132–1135 (2021). https://www.nature.com/articles/s41592-021-01256-7
29. Crameri F, Shephard GE, Heron PJ. The misuse of colour in science communication. Nat Commun 11, 5444 (2020). https://www.nature.com/articles/s41467-020-19160-7
29b. Rougier NP, Droettboom M, Bourne PE. Ten Simple Rules for Better Figures. PLoS Comput Biol 10(9): e1003833 (2014). https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1003833
30. Cumming G, Fidler F, Vaux DL. Error bars in experimental biology. J Cell Biol 177(1), 7–11 (2007). https://pmc.ncbi.nlm.nih.gov/articles/PMC2064100 ; see also Krzywinski M, Altman N. Error bars. Nat Methods 10, 921–922 (2013). https://www.nature.com/articles/nmeth.2659
31. NISO — CRediT (Contributor Roles Taxonomy), ANSI/NISO Z39.104-2022. https://credit.niso.org/
32. bioRxiv — FAQ. https://www.biorxiv.org/about/FAQ
33. GDPR Article 9 — Processing of special categories of personal data. https://gdpr-info.eu/art-9-gdpr/
34. Third-party summary of Bioinformatics formatting (used only for VERIFY items). https://manusights.com/blog/bioinformatics-formatting-requirements
35. Collins GS et al. TRIPOD+AI statement. BMJ 385, e078378 (2024). https://www.bmj.com/content/385/bmj-2023-078378 (open copy: https://epub.ub.uni-muenchen.de/116670/1/bmj-2023-078378.full.pdf)
36. TRIPOD Statement website (TRIPOD+AI, TRIPOD-LLM). https://www.tripod-statement.org/
37. Liu X et al. Reporting guidelines for clinical trial reports for interventions involving artificial intelligence: the CONSORT-AI extension. Nat Med 26, 1364–1374 (2020). https://pmc.ncbi.nlm.nih.gov/articles/PMC7598943 ; SPIRIT-AI: https://pmc.ncbi.nlm.nih.gov/articles/PMC7490785
38. NIH — How to register and submit a study in dbGaP (Institutional Certification). https://sharing.nih.gov/genomic-data-sharing-policy/submitting-genomic-data/how-to-register-and-submit-a-study-in-dbgap ; dbGaP about: https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/about.html
39. EGA — European Genome-phenome Archive (DAC and Data Access Policy). https://ega-archive.org/ (**VERIFY**: page not retrievable during compilation)

### Items still to verify on the live pages
- Bioinformatics: the current structured-abstract headings and word limit, and the figure dpi and format.
- Briefings in Bioinformatics: article types, word limits, Key Points, author biographies, figure specs.
- NAR (standard articles): the abstract limit (third-party sources say 200 words) and figure specs.
- EGA: the current DAC and DAP submission requirements.
