# Novel Statistical Model for Allele-Specific Expression (ASE) Detection

**Goal:** design, implement, and benchmark a new statistical model for ASE detection (single-cell and/or bulk) that significantly outperforms existing tools (scDALI, Airpart, DAESC) on real datasets.

You are an autonomous research agent. Work in the phases below, in order, and iterate until the goal is met. Be rigorous, reproducible, and concise.  

---

## 0. Project layout (create and keep organized)

```
sc2_project/
├── README.md                  # this file (do not edit)
├── nihms-2011184-2.pdf        # methods paper (read first)
├── PROGRESS.md                # timestamped log (see §7)
├── environment.yml            # exported conda env
├── literature/                # notes: ase_challenges.md, methods_summary.md, refs.bib
├── data/
│   ├── raw/                   # downloaded, untouched
│   ├── processed/             # count matrices, allele tables
│   └── DATASETS.md            # source, accession, URL, size, cell/sample count, why chosen
├── methods/
│   ├── baselines/             # wrappers/runners for scDALI, Airpart, DAESC, etc.
│   └── novel/                 # v1, v2, ... of the new model (code + model spec md each)
├── simulations/               # simulation framework and results
├── benchmarks/                # comparison scripts and result tables
├── figures/                   # all figures (PDF + PNG, 300 dpi), named fig_<topic>_<version>.*
└── logs/                      # raw run logs
```

## 1. Read the methods paper

Read `nihms-2011184-2.pdf` fully. For **each package** it covers (at minimum scDALI, Airpart, DAESC) write a short entry in `literature/methods_summary.md`:

- What it models (likelihood, link, random effects, dispersion, priors, clustering, cell-state handling).
- Inputs/outputs, scalability, test statistic used.
- **Statistical strengths** and **statistical weaknesses** (e.g., overdispersion handling, mapping/reference bias, genotype/phasing uncertainty, sparse counts, zero inflation, sample vs. cell-level dependence/pseudoreplication, multiple testing, power at low coverage, dynamic/continuous cell-state effects, individual-level heterogeneity).
- Failure modes reported in the paper's benchmarks.

Keep each entry to ≤ 13 lines. End with a comparison table (method × property).

## 2. Set up the environment

Create a dedicated conda env (e.g., `ase-novel`) and install **all** of: **scDALI, Airpart, DAESC**, plus their dependencies (Python + R as needed; Airpart/DAESC are R). Also install: numpy, scipy, pandas, statsmodels, scanpy/anndata, PyTorch or JAX (for custom likelihoods), pymc/numpyro (optional), rpy2, matplotlib, seaborn, jupyter.

- Export the env to `environment.yml`; record versions in `PROGRESS.md`.
- **Core baselines are exactly three: scDALI, Airpart, DAESC** (the most recent and relevant). Do not add others by default. Add a further method only if, after literature review, it is a genuinely strong, novel, recent competitor (state-of-the-art, actively used, and meaningfully different in modelling), and justify the inclusion in `PROGRESS.md`. Older/generic approaches (e.g., MBASED, plain beta-binomial GLMM, binomial tests) may be used only as sanity-check references, never as primary comparators.

## 3. Deep literature review on ASE (most recent first)

Search the most recent literature (2023 → present; preprints included: bioRxiv/medRxiv, PubMed, Nature/Cell/Genome Biology/Nat. Methods/Nat. Genet.) and write `literature/ase_challenges.md` covering in depth:

- Core ASE challenges: reference/mapping bias, allelic dropout and ambient RNA, phasing/genotype error, low coverage & sparsity, overdispersion, zero inflation, technical vs. biological allelic imbalance, imprinting and X-inactivation (random vs. skewed), cell-type/state-specific and dynamic ASE, haplotype-level vs. SNP-level aggregation, multi-individual hierarchical structure, sample-level pseudoreplication, calibration of p-values/FDR, power vs. coverage, long-read and spatial ASE.
- What current tools fail to do, and what is considered an open problem.
- For each challenge: biological cause, statistical consequence, and any proposed solution.
- Cite everything (`literature/refs.bib`).

## 4. Datasets (deep search, then acquire ≥ 2)

Investigate thoroughly and document in `data/DATASETS.md`:

1. **Datasets used to benchmark scDALI, Airpart, DAESC** (from the paper and their original publications); note which tool each was designed for and what its limitations are.
2. **Other relevant datasets**: public repositories (GEO, SRA/ENA, ArrayExpress, EGA, dbGaP, CELLxGENE, Zenodo, GTEx, 1000G, Human Cell Atlas, F1 hybrid mouse/crosses, iPSC-derived cohorts, Perturb-seq with genotypes).
3. **Recent single-cell papers** to mine for suitable data (check data-availability statements):
   - https://www.nature.com/articles/s41586-026-10721-2
   - https://www.nature.com/articles/s41586-026-11173-4
   - https://www.nature.com/articles/s41586-026-10438-2
   - plus any other recent papers/databases you identify.

For each candidate record: accession, tissue/organism, assay, #individuals, #cells, genotype/phasing availability, access restrictions, ground truth availability (known imprinted genes, X-linked genes, validated eQTL/ASE), and fit for the task.

**Dataset selection criteria (choose deliberately, not by convenience).** The datasets must allow a fair, valid, head-to-head comparison of the new model against scDALI, Airpart and DAESC, and support solid conclusions. Before choosing, score every candidate against these criteria in `data/DATASETS.md` (table with justification) and explain why the final picks were selected and others rejected:

- **Compatible with all three baselines on identical inputs:** allele-resolved counts (ref/alt or haplotype-level) per cell and SNP/gene, with genotypes/phasing, in a format each tool can legitimately consume. Check each tool's input and design assumptions (e.g., scDALI needs cell-state structure; Airpart needs cell-type/group and multi-individual structure; DAESC needs multi-individual, multi-cell-type data with random effects). The dataset must be one where each baseline is applied as intended, so no tool is handicapped.
- **Exercise the features that differentiate the methods** (multi-individual structure, cell types/states, dynamic or continuous state effects, adequate cells per individual and coverage per SNP), so differences in performance are interpretable.
- **Reliable ground truth or strong proxies:** positive controls (known imprinted genes, X-linked genes under skewed/random XCI, validated allelic eQTLs, F1 hybrid designs with known genotype) and negative controls (autosomal, non-imprinted genes). Prefer designs where the true allelic ratio is known or independently validated.
- **Statistical power and size:** enough individuals, cells, and informative het SNPs for stable estimates and confidence intervals; sufficient replication to subsample/downsample.
- **Independence and diversity:** the two datasets should differ in biology/technology (e.g., species/cross vs. human cohort; 10x vs. plate-based) so conclusions generalize. At least one may be a dataset already used by the baseline papers (for reproducing their reported results as a sanity check); at least one should be new/unseen by them.
- **Quality and accessibility:** open access, documented, with adequate QC; avoid datasets with heavy confounding (batch, mapping bias uncorrectable) unless it is the property being tested.
- **Verification step:** before benchmarking, reproduce a published result of at least one baseline on the chosen data (or on its original data) to confirm the pipeline is correct.

**Deliverable:** download and process **at least 2 significant datasets selected under the criteria above**, on which all models are comparable (prefer: one with ground-truth-like signal such as F1 hybrid / imprinting / X-inactivation, and one human multi-individual scRNA-seq with genotypes and cell-state/dynamic structure). Prefer open-access data; if controlled-access, skip and choose another. Save in `data/raw/` and `data/processed/`, with a QC report (coverage per SNP, het sites, allelic ratio distributions).

## 5. Design a novel statistical model

Build a **new** ASE model, not a re-run of existing ones. It may be beta-binomial-based, but must be a genuinely new variant that **synergistically combines strengths of the existing methods** and **adds at least one new parameter/component** modelling something currently unmodelled. Ideas (choose, combine, or invent better):

- Beta-binomial / Dirichlet-multinomial with **cell-/SNP-specific dispersion** and **zero-inflation or allelic-dropout parameter**.
- **Reference/mapping-bias parameter** estimated per SNP or per sample (shared across cells), separating technical from biological imbalance.
- **Hierarchical structure**: individual → gene → haplotype → SNP → cell, with random effects (DAESC-like) plus **continuous cell-state / pseudotime smooth effects** (scDALI-like) and **cell-type clustering/shrinkage** (Airpart-like).
- **Ambient RNA / contamination** parameter; **genotype/phasing uncertainty** as latent variable (soft haplotype assignment).
- Empirical-Bayes shrinkage across genes; calibrated testing (permutation/parametric-bootstrap/score tests) for correct FDR.
- Efficient inference (EM, variational, or autodiff MLE with Laplace approximation) that scales to 10⁵–10⁶ cells.

For every version in `methods/novel/vN/`:
- `MODEL.md`: generative model, likelihood, parameters (with **biological meaning of each** and **statistical justification**), priors, inference algorithm, test statistic, assumptions, limitations, and how it differs from each baseline.
- Code, unit tests, and a minimal usage example.

## 6. Validate, benchmark, iterate

1. **Simulation first** (`simulations/`): simulate data with known truth (varying coverage, overdispersion, dropout, mapping bias, #individuals, #cells, effect size, dynamic/cell-type-specific ASE, null calibration). Report type-I error calibration (QQ plots), power/ROC/PR, FDR control, effect-size estimation error, and runtime/memory.
2. **Real data** (≥ 2 datasets from §4): run the new model and **scDALI, Airpart and DAESC** (plus any justified extra baseline from §2) on identical inputs, using each tool as its authors intend and with equivalent filtering/FDR control. Draw conclusions only where the comparison is valid (e.g., flag cases where a baseline is not designed for the data structure). Compare: number/overlap of discoveries at fixed FDR, recovery of known imprinted/X-linked genes (positive controls), false positives on autosomal non-imprinted genes (negative controls), concordance with eQTL, replication across individuals/datasets/subsamples, robustness to downsampling, runtime.
3. **Decision rule:** the new model must beat the best baseline on pre-defined metrics (state them in `PROGRESS.md` **before** running) with statistical support (e.g., bootstrap CIs). 
   - If it **fails**, diagnose why (use the failure analysis to inform the biology/statistics), design **v(N+1)** with a revised/added parameter or structure, and repeat §5–§6.
   - Continue until it clearly outperforms, or until you can document a thorough negative result with analysis.
4. Never tune on the test metric alone; keep a held-out dataset or split. Fix random seeds.

## 7. Progress log (`PROGRESS.md`)

Append an entry after **every meaningful step** (never rewrite history). Format:

```
## [YYYY-MM-DD HH:MM] <short title>
- **Did:** what was run/built (1–3 lines, with file paths).
- **Why:** goal of the step.
- **Model/biology/statistics:** concise explanation of the model or method being tested—what each parameter represents biologically, the likelihood/test used, assumptions.
- **Result:** key numbers, figures (link to `figures/...`), pass/fail vs. pre-defined criteria.
- **Next:** decision/next step.
```

Also keep a top "Status" block (current version, best results table, open issues). Write succinctly but include every biological and statistical detail needed to understand and reproduce each model tested.

## 8. Figures (publication quality)

Generate meaningful figures into `figures/` (PDF + PNG, labeled axes, consistent palette, colorblind-safe, legends, n stated). At minimum:

- Method schematic: new model vs. baselines (what each parameter captures).
- Simulation: QQ/type-I error, power curves vs. coverage/#cells/effect size, ROC/PR, runtime scaling.
- Real data: allelic-ratio distributions/QC, volcano/Manhattan-style ASE plots, Venn/UpSet of discoveries vs. baselines, positive/negative control recovery, cell-state/pseudotime ASE trajectories for example genes, UMAP colored by allelic ratio, parameter estimate distributions (dispersion, dropout, mapping bias), downsampling robustness.
- Version-over-version improvement plot (v1 → vN vs. best baseline).

## 9. Rules of engagement

- Be succinct, precise, and evidence-based; cite sources; never fabricate results, accessions, or citations—verify every URL/accession.
- Keep raw data immutable; script every transformation; make runs reproducible (seeds, versions, one entry-point script per benchmark).
- Report negative results honestly.
- Final deliverable: `REPORT.md` summarizing the best model, its biological/statistical rationale, benchmark results vs. baselines, key figures, limitations, and how to run it.
- Ask if you have any relevant doubt