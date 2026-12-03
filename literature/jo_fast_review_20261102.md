# J/O redesign literature review

 and design rationale (verified 2026-11-02)
- scDALI (2021): null-only score tests and analytic quadratic-form reference motivate reuse; https://doi.org/10.1186/s13059-021-02593-8 .
- DAESC (2023): donor repeats and phase orientation require donor-aware models; https://doi.org/10.1038/s41467-023-42016-9 .
- spASE (2024): hierarchical smoothing and spatial effects are established; https://doi.org/10.1186/s13059-024-03317-4 .
- ASPEN, final publication 19 Dec 2025: moderated BB dispersion and distinct mean/variance targets; https://doi.org/10.1371/journal.pcbi.1013837 . Its F1 design is not silently substituted for multi-donor Cuomo inference.
- Simmons et al. (11 Apr 2026): donor effects, count recovery and mapping bias remain essential; https://doi.org/10.1186/s13059-026-04062-6 . No change to allele extraction is introduced here.
- DAESC+ (2026): GPU variational-EM and integrated preprocessing; https://pmc.ncbi.nlm.nih.gov/articles/PMC13169709/ and https://github.com/ITCUI-XJTLU/DAESC-GPU . Hardware acceleration alone does not remove 100000 repeated tests, and current allocations are CPU-only.
- Walther & Perry (2022): finite-sample scale calibration and a sparse weighted-Bonferroni scan; https://doi.org/10.1111/rssb.12549 and https://arxiv.org/abs/2008.06136 . Supports J's fast search correction, not a theorem that BB score components are exact.
- Liu & Xie (2020): analytic Cauchy combination tails; https://arxiv.org/abs/1808.09011 and https://pubmed.ncbi.nlm.nih.gov/33012899/ .
- Alsulami & Liverani (24 Oct 2025): count-data normal approximation and tail dependence can distort CCT; https://doi.org/10.1371/journal.pone.0334663 . This is why empirical calibration is retained.
- Dependent-test combination framework (Biometrics 2025): naive Cauchy is not universally exact; https://doi.org/10.1093/biomtc/ujaf001 .
- SAIGE/Meta-SAIGE and spaCRT show fast saddlepoint score calibration is possible in other likelihoods; https://doi.org/10.1038/s41588-025-02403-y and https://arxiv.org/abs/2407.08911 . Their Bernoulli/CRT cumulant generating functions cannot be copied as if they were the donor-integrated BB score CGF. A new unvalidated saddlepoint derivation is not introduced for this production replacement.
