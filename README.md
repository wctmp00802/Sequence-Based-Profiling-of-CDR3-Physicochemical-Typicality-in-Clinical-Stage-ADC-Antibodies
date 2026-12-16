# Sequence-Based Profiling of CDR3 Physicochemical Typicality in Clinical-Stage ADC Antibodies

## Scope and interpretation notice

This profiler is exploratory. What it does is flag CDR3 profiles that sit far from a clinical-stage reference set, which is useful early in screening. It does not predict whether an antibody will be approved. A low score means look closer, not reject.

## Overview

This repository accompanies the thesis "Sequence-Based Profiling of CDR3 Physicochemical Typicality in Clinical-Stage ADC Antibodies." It contains the reference dataset, the scoring engine, the script that reproduces the manuscript statistics, and a Streamlit app called ADC-CDR3 Typicality Profiler.

The reference cohort is 98 antibody moieties from covalently conjugated ADCs that reached Phase 1 or later. Data cutoff is 2026-11-14, and the set covers 60 normalized target antigens.

Inclusion required a full-length heavy and light chain from public sequence databases. Antibody format was not a criterion on its own, but every antibody that cleared the sequence requirement was a full-length IgG, so the reference set is IgG only. Because the 14 descriptors are computed from the HCDR3 and LCDR3 loops alone, an scFv or Fab derived from the same VH/VL returns exactly the parent IgG's score (measured: 0 of 14 descriptors differ). Such a score is valid as CDR3 typicality but carries no information about the format itself; the properties that dominate fragment developability — aggregation propensity, thermostability, Fc-independent clearance, linker behaviour — lie entirely outside the descriptor set. Single-domain formats (VHH) are rejected outright, since no light-chain CDR3 can be extracted. Bispecifics are the one case that fails silently: only one VH/VL pair is scored and the engine cannot detect that a second arm exists.

Heavy-chain isotypes are 92 IgG1, 3 IgG2 and 3 IgG4. Light chains are 95 kappa and 3 lambda. By origin the set holds 71 humanized, 14 human and 13 chimeric antibodies. Payloads are 92 cytotoxic and 6 non-cytotoxic, two of the latter for non-oncology indications, so 92 \+ 6 \= 98\. Non-cytotoxic covalent payloads stay in, because what gets measured is the antibody and not the payload. Non-covalent conjugates were dropped while the database was being built. Covalent attachment needs particular residues to be reactive and reachable, so the two groups do not place the same demands on the antibody.

HCDR3 and LCDR3 come out of conserved FR4 anchoring. Each loop gets seven descriptors, so 14 in all. They are length, pI, net charge at pH 7.4, net charge at pH 6.0, GRAVY, aromaticity and instability index. Length is simply counted. The other six come from Biopython's ProteinAnalysis.

The charge shift ΔCharge \= Charge6.0 − Charge7.4 is computed but kept out of the model. It is a linear combination of two descriptors that are already in there, and each loop has its own, so adding the pair leaves the 16-variable covariance matrix rank-deficient by 2 (rank 14 of 16\) and pushes the condition number up to roughly 10¹⁶.

Scoring is an unsupervised leave-one-out (LOO) Mahalanobis distance turned into a percentile on a 1.00 to 10.00 scale by S \= 1 \+ 9p. Covariance is EmpiricalCovariance. Rank comes out full at 14/14 and the condition number is 224.4 on the correlation-matrix basis. Ties are compared with atol \= 1e-12.

Clinical-stage labels stay out of the fit. The mean, the covariance, the distance and the score transform are all computed without them, and the labels only appear afterwards when the scores are evaluated. There is no path by which a label can reach a score.

## Repository structure

```
.
├── 01_서열DB_v5.xlsx     # Cohort of 98 clinical-stage covalent ADC antibodies + audit log
├── adc_scorer.py         # Scoring engine: FR4 CDR3 extraction, QC, 12 frozen regression checks
├── reproduce_stats.py    # End-to-end statistical reproduction, 39 frozen checks
├── app.py                # Streamlit web application (ADC-CDR3 Typicality Profiler)
├── requirements.txt      # Pinned dependencies for exact numerical reproducibility
└── README.md
```

| File | Description |
| :---- | :---- |
| `01_서열DB_v5.xlsx` | Sequence database (98 × 40\) and curation audit log (10 entries). |
| `adc_scorer.py` | Sequence normalization (FASTA header stripping, bracketed UAA abbreviation expansion, N-terminal Met and heavy C-terminal Lys trimming). FR4-anchored HCDR3/LCDR3 extraction. Position-aware non-standard-residue handling. Constant-region isotype (IgG1–4, IgA1/2, IgD, IgE, IgM) and κ/λ QC. Unsupervised Mahalanobis scoring. Signed and Monte Carlo Shapley (600 permutations) contribution decomposition. Saturation diagnostics. Startup integrity check (7 items) and frozen regression suite (12 items). |
| `reproduce_stats.py` |  Single-script reproduction of the manuscript's inferential statistics (Table 3, global and 42-setting max-statistic grid permutations, within-target restricted permutations, bootstrap CIs, individual-score uncertainty, Figure 8 approved counterexamples (signed decomposition only), Supplementary Tables S1 and S2, label-definition sensitivity, origin null test) with 39 frozen assertions (33 numeric \+ 6 top-feature strings). |
| `app.py` | English-UI web profiler. Nucleotide, chain-swap and isotype-aware length pre-checks, SHA-1 input fingerprinting to prevent stale results, dual contribution views (signed default, Shapley auxiliary), CSV export, and automatic startup verification against frozen manuscript values. |
| `requirements.txt` | Pinned versions across biopython, scikit-learn, scipy, numpy, pandas, openpyxl, streamlit. |
| `README.md` | This document. |

## Why there is no .joblib model file

`app.py` and the command-line scripts fit the model straight from `01_서열DB_v5.xlsx` when they start, which takes about two seconds. Streamlit keeps it in `@st.cache_resource`, keyed on the file's modification time and size, and the integrity check runs on startup. With no saved model file, nothing can fall behind the spreadsheet without being noticed.

## Quick start and reproducibility

### 1\. Installation

Python 3.12 or later is required. The pinned numpy 2.5.3 and scipy 1.18.1 declare it. The frozen reference values were generated on Python 3.13.

```sh
git clone https://github.com/wctmp00802/Sequence-Based-Profiling-of-CDR3-Physicochemical-Typicality-in-Clinical-Stage-ADC-Antibodies.git
cd Sequence-Based-Profiling-of-CDR3-Physicochemical-Typicality-in-Clinical-Stage-ADC-Antibodies
python -m venv .venv && source .venv/bin/activate   # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

Pinned reference environment:

```
streamlit==1.67.0   biopython==1.88   scikit-learn==1.9.1   scipy==1.18.1
numpy==2.5.3        pandas==3.0.5     openpyxl==3.1.5
```

Versions are pinned, not lower-bounded.

Twelve of the 14 descriptors come out of Biopython's ProteinAnalysis, and only the two lengths are counted directly. The distance comes from scikit-learn's covariance estimators. If either library changes its implementation, the published scores move with it. So run `python adc_scorer.py` first whenever you upgrade something, and check that every regression item still passes. Do not commit a `requirements.txt` change without re-verifying the suite.

### 2\. Verify the scoring engine (12 frozen checks)

This runs FR4 extraction over all 98 antibodies, LOO scoring, the identical-clone check, and a full out-of-sample re-score of the database. The frozen assertions are checked at both `tie_tol=True`, which is the manuscript setting, and `tie_tol=False`.

```sh
python adc_scorer.py
```

### 3\. Reproduce the manuscript statistics (39 frozen checks)

```sh
python reproduce_stats.py           # full run, all 39 assertions verified
python reproduce_stats.py --quick   # reduced resampling; assertions skipped
```

## Fixed statistical protocol

**Seed.** 42, everywhere a bootstrap or a permutation is drawn.

**Resampling counts.** AUC bootstrap B \= 2,000 and global permutation B \= 10,000. The 42-setting max-statistic grid permutation runs B \= 20,000, the within-target restricted permutation B \= 10,000, and the individual-score refit bootstrap B \= 2,000.

**Empirical p-value.** p \= (count ≥ observed \+ 1\) / (B \+ 1).

**The 42-setting grid.** 7 descriptor sets × 3 covariance estimators (EmpiricalCovariance, MinCovDet, LedoitWolf) × 2 protocols (LOO and 10× repeated 5-fold CV with seeds 42–51). The folds are not stratified, and that is deliberate. Stratifying ties fold composition to the labels, and that breaks the null an exact permutation test needs, which is that distance does not depend on label. Stratifying moves the AUC by under 0.006 (Empirical 0.710 to 0.709, MinCovDet 0.684 to 0.689, Ledoit-Wolf 0.694 to 0.688), so nothing is lost either way. The reason for the choice is the test, not the number.

**Label definitions sit outside the grid.** `등급_단독_보수` was the pre-specified endpoint. The other five appear separately as outcome-definition sensitivity (AUC 0.589–0.720) and do not enter the multiplicity correction.

**Target-antigen normalization.** 64 raw strings drop to 63 once 7 line breaks and one Antigen Info tag are cleaned, which merges the two CD33 spellings. Three synonym pairs (HER2/ERBB2, TROP-2/TACSTD2, FOLR1 long and short) then bring it down to 60\.

### 4\. Launch the web profiler

```sh
streamlit run app.py
```

A red banner shows at the top of the page if the startup integrity check fails. When it passes there is no banner, and the verification line sits inside the Reference Model Info panel, which starts collapsed. If you do see the red banner, the scores on screen are not the manuscript scores, so do not pass them on.

## Frozen reference results

The primary endpoint is the conservative monotherapy clinical stage (`등급_단독_보수`), a four-stage ordinal label that is dichotomized for the primary contrast. Late-stage n \= 34 (Approved 16 \+ Phase 3 18\) and early-stage n \= 64 (Phase 2 23 \+ Phase 1 41). Antibodies that reached a late stage only in combination therapy are classified early. Composite designations such as Phase 1/2 take the lower stage.

| Metric / audit item | Frozen value | Notes |
| :---- | :---- | :---- |
| Reference LOO Mahalanobis distance | median 3.91 (range 2.45–7.26) | rank 14/14, condition number 224.4 |
| Late vs. early LOO ROC-AUC | 0.7100 (0.710) | pairwise inversion rate 29.00 % (= 1 − AUC), 631 of 2,176 pairs |
| Bootstrap 95 % CI, antigen-cluster (primary) | \[0.5667, 0.8262\] | B \= 2,000, resampled over 60 normalized targets |
| Bootstrap 95 % CI, simple | \[0.5932, 0.8099\] | B \= 2,000, observation-level |
| Global exact permutation p, single / 42-grid | 0.0003 / 0.0041 | grid null 95th 0.6599, 99th 0.6949, grid-max p \= 0.0007 |
| 4-stage ordinal Spearman ρ (p) | \+0.246 (p \= 0.0146) | tie-adjusted. Unadjusted (`tie_tol=False`) is \+0.246 (p \= 0.0148) |
| Within-target restricted permutation | null median 0.6549, p \= 0.0734 | 42-grid p \= 0.2605. About 73.7 % of the above-chance AUC overlaps target structure (12 mixed-label targets, 41 antibodies) |
| One-antibody-per-target resampling (14 descriptors) | median 0.6553 \[0.595, 0.705\] | 60 independent targets |
| Individual-score refit-bootstrap 95 % CI width | median 4.78 points (range 1.8–6.2) | computed within the same 98-antibody ranking |
| Antibody-origin null test | Kruskal–Wallis p \= 0.484 | Humanized 71 / Human 14 / Chimeric 13 |

The antigen-cluster CI is the primary one. Once target structure is accepted as a confounder, an interval that assumes independent observations is the wrong tool for primary inference, so the simple CI is reported beside it only for comparison.

## Discriminative performance across estimators and protocols

| Estimator | Protocol | AUC | 95 % CI | Spearman ρ | p (ρ) | p (perm.) |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| Empirical | LOO | 0.710 | \[0.593, 0.810\] | \+0.246 | 0.0146 | 0.0003 |
| Empirical | repeated 5-fold | 0.710 | \[0.595, 0.811\] | \+0.253 | 0.0120 | 0.0003 |
| MinCovDet | LOO | 0.704 | \[0.588, 0.814\] | \+0.259 | 0.0099 | 0.0006 |
| MinCovDet | repeated 5-fold | 0.684 | \[0.565, 0.794\] | \+0.228 | 0.0241 | 0.0011 |
| Ledoit–Wolf | LOO | 0.696 | \[0.577, 0.805\] | \+0.257 | 0.0106 | 0.0009 |
| Ledoit–Wolf | repeated 5-fold | 0.694 | \[0.572, 0.802\] | \+0.255 | 0.0112 | 0.0010 |

All six settings come out significant (Spearman p \= 0.0099–0.0241). Robustness is not uniform, though. MinCovDet with repeated 5-fold is the weakest at AUC 0.684, and its CI lower bound of 0.565 is the lowest of the six.

## Descriptor-set sensitivity

Under LOO and empirical covariance the range runs from 0.506 to 0.734. CDR3 14 gives 0.710. Dropping instability gives 0.729, and dropping instability and aromaticity together gives 0.734, which is the grid maximum. Dropping the pH 6.0 charges gives 0.682. HCDR3 alone gives 0.616 and LCDR3 alone gives 0.630. The 14 full-chain descriptors give 0.506, and that is where the CDR3-specific part of the signal shows up.

The 10-descriptor subset reached the grid maximum of 0.734 with a grid-corrected p \= 0.0007, but it was not pre-specified, so reporting it as the primary outcome would be post-hoc selection. The pre-specified 14-descriptor result of 0.710 stays the main manuscript figure, and 0.734 is reported strictly as the upper bound of the sensitivity analysis.

## Multiplicity correction is monotone in grid size

| Grid | Settings | Null 95th | Null 99th | p (vs. 0.710) |
| :---- | :---- | :---- | :---- | :---- |
| Empirical × LOO alone | 1 | 0.6020 | 0.6425 | 0.0003 |
| 3 estimators × 2 protocols | 6 | 0.6222 | 0.6618 | 0.0010 |
| 6 descriptor sets × 3 estimators (LOO) | 18 | 0.6503 | 0.6850 | 0.0026 |
| 6 descriptor sets × 3 estimators × 2 protocols | 36 | 0.6544 | 0.6893 | 0.0031 |
| 7 descriptor sets × 3 estimators × 2 protocols | 42 | 0.6599 | 0.6949 | 0.0041 |

The pre-specified 0.710 sits above the 99th percentile of the 42-setting null. What this correction rules out is selection bias from searching over settings. It says nothing about target-antigen confounding, which is a bigger problem and is covered under Limitations.

## Score distribution is not monotone in stage

| Stage | n | Median | IQR |
| :---- | :---- | :---- | :---- |
| Approved | 16 | 6.58 | \[4.06, 8.39\] |
| Phase 3 | 18 | 7.29 | \[5.91, 8.83\] |
| Phase 2 | 23 | 4.12 | \[2.92, 6.46\] |
| Phase 1 | 41 | 4.90 | \[2.52, 7.38\] |
| Late-stage | 34 | 7.17 | \[4.72, 8.83\] |
| Early-stage | 64 | 4.76 | \[2.66, 6.94\] |

Phase 3 outscores Approved, and Phase 1 outscores Phase 2\. The only contrast that holds up is the binary late against early. Reading the 4-stage label as a trend would be wrong.

## Approved counterexamples scoring below 5.00

Six of the 16 approved antibodies land below the midpoint. Approval here means the first regulator to approve, whether that was FDA, EC, NMPA or MHLW/PMDA.

These scores come from `adc_scorer.점수계산()` with LOO standardization against the other 97 and signed decomposition z ⊙ (Σ⁻¹z), sorted descending. The table below lists the top three features, while the web app shows all 14\.

| Antibody | Score | Top driving feature (signed) | LOO z-score |
| :---- | :---- | :---- | :---- |
| Telisotuzumab | 4.99 | HCDR3\_Instability | \+2.34 σ |
| Loncastuximab | 4.12 | LCDR3\_Length | −3.14 σ |
| Belantamab | 3.89 | HCDR3\_Charge\_pH6.0 | −1.62 σ |
| Disitamab | 3.07 | LCDR3\_Length | −3.14 σ |
| Pivekimab | 2.61 | HCDR3\_Charge\_pH6.0 | −2.51 σ |
| Brentuximab | 2.15 | LCDR3\_Charge\_pH7.4 | −2.18 σ |

**On signed decomposition.** The terms do not depend on order and they sum to exactly d². Because descriptors are correlated a term can come out negative, which lets a positive term pass 100 %. Pivekimab is the example. Its HCDR3\_Charge\_pH6.0 reaches \+107.7 % while HCDR3\_Charge\_pH7.4 pulls back −38.1 %, and all 14 terms still sum to 100 %. The cause is the collinearity that kept ΔCharge out of the model in the first place. Pivekimab carries an HCDR3 net charge of −2.48 σ at pH 7.4 and −2.51 σ at pH 6.0, so the precision matrix loads one charge descriptor heavily positive and the other heavily negative.

A plain Cholesky decomposition does depend on order, varying 0.0–43.6 % over 200 permutations, so the Shapley view in the web app averages across random permutations. Treat that view as a diagnostic, not as a manuscript number.

## Implementation notes

**FR4 anchoring.** The extractor takes the last occurrence of the FR4 terminal motif (heavy W\[GA\]xG, light F\[GA\]xG) as the right-hand anchor, then searches backwards for the nearest conserved Cys. The boundaries agree with IMGT. Extraction worked on all 98 antibodies and gave VH 114–124 aa, VL 104–113 aa, HCDR3 7–17 aa and LCDR3 7–11 aa, with no non-standard residue inside any reference CDR3. Boundary search has to run before residue substitution. With the two steps the other way round, a 13-residue CDR3 came out as 4 residues and the score went from 7.52 to 1.92.

**Non-standard residues.** Position decides what happens. An unresolved residue inside a CDR3 stops scoring with a `ValueError`. Outside, you still get a score, but with a warning and the full-chain descriptors flagged as unreliable. A degraded score is never handed back without saying so.

**Tie tolerance.** Turn off `atol = 1e-12` and Sacituzumab and Tizetatug get different scores, even though all 14 of their descriptors are identical.

## Python API

Identifiers are in Korean. Everything the user sees is in English.

| Identifier | Meaning |
| :---- | :---- |
| `기준모형(path, 추정기, loo, 동점보정)` | Reference-model class. `추정기` is the estimator (`"표준"` empirical, `"robust"` MinCovDet, `"축소"` Ledoit–Wolf), `loo` is `"self"` or `"clone"`, `동점보정` is tie tolerance |
| `점수계산(model, 중쇄, 경쇄, ...)` | Score one antibody. `중쇄` heavy, `경쇄` light, `이름` name, `기여방식` is `"부호"` (signed) or `"shapley"` |
| `일괄점수계산(model, table)` | Batch scoring from a DataFrame with `항체명` / `중쇄서열` / `경쇄서열` |
| `회귀검증(path)` · `빠른무결성(model)` | Full regression suite (12) · fast startup check (7) |
| `변수14` | The 14 descriptor names |
| Result keys | `점수` score · `거리` distance · `순위` rank · `기여도` contributions · `범위경고` saturation warning · `서열경고` sequence warnings |

```py
from adc_scorer import 기준모형, 점수계산

model = 기준모형("01_서열DB_v5.xlsx", 조용히=True)   # fit (LOO), ~2 s
res = 점수계산(model, 중쇄=heavy_aa, 경쇄=light_aa,
               isotype="IgG1", 이름="My Antibody", 출력=False)
print(res["점수"], res["거리"], res["순위"])
print(res["기여도"].head(3))                        # top 3 contributing descriptors
```

## Data provenance and audit scope

Candidates started from ADCdb and Thera-SAbDab. Structural validation then ran over all 98 entries, checking that the constant-region motif is present, that the variable and constant boundary can be located, and that chain length is plausible. Any discrepancy it turned up went back to the primary registries, meaning USAN, WHO INN and FDA GSRS/UNII, and the entry was corrected there.

The audit-log sheet holds 10 records, one row per correction. They cover sequence corrections or restorations for 9 antibodies, 9.2 % of the cohort, and one duplicate merge of MAB802 into Trastuzumab that took the cohort from 99 to 98\. A separate review field carries 12 notes. Sequences with no structural anomaly were not re-checked one by one against the primary registries. This dataset is not exhaustively primary-source verified. If you redistribute the spreadsheet, check the terms of each upstream source first.

57 antibodies carry a discontinuation or withdrawal note, made up of 53 discontinued, 3 withdrawn after approval and 1 other, and 14 of those mention safety or toxicity. None of the 57 points at the antibody's own physicochemical properties, meaning aggregation, solubility or non-specific binding. These notes are unstructured free text and were never written to assess developability, so the absence of such a mention does not establish that physicochemical factors played no part.

## Interpretation and known limitations

**This is typicality, not clinical prediction.** The main contrast is a descriptive binary association and there is no external prospective test set. LOO resamples inside the same 98 antibodies, so the AUC measures association and not predictive performance. Stage medians are not monotonic either, and 6 of the 16 approved antibodies score below 5.00.

**Target antigen is the dominant confounder.** Antibodies raised against the same antigen share epitope-driven CDR3 chemistry. Permuting only within target strata gives a null median AUC of 0.6549 (p \= 0.0734, 42-grid p \= 0.2605). About three-quarters of the above-chance discrimination (0.2100) overlaps target structure, and with only 12 mixed-label targets covering 41 antibodies, 98 antibodies are not enough to separate out an effect that is independent of target.

**The interval on a single score is wide.** At n \= 98 the reference-refit bootstrap 95 % interval has a median width of 4.78 points on a 9-point scale. So a score is a coarse band, and two candidates cannot be ranked against each other by score. Resolution is coarse for a second reason too. One rank step is worth about 0.09 points, and the score saturates at 1.00 and 10.00 once the distance leaves the reference range.

**Coverage limits how far the score travels.** IgG1 (92/98) and κ light chains (95/98) dominate the reference set. λ light chains sit at 3/98 with a median score of 1.60 against 5.64 for κ, and non-IgG1/2/4 formats are out of domain. Both `adc_scorer.py` and `app.py` warn automatically in those cases. A low score there says the format is under-represented, not that the antibody is unsuitable.

**Only the antibody sequence is modeled.** Linker chemistry, payload class, DAR, conjugation site, binding affinity, immunogenicity of non-human frameworks and 3-D surface patches are all outside the model. So are the side-chain effects of non-standard residues.

**Survivorship.** Everything in the cohort reached the clinic. The model describes how antibodies vary inside clinical-stage space. It says nothing about the line between a clinical and a preclinical candidate.

**The audit is partial.** See Data provenance and audit scope above. Registry errors that slipped past it are still possible.

**Calendar time is an unquantified confounder.** Approval era and antibody-engineering practice have both shifted over time, so later-generation ADCs may differ in CDR3 typicality and in how far they advance. Entry-year curation and a nomenclature-based split are both unsettled, so this stays a qualitative point and a time-adjusted analysis waits for later.

## Reproducibility policy

Both scoring paths fail loudly when the numbers move. `adc_scorer.py` holds 12 frozen values and `reproduce_stats.py` holds 39\. The web app re-checks 7 of them at startup and shows a red banner on any mismatch. A small change to the LOO exclusion rule, to the tie tolerance or to a package version can move scores across the whole cohort with nothing on screen to show it. If a frozen check fails after you edit code or bump a dependency, either put the change back or update the manuscript and the frozen baselines at the same time. Do not widen the tolerances to make it pass.

The `--quick` flag lowers the resampling counts and skips every frozen assertion, so a clean `--quick` run is no evidence that the manuscript statistics reproduce. Full verification needs `python reproduce_stats.py`.

## Citation

Kwon, S. H. (2026). *Sequence-Based Profiling of CDR3 Physicochemical Typicality in Clinical-Stage ADC Antibodies.* B.S. Thesis, Department of Biomedical Engineering, Sungkyunkwan University.

## License

Code and curated data are provided for academic review and non-commercial research reproducibility accompanying the thesis. Formal open-source and dataset licensing terms will be finalized upon publication. Upstream sequence registry terms apply to redistributed data.
