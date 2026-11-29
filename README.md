# Sequence-Based Profiling of CDR3 Physicochemical Typicality in Clinical-Stage ADC Antibodies

## Scope and interpretation notice

This profiler is an exploratory tool designed for early-stage screening. It identifies CDR3 physicochemical profiles that deviate from a clinical-stage ADC reference cohort. The score does not predict regulatory approval. A low score indicates a need for closer review rather than automatic exclusion.

Individual scores carry substantial uncertainty. The 95% confidence interval for a single score has a median width of 4.78 points on a 9-point scale. Each score therefore represents a broad band. For this reason, two candidates cannot be reliably ranked against each other. One rank step corresponds to approximately 0.09 points. Scores also saturate at 1.00 and 10.00. In addition, 6 of the 16 approved antibodies score below 5.00. The observed association loses statistical significance after accounting for target antigen. Permuting labels within target strata yields $p = 0.073$ in the single pre-specified setting. Further details are provided under Interpretation and known limitations.

## Overview

This repository accompanies the thesis "Sequence-Based Profiling of CDR3 Physicochemical Typicality in Clinical-Stage ADC Antibodies." It contains the reference dataset, the scoring engine, the script that reproduces the manuscript statistics, and a Streamlit application called ADC-CDR3 Typicality Profiler.

The reference cohort consists of 98 antibody moieties from covalently conjugated ADCs that reached Phase 1 or later. The data cutoff date is 2026-11-14. The cohort spans 60 normalized target antigens. Inclusion required full-length heavy and light chain sequences from public databases. Antibody format was not an explicit inclusion criterion. Even so, every antibody meeting the sequence requirement was a full-length IgG. The reference set therefore contains only IgG antibodies. Single-chain fragments (scFv) and bispecific antibodies cannot be scored on the same basis. The descriptors require a paired heavy and light CDR3 loop.

Within the cohort, heavy-chain isotypes include 92 IgG1, 3 IgG2, and 3 IgG4 antibodies. Light chains consist of 95 kappa and 3 lambda chains. By sequence origin, 71 antibodies are humanized, 14 are human, and 13 are chimeric. Payload classes include 92 cytotoxic and 6 non-cytotoxic conjugates. Two of the non-cytotoxic conjugates address non-oncology indications. Non-cytotoxic covalent conjugates were retained because the model evaluates the antibody moiety rather than the payload. Non-covalent conjugates were excluded during database assembly. Covalent attachment requires reactive and solvent-accessible residues, which imposes different structural constraints on the antibody.

HCDR3 and LCDR3 sequences are extracted via conserved FR4 anchoring. Seven descriptors are computed for each loop, yielding 14 features in total. These features are length, isoelectric point (pI), net charge at pH 7.4, net charge at pH 6.0, GRAVY, aromaticity, and instability index. Loop length is counted directly. The remaining six descriptors are calculated using Biopython's ProteinAnalysis. The charge difference $\Delta\text{Charge} = \text{Charge}_{6.0} - \text{Charge}_{7.4}$ is computed for reference but omitted from the model. It is a linear combination of two included features. Adding it therefore reduces the matrix rank by 2 and raises the condition number to roughly $10^{16}$.

Scoring relies on an unsupervised leave-one-out (LOO) Mahalanobis distance. The distance is converted to a percentile on a 1.00 to 10.00 scale using $S = 1 + 9p$. Covariance is estimated via EmpiricalCovariance. The feature matrix has full rank ($14/14$) and a condition number of 224.4 on the correlation-matrix basis. Score ties are evaluated with atol = 1e-12. Clinical-stage labels are excluded during model fitting. The mean vector, covariance matrix, distance metric, and score transform are all computed without label input. Clinical stages are applied only during downstream evaluation.

## Repository structure

**01_서열DB_v5.xlsx**

Sequence database ($98 \times 40$) and curation audit log (10 entries).

**adc_scorer.py**

Sequence normalization, FR4-anchored HCDR3 and LCDR3 extraction, position-aware non-standard-residue handling, constant-region quality control, unsupervised Mahalanobis scoring, contribution decomposition, saturation diagnostics, a startup integrity check with 7 items, and a frozen regression suite with 12 items. Sequence normalization covers FASTA header stripping, bracketed UAA abbreviation expansion, and trimming of the N-terminal Met and the heavy-chain C-terminal Lys. Quality control covers the constant-region isotype (IgG1 through IgG4, IgA1, IgA2, IgD, IgE, and IgM) and the kappa or lambda light-chain class. Contribution decomposition is available in a signed form and in a Monte Carlo Shapley form that uses 600 permutations.

**reproduce_stats.py**

Single-script reproduction of the manuscript's inferential statistics with 39 frozen assertions. The assertions comprise 33 numeric values and 6 top-feature strings. The script covers Table 2, global permutations, the 42-setting max-statistic grid permutations, within-target restricted permutations, bootstrap confidence intervals, individual-score uncertainty, the Table 5 approved counterexamples, label-definition sensitivity, and the origin null test.

**app.py**

English-UI web profiler. It performs nucleotide, chain-swap, and isotype-aware length pre-checks. It applies SHA-1 input fingerprinting to prevent stale results. It offers dual contribution views, with the signed view as the default and the Shapley view as an auxiliary. It also provides CSV export and automatic startup verification against frozen manuscript values.

**requirements.txt**

Pinned versions for biopython, scikit-learn, scipy, numpy, pandas, openpyxl, and streamlit.

**README.md**

This document.

## Absence of a serialized .joblib model file

Both app.py and the command-line scripts fit the reference model directly from 01_서열DB_v5.xlsx at startup. This step requires approximately two seconds. Streamlit caches the fitted model using @st.cache_resource, keyed on the spreadsheet's modification time and file size, and executes the integrity check on startup. Omitting a serialized model file prevents the model from falling out of sync with the underlying spreadsheet without notice.

## Quick start and reproducibility

### 1. Installation

Python 3.12 or later is required by the pinned numpy 2.5.3 and scipy 1.18.1 packages. The frozen reference values were generated on Python 3.13.

```bash
git clone https://github.com/wctmp00802/Sequence-Based-Profiling-of-CDR3-Physicochemical-Typicality-in-Clinical-Stage-ADC-Antibodies.git
cd Sequence-Based-Profiling-of-CDR3-Physicochemical-Typicality-in-Clinical-Stage-ADC-Antibodies
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

On Windows, activate the virtual environment with .venv\Scripts\activate.

The pinned reference environment specifies streamlit==1.67.0, biopython==1.88, scikit-learn==1.9.1, scipy==1.18.1, numpy==2.5.3, pandas==3.0.5, and openpyxl==3.1.5. All package versions are pinned to exact releases rather than lower bounds.

Biopython's ProteinAnalysis computes 12 of the 14 descriptors. The two loop lengths are counted directly. Mahalanobis distances are calculated using scikit-learn covariance estimators. Updates to either library can alter the published scores. For this reason, run python adc_scorer.py after any package upgrade to confirm that all regression checks pass. Do not commit changes to requirements.txt without re-verifying the suite.

### 2. Verify the scoring engine (12 frozen checks)

This command runs FR4 extraction over all 98 antibodies, LOO scoring, an identical-clone check, and a full out-of-sample re-score of the database. The frozen assertions are verified at tie_tol=True, which is the manuscript setting, and also at tie_tol=False.

```bash
python adc_scorer.py
```

### 3. Reproduce the manuscript statistics (39 frozen checks)

```bash
python reproduce_stats.py          # full run, all 39 assertions verified
python reproduce_stats.py --quick  # reduced resampling, assertions skipped
```

## Fixed statistical protocol

Every bootstrap and permutation draw uses random seed 42. Resampling counts are fixed for each analysis. AUC bootstrap intervals use $B = 2,000$. Global permutations use $B = 10,000$. The 42-setting max-statistic grid permutation uses $B = 20,000$. Within-target restricted permutations use $B = 10,000$. Individual-score refit bootstraps use $B = 2,000$. Empirical p-values follow the formula $p = (\text{count} \ge \text{observed} + 1) / (B + 1)$.

The 42-setting grid combines 7 descriptor sets, 3 covariance estimators, and 2 evaluation protocols. The three estimators are EmpiricalCovariance, MinCovDet, and LedoitWolf. The second protocol uses 10x repeated 5-fold cross-validation across seeds 42 to 51 with unstratified folds. Stratifying folds links fold composition to class labels. This violates the null hypothesis required for the exact permutation test, which assumes that distance is independent of label. The design therefore follows from permutation test assumptions rather than from AUC performance. For reference, stratification shifts the AUC by less than 0.006. The empirical estimator moves from 0.711 to 0.709, MinCovDet from 0.684 to 0.689, and Ledoit-Wolf from 0.694 to 0.688.

Label definitions are excluded from the 42-setting grid. The pre-specified primary endpoint is 등급_단독_보수. Five alternative label definitions are evaluated separately as outcome-definition sensitivity, producing AUC values from 0.589 to 0.720. These alternatives do not enter the multiplicity correction.

Target-antigen normalization reduces 64 raw target strings to 63. This step removes 7 line breaks and one Antigen Info tag, which merges two spellings of CD33. Consolidating three synonym pairs then yields the final 60 normalized targets. The three pairs are HER2 with ERBB2, TROP-2 with TACSTD2, and the long and short forms of FOLR1.

### 4. Launch the web profiler

```bash
streamlit run app.py
```

A red banner appears at the top of the interface if the startup integrity check fails. When the check passes, no banner is shown, and the verification summary appears inside the collapsed Reference Model Info panel. If the red banner is visible, the displayed scores do not match the manuscript values and should not be reported.

## Frozen reference results

The primary endpoint is the conservative monotherapy clinical stage (등급_단독_보수). The cohort comprises 34 late-stage antibodies and 64 early-stage antibodies. The late-stage group contains 16 Approved and 18 Phase 3 antibodies. The early-stage group contains 23 Phase 2 and 41 Phase 1 antibodies. Antibodies that reached a late stage only in combination therapy are categorized as early-stage. Composite designations such as Phase 1/2 are assigned to the lower stage.

| Metric or audit item | Frozen value | Notes |
| --- | --- | --- |
| Reference LOO Mahalanobis distance | median 3.91 (range 2.45 to 7.26) | rank $14/14$, condition number 224.4 |
| Late vs. early LOO ROC-AUC | 0.710 (0.7096) | pairwise inversion rate 29.0%, equal to $1 - \text{AUC}$ |
| Bootstrap 95% CI, antigen-cluster (primary) | [0.567, 0.826] | $B = 2,000$, resampled over 60 normalized targets |
| Bootstrap 95% CI, simple | [0.593, 0.810] | $B = 2,000$, observation-level |
| Global exact permutation p, single setting | 0.0003 | grid null 95th 0.660, 99th 0.695 |
| Global exact permutation p, 42-grid | 0.0041 | grid-max $p = 0.0007$ |
| 4-stage ordinal Spearman $\rho$ ($p$) | +0.246 ($p = 0.0146$) | tie-adjusted. The unadjusted value at tie_tol=False is +0.245 ($p = 0.0150$) |
| Within-target restricted permutation | null median 0.655, $p = 0.073$ | 42-grid $p = 0.261$, 12 mixed-label targets |
| One-antibody-per-target resampling (14 descriptors) | median 0.655 [0.595, 0.705] | 60 independent targets |
| Individual-score refit-bootstrap 95% CI width | median 4.78 points (range 1.8 to 6.2) | computed within the same 98-antibody ranking |
| Antibody-origin null test | Kruskal-Wallis $p = 0.484$ | humanized 71, human 14, chimeric 13 |

The antigen-cluster bootstrap CI serves as the primary confidence interval. Target-antigen structure acts as a confounder. An interval assuming independent observations is therefore inappropriate for primary inference. The simple observation-level CI is included alongside it solely for comparison.

## Discriminative performance across estimators and protocols

| Estimator | Protocol | AUC | 95% CI | Spearman $\rho$ | $p$ ($\rho$) | $p$ (perm.) |
| --- | --- | --- | --- | --- | --- | --- |
| Empirical | LOO | 0.710 | [0.593, 0.810] | +0.246 | 0.0146 | 0.0003 |
| Empirical | repeated 5-fold | 0.710 | [0.595, 0.811] | +0.253 | 0.0120 | 0.0003 |
| MinCovDet | LOO | 0.704 | [0.588, 0.814] | +0.259 | 0.0099 | 0.0006 |
| MinCovDet | repeated 5-fold | 0.684 | [0.565, 0.794] | +0.228 | 0.0241 | 0.0011 |
| Ledoit-Wolf | LOO | 0.696 | [0.577, 0.805] | +0.257 | 0.0106 | 0.0009 |
| Ledoit-Wolf | repeated 5-fold | 0.694 | [0.572, 0.802] | +0.255 | 0.0112 | 0.0010 |

All six modeling settings reach statistical significance, with Spearman p-values from 0.0099 to 0.0241. Performance stability varies across methods. MinCovDet under repeated 5-fold cross-validation yields the lowest AUC at 0.684 and the lowest 95% CI lower bound at 0.565.

## Descriptor-set sensitivity

Under LOO and empirical covariance, AUC values across descriptor subsets range from 0.506 to 0.734. The full 14 CDR3 descriptors yield an AUC of 0.710. Removing instability raises the AUC to 0.729. Removing both instability and aromaticity reaches the grid maximum of 0.734. Excluding the pH 6.0 charges lowers the AUC to 0.682. HCDR3 alone yields 0.616, whereas LCDR3 alone yields 0.630. The 14 full-chain descriptors produce an AUC of 0.506. This result shows that the discriminative signal is specific to the CDR3 loops.

The 10-descriptor subset achieved an AUC of 0.734 with a grid-corrected $p = 0.0007$. This subset was not pre-specified. Reporting it as the primary outcome would represent post-hoc selection. The pre-specified 14-descriptor result of 0.710 therefore remains the main manuscript figure. The value of 0.734 is reported strictly as the upper bound of the sensitivity analysis.

## Multiplicity correction across grid sizes

| Grid | Settings | Null 95th | Null 99th | $p$ (vs. 0.710) |
| --- | --- | --- | --- | --- |
| Empirical LOO alone | 1 | 0.602 | 0.643 | 0.0003 |
| 3 estimators x 2 protocols | 6 | 0.622 | 0.662 | 0.0010 |
| 6 descriptor sets x 3 estimators (LOO) | 18 | 0.650 | 0.685 | 0.0026 |
| 6 descriptor sets x 3 estimators x 2 protocols | 36 | 0.654 | 0.689 | 0.0031 |
| 7 descriptor sets x 3 estimators x 2 protocols | 42 | 0.660 | 0.695 | 0.0041 |

The pre-specified AUC of 0.710 exceeds the 99th percentile of the 42-setting permutation null. This adjustment accounts for selection bias across the tested modeling settings. Target-antigen confounding is not addressed by this correction. It is discussed separately under Interpretation and known limitations.

## Score distribution across clinical stages

| Stage | $n$ | Median | IQR |
| --- | --- | --- | --- |
| Approved | 16 | 6.58 | [4.06, 8.39] |
| Phase 3 | 18 | 7.29 | [5.91, 8.83] |
| Phase 2 | 23 | 4.12 | [2.92, 6.46] |
| Phase 1 | 41 | 4.90 | [2.52, 7.38] |
| Late-stage | 34 | 7.17 | [4.72, 8.83] |
| Early-stage | 64 | 4.76 | [2.66, 6.94] |

Median scores do not increase monotonically across the four stages. Phase 3 scores higher than Approved, and Phase 1 scores higher than Phase 2. Only the binary late-stage versus early-stage contrast holds consistently. The four-stage classification should therefore not be interpreted as a monotonic trend.

## Approved counterexamples scoring below 5.00

Six of the 16 approved antibodies receive scores below the 5.00 midpoint. Approval status refers to the first regulatory agency granting approval, whether FDA, EC, NMPA, or MHLW/PMDA.

Scores and feature contributions in the table below are generated by adc_scorer.점수계산(..., 기여방식="부호"), which matches the web application display. Contributions represent the signed decomposition of the squared Mahalanobis distance, $z \odot (\Sigma^{-1}z)$. The terms are sorted in descending order and truncated to the top three features. Standardized values ($\sigma$) are computed against the remaining 97 reference antibodies under LOO, using the same basis as the typicality score. Individual terms can be negative. A positive contribution term can therefore exceed 100%.

| Antibody | Score | Top driving feature (signed) | LOO z-score |
| --- | --- | --- | --- |
| Telisotuzumab | 4.99 | HCDR3_Instability | $+2.34\sigma$ |
| Loncastuximab | 4.12 | LCDR3_Length | $-3.14\sigma$ |
| Belantamab | 3.89 | HCDR3_Charge_pH6.0 | $-1.62\sigma$ |
| Disitamab | 3.07 | LCDR3_Length | $-3.14\sigma$ |
| Pivekimab | 2.61 | HCDR3_Charge_pH6.0 | $-2.51\sigma$ |
| Brentuximab | 2.15 | LCDR3_Charge_pH7.4 | $-2.18\sigma$ |

Signed decomposition terms do not depend on feature order and sum exactly to $d^2$. The descriptors are correlated, so individual terms can be negative. This property allows a positive term to exceed 100%. Pivekimab illustrates this behavior. Its HCDR3_Charge_pH6.0 term reaches +107.7% while HCDR3_Charge_pH7.4 contributes -38.1%, and all 14 terms still sum to 100%. This reflects the same collinearity that required excluding $\Delta\text{Charge}$ from the model. Pivekimab has an HCDR3 net charge of $-2.48\sigma$ at pH 7.4 and $-2.51\sigma$ at pH 6.0. The precision matrix consequently assigns a large positive weight to one charge descriptor and a large negative weight to the other.

Standard Cholesky decomposition behaves differently. It depends on variable ordering and varied from 0.0% to 43.6% across 200 random permutations. The Shapley view in the web application therefore averages contributions across random permutations. That output should be interpreted as a supplementary diagnostic rather than as a primary manuscript value.

## Implementation notes

### FR4 anchoring

The extractor locates the last occurrence of the conserved FR4 terminal motif as the right-hand anchor. The motif is W[GA]xG in the heavy chain and F[GA]xG in the light chain. The extractor then searches backward for the nearest conserved Cys residue. The resulting boundaries match the IMGT CDR3 definition. Extraction succeeded across all 98 reference antibodies. The observed lengths were 114 to 124 aa for VH, 104 to 113 aa for VL, 7 to 17 aa for HCDR3, and 7 to 11 aa for LCDR3. No non-standard residues were present inside any reference CDR3 loop. Boundary search must execute prior to residue substitution. Reversing the sequence of these two steps truncated a 13-residue CDR3 loop to 4 residues and shifted its score from 7.52 to 1.92.

### Non-standard residues

Handling of non-standard residues depends on sequence position. Any unresolved residue inside a CDR3 loop halts execution with a ValueError. When an unresolved residue appears outside CDR3, scoring proceeds with an explicit warning and flags full-chain descriptors as unreliable. Degraded scores are never returned without a warning.

### Tie tolerance

Disabling atol = 1e-12 causes Sacituzumab and Tizetatug to receive different scores. This occurs even though all 14 of their physicochemical descriptors are identical.

## Python API

Internal Python identifiers are written in Korean, while all user-facing interface elements are in English. The original identifier names were kept because the frozen regression values are bound to this code path. Renaming them would require re-verifying all 51 frozen checks without any functional benefit.

**기준모형(path, 추정기, loo, 동점보정)**

Reference-model class. The 추정기 argument selects the estimator, where "표준" is empirical, "robust" is MinCovDet, and "축소" is Ledoit-Wolf. The loo argument sets "self" or "clone". The 동점보정 argument controls tie tolerance.

**점수계산(model, 중쇄, 경쇄, ...)**

Scores a single antibody. The 중쇄 argument is the heavy chain, and 경쇄 is the light chain. The 이름 argument is the antibody name. The 기여방식 argument is either "부호" for the signed view or "shapley".

**일괄점수계산(model, table)**

Batch scoring from a DataFrame containing 항체명, 중쇄서열, and 경쇄서열.

**회귀검증(path), 빠른무결성(model)**

Full regression suite with 12 checks and fast startup integrity check with 7 checks.

**변수14**

List of the 14 descriptor names.

Result dictionary keys map to English terms as follows. 점수 is score, 거리 is distance, 순위 is rank, 기여도 is contributions, 범위경고 is saturation warning, and 서열경고 is sequence warnings.

```python
from adc_scorer import 기준모형, 점수계산

model = 기준모형("01_서열DB_v5.xlsx", 조용히=True)
res = 점수계산(
    model,
    중쇄=heavy_aa,
    경쇄=light_aa,
    isotype="IgG1",
    이름="My Antibody",
    출력=False,
)
print(res["점수"], res["거리"], res["순위"])
print(res["기여도"].head(3))
```

## Data provenance and audit scope

Initial candidate entries were compiled from ADCdb and Thera-SAbDab. All 98 sequences underwent structural validation to verify constant-region motifs, variable-constant boundaries, and plausible chain lengths. Any entry showing a discrepancy was checked against primary registries and corrected. The registries consulted were USAN, WHO INN, and FDA GSRS/UNII.

The 수정이력 sheet contains 10 audit records. These records document sequence corrections or restorations for 9 antibodies, which is 9.2% of the cohort. They also document one duplicate merge from MAB802 into Trastuzumab, which reduced the cohort from 99 to 98. A separate 서열검토필요 field holds 12 review notes. Sequences without structural anomalies were not individually re-checked against primary registries. The dataset is therefore not exhaustively verified against primary sources. Users redistributing the spreadsheet should verify the terms of each upstream source first.

Among the 98 antibodies, 57 include a discontinuation or withdrawal note. These comprise 53 discontinued, 3 withdrawn post-approval, and 1 other. Seven of those notes mention safety or toxicity, and all seven attribute the issue to the payload or linker. None of the records cite antibody physicochemical properties such as aggregation, solubility, or non-specific binding. These notes are unstructured text and were not written to assess developability. The lack of mentions therefore does not establish that physicochemical factors were absent.

## Interpretation and known limitations

### Typicality versus clinical prediction

This score quantifies physicochemical typicality rather than clinical approval probability. The primary comparison reflects a descriptive binary association without an external prospective test set. LOO resampling operates within the same 98 antibodies. The AUC therefore reflects in-sample association instead of predictive performance. Clinical-stage medians are also non-monotonic, and 6 of the 16 approved antibodies score below 5.00.

### Target-antigen confounding

Antibodies targeting the same antigen share epitope-driven CDR3 chemistry. Permuting labels only within target strata yields a null median AUC of 0.655. Roughly 74% of the above-chance discrimination of 0.210 therefore overlaps with target structure. Under this restricted null, the association does not reach statistical significance in the single pre-specified setting, where $p = 0.073$. It also fails to reach significance across the 42-setting grid, where $p = 0.261$. Only 12 targets carry mixed clinical-stage labels, covering 41 antibodies. Statistical power is thus too limited to determine whether a target-independent CDR3 effect exists.

### Individual score uncertainty and resolution

At $n = 98$, the reference-refit bootstrap 95% confidence interval has a median width of 4.78 points on a 9-point scale. Each score represents a coarse band and cannot be used to rank two candidates against one another. Score resolution is also constrained in two further respects. One rank step equals about 0.09 points, and scores saturate at 1.00 and 10.00 beyond the reference distance range.

### Format and isotype coverage

IgG1 antibodies account for 92 of 98 entries, and kappa light chains account for 95 of 98. Both therefore dominate the reference set. Lambda light chains account for only 3 of 98 entries and show a median score of 1.60, compared with 5.64 for kappa chains. Formats outside IgG1, IgG2, and IgG4 lie outside the model domain. Both adc_scorer.py and app.py issue automatic warnings in these cases. In such cases, a low score indicates cohort under-representation rather than antibody unsuitability.

### Unmodeled factors

The model uses only the antibody amino acid sequence. Several factors are omitted. These are linker chemistry, payload class, DAR, conjugation site, binding affinity, non-human framework immunogenicity, and 3-D surface patches. Side-chain effects of non-standard residues are also excluded.

### Survivorship

Every antibody in the reference cohort entered clinical development. The model describes physicochemical variation within clinical-stage space. It does not distinguish clinical candidates from preclinical ones.

### Partial audit

As detailed under Data provenance and audit scope, primary-source verification was partial. Unidentified registry errors therefore remain possible.

### Calendar-time confounding

Approval eras and antibody-engineering practices have shifted over time. Later-generation ADCs may therefore differ in both CDR3 typicality and clinical advancement. No time-adjusted analysis is reported here. An INN-suffix split was tested, but no consistent partitioning rule could be established, and entry-year curation remains incomplete. Calendar time consequently remains a qualitative caveat without formal hypothesis testing.

## Reproducibility policy

Both scoring pipelines raise explicit errors whenever numerical results shift. Specifically, adc_scorer.py enforces 12 frozen checks, and reproduce_stats.py verifies 39 assertions consisting of 33 numeric values and 6 top-feature strings. The web application re-checks 7 of these values at startup and displays a red warning banner if any mismatch occurs. Minor changes to the LOO exclusion rule, tie tolerance, or package versions can alter cohort scores without visible interface cues. If a frozen check fails after editing code or updating dependencies, either revert the modification or update the manuscript and frozen baselines together. Do not widen tolerances to force checks to pass.

The --quick flag lowers resampling counts and skips all frozen assertions. A clean --quick run therefore does not verify that the manuscript statistics reproduce. Full verification requires running python reproduce_stats.py.

## Citation

Kwon, S. H. (2026). Sequence-Based Profiling of CDR3 Physicochemical Typicality in Clinical-Stage ADC Antibodies. B.S. Thesis, Department of Biomedical Engineering, Sungkyunkwan University.

## License

Code and curated data are provided for academic review and non-commercial research reproducibility accompanying the thesis. Formal open-source and dataset licensing terms will be finalized upon publication. Upstream sequence registry terms apply to redistributed data.
