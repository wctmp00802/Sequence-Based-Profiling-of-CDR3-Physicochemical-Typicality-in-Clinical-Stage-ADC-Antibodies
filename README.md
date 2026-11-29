# Sequence-Based-Profiling-of-CDR3-Physicochemical-Typicality-in-Clinical-Stage-ADC-Antibodies

> **Scope and interpretation notice.** This is an exploratory physicochemical typicality
> profiler. It flags outlier CDR3 profiles during early antibody screening. It does not
> predict clinical approval probability. A low typicality score means the candidate needs
> further review, not that it is unsuitable.

## Overview

This repository holds the reference dataset, the scoring engine, the statistics reproduction
script, and the Streamlit web application (ADC-CDR3 Typicality Profiler) for the thesis
*"Sequence-Based Profiling of CDR3 Physicochemical Typicality in Clinical-Stage ADC
Antibodies."*

The cohort is 98 antibody moieties of covalently conjugated ADCs that reached Phase 1 or
beyond. The data cutoff is 2026-11-14 and the set covers 60 normalized target antigens.
An antibody was included when both chains were available in full length from public sequence
databases. Antibody format was not itself an inclusion criterion. Every antibody that met the
sequence requirement turned out to be a full-length IgG, so the reference set contains IgG
only. scFv and bispecific formats cannot be compared on the same basis, because the
descriptors are computed from a paired heavy and light CDR3. Non-cytotoxic covalent payloads
are included, since the analysis target is the antibody rather than the payload. Non-covalent
conjugates were excluded when the database was built. Covalent linkage places its own demands
on residue reactivity and surface properties, so mixing the two would break the comparison.

HCDR3 and LCDR3 are extracted by conserved FR4 anchoring. Seven descriptors are computed for
each loop, giving 14 in total. They are length, pI, net charge at pH 7.4, net charge at
pH 6.0, GRAVY, aromaticity and instability index. Only the length is counted directly. The
other six come from Biopython's `ProteinAnalysis`. The charge shift
ΔCharge = Charge<sub>6.0</sub> − Charge<sub>7.4</sub> is computed but left out of the model.
It is linearly dependent by definition, which drops the rank by 2 and sends the condition
number to about 10¹⁶.

An unsupervised leave-one-out (LOO) Mahalanobis distance model maps each candidate onto a
1.00–10.00 percentile typicality score, `S = 1 + 9p`. The model uses `EmpiricalCovariance`,
reaches full rank 14/14, and has a condition number of 224.4 on the correlation-matrix basis.
Floating-point tie tolerance is `atol = 1e-12`.

Clinical-stage labels never enter model fitting. They are absent from the mean, the
covariance, the distance and the score transform, and are used only for post hoc evaluation.
Label leakage is prevented by construction.

---

## Repository structure

```text
.
├── 01_서열DB_v5.xlsx    # Cohort of 98 clinical-stage covalent ADC antibodies + audit log
├── adc_scorer.py        # Scoring engine: FR4 CDR3 extraction, QC, 12 frozen regression checks
├── reproduce_stats.py   # End-to-end statistical reproduction, 39 frozen checks
├── app.py               # Streamlit web application (ADC-CDR3 Typicality Profiler)
├── requirements.txt     # Pinned dependencies for exact numerical reproducibility
└── README.md
```

| File | Description |
|---|---|
| `01_서열DB_v5.xlsx` | Sequence database (98 × 40) and curation audit log (10 entries). |
| `adc_scorer.py` | Sequence normalization (FASTA header stripping, bracketed UAA abbreviation expansion, N-terminal Met and heavy C-terminal Lys trimming). FR4-anchored HCDR3/LCDR3 extraction. Position-aware non-standard-residue handling. Constant-region isotype (IgG1–4, IgA1/2, IgD, IgE, IgM) and κ/λ QC. Unsupervised Mahalanobis scoring. Signed and Monte Carlo Shapley (600 permutations) contribution decomposition. Saturation diagnostics. Startup integrity check (7 items) and frozen regression suite (12 items). |
| `reproduce_stats.py` | Single-script reproduction of the manuscript's inferential statistics (Table 2, global and 42-setting max-statistic grid permutations, within-target restricted permutations, bootstrap CIs, individual-score uncertainty, Table 5 approved counterexamples, label-definition sensitivity, origin null test) with 39 frozen assertions (33 numeric + 6 top-feature strings). |
| `app.py` | English-UI web profiler. Nucleotide, chain-swap and isotype-aware length pre-checks, SHA-1 input fingerprinting to prevent stale results, dual contribution views (signed default, Shapley auxiliary), CSV export, and automatic startup verification against frozen manuscript values. |
| `requirements.txt` | Pinned versions across biopython, scikit-learn, scipy, numpy, pandas, openpyxl, streamlit. |
| `README.md` | This document. |

> **Why is there no serialized model artifact (`.joblib`)?**
> `app.py` and the CLI scripts fit the reference model directly from `01_서열DB_v5.xlsx` at
> runtime, which takes about two seconds. Streamlit caches it with `@st.cache_resource` keyed
> by the file's modification time and size, and the startup integrity check runs
> automatically. Shipping no serialized model removes any chance of the source database, the
> statistical scripts and the web profiler drifting out of step.

---

## Quick start and reproducibility

### 1. Installation

Python 3.12 or later is required. The pinned `numpy 2.5.3` and `scipy 1.18.1` declare it.

```bash
git clone https://github.com/wctmp00802/Sequence-Based-Profiling-of-CDR3-Physicochemical-Typicality-in-Clinical-Stage-ADC-Antibodies.git
cd Sequence-Based-Profiling-of-CDR3-Physicochemical-Typicality-in-Clinical-Stage-ADC-Antibodies

python -m venv .venv && source .venv/bin/activate     # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

Pinned reference environment:

```text
streamlit==1.67.0   biopython==1.88   scikit-learn==1.9.1   scipy==1.18.1
numpy==2.5.3        pandas==3.0.5     openpyxl==3.1.5
```

Versions are pinned rather than lower-bounded. Twelve of the 14 descriptors come from
Biopython's `ProteinAnalysis`, and only the two lengths are counted directly. The Mahalanobis
distance comes from scikit-learn's covariance estimators. An implementation change in either
library moves the published scores. Run `python adc_scorer.py` before upgrading anything and
confirm that every regression item passes. Do not deploy a `requirements.txt` change on its
own.

### 2. Verify the scoring engine (12 frozen checks)

Runs FR4-anchored extraction across all 98 antibodies, LOO scoring, identical-clone
consistency, full-DB out-of-sample re-scoring, and the frozen assertions under both
`tie_tol=True` (manuscript primary) and `tie_tol=False`.

```bash
python adc_scorer.py
```

### 3. Reproduce the manuscript statistics (39 frozen checks)

```bash
python reproduce_stats.py            # full run, all 39 assertions verified
python reproduce_stats.py --quick    # reduced resampling; assertions skipped
```

**Fixed statistical protocol**

- **Seed 42** across every bootstrap and permutation routine.
- **Resampling counts.** AUC bootstrap *B* = 2,000. Global permutation *B* = 10,000.
  42-setting max-statistic grid permutation *B* = 20,000. Within-target restricted permutation
  *B* = 10,000. Individual-score refit bootstrap *B* = 2,000.
- **Empirical p-value.** *p* = (count ≥ observed + 1) / (*B* + 1).
- **42-setting grid.** 7 descriptor sets × 3 covariance estimators (`EmpiricalCovariance`,
  `MinCovDet`, `LedoitWolf`) × 2 protocols (LOO, and non-stratified 10× repeated 5-fold CV
  with seeds 42–51). The folds are left unstratified on purpose. Stratifying makes fold
  composition depend on the labels, which breaks the "distance is independent of label" null
  that exact permutation testing assumes. Stratification changes the AUC by less than 0.006,
  so the choice rests on test validity rather than performance.
- **Label definitions sit outside the grid.** The primary endpoint (`등급_단독_보수`) was
  pre-specified. The other five definitions are reported separately as outcome-definition
  sensitivity (AUC 0.589–0.720) rather than folded into the multiplicity correction.
- **Target-antigen normalization.** 64 raw strings become 63 after cleaning 7 line breaks and
  1 `Antigen Info` tag, which merges the two CD33 spellings. Merging 3 synonym pairs
  (HER2/ERBB2, TROP-2/TACSTD2, FOLR1 long and short) leaves 60.

### 4. Launch the web profiler

```bash
streamlit run app.py
```

A red banner appears at the top of the page when the startup integrity check fails. When the
check passes, the verification line sits inside the Reference Model Info panel, which is
collapsed by default. If the red banner appears, the displayed scores differ from the
manuscript and should not be shared.

---

## Frozen reference results

The primary endpoint is the conservative monotherapy clinical stage (`등급_단독_보수`).
Late-stage *n* = 34 (Approved 16 + Phase 3 18) and early-stage *n* = 64 (Phase 2 23 +
Phase 1 41). Antibodies that reached a late stage only in combination therapy are classified
early. Composite designations such as Phase 1/2 take the lower stage.

| Metric / audit item | Frozen value | Notes |
|---|---|---|
| Reference LOO Mahalanobis distance | median **3.91** (range 2.45–7.26) | rank 14/14, condition number 224.4 |
| **Late vs. early LOO ROC-AUC** | **0.7096** (0.710) | pairwise inversion rate 29.04 % (= 1 − AUC) |
| Bootstrap 95 % CI, antigen-cluster (primary) / simple | **[0.5667, 0.8262]** / [0.5932, 0.8099] | *B* = 2,000, 60 normalized targets |
| Global exact permutation *p*, single / 42-grid | **0.0003** / **0.0041** | grid null 95th 0.6599, 99th 0.6949, grid-max *p* = 0.0007 |
| 4-stage ordinal Spearman ρ (*p*) | **+0.246** (*p* = 0.0146) | tie-adjusted. Unadjusted (`tie_tol=False`) is +0.245 (*p* = 0.0150) |
| Within-target restricted permutation | null median **0.6549**, ***p* = 0.0734** | 42-grid *p* = 0.2605. About **73.9 %** of the above-chance AUC overlaps target structure (12 mixed-label targets) |
| One-antibody-per-target resampling (14 descriptors) | median **0.6553** [0.595, 0.705] | 60 independent targets |
| Individual-score refit-bootstrap 95 % CI width | median **4.78 points** (range 1.8–6.2) | computed within the same 98-antibody ranking |
| Antibody-origin null test | Kruskal–Wallis *p* = **0.484** | Humanized 71 / Human 14 / Chimeric 13 |

### Discriminative performance across estimators and protocols

| Estimator | Protocol | AUC | 95 % CI | Spearman ρ | *p* (ρ) | *p* (perm.) |
|---|---|---|---|---|---|---|
| **Empirical** | **LOO** | **0.710** | **[0.593, 0.810]** | **+0.246** | **0.0146** | **0.0003** |
| Empirical | repeated 5-fold | 0.710 | [0.595, 0.811] | +0.253 | 0.0120 | 0.0003 |
| MinCovDet | LOO | 0.704 | [0.588, 0.814] | +0.259 | 0.0099 | 0.0006 |
| MinCovDet | repeated 5-fold | 0.684 | [0.565, 0.794] | +0.228 | 0.0241 | 0.0011 |
| Ledoit–Wolf | LOO | 0.696 | [0.577, 0.805] | +0.257 | 0.0106 | 0.0009 |
| Ledoit–Wolf | repeated 5-fold | 0.694 | [0.572, 0.802] | +0.255 | 0.0112 | 0.0010 |

All six settings reach significance (Spearman *p* = 0.0099–0.0241), but robustness is not
uniform. MinCovDet with repeated 5-fold is the weakest setting at AUC 0.684, and its CI lower
bound of 0.565 is the lowest of the six.

Descriptor-set sensitivity under LOO and empirical covariance spans 0.506 to 0.734. CDR3 14
gives 0.710, instability-excluded 12 gives 0.729, instability and aromaticity-excluded 10
gives 0.734 (the grid maximum), pH 6.0-charge-excluded 12 gives 0.682, HCDR3-only 7 gives
0.616, LCDR3-only 7 gives 0.630, and full-chain 14 descriptors give 0.506. The signal is
specific to CDR3.

### Multiplicity correction is monotone in grid size

| Grid | Settings | Null 95th | Null 99th | *p* (vs. 0.710) |
|---|---|---|---|---|
| Empirical × LOO alone | 1 | 0.6020 | 0.6425 | 0.0003 |
| 3 estimators × 2 protocols | 6 | 0.6222 | 0.6618 | 0.0010 |
| 6 descriptor sets × 3 estimators (LOO) | 18 | 0.6503 | 0.6850 | 0.0026 |
| 6 descriptor sets × 3 estimators × 2 protocols | 36 | 0.6544 | 0.6893 | 0.0031 |
| **7 descriptor sets × 3 estimators × 2 protocols** | **42** | **0.6599** | **0.6949** | **0.0041** |

The pre-specified result of 0.710 exceeds the 99th percentile of the 42-setting null. This
correction covers selection bias arising from setting search only. Target-antigen confounding
is a separate and larger issue, treated under Limitations.

### Score distribution is not monotone in stage

| Stage | *n* | Median | IQR |
|---|---|---|---|
| Approved | 16 | 6.58 | [4.06, 8.39] |
| Phase 3 | 18 | **7.29** | [5.91, 8.83] |
| Phase 2 | 23 | 4.12 | [2.92, 6.46] |
| Phase 1 | 41 | **4.90** | [2.52, 7.38] |
| **Late-stage** | 34 | **7.17** | [4.72, 8.83] |
| **Early-stage** | 64 | **4.76** | [2.66, 6.94] |

Phase 3 outscores Approved, and Phase 1 outscores Phase 2. Only the binary late-vs-early
contrast is validated. The 4-stage label must not be read as a monotonic trend.

### Approved counterexamples scoring below 5.00

Six of the 16 approved antibodies fall below the midpoint. Approval is counted by first
regulator (FDA, EC, NMPA, MHLW/PMDA). Scores come from `adc_scorer.점수계산()` with LOO
97-antibody standardization and signed decomposition *z* ⊙ (Σ⁻¹*z*), matching the web app
output.

| Antibody | Score | Top driving feature (signed) | LOO z-score |
|---|---|---|---|
| Telisotuzumab | 4.99 | `HCDR3_Instability` | +2.34 σ |
| Loncastuximab | 4.12 | `LCDR3_Length` | −3.14 σ |
| Belantamab | 3.89 | `HCDR3_Charge_pH6.0` | −1.62 σ |
| Disitamab | 3.07 | `LCDR3_Length` | −3.14 σ |
| Pivekimab | 2.61 | `HCDR3_Charge_pH6.0` | −2.51 σ |
| Brentuximab | 2.15 | `LCDR3_Charge_pH7.4` | −2.18 σ |

> **On signed decomposition.** Terms are order-independent and sum exactly to *d*². Individual
> terms can be negative because descriptors are correlated, so a positive term's share can
> exceed 100 %. Pivekimab's `HCDR3_Charge_pH6.0` reaches +107.7 %, offset by
> `HCDR3_Charge_pH7.4` at −38.1 %. A plain Cholesky decomposition is order-dependent and
> varies 0.0–43.6 % across 200 permutations. The web profiler's Shapley view averages over
> random permutations instead, and is offered as an auxiliary diagnostic rather than a
> manuscript result.

---

## Implementation notes

- **FR4 anchoring.** The last occurrence of the FR4 terminal motif (heavy `W[GA]xG`, light
  `F[GA]xG`) is fixed as the right anchor. The nearest upstream conserved Cys is then found by
  backward search. Boundaries are IMGT-consistent and extraction succeeds on all 98 antibodies,
  giving VH 114–124 aa, VL 104–113 aa, HCDR3 7–17 aa, LCDR3 7–11 aa, and zero non-standard
  residues inside any reference CDR3.
- **Boundary search runs before residue substitution.** Reversing that order truncated a
  13-residue CDR3 to 4 residues in testing and moved a score from 7.52 to 1.92.
- **Non-standard residues are handled by position.** Unresolved residues inside a CDR3 halt
  scoring with a `ValueError`. Residues outside produce a warning and a score with full-chain
  descriptors marked unreliable. Scoring never returns a quietly degraded number.
- **Tie tolerance matters.** With `atol = 1e-12` disabled, Sacituzumab and Tizetatug receive
  different scores even though their 14 descriptors are exactly identical.

### Python API

Identifiers are Korean. User-facing strings are English.

| Identifier | Meaning |
|---|---|
| `기준모형(path, 추정기, loo, 동점보정)` | Reference-model class. `추정기` is the estimator (`"표준"` empirical, `"robust"` MinCovDet, `"축소"` Ledoit–Wolf), `loo` is `"self"` or `"clone"`, `동점보정` is tie tolerance |
| `점수계산(model, 중쇄, 경쇄, ...)` | Score one antibody. `중쇄` heavy, `경쇄` light, `이름` name, `기여방식` is `"부호"` (signed) or `"shapley"` |
| `일괄점수계산(model, table)` | Batch scoring from a DataFrame with `항체명` / `중쇄서열` / `경쇄서열` |
| `회귀검증(path)` · `빠른무결성(model)` | Full regression suite (12) · fast startup check (7) |
| `변수14` | The 14 descriptor names |
| Result keys | `점수` score · `거리` distance · `순위` rank · `기여도` contributions · `범위경고` saturation warning · `서열경고` sequence warnings |

```python
from adc_scorer import 기준모형, 점수계산

model = 기준모형("01_서열DB_v5.xlsx", 조용히=True)        # fit (LOO), ~2 s

res = 점수계산(model, 중쇄=heavy_aa, 경쇄=light_aa,
               isotype="IgG1", 이름="My Antibody", 출력=False)

print(res["점수"], res["거리"], res["순위"])              # e.g. 5.64  3.857  48
print(res["기여도"].head(3))                              # top 3 contributing descriptors
```

---

## Data provenance and audit scope

Initial candidates were collected from ADCdb and Thera-SAbDab. Structural validation was then
applied to all 98 entries. It checks constant-region motif presence, variable and constant
boundary identification, and chain-length plausibility. Discrepancies found this way were
cross-checked against primary registries (USAN, WHO INN, FDA GSRS/UNII) and corrected. Every
correction is logged row by row in the audit-log sheet of the spreadsheet.

Sequences without structural anomalies were not individually re-audited against primary
registries. This dataset is therefore not exhaustively primary-source verified. Anyone
redistributing the spreadsheet should confirm the terms of each upstream source.

A discontinuation or withdrawal note is recorded for 57 antibodies. Safety or toxicity is
cited in 14 of them. None of the 57 attributes the failure to the antibody's own
physicochemical properties such as aggregation, solubility or non-specific binding.

---

## Interpretation and known limitations

1. **Exploratory typicality, not clinical prediction.** The primary contrast is a descriptive
   binary association with no external prospective test set. LOO is internal resampling within
   the same 98 antibodies, so the AUC is an association rather than predictive performance.
   Stage medians are not monotonic, and 6 of 16 approved antibodies score below 5.00.
2. **Target-antigen confounding is the dominant limitation.** Antibodies against the same
   antigen share epitope-driven CDR3 chemistry. Restricting permutation to within-target strata
   gives a null median AUC of 0.6549 (*p* = 0.0734, 42-grid *p* = 0.2605). Roughly
   three-quarters of the above-chance discrimination overlaps target structure, and this cohort
   lacks the power to isolate a purely target-independent effect.
3. **Individual uncertainty is wide.** At *n* = 98 the reference-refit bootstrap 95 % interval
   for an individual score has a median width of 4.78 points on a 9-point scale. Scores are
   coarse typicality bands and cannot rank two candidates against each other. Resolution is
   likewise coarse, with one rank step worth about 0.09 points, and scores saturate at 1.00 and
   10.00 outside the reference distance range.
4. **Domain coverage limits extrapolation.** The reference set is dominated by IgG1 (92/98) and
   κ light chains (95/98). λ light chains (3/98, median score 1.60 against 5.64 for κ) and
   non-IgG1/2/4 formats are out-of-domain and trigger automatic warnings in both
   `adc_scorer.py` and `app.py`. A low score there reflects under-representation rather than
   unsuitability.
5. **Antibody sequence only.** Linker chemistry, payload class, DAR, conjugation site, binding
   affinity, immunogenicity of non-human frameworks, and 3-D surface patches are not modeled.
   Side-chain effects of non-standard residues are not modeled either.
6. **Survivorship.** The cohort contains only antibodies that reached the clinic. The model
   describes variation within clinical-stage space, not the boundary between clinical and
   preclinical candidates.
7. **The audit is partial.** See Data provenance and audit scope above. Undetected registry
   errors remain possible.
8. **Calendar time is an unquantified confounder.** Approval era and antibody-engineering norms
   have shifted over time, and later-generation ADCs may differ in both CDR3 typicality and
   clinical advancement rate. Entry-year curation and nomenclature-based stratification are not
   finalized, so calendar-time confounding is noted qualitatively here and left for a future
   time-adjusted analysis.

---

## Reproducibility policy

Neither scoring path runs quietly when the numbers move. `adc_scorer.py` holds 12 frozen values
and `reproduce_stats.py` holds 39. The web app re-checks a 7-item subset at startup and shows a
red banner on any mismatch.

Small changes to LOO exclusion rules, tie-handling tolerance or package versions can shift
scores across the whole cohort without any visible error. If a frozen check fails after a code
or dependency edit, revert the change, or update the manuscript and the frozen baselines
together. Do not loosen the tolerances.

---

## Citation

> Kwon, S. H. (2026). *Sequence-Based Profiling of CDR3 Physicochemical Typicality in
> Clinical-Stage ADC Antibodies.* B.S. Thesis, Department of Biomedical Engineering,
> Sungkyunkwan University.

## License

Code and curated data are provided for academic review and non-commercial research
reproducibility accompanying the thesis. Formal open-source and dataset licensing terms will be
finalized upon publication. Upstream sequence registry terms apply to redistributed data.
