# -*- coding: utf-8 -*-
"""
app.py — ADC-CDR3 Typicality Profiler (Streamlit, English UI for Thesis & Demo)
"""

import re
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import streamlit as st

from adc_scorer import 기준모형, 점수계산, 서열정리, 변수14, 빠른무결성

DATA_PATH = str(Path(__file__).resolve().parent / "01_서열DB_v5.xlsx")
NOT_SPECIFIED = "— Not specified —"

_FEAT_EN = {
    "HCDR3_길이": "HCDR3_Length",
    "HCDR3_pI": "HCDR3_pI",
    "HCDR3_전하74": "HCDR3_Charge_pH7.4",
    "HCDR3_전하60": "HCDR3_Charge_pH6.0",
    "HCDR3_GRAVY": "HCDR3_GRAVY",
    "HCDR3_방향족": "HCDR3_Aromaticity",
    "HCDR3_불안정": "HCDR3_Instability",
    "LCDR3_길이": "LCDR3_Length",
    "LCDR3_pI": "LCDR3_pI",
    "LCDR3_전하74": "LCDR3_Charge_pH7.4",
    "LCDR3_전하60": "LCDR3_Charge_pH6.0",
    "LCDR3_GRAVY": "LCDR3_GRAVY",
    "LCDR3_방향족": "LCDR3_Aromaticity",
    "LCDR3_불안정": "LCDR3_Instability",
}

st.set_page_config(page_title="ADC-CDR3 Typicality Profiler", page_icon="🧬", layout="wide")


def file_signature(path: str) -> tuple:
    """Use file mtime and size as a cache key to auto-refresh when the DB is updated."""
    st_ = Path(path).stat()
    return (st_.st_mtime_ns, st_.st_size)

@st.cache_resource(show_spinner="Fitting reference model from sequence database...")
def load_model(path: str, signature: tuple):
    return 기준모형(path, 추정기="표준", 조용히=True, loo="self", 동점보정=True)


@st.cache_resource(show_spinner="Verifying frozen reference integrity...")
def load_integrity(_model, signature: tuple):
    return 빠른무결성(_model)

_HEAVY_LEN_RANGES = {
    "IgG1": (410, 490, "~440–460 aa"),
    "IgG2": (410, 490, "~440–460 aa"),
    "IgG4": (410, 490, "~440–460 aa"),
    "IgA1": (430, 510, "~460–480 aa"),
    "IgA2": (430, 510, "~460–480 aa"),
    "IgG3": (460, 560, "~490–520 aa"),
    "IgD":  (470, 550, "~500–520 aa"),
    "IgE":  (510, 590, "~540–560 aa"),
    "IgM":  (540, 620, "~570–590 aa"),
    "Other (Fab/scFv, etc.)": (95, 700, "~100–300 aa for fragments"),
}


def precheck_sequence(raw: str, label: str, isotype: str = NOT_SPECIFIED, is_heavy: bool = True):
    """Syntax, nucleotide, and isotype-aware length pre-check."""
    errors, warns = [], []
    if ">" in str(raw):
        warns.append(f"{label}: FASTA header detected and stripped automatically.")
    s = 서열정리(raw)
    if not s:
        errors.append(f"{label}: Sequence is empty after stripping headers and whitespace.")
        return s, errors, warns
    if set(s) <= set("ACGTUN") and len(s) > 30:
        errors.append(f"{label}: Input appears to be a nucleotide sequence. Please enter an amino acid sequence.")

    if is_heavy:
        if isotype in _HEAVY_LEN_RANGES:
            lo, hi, desc = _HEAVY_LEN_RANGES[isotype]
            if not lo <= len(s) <= hi:
                warns.append(f"{label}: Length is {len(s)} aa (typical {isotype} heavy chain: {desc}).")
        elif not 150 <= len(s) <= 650:
            warns.append(
                f"{label}: Length is {len(s)} aa (typical full-length heavy chain: "
                f"IgG1/2/4 ~440–460 aa; IgA ~460–480 aa; IgG3/IgD ~490–520 aa; IgE/IgM ~540–590 aa)."
            )
    else:
        lo, hi = (95, 350) if isotype == "Other (Fab/scFv, etc.)" else (180, 300)
        if not lo <= len(s) <= hi:
            warns.append(
                f"{label}: Length is {len(s)} aa (typical light chain: ~210–220 aa; up to ~270 aa for masked/probody formats)."
            )

    return s, errors, warns

def format_contrib_en(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    if "변수" in out.columns:
        out["변수"] = out["변수"].map(lambda x: _FEAT_EN.get(x, x))
    return out.rename(columns={
        "변수": "Feature",
        "표준화값": "Z-score",
        "기여": "Contribution",
        "기여(Shapley)": "Contribution (Shapley)",
        "기여율%": "Share (%)",
    })

# ---------------------------------------------------------------- 헤더
st.title("ADC-CDR3 Typicality Profiler")
st.caption(
    "Unsupervised Mahalanobis profiling against 98 clinical-stage ADC antibodies "
    "— descriptive typicality, not a probability of clinical success."
)

try:
    _sig = file_signature(DATA_PATH)
except OSError:
    st.error(
        f"Sequence database not found or unreadable: `{DATA_PATH}`\n\n"
        f"Make sure `app.py`, `adc_scorer.py`, and `01_서열DB_v5.xlsx` are located in the same folder."
    )
    st.stop()

try:
    model = load_model(DATA_PATH, _sig)
except Exception as e:
    st.error(f"Failed to initialize reference model: {e}")
    st.stop()

_ok, _items =load_integrity(model, _sig)
if not _ok:
    st.error(
        "Frozen reference integrity check failed — scores may differ from the manuscript.\n\n"
        + "\n".join(("✅ " if o else "❌ ") + t for o, t in _items)
    )
with st.expander("Reference Model Info", expanded=False):
    c = st.columns(4)
    c[0].metric("Reference Antibodies", f"{len(model.X)}")
    c[1].metric("Descriptors", f"{len(변수14)}")
    c[2].metric("Median Distance", f"{np.median(model.기준거리):.2f}")
    c[3].metric("Distance Range", f"{model.기준거리.min():.2f} – {model.기준거리.max():.2f}")
    st.caption(
        f"Covariance: Empirical   \n"
        f"LOO mode: `{model.loo}` · Tie tolerance: `{model.동점보정}`  \n"
        f"Reference composition: IgG1 (92), IgG2 (3), IgG4 (3) · kappa (95), lambda (3)  \n"
        f"Clinical stage labels are never used in model fitting."
    )
    if _ok:
        st.caption("✓ Frozen manuscript reference values (v5) verified.")

# ---------------------------------------------------------------- 입력
st.subheader("1. Antibody Information")
c_name, c_iso, c_ori = st.columns([2, 1, 1])
name = c_name.text_input("Antibody name", placeholder="e.g., Enfortumab")
isotype = c_iso.selectbox(
    "Isotype (QC check only; not used in scoring)",
    [NOT_SPECIFIED, "IgG1", "IgG2", "IgG3", "IgG4", "IgA1", "IgA2", "IgD", "IgE", "IgM", "Other (Fab/scFv, etc.)"],
)
origin = c_ori.selectbox(
    "Antibody origin (metadata only; not used in scoring)",
    [NOT_SPECIFIED, "Human", "Humanized", "Chimeric", "Murine"],
)

st.subheader("2. Full-Length Sequences")
c1, c2 = st.columns(2)
heavy = c1.text_area("Heavy chain (amino acid or FASTA)", height=220)
light = c2.text_area("Light chain (amino acid or FASTA)", height=220)

decomp_label = st.radio(
    "Feature contribution method",
    ["Signed decomposition (manuscript default)", "Shapley (order-independent auxiliary diagnostic)"],
    horizontal=True,
    help="Signed decomposition z ⊙ (Σ⁻¹z) is order-independent and sums to d², but individual "
         "terms can be negative due to feature correlations. Shapley averages Cholesky decompositions "
         "over random permutations (all non-negative, sum = d², auxiliary diagnostic only).",
)
contrib_mode = "부호" if decomp_label.startswith("Signed") else "shapley"

fp = hashlib.sha1(f"{name}|{isotype}|{origin}|{heavy}|{light}|{contrib_mode}".encode()).hexdigest()
if st.session_state.get("fp") != fp:
    st.session_state.pop("result", None)

if st.button("Analyze Antibody", type="primary"):
    st.session_state.pop("result", None)
    if not name.strip():
        st.error("Please enter an antibody name.")
    elif not heavy.strip() or not light.strip():
        st.error("Please enter both heavy and light chain sequences.")
    else:
        H, eH, wH = precheck_sequence(heavy, "Heavy chain", isotype=isotype, is_heavy=True)
        L, eL, wL = precheck_sequence(light, "Light chain", isotype=isotype, is_heavy=False)
        if H and L and len(H) < len(L):
            wH.append("Heavy chain is shorter than light chain — verify that the two fields are not swapped.")
        for w in wH + wL:
            st.warning(w)
        if eH or eL:
            for e in eH + eL:
                st.error(e)
        else:
            try:
                if isotype == "Other (Fab/scFv, etc.)":
                    st.warning(
                        "Out-of-domain format: the reference set (n = 98) contains only full-length IgG "
                        "(IgG1 92 / IgG2 3 / IgG4 3). A fragment derived from the same VH/VL returns the "
                        "parent IgG's CDR3 score unchanged; the score does not reflect format viability."
                        )
                iso_arg = None if isotype in (NOT_SPECIFIED, "Other (Fab/scFv, etc.)") else isotype
                ori_arg = None if origin == NOT_SPECIFIED else origin
                res = 점수계산(
                    model, 중쇄=heavy, 경쇄=light,
                    isotype=iso_arg, origin=ori_arg,
                    이름=name.strip(), 출력=False, 기여방식=contrib_mode,
                )
                st.session_state["result"] = res
                st.session_state["fp"] = fp
            except ValueError as e:
                st.error(str(e))
            except Exception as e:
                st.error(f"Analysis failed: {e}")

# ---------------------------------------------------------------- 결과
if "result" in st.session_state:
    R = st.session_state["result"]
    n = R["기준수"]
    st.divider()
    st.subheader("3. Profiling Result")

    m1, m2, m3 = st.columns(3)
    m1.metric("CDR3 Typicality Score", f"{R['점수']:.2f} / 10.00")
    m2.metric(
        "Mahalanobis Distance", f"{R['거리']:.3f}",
        help=f"Reference median: {np.median(model.기준거리):.3f} / max: {R['기준최대']:.3f}",
    )
    _분모 = n if R.get("DB중복") else n + 1
    m3.metric("Reference Rank", f"{R['순위']} / {_분모}")

    if R["범위경고"]:
        st.error(R["범위경고"])
    if R["Isotype도메인경고"]:
        st.warning(R["Isotype도메인경고"])
    if R["기원경고"]:
        st.info(R["기원경고"])
    for sw in R.get("서열경고", []):
        st.warning(sw)
    for u in R.get("UAA기록", []):
        st.info(f"Non-standard residue handling: {u}")
    if not R.get("전장특성신뢰", True):
        st.warning(
            "Full-chain descriptors are affected by removed non-standard residues. "
            "The CDR3-based typicality score is unaffected."
        )

    st.info(
        f"Resolution: 1 rank = {9 / n:.2f} points. Bootstrap 95% intervals for individual scores "
        f"span approximately 2–6 points; interpret individual scores as broad bands rather than exact rankings."
    )

    if R.get("DB중복"):
        st.caption(
            f"Note: Identical 14-feature CDR3 profile to reference entry ({R['DB중복']}). "
            f"Evaluated out-of-sample after excluding the matching reference entry."
        )
        
    st.subheader("Extracted CDR3 Regions")
    st.write(
        f"**HCDR3:** `{R['HCDR3']}` ({len(R['HCDR3'])} aa)  ·  "
        f"**LCDR3:** `{R['LCDR3']}` ({len(R['LCDR3'])} aa)"
    )
    norm_txt = f"  ·  Normalized: {', '.join(R['정규화기록'])}" if R["정규화기록"] else ""
    st.caption(
        f"Heavy: {R['중쇄길이']} aa → VH {R['VH길이']} aa  ·  "
        f"Light: {R['경쇄길이']} aa → VL {R['VL길이']} aa{norm_txt}"
    )

    st.subheader("Isotype & Origin Metadata")
    if R["Isotype판정"] == "일치":
        st.success(f"Isotype confirmed: {R['Isotype추정']} ({R['Isotype메시지']})")
    elif R["Isotype판정"] in ("생략", "자동추정"):
        st.info(R["Isotype메시지"])
    else:
        st.warning(R["Isotype메시지"])
    st.caption(
        f"Detected light-chain constant region: {R['경쇄종류'] or 'not detected'}  ·  "
        f"Declared origin: {R['항체기원']}  ·  "
        f"Isotype and origin are used for QC/metadata only and do not enter the scoring model."
    )

    contrib_title = (
        "Feature Contributions to d² — Signed Decomposition z ⊙ (Σ⁻¹z)"
        if R["기여방식"] == "부호"
        else "Feature Contributions to d² — Shapley (Order-Independent)"
    )
    st.subheader(contrib_title)
    if R["기여방식"] == "부호":
        st.caption(
            "Sum = d² (order-independent, manuscript default). Negative values indicate "
            "correlation-adjusted offsets that reduce Mahalanobis distance."
        )
    else:
        st.caption(
            "Sum = d², all non-negative, order-independent (averaged over random Cholesky permutations). "
            "Auxiliary diagnostic for the web app; use signed decomposition for manuscript tables."
        )
        
    contrib_en = format_contrib_en(R["기여도"])
    st.dataframe(contrib_en, width="stretch", hide_index=True)

    safe_name = re.sub(r"[^A-Za-z0-9._-]", "_", R["이름"])
    st.download_button(
        "Download Contributions (CSV)",
        data=contrib_en.to_csv(index=False).encode("utf-8-sig"),
        file_name=f"{safe_name}_contributions.csv",
        mime="text/csv",
    )

    with st.expander("Reference Score Distribution (n = 98)"):
        DB = model.DB
        rows = []
        if "후기임상" in DB:
            for lbl, mask in (("Late-stage (Phase 3 / Approved)", DB.후기임상 == 1),
                              ("Early-stage (Phase 1–2)", DB.후기임상 == 0)):
                v = DB.loc[mask, "기준점수"]
                rows.append({
                    "Group": lbl, "n": len(v),
                    "Median": round(v.median(), 2),
                    "Q1": round(v.quantile(0.25), 2),
                    "Q3": round(v.quantile(0.75), 2),
                })
                                  
        if "라벨" in DB:
            for code, lbl in ((4, "└ Approved"), (3, "└ Phase 3"), (2, "└ Phase 2"), (1, "└ Phase 1")):
                v = DB.loc[DB.라벨 == code, "기준점수"]
                if len(v):
                    rows.append({
                        "Group": lbl, "n": len(v),
                        "Median": round(v.median(), 2),
                        "Q1": round(v.quantile(0.25), 2),
                        "Q3": round(v.quantile(0.75), 2),
                    })
        st.dataframe(pd.DataFrame(rows), width="stretch", hide_index=True)
        st.caption(
            "The primary contrast is binary (late-stage vs. early-stage). "
            "Stage medians are non-monotonic (Phase 3 > Approved); do not interpret as a 4-stage monotonic trend."
        )

    st.warning(
        "This score measures CDR3 physicochemical typicality relative to 98 clinical-stage ADC antibodies. "
        "It is **not** a probability of clinical success, and an atypical score indicates a need for "
        "further review rather than intrinsic unsuitability."
    )
