# -*- coding: utf-8 -*-
"""
app.py — ADC Antibody CDR3 Typicality Profiling (Streamlit, v8 최종 배포본)
"""

import re
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import streamlit as st

from adc_scorer import 기준모형, 점수계산, 서열정리, 변수14, 빠른무결성

DATA_PATH = str(Path(__file__).resolve().parent / "01_서열DB_v5.xlsx")
미입력 = "— 미입력 —"

st.set_page_config(page_title="ADC CDR3 Typicality", page_icon="🧬", layout="wide")


def 파일서명(path: str):
    """엑셀 파일의 수정시각·크기를 캐시 키로 쓴다.

    @st.cache_resource 는 인자값으로만 캐시를 구분하므로, 경로만 넘기면
    서열 DB 를 교체해도 옛 기준모형이 그대로 재사용된다. 수정시각과 크기를
    함께 넘겨 파일이 바뀌면 자동으로 다시 적합하게 한다.
    """
    st_ = Path(path).stat()
    return (st_.st_mtime_ns, st_.st_size)


@st.cache_resource(show_spinner="서열 DB 로 기준모형을 적합하는 중…")
def load_model(path: str, 서명: tuple):
    return 기준모형(path, 추정기="표준", 조용히=True, loo="self", 동점보정=True)


@st.cache_resource(show_spinner="동결 수치 무결성을 확인하는 중…")
def load_무결성(_model, 서명: tuple):
    """무결성 검사는 위젯을 누를 때마다 다시 돌 필요가 없으므로 캐시한다.

    인자명 앞의 _ 는 Streamlit 이 해시하지 않는다는 표시다(기준모형 객체는
    해시할 수 없다). 캐시 구분은 뒤의 서명 인자가 담당한다.
    """
    return 빠른무결성(_model)


def 사전검사(raw: str, 라벨: str):
    오류, 경고 = [], []
    if ">" in str(raw):
        경고.append(f"{라벨}: FASTA 헤더를 감지하여 자동 제거했습니다.")
    s = 서열정리(raw)
    if not s:
        오류.append(f"{라벨}: 헤더·공백을 제거하면 서열이 비어 있습니다.")
        return s, 오류, 경고
    if set(s) <= set("ACGTUN") and len(s) > 30:
        오류.append(f"{라벨}: 핵산 서열로 보입니다. 아미노산 서열을 입력하십시오.")
    if not 150 <= len(s) <= 700:
        경고.append(f"{라벨}: 길이가 {len(s)}aa 입니다 "
                    f"(일반적 IgG — 중쇄 약 440~460aa, 경쇄 약 210~220aa. "
                    f"IgG3·IgA·IgM 중쇄는 더 길 수 있습니다).")
    return s, 오류, 경고


# ---------------------------------------------------------------- 헤더
st.title("ADC CDR3 Physicochemical Typicality")
st.caption("임상 진입 ADC 항체 98개에 대한 비지도 마할라노비스 전형성 "
           "— 기술적 프로파일링이며 임상 성공 확률이 아닙니다.")

try:
    _서명 = 파일서명(DATA_PATH)
except OSError:
    st.error(f"서열 데이터베이스를 찾을 수 없습니다: `{DATA_PATH}`\n\n"
             f"app.py · adc_scorer.py · 01_서열DB_v5.xlsx 세 파일이 "
             f"같은 폴더에 있는지 확인하십시오.")
    st.stop()

try:
    model = load_model(DATA_PATH, _서명)
except FileNotFoundError:
    st.error(f"서열 데이터베이스를 찾을 수 없습니다: `{DATA_PATH}`")
    st.stop()
except Exception as e:
    st.error(f"기준모형 초기화 실패: {e}")
    st.stop()

_ok, _항목 = load_무결성(model, _서명)
if _ok:
    st.success("동결 수치 무결성 확인 — " + " · ".join(t for _, t in _항목))
else:
    st.error("⚠ 동결 수치 불일치 — 이 앱의 점수는 논문 수치와 다릅니다. "
             "서열 DB 또는 코드가 변경되었는지 확인하십시오.\n\n"
             + "\n".join(("✅ " if o else "❌ ") + t for o, t in _항목))

with st.expander("기준모형 정보", expanded=False):
    c = st.columns(4)
    c[0].metric("기준 항체", f"{len(model.X)}개")
    c[1].metric("변수", f"{len(변수14)}개")
    c[2].metric("거리 중앙값", f"{np.median(model.기준거리):.2f}")
    c[3].metric("거리 범위", f"{model.기준거리.min():.2f} ~ {model.기준거리.max():.2f}")
    st.caption(
        f"공분산 {model.추정기명} · LOO {model.loo} · 동점보정 {model.동점보정} · "
        f"아이소타입 구성 IgG1 92 / IgG2 3 / IgG4 3 · 경쇄 kappa 95 / lambda 3. "
        f"임상 단계 라벨은 점수 계산에 전혀 사용되지 않습니다."
    )

# ---------------------------------------------------------------- 입력
st.subheader("1. 항체 정보")
c_name, c_iso, c_ori = st.columns([2, 1, 1])
name = c_name.text_input("항체명", placeholder="예: Enfortumab")
isotype = c_iso.selectbox("Isotype (검증 전용, 점수 미반영)",
                          [미입력, "IgG1", "IgG2", "IgG3", "IgG4", "IgA", "IgM"])
origin = c_ori.selectbox("항체 기원 (메타데이터, 점수 미반영)",
                         [미입력, "Human", "Humanized", "Chimeric", "Murine"])

st.subheader("2. 전장 서열")
c1, c2 = st.columns(2)
heavy = c1.text_area("중쇄 (아미노산 또는 FASTA)", height=220)
light = c2.text_area("경쇄 (아미노산 또는 FASTA)", height=220)

기여방식라벨 = st.radio(
    "기여도 분해 방식", ["부호 분해 (논문 수록 방식)", "Shapley (변수순서 비의존 보조 진단)"],
    horizontal=True,
    help="부호 분해 z⊙(Σ⁻¹z) 는 변수 순서에 의존하지 않지만 상관 보정 때문에 "
         "개별 항이 음수가 될 수 있습니다. Shapley 는 전 항이 비음수이고 합이 d² 이며 "
         "변수 순서에 의존하지 않습니다. 단 논문 표·그림에는 부호 분해를 쓰십시오.")
기여방식 = "부호" if 기여방식라벨.startswith("부호") else "shapley"

fp = hashlib.sha1(f"{name}|{isotype}|{origin}|{heavy}|{light}|{기여방식}".encode()).hexdigest()
if st.session_state.get("fp") != fp:
    st.session_state.pop("result", None)

if st.button("항체 분석", type="primary"):
    st.session_state.pop("result", None)
    if not name.strip():
        st.error("항체명을 입력하십시오.")
    elif not heavy.strip() or not light.strip():
        st.error("중쇄와 경쇄를 모두 입력하십시오.")
    else:
        H, eH, wH = 사전검사(heavy, "중쇄")
        L, eL, wL = 사전검사(light, "경쇄")
        if H and L and len(H) < len(L):
            wH.append("중쇄가 경쇄보다 짧습니다 — 두 입력란이 바뀌지 않았는지 확인하십시오.")
        for w in wH + wL:
            st.warning(w)
        if eH or eL:
            for e in eH + eL:
                st.error(e)
        else:
            try:
                res = 점수계산(model, 중쇄=heavy, 경쇄=light,
                              isotype=(None if isotype == 미입력 else isotype),
                              origin=(None if origin == 미입력 else origin),
                              이름=name.strip(), 출력=False, 기여방식=기여방식)
                st.session_state["result"] = res
                st.session_state["fp"] = fp
            except ValueError as e:
                st.error(str(e))
            except Exception as e:
                st.error(f"분석 실패: {e}")

# ---------------------------------------------------------------- 결과
if "result" in st.session_state:
    R = st.session_state["result"]
    n = R["기준수"]
    st.divider()
    st.subheader("3. 분석 결과")

    m1, m2, m3 = st.columns(3)
    m1.metric("CDR3 전형성 점수", f"{R['점수']:.2f} / 10.00")
    m2.metric("마할라노비스 거리", f"{R['거리']:.3f}",
              help=f"기준 중앙값 {np.median(model.기준거리):.3f} / 최대 {R['기준최대']:.3f}")
    m3.metric("기준 내 순위", f"{R['순위']} / {n}")

    if R["범위경고"]:
        st.error(R["범위경고"])
    if R["Isotype도메인경고"]:
        st.warning(R["Isotype도메인경고"])
    if R["기원경고"]:
        st.info(R["기원경고"])
    for sw in R.get("서열경고", []):
        st.warning(sw)
    for u in R.get("UAA기록", []):
        st.info(f"비표준 아미노산 처리: {u}")
    if not R.get("전장특성신뢰", True):
        st.warning("중쇄·경쇄 전장 특성값은 비표준 잔기가 삭제된 상태입니다. "
                   "CDR3 기반 점수에는 영향이 없으나 전장 특성은 참고하지 마십시오.")

    st.info(f"해상도: 1순위 = {9/n:.2f}점. 개별 점수의 부트스트랩 95% 구간은 "
            f"실측상 약 2~6점 폭입니다(기준 항체 4개 측정: 1.7 / 3.6 / 3.7 / 5.9점). "
            f"개별 점수는 정확한 순위가 아니라 넓은 구간으로 읽으십시오.")

    if R.get("DB중복"):
        st.caption(f"참고: 기준 항체 '{R['DB중복']}' 와 14변수가 동일합니다. "
                   f"해당 항체를 제외한 뒤 표본 외 조건으로 채점했습니다.")

    st.subheader("추출된 CDR3")
    st.write(f"**HCDR3:** `{R['HCDR3']}` ({len(R['HCDR3'])} aa)  ·  "
             f"**LCDR3:** `{R['LCDR3']}` ({len(R['LCDR3'])} aa)")
    정규 = f"  ·  정규화: {', '.join(R['정규화기록'])}" if R["정규화기록"] else ""
    st.caption(f"중쇄 {R['중쇄길이']}aa → VH {R['VH길이']}aa  ·  "
               f"경쇄 {R['경쇄길이']}aa → VL {R['VL길이']}aa{정규}")

    st.subheader("Isotype · 기원 메타데이터")
    if R["Isotype판정"] == "일치":
        st.success(R["Isotype메시지"])
    elif R["Isotype판정"] in ("생략", "자동추정"):
        st.info(R["Isotype메시지"])
    else:
        st.warning(R["Isotype메시지"])
    st.caption(f"검출된 경쇄 불변영역: {R['경쇄종류'] or '미검출'}  ·  "
               f"입력된 기원: {R['항체기원']}  ·  "
               f"Isotype 과 기원은 점수 모형의 변수가 아니며 입력 검증·기록 용도입니다.")

    라벨 = ("거리 제곱 기여도 — 부호 분해 z⊙(Σ⁻¹z)" if R["기여방식"] == "부호"
            else "거리 제곱 기여도 — Shapley (변수순서 비의존)")
    st.subheader(라벨)
    if R["기여방식"] == "부호":
        st.caption("합 = d². 변수 순서에 의존하지 않습니다. 변수 간 상관 보정 때문에 "
                   "개별 항이 음수가 될 수 있으며, 음수는 그 변수가 거리를 깎았다는 뜻입니다. "
                   "논문 표·그림에 쓰는 방식입니다.")
    else:
        st.caption("합 = d², 전 항 비음수, 변수 순서에 의존하지 않습니다. "
                   "순서 고정 콜레스키 분해는 같은 항체에서 한 변수의 기여율이 "
                   "순서에 따라 0~44% 까지 변해 단독으로 해석할 수 없으므로, "
                   "무작위 순서 평균을 취했습니다. 논문 집필 후 추가된 보조 진단이므로 "
                   "주결과 표에는 넣지 마십시오.")
    st.dataframe(R["기여도"], width="stretch")

    안전명 = re.sub(r"[^A-Za-z0-9가-힣._-]", "_", R["이름"])
    st.download_button("기여도 CSV 내려받기",
                       data=R["기여도"].to_csv(index=False).encode("utf-8-sig"),
                       file_name=f"{안전명}_contributions.csv", mime="text/csv")

    with st.expander("기준 98개의 점수 분포"):
        DB = model.DB
        행 = []
        if "후기임상" in DB:
            for k, mask in (("후기임상 (Phase 3·승인)", DB.후기임상 == 1),
                            ("조기임상 (Phase 1·2)", DB.후기임상 == 0)):
                v = DB.loc[mask, "기준점수"]
                행.append({"구분": k, "n": len(v), "중앙값": round(v.median(), 2),
                           "Q1": round(v.quantile(.25), 2), "Q3": round(v.quantile(.75), 2)})
        if "라벨" in DB:
            for 라, 표 in ((4, "└ 승인"), (3, "└ Phase 3"), (2, "└ Phase 2"), (1, "└ Phase 1")):
                v = DB.loc[DB.라벨 == 라, "기준점수"]
                if len(v):
                    행.append({"구분": 표, "n": len(v), "중앙값": round(v.median(), 2),
                               "Q1": round(v.quantile(.25), 2), "Q3": round(v.quantile(.75), 2)})
        st.dataframe(pd.DataFrame(행), width="stretch", hide_index=True)
        st.caption("모형이 검증된 대비는 후기 vs 조기 이진 구분입니다. "
                   "Phase 3 가 Approved 보다 중심에 가까우므로 4단계 단조 증가로 읽지 마십시오.")

    st.warning("이 점수는 임상 진입 ADC 항체 98개에 대한 CDR3 물리화학적 전형성입니다. "
               "임상 성공 확률이 **아니며**, 낮은 점수는 '부적합'이 아니라 '확인 필요'를 뜻합니다. "
               "비대칭 해석: 높은 점수는 약한 긍정 증거, 낮은 점수는 확인 요청 신호입니다.")