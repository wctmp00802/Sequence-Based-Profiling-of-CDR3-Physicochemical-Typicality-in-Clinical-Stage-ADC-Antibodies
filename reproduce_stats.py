# -*- coding: utf-8 -*-
"""
reproduce_stats.py — 논문 추론 통계량 단일 재현·동결 검증 스크립트
2026-11-29 최종 확정 (Figure 8 · 개별 점수 CI · 표적당 1개 AUC 포함)

역할 분담
  · adc_scorer.py  — 채점 엔진. Streamlit 웹앱(app.py)이 불러 쓴다.
    동결 검증은 점수·LOO AUC·Spearman 등 '가벼운' 12항목만 지킨다. 손대지 않는다.
  · reproduce_stats.py (이 파일) — 논문 본문·Abstract·Table 3·Figure 8 에 실리는
    추론 통계량을 산출하고 동결값과 대조한다. 수만 회 순열이 필요하므로 웹앱
    경로에서 분리한다.

    python reproduce_stats.py          # 산출 + 동결 검증 (39항목)
    python reproduce_stats.py --quick  # 순열 횟수를 줄인 빠른 점검(동결 검증 생략)

고정 사항
  · 시드 42 (모든 재표집·순열)
  · 부트스트랩 B = 2,000 · 순열검정 B = 10,000 · 격자 순열 B = 20,000
    표적 내 제한 순열 B = 10,000 · 개별 점수 부트스트랩 B = 2,000
  · p = (관측 이상 횟수 + 1) / (반복 + 1)
  · 반복 5-fold: 비층화 KFold(5, shuffle=True), 시드 42~51 의 10회 반복,
    폴드 외 거리를 반복 평균. 층화하지 않는 이유는 폴드 구성이 라벨에 의존하면
    '거리는 라벨과 독립'이라는 전제가 깨져 순열검정이 정확하지 않게 되기 때문이다.
    (층화 시 AUC 차이는 0.006 미만 — 성능이 아니라 전제 보존이 선택 근거다.)
  · 격자 42조합 = 변수집합 7종 × 공분산 추정기 3종 × 검증 프로토콜 2종
  · 라벨 정의 6종은 격자에 포함하지 않는다. 주 결과변수(등급_단독_보수)는 사전
    지정되었으므로 나머지 5종은 결과 정의 민감도 분석으로 별도 보고한다.
  · 표적 항원 정규화 = 60종. 원문 64종 → 줄바꿈 7건·'Antigen Info' 꼬리표 1건
    정제(CD33 2표기 병합) → 63종 → 동의어 3쌍 병합(HER2/ERBB2,
    TROP-2/TACSTD2, FOLR1 장단 표기) → 60종.
  · Figure 8 기여도 = 부호 분해 z⊙(Σ⁻¹z), 기여 내림차순 상위 3개.
    표준화값(σ)은 해당 항체를 제외한 97개 기준(LOO). adc_scorer.점수계산() 을
    직접 호출하므로 웹앱 화면 출력과 일치한다.
  · 개별 점수 부트스트랩은 동일 기준 98개 안에서 백분위를 계산한다. 표본 내
    거리와 표본 외 거리를 섞으면 폭이 과장되므로 그 구현을 쓰지 않는다.
"""

import re
import sys
import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr, kruskal
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler
from sklearn.covariance import EmpiricalCovariance, MinCovDet, LedoitWolf
from sklearn.model_selection import KFold

from adc_scorer import 기준모형, 점수계산, 변수14, 특성7

DATA = "01_서열DB_v5.xlsx"
SEED = 42
추정기 = {"표준": EmpiricalCovariance, "robust": MinCovDet, "축소": LedoitWolf}
프로토콜 = ("LOO", "5fold")
사례항체 = ["Telisotuzumab", "Loncastuximab", "Belantamab",
            "Disitamab", "Pivekimab", "Brentuximab"]

# ---------------------------------------------------------------- 동결 수치
동결 = {
    # --- 주결과 ---
    "주결과_AUC":            (0.710, 0.0005),
    "Spearman_rho":          (0.246, 0.0005),
    "Spearman_p":            (0.0146, 0.0005),
    "역전비율_pct":           (29.00, 0.05),
    "단순CI_하한":            (0.5937, 0.005),
    "단순CI_상한":            (0.8104, 0.005),
    # --- 전역 순열 기준 다중비교 ---
    "격자_조합수":            (42, 0),
    "격자_귀무95":           (0.6595, 0.002),
    "격자_귀무99":           (0.6946, 0.002),
    "격자보정_p_주결과":       (0.0038, 0.002),
    "격자보정_p_최고값":       (0.0008, 0.001),
    "전역순열_p":             (0.0003, 0.0003),
    # --- 표적 항원 교란 ---
    "표적_종수":              (60, 0),
    "표적_혼재종수":           (12, 0),
    "표적내_귀무중앙":         (0.6549, 0.005),
    "표적내_p_단일":          (0.0705, 0.010),
    "표적내_p_42조합":        (0.2548, 0.020),
    "표적당1개_AUC중앙":      (0.6553, 0.010),
    "클러스터CI_하한": (0.5687, 0.010),
    "클러스터CI_상한":         (0.8262, 0.010),
    # --- 개별 점수 불확실성 ---
    "개별CI폭_중앙값":         (4.78, 0.10),
    # --- Figure 8 사례 6건 (점수) ---
    "T5_Telisotuzumab_점수":  (4.99, 0.005),
    "T5_Loncastuximab_점수":  (4.12, 0.005),
    "T5_Belantamab_점수":     (3.89, 0.005),
    "T5_Disitamab_점수":      (3.07, 0.005),
    "T5_Pivekimab_점수":      (2.61, 0.005),
    "T5_Brentuximab_점수":    (2.15, 0.005),
    # --- Figure 8 사례 6건 (부호 분해 1위 변수의 σ) ---
    "T5_Telisotuzumab_1위σ":  (2.34, 0.01),
    "T5_Loncastuximab_1위σ":  (-3.14, 0.01),
    "T5_Belantamab_1위σ":     (-1.62, 0.01),
    "T5_Disitamab_1위σ":      (-3.14, 0.01),
    "T5_Pivekimab_1위σ":      (-2.51, 0.01),
    "T5_Brentuximab_1위σ":    (-2.18, 0.01),
}

# Figure 8 부호 분해 1위 변수명 (문자열 동결)
동결_1위변수 = {
    "Telisotuzumab": "HCDR3_불안정",
    "Loncastuximab": "LCDR3_길이",
    "Belantamab":    "HCDR3_전하60",
    "Disitamab":     "LCDR3_길이",
    "Pivekimab":     "HCDR3_전하60",
    "Brentuximab":   "LCDR3_전하74",
}

별칭 = {"ERBB2": "HER2", "TACSTD2": "TROP-2"}


def 표적정규화(항원명):
    """원문 64종 → 60종. 줄바꿈·'Antigen Info' 꼬리표 제거 후 동의어 병합."""
    s = re.split(r"Antigen\s*Info", str(항원명))[0]
    s = re.sub(r"\s+", " ", s.replace("\n", " ")).strip().strip(",;/").upper()
    괄호 = re.findall(r"\(([^()]*)\)", s)
    심볼 = 괄호[-1] if 괄호 else s
    토큰 = [t.strip() for t in 심볼.split(";") if t.strip()]
    for t in 토큰:
        if t in 별칭:
            return 별칭[t]
    return 토큰[0] if 토큰 else s

def 동점병합(Xm, d):
    _, inv, cnt = np.unique(Xm, axis=0, return_inverse=True, return_counts=True)
    out = np.asarray(d, dtype=float).copy()
    for c in np.where(cnt > 1)[0]:
        ix = np.where(inv == c)[0]
        out[ix] = out[ix].mean()
    return out


# ---------------------------------------------------------------- 거리 산출
def loo_거리(X, est):
    E = 추정기[est]
    out = np.empty(len(X))
    for k in range(len(X)):
        tr = np.setdiff1d(np.arange(len(X)), [k])
        sc = StandardScaler().fit(X[tr])
        e = E(random_state=SEED) if est == "robust" else E()
        e.fit(sc.transform(X[tr]))
        out[k] = np.sqrt(e.mahalanobis(sc.transform(X[k:k + 1]))[0])
    return out


def kfold_거리(X, est, 반복=10):
    """비층화 KFold 5분할 · 시드 42~51 · 폴드 외 거리 반복 평균."""
    E = 추정기[est]
    acc = np.zeros(len(X))
    for r in range(반복):
        out = np.empty(len(X))
        for tr, te in KFold(5, shuffle=True, random_state=SEED + r).split(X):
            sc = StandardScaler().fit(X[tr])
            e = E(random_state=SEED) if est == "robust" else E()
            e.fit(sc.transform(X[tr]))
            out[te] = np.sqrt(e.mahalanobis(sc.transform(X[te])))
        acc += out
    return acc / 반복


def 백분위점수(d):
    out = []
    for v in d:
        큼 = int((d > v + 1e-12).sum())
        같 = int(np.isclose(d, v, rtol=0, atol=1e-12).sum())
        out.append(round(1.0 + 9.0 * (큼 + 0.5 * 같) / len(d), 2))
    return np.array(out)


# ------------------------------------------------------- 순열 / 부트스트랩
class 순열기:
    """거리를 고정하고 라벨만 치환. 그룹이 주어지면 그룹 내에서만 치환."""

    def __init__(self, y, 그룹=None):
        self.y = y
        self.n = len(y)
        self.n1 = int(y.sum())
        self.n0 = self.n - self.n1
        self.base = self.n1 * (self.n1 + 1) / 2.0
        self.den = self.n1 * self.n0
        self.gi = None if 그룹 is None else [np.where(그룹 == t)[0]
                                             for t in np.unique(그룹)]

    def _양성(self, rng):
        if self.gi is None:
            return rng.choice(self.n, self.n1, replace=False)
        yy = self.y.copy()
        for ix in self.gi:
            if len(ix) > 1:
                yy[ix] = rng.permutation(yy[ix])
        return np.where(yy == 1)[0]

    def p값(self, 거리들, 기준, B, seed=SEED):
        M = np.array([rankdata(-d) for d in 거리들])
        rng = np.random.default_rng(seed)
        mx = np.empty(B)
        for i in range(B):
            idx = self._양성(rng)
            mx[i] = (M[:, idx].sum(axis=1).max() - self.base) / self.den
        c = int((mx >= 기준 - 1e-12).sum())
        return np.median(mx), np.percentile(mx, 95), np.percentile(mx, 99), (c + 1) / (B + 1)


def 부트스트랩_CI(d, y, B=2000, 그룹=None, seed=SEED):
    """그룹이 주어지면 그룹(표적 항원)을 재표집 단위로 하는 클러스터 부트스트랩."""
    rng = np.random.default_rng(seed)
    n = len(y)
    uq = None if 그룹 is None else np.unique(그룹)
    a = []
    for _ in range(B):
        if uq is None:
            idx = rng.integers(0, n, n)
        else:
            pick = rng.choice(uq, len(uq), replace=True)
            idx = np.concatenate([np.where(그룹 == t)[0] for t in pick])
        if len(set(y[idx])) > 1:
            a.append(roc_auc_score(y[idx], -d[idx]))
    a = np.array(a)
    return np.percentile(a, 2.5), np.percentile(a, 97.5)


def 개별점수_CI(X, B=2000, seed=SEED):
    """기준집단 재적합 부트스트랩. 동일 기준 98개 안에서 백분위를 계산한다."""
    n = len(X)
    rng = np.random.default_rng(seed)
    arr = np.full((B, n), np.nan)
    for b in range(B):
        Xb = X[rng.integers(0, n, n)]
        try:
            sc = StandardScaler().fit(Xb)
            e = EmpiricalCovariance().fit(sc.transform(Xb))
            d = np.sqrt(e.mahalanobis(sc.transform(X)))
            arr[b] = [1.0 + 9.0 * ((d > v).sum()
                                   + 0.5 * np.isclose(d, v, atol=1e-12).sum()) / n
                      for v in d]
        except Exception:
            pass
    lo = np.nanpercentile(arr, 2.5, axis=0)
    hi = np.nanpercentile(arr, 97.5, axis=0)
    return lo, hi, hi - lo


def 표적당1개_AUC(d, y, 그룹, B=2000, seed=SEED):
    rng = np.random.default_rng(seed)
    uq = np.unique(그룹)
    a = []
    for _ in range(B):
        idx = np.array([rng.choice(np.where(그룹 == t)[0]) for t in uq])
        if len(set(y[idx])) > 1:
            a.append(roc_auc_score(y[idx], -d[idx]))
    a = np.array(a)
    return np.median(a), np.percentile(a, 2.5), np.percentile(a, 97.5)


# ---------------------------------------------------------------------- 본체
def main(quick=False):
    B_CI = 500 if quick else 2000
    B_PERM = 1000 if quick else 10000
    B_GRID = 2000 if quick else 20000
    B_TGT = 1000 if quick else 10000
    B_IND = 300 if quick else 2000

    m = 기준모형(DATA, 조용히=True)
    DB, F, X = m.DB, m.특성표, m.X
    y = DB.후기임상.astype(int).values
    그룹 = DB.항원명.map(표적정규화).values
    측정 = {}

    변수집합 = {
        "CDR3 14변수": 변수14,
        "불안정 제외 12": [c for c in 변수14 if not c.endswith("_불안정")],
        "불안정+방향족 제외 10": [c for c in 변수14
                                 if not (c.endswith("_불안정") or c.endswith("_방향족"))],
        "전하60 제외 12": [c for c in 변수14 if not c.endswith("_전하60")],
        "HCDR3만 7": [c for c in 변수14 if c.startswith("HCDR3")],
        "LCDR3만 7": [c for c in 변수14 if c.startswith("LCDR3")],
        "전장 중쇄+경쇄 14": [f"{영}_{특}" for 영 in ("중쇄", "경쇄") for 특 in 특성7],
    }

    print("=" * 98)
    print(" 격자 거리 산출 (변수집합 7 × 추정기 3 × 프로토콜 2)")
    print("=" * 98)
    격자 = {}
    for s, cols in 변수집합.items():
        Xm = F[cols].values.astype(float)
        for est in 추정기:
            격자[(s, est, "LOO")] = 동점병합(Xm, loo_거리(Xm, est))
            격자[(s, est, "5fold")] = kfold_거리(Xm, est)
        print(f"  {s} 완료", flush=True)
    측정["격자_조합수"] = len(격자)
    print("\n 변수집합별 LOO AUC (Table 4)")
    for s in 변수집합:
        print(f"   {s:<22} {roc_auc_score(y, -격자[(s, '표준', 'LOO')]):.4f}")
    주거리 = 격자[("CDR3 14변수", "표준", "LOO")]
    주AUC = roc_auc_score(y, -주거리)
    측정["주결과_AUC"] = 주AUC

    # ---- Table 3 ----
    print("\n" + "=" * 98)
    print(" Table 3 — Discriminative performance across estimators and protocols")
    print("=" * 98)
    print(f" {'추정기':<9}{'프로토콜':<9}{'AUC':>8}{'95% CI':>20}{'Spearman':>11}"
          f"{'p(Sp)':>9}{'p(순열)':>10}")
    print("-" * 98)
    전역 = 순열기(y)
    for est in 추정기:
        for pr in 프로토콜:
            d = 격자[("CDR3 14변수", est, pr)]
            auc = roc_auc_score(y, -d)
            lo, hi = 부트스트랩_CI(d, y, B_CI)
            r, p = spearmanr(백분위점수(d), DB.라벨.values)
            *_, pp = 전역.p값([d], auc, B_PERM)
            print(f" {est:<9}{pr:<9}{auc:>8.3f}   [{lo:.3f}, {hi:.3f}]"
                  f"{r:>+11.3f}{p:>9.4f}{pp:>10.4f}")
            if (est, pr) == ("표준", "LOO"):
                측정.update({"단순CI_하한": lo, "단순CI_상한": hi,
                            "Spearman_rho": r, "Spearman_p": p, "전역순열_p": pp})
    print("-" * 98)

    # ---- 전역 순열 기준 격자 보정 ----
    거리들 = list(격자.values())
    최고AUC = max(roc_auc_score(y, -d) for d in 거리들)
    print("\n" + "=" * 98)
    print(" 다중비교 보정 — 전역 순열 기준 (설정 탐색 편향만 배제)")
    print("=" * 98)
    _, g95, g99, gp주 = 전역.p값(거리들, 주AUC, B_GRID)
    *_, gp최 = 전역.p값(거리들, 최고AUC, B_GRID)
    측정.update({"격자_귀무95": g95, "격자_귀무99": g99,
                "격자보정_p_주결과": gp주, "격자보정_p_최고값": gp최})
    print(f"  주결과 AUC {주AUC:.4f} / 격자 최고 AUC {최고AUC:.4f}")
    print(f"  귀무 최고AUC 95백분위 {g95:.4f} / 99백분위 {g99:.4f}")
    print(f"  격자 보정 p — 주결과 기준  {gp주:.4f}   ← 논문에 쓸 값")
    print(f"  격자 보정 p — 최고값 기준  {gp최:.4f}   (사전 지정 설정이 아님)")

    # ---- 표적 항원 교란 ----
    uq = np.unique(그룹)
    혼재 = [t for t in uq if DB.후기임상[그룹 == t].nunique() > 1]
    측정["표적_종수"] = len(uq)
    측정["표적_혼재종수"] = len(혼재)
    제한 = 순열기(y, 그룹)
    print("\n" + "=" * 98)
    print(" 표적 항원 교란 — 표적 내 제한 순열 (전역 보정과 범위가 다름)")
    print("=" * 98)
    print(f"  정규화 표적 {len(uq)}종 / 라벨 혼재 {len(혼재)}종 / 혼재 소속 항체 "
          f"{int(pd.Series(그룹).isin(혼재).sum())}개")
    md1, _, _, tp1 = 제한.p값([주거리], 주AUC, B_TGT)
    *_, tp42 = 제한.p값(거리들, 주AUC, B_TGT)
    측정.update({"표적내_귀무중앙": md1, "표적내_p_단일": tp1, "표적내_p_42조합": tp42})
    print(f"  단일 설정   귀무 중앙값 {md1:.4f}   p = {tp1:.4f}")
    print(f"  42조합 보정                       p = {tp42:.4f}")
    print(f"  우연 초과 판별력 {주AUC-0.5:.4f} 중 귀무 중앙값 설명 비율 "
          f"{(md1-0.5)/(주AUC-0.5)*100:.1f}%")
    om, olo, ohi = 표적당1개_AUC(주거리, y, 그룹, B_CI)
    측정["표적당1개_AUC중앙"] = om
    print(f"  표적당 1개 추출 (주결과 14변수)     AUC 중앙값 {om:.4f} [{olo:.4f}, {ohi:.4f}]")
    clo, chi = 부트스트랩_CI(주거리, y, B_CI, 그룹)
    측정.update({"클러스터CI_하한": clo, "클러스터CI_상한": chi})
    print(f"  항원 클러스터 부트스트랩 95% CI   [{clo:.4f}, {chi:.4f}]")

    # ---- 반례 ----
    pos, neg = -주거리[y == 1], -주거리[y == 0]
    쌍 = len(pos) * len(neg)
    엄격 = int(sum(1 for a in pos for b in neg if a < b))
    동점 = int(sum(1 for a in pos for b in neg if a == b))
    역전 = 엄격 + 0.5 * 동점     # = 631, 29.00%
    측정["역전비율_pct"] = 역전 / 쌍 * 100
    print("\n" + "=" * 98)
    print(f" 반례: 후기×조기 {쌍}쌍 중 {역전}쌍 역전 ({역전/쌍*100:.2f}%) = 1 − AUC")
    print("=" * 98)

    # ---- 개별 점수 불확실성 ----
    lo_i, hi_i, w_i = 개별점수_CI(X, B_IND)
    측정["개별CI폭_중앙값"] = float(np.median(w_i))
    print(f"\n 개별 점수 95% CI 폭: 중앙값 {np.median(w_i):.2f}  평균 {w_i.mean():.2f}  "
          f"범위 [{w_i.min():.2f}, {w_i.max():.2f}]  (B={B_IND})")

    # ---- Figure 8 ----
    print("\n" + "=" * 98)
    print(" Figure 8 — 승인 항체 중 5.00 미만 6건 (부호 분해, LOO 97개 기준 표준화)")
    print("=" * 98)
    for nm in 사례항체:
        r = DB[DB.항체명 == nm].iloc[0]
        R = 점수계산(m, r.중쇄서열, r.경쇄서열, r.get("Isotype", "Unknown"),
                    origin=r.get("항체기원", "Unknown"), 이름=nm,
                    출력=False, 기여방식="부호")
        상위 = R["기여도"].head(3)
        측정[f"T5_{nm}_점수"] = R["점수"]
        측정[f"T5_{nm}_1위σ"] = float(상위.iloc[0].표준화값)
        측정[f"T5_{nm}_1위변수"] = 상위.iloc[0].변수
        print(f"\n  {nm}  점수 {R['점수']:.2f} / {R['순위']}위  거리 {R['거리']:.3f}")
        print(f"    HCDR3 {R['HCDR3']} ({len(R['HCDR3'])}aa)  "
              f"LCDR3 {R['LCDR3']} ({len(R['LCDR3'])}aa)")
        for _, x in 상위.iterrows():
            print(f"      {x.변수:<14} {x.표준화값:+6.2f}σ   기여율 {x['기여율%']:6.1f}%")
    print("\n  ※ 부호 분해의 항은 합이 d²이지만 개별 항이 음수일 수 있어, 양수 항의")
    print("     기여율이 100%를 넘을 수 있다(Pivekimab HCDR3_전하60 107.7%). 해당 항체는")
    print("     HCDR3_전하74 가 −38.1% 로 상쇄한다. Figure 8 캡션에 명시할 것.")

    # ---- 라벨 정의 민감도 (격자 밖) ----
    print("\n 라벨 정의 민감도 (주 결과변수 등급_단독_보수는 사전 지정, 격자 미포함)")
    for col in ["등급_단독_보수", "등급_단독_적극", "등급_전체_보수",
                "등급_전체_적극", "등급_병용_보수", "등급_병용_적극"]:
        ok = DB[col].notna()
        lab = (DB.loc[ok, col] >= 3).astype(int)
        if lab.nunique() > 1:
            print(f"   {col:<16} n={int(ok.sum()):<3} AUC "
                  f"{roc_auc_score(lab, -주거리[ok.values]):.4f}")

    g = [DB.loc[DB.항체기원 == k, "기준점수"].values
         for k in ("Chimeric", "Human", "Humanized")]
    print(f"\n 기원별 점수 Kruskal-Wallis p = {kruskal(*g).pvalue:.4f} "
          f"(Chimeric {np.median(g[0]):.2f} / Human {np.median(g[1]):.2f} "
          f"/ Humanized {np.median(g[2]):.2f})")

    return 측정


def 동결검증(측정):
    print("\n" + "=" * 98)
    print(" 동결 수치 검증 — 논문에 실린 추론 통계량 및 Figure 8")
    print("=" * 98)
    실패 = []
    for 키, (기대, tol) in 동결.items():
        if 키 not in 측정:
            실패.append(f"{키}: 미산출")
            continue
        실제 = 측정[키]
        ok = abs(실제 - 기대) <= tol
        print(f"  {'[PASS]' if ok else '[FAIL]'} {키:<24} {실제:>10.4f}  "
              f"(기대 {기대} ± {tol})")
        if not ok:
            실패.append(f"{키}: {실제} (기대 {기대} ± {tol})")
    for nm, 기대 in 동결_1위변수.items():
        키 = f"T5_{nm}_1위변수"
        실제 = 측정.get(키)
        ok = 실제 == 기대
        print(f"  {'[PASS]' if ok else '[FAIL]'} {키:<24} {str(실제):>14}  (기대 {기대})")
        if not ok:
            실패.append(f"{키}: {실제} (기대 {기대})")
    print()
    if 실패:
        print("  논문 수치가 바뀌는 변경입니다. 되돌리거나 논문을 함께 갱신해야 합니다:")
        for f in 실패:
            print(f"    - {f}")
        raise AssertionError(f"동결 수치 {len(실패)}건 불일치")
    print(f"  전 항목 통과({len(동결) + len(동결_1위변수)}항목) — 논문 수치가 "
          f"그대로 재현됩니다.")


if __name__ == "__main__":
    quick = "--quick" in sys.argv
    측정 = main(quick)
    if quick:
        print("\n  --quick 모드: 순열 횟수를 줄였으므로 동결 검증을 생략합니다.")
    else:
        동결검증(측정)
