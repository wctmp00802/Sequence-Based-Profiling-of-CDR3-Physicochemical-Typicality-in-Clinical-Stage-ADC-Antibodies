# -*- coding: utf-8 -*-
"""
===============================================================================
adc_scorer.py — ADC Antibody CDR3 Physicochemical Typicality Scorer
===============================================================================
"""

import re
import numpy as np
import pandas as pd
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from sklearn.covariance import EmpiricalCovariance, MinCovDet, LedoitWolf
from sklearn.preprocessing import StandardScaler

__all__ = [
    "기준모형", "점수계산", "일괄점수계산",
    "서열정리", "서열정규화", "가변영역추출", "CDR3추출", "괄호표기전개",
    "특성계산", "항체특성", "Isotype검증", "비표준검사",
    "표준20", "변수14", "기준_ISOTYPE", "UAA_모체",
    "회귀검증", "빠른무결성", "동결수치",
]

# =============================================================================
# 0부. 상수
# =============================================================================

표준20 = set("ACDEFGHIKLMNPQRSTVWY")
기준_ISOTYPE = {"IgG1", "IgG2", "IgG4"}

특성7 = ("길이", "pI", "전하74", "전하60", "GRAVY", "방향족", "불안정")
변수14 = [f"{영역}_{특}" for 영역 in ("HCDR3", "LCDR3") for 특 in 특성7]

UAA_모체 = {
    "U": "C",   # selenocysteine
    "O": "K",   # pyrrolysine
    "X": None, "B": None, "Z": None, "J": None,
}
UAA_약칭 = {
    "PAMF": "F", "PACF": "F", "PAZF": "F", "AZF": "F",   # Phe derivatives
    "AZK": "K", "BCNK": "K", "PRK": "K",                 # Lys derivatives
    "SEC": "C", "PYL": "K",
}
_괄호토큰 = re.compile(r"[\[\(]\s*([A-Za-z0-9\-]{2,12})\s*[\]\)]")


def _헤더제거(s):
    """Strip FASTA header lines starting with '>'."""
    return "".join(
        ln.strip() for ln in str(s or "").splitlines()
        if not ln.strip().startswith(">")
    )


def 괄호표기전개(s):
    """Expand bracketed UAA abbreviations to single-letter codes and return (seq, logs)."""
    기록 = []

    def _치환(m):
        원문 = m.group(0)
        키 = m.group(1).upper().replace("-", "")
        단일 = UAA_약칭.get(키)
        if 단일:
            기록.append(f"{원문} → '{단일}' (expanded to chemical parent residue)")
            return 단일
        기록.append(f"{원문} → 'X' (unregistered non-standard residue — parent sequence verification recommended)")
        return "X"

    return _괄호토큰.sub(_치환, str(s or "")), 기록


_추정기 = {"표준": EmpiricalCovariance, "robust": MinCovDet, "축소": LedoitWolf}


# =============================================================================
# 1부. 서열 처리
# =============================================================================

def 서열정리(s):
    """Strip FASTA headers, expand bracketed UAA codes, and keep uppercase letters."""
    전개, _ = 괄호표기전개(_헤더제거(s))
    return re.sub(r"[^A-Z]", "", 전개.upper())


_가변영역시작 = re.compile(r"^M(?=[EQD][IVS])")


def 서열정규화(중쇄, 경쇄):
    """Clean sequences, expand UAA brackets, and trim N-term Met / heavy C-term Lys."""
    전개H, 기록H = 괄호표기전개(_헤더제거(중쇄))
    전개L, 기록L = 괄호표기전개(_헤더제거(경쇄))
    H = re.sub(r"[^A-Z]", "", 전개H.upper())
    L = re.sub(r"[^A-Z]", "", 전개L.upper())
    if not H or not L:
        raise ValueError("Both heavy and light chain sequences are required.")
    기록 = [f"중쇄 {x}" for x in 기록H] + [f"경쇄 {x}" for x in 기록L]
    if _가변영역시작.match(H):
        H = H[1:]; 기록.append("Heavy N-term Met removed")
    if _가변영역시작.match(L):
        L = L[1:]; 기록.append("Light N-term Met removed")
    if H.endswith("SLSLSPGK") or H.endswith("SLSLSLGK"):
        H = H[:-1]; 기록.append("Heavy C-term Lys removed")
    return H, L, 기록


# CH1 시작 모티프: IgG1~4 | IgA1/2 | IgD | IgE | IgM
_CH1시작 = re.compile(
    r"[AC]STKGPSVFPLAP|[AT]S[PT]TSPKVFPLSL|APTKAPDVFPIIS|ASTQSPSVFPLTR|GSASAPTLFPLVS"
)
_CL시작 = re.compile(r"RTVAAPSVFIFPPSD|GQPKAAPSVTLFPPSS")
_경쇄시작 = re.compile(r"[DEQ][IVS][QVEA][LM]TQ")
_경쇄시작_느슨 = re.compile(r"[A-Z]{3}[LMVI]TQ")
_FR4_H = re.compile(r"W[GA][A-Z]G")
_FR4_L = re.compile(r"F[GA][A-Z]G")


def 가변영역추출(중쇄, 경쇄, 경고=None):
    경고 = 경고 if 경고 is not None else []

    m = _CH1시작.search(중쇄)
    if m:
        VH = 중쇄[:m.start()]
    else:
        t = list(_FR4_H.finditer(중쇄))
        if t:
            VH = 중쇄[:t[0].end()]
            경고.append("Heavy chain CH1 motif not detected (possible non-IgG/fragment format); VH trimmed using FR4 terminal motif")
        else:
            VH = 중쇄
            경고.append("Neither CH1 nor FR4 motif detected in heavy chain; scanning full sequence for HCDR3.")

    s = _경쇄시작.search(경쇄)
    if s is None:
        s = _경쇄시작_느슨.search(경쇄[:120])
        if s is not None:
            경고.append("Strict VL N-terminal motif not matched; used relaxed motif — please verify extracted LCDR3.")
    시작 = s.start() if s else 0
    if s is None:
        경고.append("Light chain variable start motif not detected; scanning from N-terminus.")

    m2 = _CL시작.search(경쇄, 시작)
    if m2:
        VL = 경쇄[시작:m2.start()]
    else:
        t = list(_FR4_L.finditer(경쇄[시작:]))
        if t:
            VL = 경쇄[시작:시작 + t[0].end()]
            경고.append("Light chain CL motif not detected; VL trimmed using FR4 terminal motif.")
        else:
            VL = 경쇄[시작:]
            경고.append("Neither CL nor FR4 motif detected in light chain; scanning to C-terminus.")
    return VH, VL


def CDR3추출(가변영역, 중쇄여부=True, 최소=3, 최대=None):
    """FR4-anchored extraction: locate the last FR4 motif and search backward for the nearest Cys."""
    최대 = 최대 if 최대 is not None else (30 if 중쇄여부 else 25)
    패턴 = _FR4_H if 중쇄여부 else _FR4_L
    후보 = list(패턴.finditer(가변영역))
    if not 후보:
        return None
    경계 = 후보[-1].start()
    for j in range(경계 - 최소 - 1, 경계 - 최대 - 2, -1):
        if j < 0:
            break
        if 가변영역[j] == "C":
            return 가변영역[j + 1:경계]
    return None


# =============================================================================
# 2부. 비표준 아미노산(UAA) 처리
# =============================================================================

def 비표준검사(서열, 이름="Sequence", 번호오프셋=0):
    s = 서열정리(서열)
    미해결, 기록 = [], []
    새 = list(s)
    for i, c in enumerate(s):
        if c in 표준20:
            continue
        모체 = UAA_모체.get(c, None)
        번호 = i + 1 + 번호오프셋
        if 모체:
            새[i] = 모체
            기록.append(f"{이름} pos {번호} ('{c}') → substituted with chemical parent '{모체}'")
        else:
            미해결.append((번호, c))
    return "".join(새), 기록, 미해결


def _UAA_안내(미해결, 위치설명):
    목록 = ", ".join(f"{p}번 '{c}'" for p, c in 미해결)
    return (
        f"Non-standard amino acid(s) detected {위치설명} ({목록}).\n"
        f"  Tier 1 — Restore the original parent-sequence residue from primary sources "
        f"(USAN / WHO INN / GSRS) if available (e.g., Luveltamab pAMF restored to Y188/F412).\n"
        f"  Tier 2 — If unknown, substitute with the chemical parent natural amino acid "
        f"(pAMF/pAcF/pAzF → F, AzK/BCNK → K, Sec → C).\n"
        f"  Note: Silent deletion biases length downward and inflates aromaticity/GRAVY. "
        f"Side-chain modification effects are not modeled."
    )


# =============================================================================
# 3부. 특성 계산
# =============================================================================

def 특성계산(서열, 접두어):
    s = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "", str(서열 or "").upper())
    if not s:
        return {}
    p = ProteinAnalysis(s)
    c74, c60 = p.charge_at_pH(7.4), p.charge_at_pH(6.0)
    return {
        f"{접두어}_길이":     len(s),
        f"{접두어}_pI":       p.isoelectric_point(),
        f"{접두어}_전하74":   c74,
        f"{접두어}_전하60":   c60,
        f"{접두어}_전하변화": c60 - c74,
        f"{접두어}_GRAVY":    p.gravy(),
        f"{접두어}_방향족":   p.aromaticity(),
        f"{접두어}_불안정":   p.instability_index(),
    }


def 항체특성(중쇄, 경쇄, 이름=None):
    꼬리 = f" [{이름}]" if 이름 else ""
    H0, L0, 정규화기록 = 서열정규화(중쇄, 경쇄)
    경고, UAA기록 = [], []

    VH, VL = 가변영역추출(H0, L0, 경고)
    HCDR3_원 = CDR3추출(VH, True)
    LCDR3_원 = CDR3추출(VL, False)

    오프셋H = 1 if "Heavy N-term Met removed" in 정규화기록 else 0
    오프셋L = 1 if "Light N-term Met removed" in 정규화기록 else 0
    H, r1, 미해결H = 비표준검사(H0, "Heavy chain", 오프셋H)
    L, r2, 미해결L = 비표준검사(L0, "Light chain", 오프셋L)
    UAA기록 += r1 + r2

    HCDR3 = 비표준검사(HCDR3_원, "HCDR3")[0] if HCDR3_원 else None
    LCDR3 = 비표준검사(LCDR3_원, "LCDR3")[0] if LCDR3_원 else None

    if HCDR3 is None or LCDR3 is None:
        없음 = "HCDR3" if HCDR3 is None else "LCDR3"
        raise ValueError(
            f"Failed to extract {없음}{꼬리}. Could not locate FR4 terminal motif "
            f"(Heavy WGxG / Light FGxG) with upstream conserved Cys. "
            f"Verify that sequences are valid and not swapped (detected VH {len(VH)} aa / VL {len(VL)} aa).")

    cdr3_bad_H = sorted(set(HCDR3) - 표준20)
    cdr3_bad_L = sorted(set(LCDR3) - 표준20)
    if cdr3_bad_H or cdr3_bad_L:
        어디 = []
        if cdr3_bad_H:
            어디.append(f"HCDR3({', '.join(cdr3_bad_H)})")
        if cdr3_bad_L:
            어디.append(f"LCDR3({', '.join(cdr3_bad_L)})")
        pos = [(HCDR3.find(c) + 1, c) for c in cdr3_bad_H] + [(LCDR3.find(c) + 1, c) for c in cdr3_bad_L]
        raise ValueError(
                         f"Scoring halted due to non-standard amino acid(s) inside CDR3{꼬리}: "
                         + " / ".join(어디) + "\n" + _UAA_안내(pos, "inside CDR3"))

    외부 = [(p, c) for p, c in 미해결H if c not in 표준20] + [(p, c) for p, c in 미해결L if c not in 표준20]
    if 외부:
        경고.append("Non-standard residue(s) outside CDR3 (framework/constant region): "
            "CDR3-based 14 descriptors and typicality score are unaffected, "
            "but full-chain descriptors are unreliable.\n"
            + _UAA_안내(외부, "outside CDR3"))

    d = {}
    d.update(특성계산(HCDR3, "HCDR3"))
    d.update(특성계산(LCDR3, "LCDR3"))
    d.update(특성계산(H, "중쇄"))
    d.update(특성계산(L, "경쇄"))
    return {"중쇄": H, "경쇄": L, "VH": VH, "VL": VL,
            "HCDR3": HCDR3, "LCDR3": LCDR3,
            "정규화기록": 정규화기록, "서열경고": 경고,
            "UAA기록": UAA기록, "전장특성신뢰": not 외부, "특성": d}


# =============================================================================
# 4부. Isotype 검증
# =============================================================================

_ISOTYPE_모티프 = {
    "IgG1": {"decisive": ("EPKSCDKTHTCPPCP", "VVVDVSHEDPEVKFNWYV"), "shared": ("SLSLSPG",)},
    "IgG2": {"decisive": ("ERKCCVECPPCP", "VVVDVSHEDPEVQFNWYV"),    "shared": ("SLSLSPG",)},
    "IgG3": {"decisive": ("EPKSCDTPPPCPRCP", "ELKTPLGDTTHTCPRCP"),  "shared": ("SLSLSPG",)},
    "IgG4": {"decisive": ("ESKYGPPCP", "VVVDVSQEDPEVQFNWYV"),       "shared": ("SLSLSLG",)},
    "IgA1": {"decisive": ("VPSTPPTPSPSTPPTPSPS",),                  "shared": ("ASPTSPKVFPLSL", "MAEVDGTCY")},
    "IgA2": {"decisive": ("VPPPPPCCHPRLSLHRPAL",),                  "shared": ("ASPTSPKVFPLSL", "MAEVDGTCY")},
    "IgD":  {"decisive": ("APTKAPDVFPIIS", "AQASSVPTAQPQAEG"),      "shared": ()},
    "IgE":  {"decisive": ("ASTQSPSVFPLTR", "DFTPPTVKILQSSCD"),      "shared": ()},
    "IgM":  {"decisive": ("GSASAPTLFPLVS", "ENSPSDTSSVAVGCLAQDFLPDSIT"), "shared": ("SLVMSDTAGTCY",)},
}
_경쇄모티프 = {"kappa": "RTVAAPSVFIFPPSD", "lambda": "GQPKAAPSVTLFPPSS"}
_미지정표현 = ("", "unknown", "unknown / not specified", "— not specified —", "선택하세요", "미상", "n/a", "na", "—", "-")

def Isotype검증(중쇄, 경쇄, 신고Isotype="Unknown"):
    H, L = 서열정리(중쇄), 서열정리(경쇄)
    경쇄종류 = next((k for k, m in _경쇄모티프.items() if m in L), None)

    결정 = {k: sum(m in H for m in v["decisive"]) for k, v in _ISOTYPE_모티프.items()}
    공유 = {k: sum(m in H for m in v["shared"]) for k, v in _ISOTYPE_모티프.items()}
    점수 = {k: 결정[k] * 2 + 공유[k] for k in _ISOTYPE_모티프}
    최고 = max(점수, key=점수.get)
    추정 = 최고 if 결정[최고] >= 1 else None
    결정총수 = len(_ISOTYPE_모티프[추정]["decisive"]) if 추정 else 0

    신고 = str(신고Isotype or "").strip()
    미지정 = 신고.lower() in _미지정표현

    if 미지정:
        판정 = "자동추정" if 추정 else "생략"
        메시지 = (
            f"Auto-detected {추정} (decisive motifs {결정[추정]}/{결정총수}, shared {공유[추정]})"
            if 추정 else "Isotype not specified and constant-region motifs were not matched."
        )
    elif 추정 is None:
        판정 = "판정불가"
        메시지 = f"Unable to verify isotype from constant-region motifs (declared: {신고}). Please verify the sequence."
    elif 추정.lower() == 신고.lower().replace(" ", ""):
        판정 = "일치"
        메시지 = f"decisive motifs {결정[추정]}/{결정총수}, shared {공유[추정]}"
    else:
        판정 = "불일치"
        메시지 = (
            f"Mismatch: declared {신고}, but constant-region motifs match {추정} "
            f"(decisive {결정[추정]}/{결정총수}) — primary source verification recommended."
        )

    활성 = 추정 or (None if 미지정 else 신고)
    도메인경고 = None
    if 활성 and 활성 not in 기준_ISOTYPE:
        도메인경고 = (
            f"Out-of-domain isotype ({활성}): the reference set (n = 98) contains only "
            f"IgG1 (92), IgG2 (3), and IgG4 (3). CDR3 descriptors are isotype-independent, "
            f"but interpret this score strictly as an out-of-distribution exploratory reference."
        )
    if 경쇄종류 == "lambda":
        추가 = (
            "Out-of-domain light chain (lambda): the reference set contains only 3 lambda antibodies "
            "(kappa 95 / lambda 3; lambda median score 1.60 vs. kappa 5.64). A low score reflects "
            "reference under-representation rather than intrinsic unsuitability."
        )
        도메인경고 = (도메인경고 + "\n\n" + 추가) if 도메인경고 else 추가
    return 판정, 추정, 경쇄종류, 메시지, 도메인경고


# =============================================================================
# 5부. 기준모형
# =============================================================================

class 기준모형:
    def __init__(self, 엑셀경로="01_서열DB_v5.xlsx", 추정기="표준", 조용히=False,
                 제외항체=None, loo="self", 동점보정=True):
        if 추정기 not in _추정기:
            raise ValueError(f"Unknown estimator: {추정기}")
        if loo not in ("self", "clone"):
            raise ValueError("loo must be 'self' or 'clone'")
        self.추정기명, self.loo, self.동점보정 = 추정기, loo, 동점보정
        self._eps = 1e-12 if 동점보정 else 0.0

        DB = pd.read_excel(엑셀경로, sheet_name="서열DB")
        if 제외항체:
            앞 = len(DB)
            DB = DB[~DB.항체명.isin(제외항체)].reset_index(drop=True)
            if not 조용히:
                print(f"Excluded {앞 - len(DB)} antibodies → n={len(DB)}")
             
        행 = []
        for _, r in DB.iterrows():
            res = 항체특성(r["중쇄서열"], r["경쇄서열"], 이름=r["항체명"])
            행.append(res["특성"])
        특성표 = pd.DataFrame(행)

        self.DB = DB.reset_index(drop=True)
        self.특성표 = 특성표
        self.X = 특성표[변수14].values.astype(float)
        n = len(self.X)
        E = _추정기[추정기]

        self.scaler = StandardScaler().fit(self.X)
        self.cov = (E(random_state=42) if 추정기 == "robust" else E())
        self.cov.fit(self.scaler.transform(self.X))
        self.정밀도 = self.cov.get_precision()

        self.기준거리 = np.empty(n)
        for k in range(n):
            tr = np.setdiff1d(np.arange(n), self._제외집합(k))
            sc = StandardScaler().fit(self.X[tr])
            e = (E(random_state=42) if 추정기 == "robust" else E())
            e.fit(sc.transform(self.X[tr]))
            self.기준거리[k] = np.sqrt(e.mahalanobis(sc.transform(self.X[k:k + 1]))[0])

        self.DB["기준거리"] = self.기준거리
        self.DB["기준점수"] = [self._백분위점수(d) for d in self.기준거리]

        if not 조용히:
            self.요약()

    def _제외집합(self, k):
        if self.loo == "self":
            return np.array([k])
        return np.where(np.all(np.isclose(self.X, self.X[k:k + 1], rtol=0, atol=1e-9), axis=1))[0]

    def 동일클론군(self):
        본 = set(); 군 = []
        for k in range(len(self.X)):
            s = tuple(np.where(np.all(np.isclose(self.X, self.X[k:k + 1], rtol=0, atol=1e-9), axis=1))[0])
            if len(s) > 1 and s not in 본:
                본.add(s)
                군.append([self.DB.at[i, "항체명"] for i in s])
        return 군

    def 요약(self):
        from sklearn.metrics import roc_auc_score
        from scipy.stats import spearmanr
            print(f"Reference model fitted — n={len(self.X)} / p={len(변수14)} / "
            f"cov={self.추정기명} / LOO={self.loo} / tie_tol={self.동점보정}")
            print(f" Covariance rank {np.linalg.matrix_rank(self.cov.covariance_)}/{len(변수14)}, "
            f"condition number {np.linalg.cond(self.cov.covariance_):.1f}")
            print(f" Reference distance median {np.median(self.기준거리):.2f} "
            f"[{self.기준거리.min():.2f} ~ {self.기준거리.max():.2f}]")
        if "후기임상" in self.DB:
            auc = roc_auc_score(self.DB.후기임상.astype(int), -self.기준거리)
            print(f" Descriptive association (LOO, no external test set) — Late vs Early AUC {auc:.3f}")
        if "라벨" in self.DB:
            r, p = spearmanr(self.DB.기준점수, self.DB.라벨)
            print(f" Spearman (score vs 4-stage label) {r:+.3f}, p={p:.4f}")
        if self.loo == "clone":
            print("  * Note: loo='clone' is for sensitivity analysis; the manuscript primary setting is loo='self'.")

    def _백분위점수(self, d):
        e = self._eps
        if e:
            큼 = np.sum(self.기준거리 > d + e)
            같음 = np.sum(np.isclose(self.기준거리, d, rtol=0, atol=e))
        else:
            큼 = np.sum(self.기준거리 > d)
            같음 = np.sum(self.기준거리 == d)
        p = (큼 + 0.5 * 같음) / len(self.기준거리)
        return round(1.0 + 9.0 * p, 2)

    def 거리(self, 특성딕트):
        x = np.array([[특성딕트[c] for c in 변수14]], dtype=float)
        동일 = np.where(np.all(np.isclose(self.X, x, rtol=0, atol=1e-9), axis=1))[0]

        if len(동일) == 0:
            z = self.scaler.transform(x)[0]
            d = float(np.sqrt(self.cov.mahalanobis(z.reshape(1, -1))[0]))
            return d, z, self.정밀도, None

        제외 = 동일 if self.loo == "clone" else 동일[:1]
        E = _추정기[self.추정기명]
        tr = np.setdiff1d(np.arange(len(self.X)), 제외)
        sc = StandardScaler().fit(self.X[tr])
        e = (E(random_state=42) if self.추정기명 == "robust" else E())
        e.fit(sc.transform(self.X[tr]))
        z = sc.transform(x)[0]
        d = float(np.sqrt(e.mahalanobis(z.reshape(1, -1))[0]))
        이름들 = ", ".join(self.DB.loc[동일, "항체명"].astype(str))
        return d, z, e.get_precision(), 이름들

    def 기여도(self, z, d=None, 정밀도=None, 방식="부호"):
        P = self.정밀도 if 정밀도 is None else 정밀도
        z = np.asarray(z, dtype=float)
        d2 = float(z @ P @ z) if d is None else float(d) ** 2

        if 방식 == "부호":
            c = z * (P @ z)
            열 = "기여"
        elif 방식 == "shapley":
            S = np.linalg.inv(P); S = 0.5 * (S + S.T)
            rng = np.random.default_rng(42)
            acc = np.zeros(len(z))
            for _ in range(600):
                o = rng.permutation(len(z))
                L = np.linalg.cholesky(S[np.ix_(o, o)])
                w = np.linalg.solve(L, z[o])
                acc[o] += w ** 2
            c = acc / 600
            열 = "기여(Shapley)"
        else:
            raise ValueError("방식 must be '부호' or 'shapley'")

        return pd.DataFrame({
            "변수": 변수14,
            "표준화값": np.round(z, 3),
            열: np.round(c, 3),
            "기여율%": np.round(c / d2 * 100 if d2 > 0 else np.zeros_like(c), 1),
        }).sort_values(열, ascending=False).reset_index(drop=True)

    def 범위진단(self, d):
        최대 = float(self.기준거리.max())
        최소 = float(self.기준거리.min())
        초과 = bool(d > 최대 + 1e-12)
        미달 = bool(d < 최소 - 1e-12)
        경고 = None
        if 초과:
            경고 = (
                f"Mahalanobis distance ({d:.2f}) exceeds the reference maximum ({최대:.2f}) "
                f"by {d / 최대:.2f}x — score is saturated at the 1.00 lower bound. "
                f"Refer to the distance ({d:.2f}) and rank rather than the saturated score."
            )
        elif 미달:
            경고 = (
                f"Mahalanobis distance ({d:.2f}) is below the reference minimum ({최소:.2f}) "
                f"— score is saturated at the 10.00 upper bound."
            )
        return {"기준최대": 최대, "기준최소": 최소, "범위초과": 초과,
                "범위미달": 미달, "범위경고": 경고}


# =============================================================================
# 6부. 점수 계산 (사용자 진입점)
# =============================================================================

def 점수계산(모형, 중쇄, 경쇄, isotype="Unknown", origin="Unknown",
             이름="Query Antibody", 출력=True, 기여방식="부호"):
    res = 항체특성(중쇄, 경쇄, 이름=이름)
    판정, 추정, 경쇄종류, 검증메시지, 도메인경고 = Isotype검증(res["중쇄"], res["경쇄"], isotype)
    d, z, 정밀도, DB중복 = 모형.거리(res["특성"])
    점수 = 모형._백분위점수(d)
    기여 = 모형.기여도(z, d, 정밀도, 방식=기여방식)
    범위 = 모형.범위진단(d)
    순위 = int(np.sum(모형.기준거리 < d - 모형._eps)) + 1

    기원 = str(origin or "").strip()
    기원경고 = None
    if 기원.lower() not in _미지정표현:
        기원경고 = (
            "Antibody origin is recorded as metadata only and does not enter the scoring model. "
            "No significant score difference was observed across origins in the reference set "
            "(Kruskal–Wallis p = 0.484; Humanized 71 / Human 14 / Chimeric 13)."
        )
        if 기원.lower() in ("chimeric", "murine"):
            기원경고 += (
                f" Non-human framework immunogenicity risk associated with {기원} antibodies "
                f"is not captured by this CDR3 typicality score."
            )

    DB = 모형.DB
    참조 = {}
    if "후기임상" in DB:
        참조["Late-stage (Phase 3 / Approved)"] = DB.loc[DB.후기임상 == 1, "기준점수"]
        참조["Early-stage (Phase 1–2)"] = DB.loc[DB.후기임상 == 0, "기준점수"]
    if "라벨" in DB:
        for 라, 표 in ((4, "  └ Approved"), (3, "  └ Phase 3"), (2, "  └ Phase 2"), (1, "  └ Phase 1")):
            참조[표] = DB.loc[DB.라벨 == 라, "기준점수"]

    결과 = {"이름": 이름, "점수": 점수, "거리": d, "순위": 순위, "기준수": len(모형.기준거리),
            "HCDR3": res["HCDR3"], "LCDR3": res["LCDR3"],
            "중쇄길이": len(res["중쇄"]), "경쇄길이": len(res["경쇄"]),
            "VH길이": len(res["VH"]), "VL길이": len(res["VL"]),
            "Isotype판정": 판정, "Isotype추정": 추정, "Isotype메시지": 검증메시지,
            "Isotype도메인경고": 도메인경고, "경쇄종류": 경쇄종류,
            "항체기원": 기원 or "Unknown", "기원경고": 기원경고,
            "정규화기록": res["정규화기록"], "서열경고": res["서열경고"],
            "UAA기록": res["UAA기록"], "전장특성신뢰": res["전장특성신뢰"],
            "DB중복": DB중복, "기여도": 기여, "기여방식": 기여방식,
            "특성": res["특성"], **범위}
    if 출력:
        _보고서(모형, 결과, 참조)
    return 결과


def _보고서(모형, R, 참조):
    경계 = "=" * 68
    print(경계); print(f" {R['이름']}"); print(경계)
    print(f"\n  CDR3 Typicality Score   {R['점수']:.2f} / 10.00")
    칸 = int(round(R["점수"]))
    print(f"  {'■' * 칸}{'·' * (10 - 칸)}   (Rank {R['순위']} / {R['기준수']})")
    print(f"\n  Mahalanobis Distance    {R['거리']:.3f}  "
          f"(reference median {np.median(모형.기준거리):.3f}, max {R['기준최대']:.3f})")
    if R["범위경고"]:
        print(f"  ⚠ {R['범위경고']}")
    if R.get("DB중복"):
        print(f"  * Note: Identical 14-feature profile to '{R['DB중복']}' in reference DB "
              f"— evaluated out-of-sample after excluding the matching entry.")

    print("\n  [Sequence Processing]")
    print(f"    Heavy: {R['중쇄길이']} aa → VH {R['VH길이']} aa → HCDR3 {R['HCDR3']} ({len(R['HCDR3'])} aa)")
    print(f"    Light: {R['경쇄길이']} aa → VL {R['VL길이']} aa → LCDR3 {R['LCDR3']} ({len(R['LCDR3'])} aa)")
    if R["정규화기록"]:
        print(f"    Normalized: {', '.join(R['정규화기록'])}")
    for x in R["UAA기록"]:
        print(f"    UAA: {x}")
    for w in R["서열경고"]:
        print(f"    ⚠ {w}")

    표시 = {"일치": "Confirmed", "불일치": "⚠ Mismatch", "판정불가": "⚠ Unverifiable",
            "자동추정": "Auto-detected", "생략": "Skipped"}[R["Isotype판정"]]
    print(f"\n  [Isotype QC]  {표시}   (not used in scoring)")
    print(f"    {R['Isotype메시지']}")
    print(f"    Light-chain constant: {R['경쇄종류'] or 'not detected'}   /   Origin: {R['항체기원']}")
    if R["Isotype도메인경고"]:
        print(f"    ⚠ {R['Isotype도메인경고']}")
    if R["기원경고"]:
        print(f"    · {R['기원경고']}")

    라벨 = ("Top 3 Distance-Driving Features (Signed)" if R["기여방식"] == "부호"
           else "Top 3 Distance-Driving Features (Shapley)")
    print(f"\n  [{라벨}]")
    for _, r in R["기여도"].head(3).iterrows():
        방향 = "above mean" if r.표준화값 > 0 else "below mean"
        print(f"    {r.변수:<14} {방향:<10} ({r.표준화값:+.2f}σ)   share {r['기여율%']:5.1f}%")

    if 참조:
        print("\n  [Reference Score Distribution]  (validated contrast: Late vs. Early)")
        for k, v in 참조.items():
            if len(v):
                print(f"    {k:<32} n={len(v):<3} median {v.median():.2f}   "
                      f"IQR [{v.quantile(.25):.2f}, {v.quantile(.75):.2f}]")

    print(f"\n  * Note: This score measures CDR3 physicochemical typicality relative to")
    print(f"    {R['기준수']} clinical-stage ADC antibodies, not clinical success probability.")
    print(f"    Low scores indicate a need for review rather than unsuitability.")
    print(f"    Bootstrap 95% intervals span ~2–6 points; interpret as broad bands.")
    print(경계)


def 일괄점수계산(모형, 입력표, 기여방식="부호"):
    출력 = []
    for _, r in 입력표.iterrows():
        이름 = r.get("항체명", "?")
        try:
            R = 점수계산(모형, r["중쇄서열"], r["경쇄서열"],
                        isotype=r.get("Isotype", "Unknown"),
                        origin=r.get("항체기원", "Unknown"),
                        이름=이름, 출력=False, 기여방식=기여방식)
            출력.append({"항체명": R["이름"], "점수": R["점수"], "거리": round(R["거리"], 3),
                        "순위": R["순위"], "HCDR3": R["HCDR3"], "LCDR3": R["LCDR3"],
                        "Isotype판정": R["Isotype판정"], "Isotype추정": R["Isotype추정"],
                        "경쇄종류": R["경쇄종류"], "범위초과": R["범위초과"],
                        "최대기여변수": R["기여도"].iloc[0]["변수"], "오류": None})
        except Exception as e:
            출력.append({"항체명": 이름, "점수": None, "오류": str(e).splitlines()[0][:120]})
    return pd.DataFrame(출력)


# =============================================================================
# 7부. 동결 수치 회귀 테스트
# =============================================================================

동결수치 = {
    "n": 98, "rank": 14, "조건수": 224.4, "거리중앙값": 3.91,
    "AUC": 0.710, "Brentuximab_점수": 2.15, "Brentuximab_순위": 86,
    "승인_5점미만": 6,
}
동결_Spearman = {True: (0.246, 0.0146), False: (0.245, 0.0150)}


def 빠른무결성(모형):
    from sklearn.metrics import roc_auc_score
    항목 = []

    def chk(이름, 실제, 기대, tol=0.0):
        항목.append((abs(실제 - 기대) <= tol, f"{이름} {실제} (expected {기대})"))

    chk("n", len(모형.X), 동결수치["n"])
    chk("cov rank", int(np.linalg.matrix_rank(모형.cov.covariance_)), 동결수치["rank"])
    chk("cond", round(float(np.linalg.cond(모형.cov.covariance_)), 1), 동결수치["조건수"], 0.1)
    chk("median dist", round(float(np.median(모형.기준거리)), 2), 동결수치["거리중앙값"], 0.005)
    if "후기임상" in 모형.DB:
        chk("LOO AUC", round(float(roc_auc_score(모형.DB.후기임상.astype(int), -모형.기준거리)), 3),
            동결수치["AUC"], 0.0005)
    if (모형.DB.항체명 == "Brentuximab").any():
        b = 모형.DB[모형.DB.항체명 == "Brentuximab"].iloc[0]
        chk("Brentuximab score", float(b.기준점수), 동결수치["Brentuximab_점수"], 0.005)
    동일 = all(len({round(모형.DB.loc[모형.DB.항체명 == a, "기준점수"].iloc[0], 2) for a in 군}) == 1
               for 군 in 모형.동일클론군())
    항목.append((동일 or not 모형.동점보정, f"identical clone score match {동일}"))
    return all(ok for ok, _ in 항목), 항목


def 회귀검증(엑셀경로="01_서열DB_v5.xlsx", 동점보정=True):
    from sklearn.metrics import roc_auc_score
    from scipy.stats import spearmanr
    m = 기준모형(엑셀경로, 조용히=True, 동점보정=동점보정)
    통과, 실패 = [], []

    def chk(이름, 실제, 기대, tol=0.0):
        ok = abs(실제 - 기대) <= tol
        (통과 if ok else 실패).append(f"{이름}: {실제} (expected {기대})")
        return ok

    chk("n", len(m.X), 동결수치["n"])
    chk("cov rank", int(np.linalg.matrix_rank(m.cov.covariance_)), 동결수치["rank"])
    chk("cond", round(float(np.linalg.cond(m.cov.covariance_)), 1), 동결수치["조건수"], 0.1)
    chk("median dist", round(float(np.median(m.기준거리)), 2), 동결수치["거리중앙값"], 0.005)
    chk("LOO AUC", round(float(roc_auc_score(m.DB.후기임상.astype(int), -m.기준거리)), 3),
        동결수치["AUC"], 0.0005)
    b = m.DB[m.DB.항체명 == "Brentuximab"].iloc[0]
    chk("Brentuximab score", float(b.기준점수), 동결수치["Brentuximab_점수"], 0.005)
    순위 = int(np.sum(m.기준거리 < b.기준거리 - m._eps)) + 1
    chk("Brentuximab rank", 순위, 동결수치["Brentuximab_순위"])
    chk("Approved < 5.0", int(((m.DB.라벨 == 4) & (m.DB.기준점수 < 5)).sum()),
        동결수치["승인_5점미만"])
    sr, sp = 동결_Spearman[동점보정]
    r, p = spearmanr(m.DB.기준점수, m.DB.라벨)
    chk(f"Spearman rho (tie_tol={동점보정})", round(float(r), 3), sr, 0.0005)
    chk(f"Spearman p   (tie_tol={동점보정})", round(float(p), 4), sp, 0.00005)

    동일점수 = all(len({round(m.DB.loc[m.DB.항체명 == a, "기준점수"].iloc[0], 2) for a in 군}) == 1
                   for 군 in m.동일클론군())
    if 동점보정:
        (통과 if 동일점수 else 실패).append(f"identical clone match: {동일점수} (expected True)")
    else:
        통과.append(f"identical clone match: {동일점수} (expected False when tie_tol=False)")

    차이최대 = 0.0
    for 이름 in m.DB.항체명:
        r = m.DB[m.DB.항체명 == 이름].iloc[0]
        R = 점수계산(m, r.중쇄서열, r.경쇄서열, r.get("Isotype", "Unknown"),
                    이름=이름, 출력=False)
        차이최대 = max(차이최대, abs(R["점수"] - r.기준점수))
    if 동점보정:
        chk("DB re-score max diff", round(차이최대, 4), 0.0, 0.0001)
    else:
        통과.append(f"DB re-score max diff: {round(차이최대, 4)} (known tie_tol=False behavior)")

    print("=" * 68)
    print(f" Frozen Reference Regression Check (tie_tol={동점보정})")
    print("=" * 68)
    for t in 통과:
        print(f"  ✅ {t}")
    for f in 실패:
        print(f"  ❌ {f}")
    print()
    if 실패:
        raise AssertionError(f"{len(실패)} frozen reference checks failed.")
    print("  All checks passed.")
    return m

if __name__ == "__main__":
    모형 = 회귀검증("01_서열DB_v5.xlsx", 동점보정=True)
    회귀검증("01_서열DB_v5.xlsx", 동점보정=False)
    모형.요약()
