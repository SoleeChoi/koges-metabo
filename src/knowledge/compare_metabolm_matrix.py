"""MetaboLM 공개 지식 행렬과 우리 STITCH 지식 행렬의 불일치(겹치는 55쌍 중 11쌍) 원인 검증.

목적
  우리 행렬(resources/knowledge_matrix/KoGES_지식행렬_STITCH.csv)과 MetaboLM 논문 버전(v1.0.0, 커밋 494df07)의
  Pre-training/metabolomic_correlation_matrix.csv를 겹치는 대사체 11개(55쌍)에서 비교하고,
  불일치 원인 가설(라벨 통째 교환, 비대칭, 다른 CID, 최댓값 규칙, CID 순서에 따른 글리신 행 덮어쓰기)을
  STITCH 5 원본 점수로 검증한다. 겹치는 11개 밖의 MetaboLM 연결 대사체(24개)까지 STITCH로 재구성해 규칙이
  행렬 전체에서도 성립하는지 확인한다.

실행
  .venv/bin/python -I src/knowledge/compare_metabolm_matrix.py  (어느 폴더에서 실행해도 프로젝트 루트 기준, 약 20초)

입력
  - data/external/metabolm_v1.0.0/metabolomic_correlation_matrix.csv : MetaboLM v1.0.0 행렬(168×168).
      Zenodo 레코드 17083417(DOI 10.5281/zenodo.17083417)의 Qiu-Shizheng/MetaboLM-v1.0.0.zip에서 이 파일만 꺼냄.
      zip 주석의 커밋 = 494df071db3a765d6597923fafd794e662a5f9c6. 신뢰하지 않는 자료라 CSV를 데이터로만 읽는다.
  - data/external/metabolm_v1.0.0/MetaboLM-v1.0.0.zip : 출처 기록용(SHA-256만 계산, 압축 안의 코드는 실행하지 않음)
  - resources/knowledge_matrix/KoGES_지식행렬_STITCH.csv : 우리 135×135 행렬(값 = combined_score/1000)
  - data/external/chemical_chemical.links.detailed.v5.0.tsv.gz : STITCH 5 화학물질–화학물질 연결
  - data/external/9606.protein_chemical.links.detailed.v5.0.tsv.gz : STITCH 5 사람 단백질–화학물질 연결
      (MetaboLM의 Apolipoprotein A1/B 행 재구성용)

산출물 (results/knowledge/metabolm_compare/)
  - source_info.csv        : 받은 파일 출처(URL, 커밋, SHA-256, 크기, 모양)와 대칭성 등 기본 점검
  - pairs55.csv            : 겹치는 55쌍 전체(MetaboLM 값, 우리 값, 일치 여부, 가설별 예측값)
  - mismatches.csv         : 불일치 쌍만
  - alt_id_scores.csv      : 불일치 쌍마다 STITCH의 다른 ID 조합(CIDm/CIDs × 입체 구분 없음/L형)의 점수와 재현 여부
  - hypothesis_summary.csv : 가설별로 55쌍 예측 일치 수, 불일치 쌍 중 설명된 수
  - full_reconstruction.csv: MetaboLM 연결 대사체 24개의 276쌍을 STITCH로 재구성(덮어쓰기 규칙 적용 전·후)한 비교
"""
import gzip, hashlib, itertools
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[2]
MLM_DIR = ROOT / "data/external/metabolm_v1.0.0"
MLM_CSV = MLM_DIR / "metabolomic_correlation_matrix.csv"
MLM_ZIP = MLM_DIR / "MetaboLM-v1.0.0.zip"
OURS = ROOT / "resources/knowledge_matrix/KoGES_지식행렬_STITCH.csv"
CHEM = ROOT / "data/external/chemical_chemical.links.detailed.v5.0.tsv.gz"
PROT = ROOT / "data/external/9606.protein_chemical.links.detailed.v5.0.tsv.gz"
OUT = ROOT / "results/knowledge/metabolm_compare"
OUT.mkdir(parents=True, exist_ok=True)

SRC_URL = "https://zenodo.org/api/records/17083417/files/Qiu-Shizheng/MetaboLM-v1.0.0.zip/content"
COMMIT = "494df071db3a765d6597923fafd794e662a5f9c6"
CUT = 150  # 우리 행렬과 MetaboLM 모두 0.15 미만은 0

# MetaboLM 이름 → KoGES 이름 (src/build_knowledge_matrix.py의 ov와 같음)
OV = {"Alanine": "Ala", "Glutamine": "Gln", "Glycine": "Gly", "Histidine": "His", "Isoleucine": "Ile",
      "Leucine": "Leu", "Phenylalanine": "Phe", "Tyrosine": "Tyr", "Valine": "Val",
      "Creatinine": "Creatinine", "Glucose": "H1"}
# 겹치는 11개: (입체 구분 없는 CID = 우리 행렬에 쓴 CIDm, L형/D-글루코스 등 입체 구분 CID 목록)
CID11 = {"Alanine": (602, [5950]), "Glutamine": (738, [5961]), "Glycine": (750, []), "Histidine": (773, [6274]),
         "Isoleucine": (791, [6306]), "Leucine": (857, [6106]), "Phenylalanine": (994, [6140]),
         "Tyrosine": (1153, [6057]), "Valine": (1182, [6287]), "Creatinine": (588, []), "Glucose": (206, [5793])}
# 겹치지 않는 MetaboLM 연결 대사체의 CID: 이 스크립트를 만들 때 글루타민·글리신을 뺀 9개 대사체와의 CIDm 점수가
# MetaboLM 값과 모두 같아지는 CID를 STITCH에서 찾아 정한 것(역추정, 이름으로 확인한 것이 아님)
CID_OTHER = {"Acetate": 175, "Acetone": 180, "Citrate": 311, "Docosahexaenoic Acid": 3144, "Lactate": 612,
             "Linoleic Acid": 3931, "Omega-3 Fatty Acids": 56842239, "Omega-6 Fatty Acids": 56842208,
             "Pyruvate": 1060, "Sphingomyelins": 24848925, "Total Cholesterol": 304}
# 단백질 노드: STITCH 단백질–화학물질 점수로 확인(ApoA1–ApoB 쌍은 단백질–단백질이라 STITCH 화학 파일에 없음)
PROT_NODE = {"Apolipoprotein A1": "9606.ENSP00000236850", "Apolipoprotein B": "9606.ENSP00000233242"}
GLN, GLY = 738, 750


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


# ---------- 1. 읽기와 기본 점검 ----------
R = pd.read_csv(MLM_CSV, index_col=0, encoding="utf-8-sig")  # 파일 첫머리에 BOM이 있음
M = pd.read_csv(OURS, index_col=0)
Rv = R.values
info = {
    "url": SRC_URL, "zenodo_doi": "10.5281/zenodo.17083417", "commit": COMMIT,
    "zip_sha256": sha256(MLM_ZIP) if MLM_ZIP.exists() else "", "zip_bytes": MLM_ZIP.stat().st_size if MLM_ZIP.exists() else "",
    "csv_sha256": sha256(MLM_CSV), "csv_bytes": MLM_CSV.stat().st_size, "shape": f"{R.shape[0]}x{R.shape[1]}",
    "row_names_equal_col_names": bool((R.index == R.columns).all()),
    "symmetric": bool(np.array_equal(Rv, Rv.T)), "max_abs_asymmetry": float(np.abs(Rv - Rv.T).max()),
    "diag_all_zero": bool((np.diag(Rv) == 0).all()),
    "linked_metabolites": int((Rv > 0).any(axis=1).sum()),
    "nonzero_pairs": int((np.triu(Rv, 1) > 0).sum()),
    "min_nonzero": float(Rv[Rv > 0].min()), "max": float(Rv.max()),
    "values_are_3_decimals": bool(np.allclose(Rv * 1000, np.round(Rv * 1000))),
}
pd.Series(info).to_csv(OUT / "source_info.csv", header=["value"])
print("MetaboLM 행렬:", info["shape"], "대칭:", info["symmetric"], "연결 대사체:", info["linked_metabolites"],
      "쌍:", info["nonzero_pairs"])

# ---------- 2. STITCH 원본에서 필요한 행만 읽기 ----------
need = {c for f, ex in CID11.values() for c in [f] + ex} | set(CID_OTHER.values())
chem = {}  # (prefix1, cid1, prefix2, cid2) -> combined_score (양방향 모두 파일에 있음)
with gzip.open(CHEM, "rt") as fh:
    next(fh)
    for line in fh:
        p = line.split("\t")
        a, b = int(p[0][4:]), int(p[1][4:])
        if a in need and b in need:
            chem[(p[0][:4], a, p[1][:4], b)] = int(p[6])
prot = {}  # (protein, cid) -> CIDm combined_score
with gzip.open(PROT, "rt") as fh:
    next(fh)
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if p[1] in PROT_NODE.values() and p[0][:4] == "CIDm" and int(p[0][4:]) in need:
            prot[(p[1], int(p[0][4:]))] = int(p[6])


def s_m(a, b):
    """CIDm끼리 combined_score (0.15 미만은 0) — 우리 행렬과 같은 규칙."""
    s = chem.get(("CIDm", a, "CIDm", b), 0)
    return s if s >= CUT else 0


# ---------- 3. 55쌍 비교와 가설별 예측 ----------
F = {n: f for n, (f, _) in CID11.items()}


def bug_value(a, b, cid):
    """가설 H5: CID가 작은 쪽을 행으로 보고 (작은 CID, 큰 CID) 순서로 채울 때, 글리신(750)이 작은 쪽이면
    그 값이 글루타민 칸에 기록되고(앞서 쓴 글루타민 값을 덮어씀) 글리신 칸에는 아무것도 기록되지 않는다고 가정한 값."""
    ca, cb = cid[a], cid[b]
    names = {a: ca, b: cb}
    if {a, b} & {"Glycine"} and a != b:
        other = b if a == "Glycine" else a
        if cid[other] > GLY and cid[other] != GLN:  # 글리신이 작은 쪽 → 글리신 칸은 비게 됨
            return 0
    if {a, b} & {"Glutamine"} and "Glycine" not in (a, b):
        other = b if a == "Glutamine" else a
        if cid[other] > GLY and s_m(GLY, cid[other]) > 0:  # 글리신 값이 있으면 그것으로 덮어씀
            return s_m(GLY, cid[other])
    return s_m(ca, cb)


rows = []
for (a, ka), (b, kb) in itertools.combinations(OV.items(), 2):
    r = round(R.loc[a, b] * 1000); o = round(M.loc[ka, kb] * 1000)
    swap = {"Glutamine": "Glycine", "Glycine": "Glutamine"}
    ka2, kb2 = OV[swap.get(a, a)], OV[swap.get(b, b)]
    h1 = round(M.loc[ka2, kb2] * 1000)  # H1: 글루타민·글리신 라벨 통째 교환
    if "Glutamine" in (a, b) and "Glycine" not in (a, b):
        x = b if a == "Glutamine" else a
        h4 = max(s_m(GLN, F[x]), s_m(GLY, F[x]))  # H4: 두 값 중 최댓값
    else:
        h4 = o
    rows.append(dict(metabolm_a=a, metabolm_b=b, koges_a=ka, koges_b=kb, metabolm=r, ours=o, match=r == o,
                     stitch_CIDm=s_m(F[a], F[b]), H1_swap=h1, H4_max=h4, H5_gly_overwrite=bug_value(a, b, F)))
P = pd.DataFrame(rows)
P.to_csv(OUT / "pairs55.csv", index=False)
mis = P[~P.match]
mis.to_csv(OUT / "mismatches.csv", index=False)
print(f"55쌍 중 일치 {int(P.match.sum())}, 불일치 {len(mis)}")
print(mis[["metabolm_a", "metabolm_b", "metabolm", "ours", "H5_gly_overwrite"]].to_string(index=False))

# ---------- 4. 다른 ID 조합 (H3) ----------
alt = []
for t in mis.itertuples():
    for ia, ib in itertools.product([CID11[t.metabolm_a][0]] + CID11[t.metabolm_a][1],
                                    [CID11[t.metabolm_b][0]] + CID11[t.metabolm_b][1]):
        for pa, pb in [("CIDm", "CIDm"), ("CIDs", "CIDs"), ("CIDm", "CIDs"), ("CIDs", "CIDm")]:
            s = chem.get((pa, ia, pb, ib))
            if s is None: continue
            alt.append(dict(metabolm_a=t.metabolm_a, metabolm_b=t.metabolm_b, id_a=f"{pa}{ia}", id_b=f"{pb}{ib}",
                            combined_score=s, metabolm=t.metabolm, reproduces=s == t.metabolm))
A = pd.DataFrame(alt)
A.to_csv(OUT / "alt_id_scores.csv", index=False)
# MetaboLM 값이 0이 아닌 쌍: 어떤 ID 조합의 점수가 정확히 같으면 재현.
# MetaboLM 값이 0인 쌍: 파일에 있는 모든 ID 조합의 점수가 0.15 미만일 때만 재현으로 본다(보수적).
def h3_ok(t):
    g = A[(A.metabolm_a == t.metabolm_a) & (A.metabolm_b == t.metabolm_b)]
    return bool((g.combined_score < CUT).all()) if t.metabolm == 0 else bool(g.reproduces.any())
n_h3 = sum(h3_ok(t) for t in mis.itertuples())

# ---------- 5. 가설 요약 ----------
def summ(name, col, note):
    pred_ok = (P[col] == P.metabolm)
    return dict(hypothesis=name, pairs55_predicted_exact=int(pred_ok.sum()),
                mismatches_explained=int(pred_ok[~P.match].sum()), mismatches_total=len(mis), note=note)

H = [summ("H0 우리 규칙 그대로(CIDm끼리 점수)", "stitch_CIDm", "우리 행렬과 같은 값"),
     summ("H1 글루타민·글리신 라벨 통째 교환", "H1_swap", "교환하면 Creatinine·Glucose 열 4쌍이 새로 틀림"),
     dict(hypothesis="H2 MetaboLM 행렬 비대칭", pairs55_predicted_exact="", mismatches_explained=0,
          mismatches_total=len(mis), note=f"행렬이 완전히 대칭(최대 차이 {info['max_abs_asymmetry']})"),
     dict(hypothesis="H3 다른 ID 조합(CIDm/CIDs × 입체 구분 없음/L형)", pairs55_predicted_exact="",
          mismatches_explained=n_h3, mismatches_total=len(mis),
          note="글루타민 쪽 어떤 ID로도 MetaboLM 값이 안 나옴; 재현되는 것은 글리신 CID(750)를 쓸 때뿐"),
     summ("H4 글루타민·글리신 값 중 최댓값", "H4_max", "Leu(996>995), Tyr(953>943)에서 틀림 → 최댓값이 아니라 덮어쓰기"),
     summ("H5 CID 순서상 글리신이 작은 쪽일 때 글리신 값이 글루타민 칸에 기록(덮어쓰기)", "H5_gly_overwrite",
          "55쌍 전부 재현")]

# ---------- 6. MetaboLM 연결 대사체 24개 전체 재구성 ----------
cid_all = {**F, **CID_OTHER}
linked = list(R.index[(R > 0).any(axis=1)])
full = []
for a, b in itertools.combinations(linked, 2):
    r = round(R.loc[a, b] * 1000)
    if a in PROT_NODE and b in PROT_NODE:
        plain = bug = None; kind = "단백질-단백질(STITCH 화학 파일 밖, 재구성 안 함)"
    elif a in PROT_NODE or b in PROT_NODE:
        pn, cn = (a, b) if a in PROT_NODE else (b, a)
        s = prot.get((PROT_NODE[pn], cid_all[cn]), 0); plain = bug = s if s >= CUT else 0
        kind = "단백질-화학물질"
    else:
        plain = s_m(cid_all[a], cid_all[b]); bug = bug_value(a, b, cid_all); kind = "화학물질-화학물질"
    full.append(dict(a=a, b=b, kind=kind, metabolm=r, stitch_CIDm=plain, H5_gly_overwrite=bug,
                     match_plain=(plain == r) if plain is not None else None,
                     match_H5=(bug == r) if bug is not None else None,
                     involves_gln_gly=bool({a, b} & {"Glutamine", "Glycine"})))
FR = pd.DataFrame(full)
FR.to_csv(OUT / "full_reconstruction.csv", index=False)
ev = FR[FR.match_plain.notna()]
n_plain = int(ev.match_plain.astype(bool).sum()); n_h5 = int(ev.match_H5.astype(bool).sum())
bad_plain = ev[~ev.match_plain.astype(bool)]
H.append(dict(hypothesis="H5 확장: MetaboLM 연결 24개 전체 276쌍 재구성", pairs55_predicted_exact="",
              mismatches_explained=f"{n_h5}/{len(ev)} 쌍 재현(H0 규칙만으로는 {n_plain}/{len(ev)})",
              mismatches_total="",
              note=f"H0로 안 맞는 {len(bad_plain)}쌍 중 글루타민·글리신 관련 {int(bad_plain.involves_gln_gly.sum())}쌍은 H5로 전부 재현; "
                   f"나머지 {int((~bad_plain.involves_gln_gly).sum())}쌍(단백질-화학물질)은 H5와 무관한 별도 불일치; "
                   f"ApoA1–ApoB 1쌍은 비교 제외"))
pd.DataFrame(H).to_csv(OUT / "hypothesis_summary.csv", index=False)
print(pd.DataFrame(H)[["hypothesis", "pairs55_predicted_exact", "mismatches_explained"]].to_string(index=False))
print(f"전체 재구성: H0 {n_plain}/{len(ev)}, H5 {n_h5}/{len(ev)}; H0 불일치 {len(bad_plain)}쌍")
print(bad_plain[["a", "b", "metabolm", "stitch_CIDm", "H5_gly_overwrite"]].to_string(index=False))
