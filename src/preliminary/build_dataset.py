"""예비 분석(preliminary MetaboRS)용 데이터 만들기.

대사체 파일의 2,580명으로 3기 역학 탭 6개를 걸러 합치고, 대사증후군을 판정한 뒤
판정할 수 없는 사람을 사유별로 제외한다. 규칙은 docs/variables.md를 따른다.

실행: python src/preliminary/build_dataset.py (프로젝트 루트에서)
산출물. 실행할 때마다 빌드 ID(실행 시각 YYYYMMDD-HHMMSS)로 새로 쌓고 덮어쓰지 않는다.
  - data/processed/preliminary_builds/<빌드ID>/preliminary_dataset.parquet : 개인 단위 분석 데이터(git 제외)
  - data/processed/preliminary_dataset.parquet : 가장 최근 빌드의 사본(주 분석 표본, Kim 제외 방식). fit_metabors.py가 읽는다
  - data/processed/preliminary_dataset_valid.parquet : 민감도 분석 표본(판정 불가자만 제외)
  - data/processed/preliminary_dataset.json    : 위 사본이 어느 빌드인지(빌드 ID, 지문)
  - results/preliminary/build_runs/<빌드ID>/dataset_summary.csv : 집계 요약(개인 값 없음)
  - results/preliminary/build_runs/<빌드ID>/definition_steps.csv : 정의 단계별 인원·유병률(Kim et al. 정의 대조)
  - results/preliminary/build_runs/<빌드ID>/build_info.json     : 원자료·스크립트·산출물 지문, 패키지 버전
  - results/preliminary/build_log.csv : 모든 빌드의 한 줄 요약이 누적됨

주의: KoGES 자료 이용 서약상 개인별 값은 화면에 출력하지 않는다. 출력은 모두 집계다.
"""
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

import run_record as rr

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
EPI1 = RAW / "ASAS3_역학데이터_1of2_AS3_01-AS3_19.xlsx"
EPI2 = RAW / "ASAS3_역학데이터_2of2_AS3_19-AS3_25.xlsx"
METAB = RAW / "METABO_MetIDQ_2580.xlsx"
PROCESSED = ROOT / "data" / "processed"
BUILDS = PROCESSED / "preliminary_builds"
LATEST_DATA = PROCESSED / "preliminary_dataset.parquet"
LATEST_INFO = PROCESSED / "preliminary_dataset.json"
RESULTS = ROOT / "results" / "preliminary"
BUILD_RUNS = RESULTS / "build_runs"
BUILD_LOG = RESULTS / "build_log.csv"

# 코드북 '이용 설명서'의 기본 특수 코드(66666 조사안함, 77777 해당없음, 99999 미상/무응답/미측정).
# 아래 변수들은 코드북에 변수별 특수 코드가 따로 없어 기본 코드를 적용한다(docs/variables.md 1·2절).
SPECIAL_CODES = [66666, 77777, 99999]

# 탭별로 쓰는 변수(열 이름은 대문자로 맞춘 뒤 사용)
EPI_VARS = {
    (EPI1, "AS3_01_EXAMINEE"): ["AS3_AREA", "AS3_SEX", "AS3_AGE", "AS3_EDATE3"],
    # 지난 2년간(1차 추적 이후) 고혈압·당뇨병 진단 여부. 1=아니오, 2=예(안성·안산 공통)
    (EPI1, "AS3_06_DISEASE"): ["AS3_PDFHT", "AS3_PDFDM"],
    (EPI1, "AS3_07_TREAT"): ["AS3_TREATYN", "AS3_TRTHT", "AS3_TRTDM", "AS3_TRTLP"],
    # 약물 복용. 지역마다 문항이 달라 안성은 AS3_DRUG*, 안산은 AS3_DRUGF*(1차 추적 이후)에 답했다.
    # *=복용 여부, *CU=현재 지속 여부. 모두 1=아니오, 2=예(코드북 '공개 코드북' 비고 열)
    (EPI1, "AS3_09_DRUG"): [
        "AS3_DRUGHT", "AS3_DRUGHTCU", "AS3_DRUGFHT", "AS3_DRUGFHTCU",
        "AS3_DRUGDM", "AS3_DRUGDMCU", "AS3_DRUGFDM", "AS3_DRUGFDMCU",
        "AS3_DRUGINS", "AS3_DRUGINSCU", "AS3_DRUGFINS", "AS3_DRUGFINSCU",
    ],
    (EPI2, "AS3_20_BIOCHEM"): ["AS3_GLU0", "AS3_TG", "AS3_HDL", "AS3_CREATININE"],
    (EPI2, "AS3_21_ANTHRO"): [
        "AS3_WAIST1", "AS3_WAIST2", "AS3_WAIST3",
        "AS3_BPSIT2S", "AS3_BPSIT2D", "AS3_BPSIT3S", "AS3_BPSIT3D", "AS3_BMI",
    ],
}
TREAT_VARS = ["AS3_TREATYN", "AS3_TRTHT", "AS3_TRTDM", "AS3_TRTLP"]
COMPONENTS = ["mets_waist", "mets_bp", "mets_glucose", "mets_tg", "mets_hdl"]


def read_metabolites() -> pd.DataFrame:
    met = pd.read_excel(METAB, dtype={"ID": str})
    met = met.rename(columns={"ID": "DIST_ID"})
    assert met["DIST_ID"].is_unique, "대사체 파일 ID 중복"
    return met


def read_epi(ids: pd.Index) -> pd.DataFrame:
    merged = pd.DataFrame({"DIST_ID": ids})
    for (path, sheet), cols in EPI_VARS.items():
        tab = pd.read_excel(path, sheet_name=sheet, dtype={"DIST_ID": str})
        tab.columns = [c.upper() for c in tab.columns]
        assert tab["DIST_ID"].is_unique, f"{sheet} DIST_ID 중복"
        missing_cols = set(cols) - set(tab.columns)
        assert not missing_cols, f"{sheet}에 없는 열: {missing_cols}"
        merged = merged.merge(tab[["DIST_ID"] + cols], on="DIST_ID", how="left", validate="1:1")
    return merged


def replace_special_codes(epi: pd.DataFrame) -> pd.DataFrame:
    """특수 코드를 결측으로 바꾸고, 변수별로 바꾼 건수를 돌려준다."""
    rows = []
    for col in [c for c in epi.columns if c != "DIST_ID"]:
        for code in SPECIAL_CODES:
            n = int((epi[col] == code).sum())
            if n:
                rows.append({"항목": "특수코드→결측", "세부": f"{col}={code}", "값": n})
        epi[col] = epi[col].where(~epi[col].isin(SPECIAL_CODES))
    return pd.DataFrame(rows)


def current_drug(d: pd.DataFrame, ansung: str, ansan: str) -> pd.Series:
    """현재 복용 중인 약(복용 여부=2이고 현재 지속=2). 안성·안산 문항을 합친다."""
    return ((d[ansung] == 2) & (d[ansung + "CU"] == 2)) | ((d[ansan] == 2) & (d[ansan + "CU"] == 2))


# 정의 단계(1단계: Kim et al. 2025와 정의 맞추기, docs/kogo_plan.md 1단계).
# glu_strict: 공복혈당 >100(Kim) / ≥100(이전). dx: 진단 병력 포함. drug: 현재 약물 복용 포함.
DEFINITIONS = {
    "v1": dict(glu_strict=False, dx=False, drug=False, label="이전 정의(≥100, 치료 중만)"),
    "v2": dict(glu_strict=True, dx=False, drug=False, label="+ 공복혈당 >100"),
    "v3": dict(glu_strict=True, dx=True, drug=False, label="+ 고혈압·당뇨 진단 병력"),
    "main": dict(glu_strict=True, dx=True, drug=True, label="+ 현재 약물 복용(주 정의, Kim et al. 기준)"),
}


def judge_mets(d: pd.DataFrame, glu_strict: bool, dx: bool, drug: bool) -> pd.DataFrame:
    """대사증후군 구성요소와 판정. 판정할 수 없는 구성요소는 NaN으로 둔다.

    혈압: ≥130/85 또는 고혈압 치료 중(+ 진단 병력, 현재 혈압약)
    혈당: 공복혈당 >100(또는 ≥100) 또는 당뇨 치료 중(+ 진단 병력, 현재 경구약·인슐린)
    진단·약물 문항은 '예'일 때만 충족 경로로 더한다. 결측이어도 제외 사유로 쓰지 않는다.
    """
    out = pd.DataFrame(index=d.index)
    male = d["AS3_SEX"] == 1

    def component(met_by_value, value_known, treated=None, treat_known=None, extra=None):
        """측정값 기준 또는 치료 중이면 1. 둘 다로 판정할 수 없으면 NaN."""
        res = pd.Series(np.nan, index=d.index)
        res[value_known & ~met_by_value] = 0.0
        res[value_known & met_by_value] = 1.0
        if treated is not None:
            # 치료 응답이 없으면 측정값이 정상이어도 '약으로 낮아진 것'인지 알 수 없다
            res[res.eq(0) & ~treat_known] = np.nan
            res[treated] = 1.0
        if extra is not None:
            res[extra] = 1.0
        return res

    ht_extra = pd.Series(False, index=d.index)
    dm_extra = pd.Series(False, index=d.index)
    if dx:
        ht_extra |= d["AS3_PDFHT"] == 2
        dm_extra |= d["AS3_PDFDM"] == 2
    if drug:
        ht_extra |= current_drug(d, "AS3_DRUGHT", "AS3_DRUGFHT")
        dm_extra |= current_drug(d, "AS3_DRUGDM", "AS3_DRUGFDM") | current_drug(d, "AS3_DRUGINS", "AS3_DRUGFINS")

    glu_met = d["AS3_GLU0"] > 100 if glu_strict else d["AS3_GLU0"] >= 100
    out["mets_waist"] = component(
        (male & (d["waist"] >= 90)) | (~male & (d["waist"] >= 85)), d["waist"].notna())
    out["mets_bp"] = component(
        (d["sbp"] >= 130) | (d["dbp"] >= 85), d["sbp"].notna() & d["dbp"].notna(),
        d["AS3_TRTHT"] == 2, d["AS3_TRTHT"].notna(), ht_extra)
    # 당뇨 치료 중이면 공복혈당이 결측이어도 혈당 구성요소 충족(docs/variables.md 3절)
    out["mets_glucose"] = component(
        glu_met, d["AS3_GLU0"].notna(), d["AS3_TRTDM"] == 2, d["AS3_TRTDM"].notna(), dm_extra)
    out["mets_tg"] = component(d["AS3_TG"] >= 150, d["AS3_TG"].notna())
    out["mets_hdl"] = component(
        (male & (d["AS3_HDL"] < 40)) | (~male & (d["AS3_HDL"] < 50)), d["AS3_HDL"].notna())

    out["mets_n"] = out[COMPONENTS].sum(axis=1, min_count=len(COMPONENTS))
    out["mets"] = (out["mets_n"] >= 3).astype(float).where(out["mets_n"].notna())

    # 민감도 분석용: 고지혈증 치료(AS3_TRTLP=2)를 지질 구성요소 충족으로 보는 두 가지 버전.
    lp = d["AS3_TRTLP"] == 2
    tg_lp = out["mets_tg"].where(~lp, 1.0)
    hdl_lp = out["mets_hdl"].where(~lp, 1.0)
    base = out[["mets_waist", "mets_bp", "mets_glucose"]]
    for name, extra in [("mets_lp_tg", [tg_lp, out["mets_hdl"]]),
                        ("mets_lp_tghdl", [tg_lp, hdl_lp])]:
        n = pd.concat([base] + extra, axis=1).sum(axis=1, min_count=len(COMPONENTS))
        out[name] = (n >= 3).astype(float).where(n.notna())
    return out


def add_measures(d: pd.DataFrame) -> pd.DataFrame:
    d = d.copy()  # 대사체 135열을 합친 뒤라 열 추가 시 단편화 경고가 나지 않도록 복사
    d["waist"] = d[["AS3_WAIST1", "AS3_WAIST2", "AS3_WAIST3"]].mean(axis=1, skipna=False)
    # 혈압: sys.이 높은 팔의 2·3회 평균(1회는 팔 선택용 측정이라 제외, docs/variables.md 4절)
    d["sbp"] = d[["AS3_BPSIT2S", "AS3_BPSIT3S"]].mean(axis=1, skipna=False)
    d["dbp"] = d[["AS3_BPSIT2D", "AS3_BPSIT3D"]].mean(axis=1, skipna=False)
    return d


def definition_steps(d: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """정의 단계별 판정 열(mets_<단계>)과 단계별 인원·유병률 요약.

    단계마다 '그 정의로 판정할 수 없는 사람 + 치료 응답 결측자'를 뺀 인원에서 유병률을 센다.
    마지막 줄은 주 정의에 Kim et al.의 제외 기준(구성요소 측정값 결측 전원, BMI 결측)을 적용한 값이다.
    Kim의 식이 결측 제외(14명)는 FFQ 탭을 쓰지 않아 재현하지 않았다.
    """
    treat_missing = d[TREAT_VARS].isna().any(axis=1)
    cols, rows = {}, []
    for key, spec in DEFINITIONS.items():
        j = judge_mets(d, spec["glu_strict"], spec["dx"], spec["drug"])
        cols[f"mets_{key}"] = j["mets"]
        keep = j["mets"].notna() & ~treat_missing
        rows.append({"항목": "정의 단계별", "세부": f"{key}: {spec['label']}",
                     "인원": int(keep.sum()), "대사증후군": int(j.loc[keep, "mets"].sum()),
                     "유병률(%)": round(float(j.loc[keep, "mets"].mean()) * 100, 1)})
    j = judge_mets(d, **{k: v for k, v in DEFINITIONS["main"].items() if k != "label"})
    kim_keep = ~exclusion_flags(d.assign(mets=j["mets"]), "kim").any(axis=1)
    rows.append({"항목": "정의 단계별", "세부": "main + Kim 제외 방식(주 분석 표본)",
                 "인원": int(kim_keep.sum()), "대사증후군": int(j.loc[kim_keep, "mets"].sum()),
                 "유병률(%)": round(float(j.loc[kim_keep, "mets"].mean()) * 100, 1)})
    return pd.DataFrame(cols), pd.DataFrame(rows)


# 제외 방식(2026-12-20 결정: 주 분석은 Kim 방식, docs/kogo_results.md 1단계)
#  - kim  : Kim et al. 2025처럼 구성요소 측정값·BMI가 하나라도 없으면 제외(당뇨 치료 중인 공복혈당 결측자도 제외).
#           Kim의 식이 자료 결측 제외(14명)는 FFQ 탭을 쓰지 않아 재현하지 않는다.
#  - valid: 대사증후군을 판정할 수 없는 사람만 제외(이전 주 분석, 이제 민감도 분석)
def exclusion_flags(d: pd.DataFrame, mode: str) -> pd.DataFrame:
    """제외 사유별 표시(사유는 겹칠 수 있다)."""
    treat_missing = d[TREAT_VARS].isna().any(axis=1)
    if mode == "kim":
        reasons = {
            "①공복혈당 결측(당뇨 치료 중이어도 제외)": d["AS3_GLU0"].isna(),
            "②허리둘레 결측": d["waist"].isna(),
            "③중성지방 결측": d["AS3_TG"].isna(),
            "④HDL·혈압 결측": d[["AS3_HDL", "sbp", "dbp"]].isna().any(axis=1),
            "⑤BMI 결측": d["AS3_BMI"].isna(),
            "⑥성별·나이 결측": d[["AS3_SEX", "AS3_AGE"]].isna().any(axis=1),
            # 측정값이 모두 있어도 치료 응답이 없으면 '약으로 정상'인지 알 수 없어 판정 불가가 될 수 있다.
            # 이전 방식과 같이 보수적으로 제외한다(남은 판정 불가자는 exclusion_flow의 assert로 확인)
            "⑦치료 여부 응답 결측": treat_missing,
        }
    elif mode == "valid":
        reasons = {
            # 공복혈당이 없어도 당뇨 치료·진단·약물 중 하나가 '예'면 혈당 구성요소 충족으로 판정된다
            "①혈당 판정 불가(공복혈당 결측, 당뇨 치료·진단·약물 모두 아님)":
                d["AS3_GLU0"].isna() & d["mets_glucose"].isna(),
            "②허리둘레 결측": d["waist"].isna(),
            "③중성지방 결측": d["AS3_TG"].isna(),
            # 치료 응답 결측자는 측정값으로 판정되는 경우가 있어도 보수적으로 모두 제외한다
            "④치료 여부 응답 결측": treat_missing,
            "기타: 혈압·HDL·성별 결측": d[["sbp", "dbp", "AS3_HDL", "AS3_SEX"]].isna().any(axis=1),
        }
    else:
        raise ValueError(mode)
    return pd.DataFrame(reasons)


def exclusion_flow(d: pd.DataFrame, mode: str) -> tuple[pd.Series, pd.DataFrame]:
    flags = exclusion_flags(d, mode)
    exclude = flags.any(axis=1)
    # 제외하지 않은 사람은 모든 구성요소가 판정돼 있어야 한다
    assert d.loc[~exclude, "mets"].notna().all(), f"{mode}: 제외 규칙 밖에서 판정 불가자가 남음"
    tag = {"kim": "제외 사유(주 분석, Kim 방식)", "valid": "제외 사유(민감도, 판정 불가자만 제외)"}[mode]
    rows = [{"항목": tag, "세부": k, "값": int(v.sum())} for k, v in flags.items()]
    rows.append({"항목": tag, "세부": "최종 제외(합집합)", "값": int(exclude.sum())})
    return exclude, pd.DataFrame(rows)


def summarize(d: pd.DataFrame, n_total: int) -> pd.DataFrame:
    rows = [{"항목": "인원", "세부": "대사체 측정 대상자", "값": n_total},
            {"항목": "인원", "세부": "분석 대상", "값": len(d)}]
    pct = lambda s: round(float(s.mean()) * 100, 1)
    rows += [
        {"항목": "대사증후군 유병률(%)", "세부": "주 정의(Kim et al. 기준, 고지혈증 치료 미포함)", "값": pct(d["mets"])},
        {"항목": "대사증후군 유병률(%)", "세부": "민감도: 고지혈증 치료=중성지방 충족", "값": pct(d["mets_lp_tg"])},
        {"항목": "대사증후군 유병률(%)", "세부": "민감도: 고지혈증 치료=중성지방·HDL 충족", "값": pct(d["mets_lp_tghdl"])},
    ]
    for sex, label in [(1, "남"), (2, "여")]:
        rows.append({"항목": "대사증후군 유병률(%)", "세부": f"주 정의, {label}",
                     "값": pct(d.loc[d["AS3_SEX"] == sex, "mets"])})
    names = {"mets_waist": "허리둘레", "mets_bp": "혈압", "mets_glucose": "혈당",
             "mets_tg": "중성지방", "mets_hdl": "HDL"}
    rows += [{"항목": "구성요소 충족률(%)", "세부": names[c], "값": pct(d[c])} for c in COMPONENTS]
    rows += [
        {"항목": "치료로 충족", "세부": "공복혈당 결측이지만 혈당 구성요소 충족(치료·진단·약물)",
         "값": int((d["AS3_GLU0"].isna() & d["mets_glucose"].eq(1)).sum())},
        {"항목": "진단·약물", "세부": "고혈압 진단 병력 예(AS3_PDFHT=2)", "값": int((d["AS3_PDFHT"] == 2).sum())},
        {"항목": "진단·약물", "세부": "당뇨병 진단 병력 예(AS3_PDFDM=2)", "값": int((d["AS3_PDFDM"] == 2).sum())},
        {"항목": "진단·약물", "세부": "현재 혈압약 복용",
         "값": int(current_drug(d, "AS3_DRUGHT", "AS3_DRUGFHT").sum())},
        {"항목": "진단·약물", "세부": "현재 경구 당뇨약 또는 인슐린",
         "값": int((current_drug(d, "AS3_DRUGDM", "AS3_DRUGFDM")
                    | current_drug(d, "AS3_DRUGINS", "AS3_DRUGFINS")).sum())},
        {"항목": "진단·약물", "세부": "혈압: 치료 중은 아니나 진단·약물로만 충족",
         "값": int(((d["AS3_TRTHT"] != 2) & ((d["sbp"] < 130) & (d["dbp"] < 85)) & d["mets_bp"].eq(1)).sum())},
        {"항목": "진단·약물", "세부": "혈당: 치료 중은 아니나 진단·약물로만 충족",
         "값": int(((d["AS3_TRTDM"] != 2) & ~(d["AS3_GLU0"] > 100) & d["mets_glucose"].eq(1)).sum())},
        {"항목": "기본 특성", "세부": "남자 수", "값": int((d["AS3_SEX"] == 1).sum())},
        {"항목": "기본 특성", "세부": "안성 수", "값": int((d["AS3_AREA"] == 1).sum())},
        {"항목": "기본 특성", "세부": "나이 평균", "값": round(float(d["AS3_AGE"].mean()), 1)},
    ]
    for m in ["Creatinine", "Spermine", "Putrescine"]:
        rows.append({"항목": "대사체 결측(분석 대상 중)", "세부": m, "값": int(d[m].isna().sum())})
    return pd.DataFrame(rows)


def main() -> None:
    met = read_metabolites()
    metabolite_cols = [c for c in met.columns if c != "DIST_ID"]
    assert len(metabolite_cols) == 135, f"대사체 수가 135가 아님: {len(metabolite_cols)}"

    epi = read_epi(met["DIST_ID"])
    assert epi.drop(columns="DIST_ID").notna().any(axis=1).all(), "역학 자료에 없는 대사체 ID가 있음"
    special = replace_special_codes(epi)

    d = add_measures(met.merge(epi, on="DIST_ID", validate="1:1"))
    main_spec = {k: v for k, v in DEFINITIONS["main"].items() if k != "label"}
    d = pd.concat([d, judge_mets(d, **main_spec)], axis=1)
    step_cols, steps = definition_steps(d)
    d = pd.concat([d, step_cols], axis=1)
    assert d["mets"].equals(d["mets_main"]), "주 정의와 단계표 main이 다름"
    exclude, flow = exclusion_flow(d, "kim")
    exclude_valid, flow_valid = exclusion_flow(d, "valid")
    assert not (exclude_valid & ~exclude).any(), "Kim 방식 표본이 민감도 표본에 포함되지 않음"
    analysis = d.loc[~exclude].reset_index(drop=True)
    analysis_valid = d.loc[~exclude_valid].reset_index(drop=True)

    derived = (["waist", "sbp", "dbp"] + COMPONENTS + ["mets_n", "mets", "mets_lp_tg", "mets_lp_tghdl"]
               + [f"mets_{k}" for k in DEFINITIONS if k != "main"])
    epi_cols = [c for c in epi.columns if c != "DIST_ID"]
    valid_rows = pd.DataFrame([
        {"항목": "민감도 표본(판정 불가자만 제외)", "세부": "인원", "값": len(analysis_valid)},
        {"항목": "민감도 표본(판정 불가자만 제외)", "세부": "대사증후군 유병률(%)",
         "값": round(float(analysis_valid["mets"].mean()) * 100, 1)},
    ])
    summary = pd.concat([summarize(analysis, len(d)), flow, valid_rows, flow_valid, special],
                        ignore_index=True)

    # 빌드별 저장(덮어쓰지 않음)
    build_id, result_dir = rr.new_run_dir(BUILD_RUNS)
    data_dir = BUILDS / build_id
    data_dir.mkdir(parents=True, exist_ok=False)
    data_path = data_dir / "preliminary_dataset.parquet"
    keep_cols = ["DIST_ID"] + epi_cols + derived + metabolite_cols
    analysis[keep_cols].to_parquet(data_path, index=False)
    valid_path = data_dir / "preliminary_dataset_valid.parquet"
    analysis_valid[keep_cols].to_parquet(valid_path, index=False)
    summary.to_csv(result_dir / "dataset_summary.csv", index=False, encoding="utf-8-sig")
    steps.to_csv(result_dir / "definition_steps.csv", index=False, encoding="utf-8-sig")

    data_sha = rr.sha256(data_path)
    info = {
        "build_id": build_id,
        "script": rr.file_record(Path(__file__)),
        "inputs": [rr.file_record(p) for p in (METAB, EPI1, EPI2)],
        "output": {"path": rr.rel(data_path), "sha256": data_sha,
                   "rows": len(analysis), "columns": len(keep_cols)},
        "output_valid": {"path": rr.rel(valid_path), "sha256": rr.sha256(valid_path),
                         "rows": len(analysis_valid)},
        "exclusion_main": "kim",
        "n_total": len(d),
        "n_excluded": int(exclude.sum()),
        "n_analysis": len(analysis),
        "mets_prevalence_pct": round(float(analysis["mets"].mean()) * 100, 1),
        "special_codes": SPECIAL_CODES,
        **rr.environment(),
    }
    rr.write_json(result_dir / "build_info.json", info)

    # 가장 최근 빌드를 고정 경로에 복사(다음 단계 스크립트가 읽음)
    shutil.copyfile(data_path, LATEST_DATA)
    shutil.copyfile(valid_path, PROCESSED / "preliminary_dataset_valid.parquet")
    rr.write_json(LATEST_INFO, {"build_id": build_id, "sha256": data_sha,
                                "source": rr.rel(data_path)})

    rr.append_log(BUILD_LOG, pd.DataFrame([{
        "build_id": build_id,
        "n_total": info["n_total"],
        "n_excluded": info["n_excluded"],
        "n_analysis": info["n_analysis"],
        "mets_prevalence_pct": info["mets_prevalence_pct"],
        "dataset_sha256": data_sha[:12],
        "script_sha256": info["script"]["sha256"][:12],
        "inputs_sha256": " ".join(f["sha256"][:12] for f in info["inputs"]),
    }]))

    with pd.option_context("display.max_rows", 100, "display.width", 200):
        print(summary.to_string(index=False))
        print("\n[정의 단계별 인원·유병률]")
        print(steps.to_string(index=False))
    print(f"\n빌드 ID: {build_id}")
    print(f"저장: {rr.rel(data_path)} ({len(analysis)}행), 최근 빌드 사본: {rr.rel(LATEST_DATA)}")
    print(f"저장: {rr.rel(result_dir)}/ , 기록 추가: {rr.rel(BUILD_LOG)}")


if __name__ == "__main__":
    main()
