"""예비 분석(preliminary MetaboRS)용 데이터 만들기.

대사체 파일의 2,580명으로 3기 역학 탭 4개를 걸러 합치고, 대사증후군을 판정한 뒤
판정할 수 없는 사람을 사유별로 제외한다. 규칙은 docs/variables.md를 따른다.

실행: python src/preliminary/build_dataset.py (프로젝트 루트에서)
산출물. 실행할 때마다 빌드 ID(실행 시각 YYYYMMDD-HHMMSS)로 새로 쌓고 덮어쓰지 않는다.
  - data/processed/preliminary_builds/<빌드ID>/preliminary_dataset.parquet : 개인 단위 분석 데이터(git 제외)
  - data/processed/preliminary_dataset.parquet : 가장 최근 빌드의 사본. fit_metabors.py가 읽는다
  - data/processed/preliminary_dataset.json    : 위 사본이 어느 빌드인지(빌드 ID, 지문)
  - results/preliminary/build_runs/<빌드ID>/dataset_summary.csv : 집계 요약(개인 값 없음)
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
    (EPI1, "AS3_07_TREAT"): ["AS3_TREATYN", "AS3_TRTHT", "AS3_TRTDM", "AS3_TRTLP"],
    (EPI2, "AS3_20_BIOCHEM"): ["AS3_GLU0", "AS3_TG", "AS3_HDL", "AS3_CREATININE"],
    (EPI2, "AS3_21_ANTHRO"): [
        "AS3_WAIST1", "AS3_WAIST2", "AS3_WAIST3",
        "AS3_BPSIT2S", "AS3_BPSIT2D", "AS3_BPSIT3S", "AS3_BPSIT3D",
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


def judge_mets(d: pd.DataFrame) -> pd.DataFrame:
    """대사증후군 구성요소와 판정. 판정할 수 없는 구성요소는 NaN으로 둔다."""
    d = d.copy()  # 대사체 135열을 합친 뒤라 열 추가 시 단편화 경고가 나지 않도록 복사
    male = d["AS3_SEX"] == 1

    d["waist"] = d[["AS3_WAIST1", "AS3_WAIST2", "AS3_WAIST3"]].mean(axis=1, skipna=False)
    # 혈압: sys.이 높은 팔의 2·3회 평균(1회는 팔 선택용 측정이라 제외, docs/variables.md 4절)
    d["sbp"] = d[["AS3_BPSIT2S", "AS3_BPSIT3S"]].mean(axis=1, skipna=False)
    d["dbp"] = d[["AS3_BPSIT2D", "AS3_BPSIT3D"]].mean(axis=1, skipna=False)

    def component(met_by_value, value_known, treated=None, treat_known=None):
        """측정값 기준 또는 치료 중이면 1. 둘 다로 판정할 수 없으면 NaN."""
        out = pd.Series(np.nan, index=d.index)
        out[value_known & ~met_by_value] = 0.0
        out[value_known & met_by_value] = 1.0
        if treated is not None:
            # 치료 응답이 없으면 측정값이 정상이어도 '약으로 낮아진 것'인지 알 수 없다
            out[out.eq(0) & ~treat_known] = np.nan
            out[treated] = 1.0
        return out

    d["mets_waist"] = component(
        (male & (d["waist"] >= 90)) | (~male & (d["waist"] >= 85)), d["waist"].notna())
    d["mets_bp"] = component(
        (d["sbp"] >= 130) | (d["dbp"] >= 85), d["sbp"].notna() & d["dbp"].notna(),
        d["AS3_TRTHT"] == 2, d["AS3_TRTHT"].notna())
    # 당뇨 치료 중이면 공복혈당이 결측이어도 혈당 구성요소 충족(docs/variables.md 3절)
    d["mets_glucose"] = component(
        d["AS3_GLU0"] >= 100, d["AS3_GLU0"].notna(),
        d["AS3_TRTDM"] == 2, d["AS3_TRTDM"].notna())
    d["mets_tg"] = component(d["AS3_TG"] >= 150, d["AS3_TG"].notna())
    d["mets_hdl"] = component(
        (male & (d["AS3_HDL"] < 40)) | (~male & (d["AS3_HDL"] < 50)), d["AS3_HDL"].notna())

    d["mets_n"] = d[COMPONENTS].sum(axis=1, min_count=len(COMPONENTS))
    d["mets"] = (d["mets_n"] >= 3).astype(float).where(d["mets_n"].notna())

    # 민감도 분석용: 고지혈증 치료(AS3_TRTLP=2)를 지질 구성요소 충족으로 보는 두 가지 버전.
    # 어느 버전을 쓸지는 아직 정하지 않았다(교수님 확인 필요).
    lp = d["AS3_TRTLP"] == 2
    tg_lp = d["mets_tg"].where(~lp, 1.0)
    hdl_lp = d["mets_hdl"].where(~lp, 1.0)
    base = d[["mets_waist", "mets_bp", "mets_glucose"]]
    for name, extra in [("mets_lp_tg", [tg_lp, d["mets_hdl"]]),
                        ("mets_lp_tghdl", [tg_lp, hdl_lp])]:
        n = pd.concat([base] + extra, axis=1).sum(axis=1, min_count=len(COMPONENTS))
        d[name] = (n >= 3).astype(float).where(n.notna())
    return d


def exclusion_flow(d: pd.DataFrame) -> tuple[pd.Series, pd.DataFrame]:
    """제외 사유별 인원. 사유는 겹칠 수 있다(docs/variables.md 3절 표의 ①~④)."""
    reasons = {
        "①공복혈당 결측이면서 당뇨 치료 아님": d["AS3_GLU0"].isna() & (d["AS3_TRTDM"] == 1),
        "②허리둘레 결측": d["waist"].isna(),
        "③중성지방 결측": d["AS3_TG"].isna(),
        # 치료 응답 결측자는 측정값으로 판정되는 경우가 있어도 보수적으로 모두 제외한다
        "④치료 여부 응답 결측": d[TREAT_VARS].isna().any(axis=1),
        "기타: 혈압·HDL·성별 결측": d[["sbp", "dbp", "AS3_HDL", "AS3_SEX"]].isna().any(axis=1),
    }
    flags = pd.DataFrame(reasons)
    exclude = flags.any(axis=1)
    # 제외하지 않은 사람은 모든 구성요소가 판정돼 있어야 한다
    assert d.loc[~exclude, "mets"].notna().all(), "제외 규칙 밖에서 판정 불가자가 남음"
    rows = [{"항목": "제외 사유", "세부": k, "값": int(v.sum())} for k, v in flags.items()]
    rows.append({"항목": "제외 사유", "세부": "①과 ② 겹침",
                 "값": int((flags.iloc[:, 0] & flags.iloc[:, 1]).sum())})
    rows.append({"항목": "제외 사유", "세부": "최종 제외(합집합)", "값": int(exclude.sum())})
    return exclude, pd.DataFrame(rows)


def summarize(d: pd.DataFrame, n_total: int) -> pd.DataFrame:
    rows = [{"항목": "인원", "세부": "대사체 측정 대상자", "값": n_total},
            {"항목": "인원", "세부": "분석 대상", "값": len(d)}]
    pct = lambda s: round(float(s.mean()) * 100, 1)
    rows += [
        {"항목": "대사증후군 유병률(%)", "세부": "주 정의(고지혈증 치료 미포함)", "값": pct(d["mets"])},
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
        {"항목": "치료로 충족", "세부": "공복혈당 결측이지만 당뇨 치료 중(혈당 충족)",
         "값": int((d["AS3_GLU0"].isna() & (d["AS3_TRTDM"] == 2)).sum())},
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

    d = judge_mets(met.merge(epi, on="DIST_ID", validate="1:1"))
    exclude, flow = exclusion_flow(d)
    analysis = d.loc[~exclude].reset_index(drop=True)

    derived = ["waist", "sbp", "dbp"] + COMPONENTS + ["mets_n", "mets", "mets_lp_tg", "mets_lp_tghdl"]
    epi_cols = [c for c in epi.columns if c != "DIST_ID"]
    summary = pd.concat([summarize(analysis, len(d)), flow, special], ignore_index=True)

    # 빌드별 저장(덮어쓰지 않음)
    build_id, result_dir = rr.new_run_dir(BUILD_RUNS)
    data_dir = BUILDS / build_id
    data_dir.mkdir(parents=True, exist_ok=False)
    data_path = data_dir / "preliminary_dataset.parquet"
    analysis[["DIST_ID"] + epi_cols + derived + metabolite_cols].to_parquet(data_path, index=False)
    summary.to_csv(result_dir / "dataset_summary.csv", index=False, encoding="utf-8-sig")

    data_sha = rr.sha256(data_path)
    info = {
        "build_id": build_id,
        "script": rr.file_record(Path(__file__)),
        "inputs": [rr.file_record(p) for p in (METAB, EPI1, EPI2)],
        "output": {"path": rr.rel(data_path), "sha256": data_sha,
                   "rows": len(analysis), "columns": len(epi_cols + derived + metabolite_cols) + 1},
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
    print(f"\n빌드 ID: {build_id}")
    print(f"저장: {rr.rel(data_path)} ({len(analysis)}행), 최근 빌드 사본: {rr.rel(LATEST_DATA)}")
    print(f"저장: {rr.rel(result_dir)}/ , 기록 추가: {rr.rel(BUILD_LOG)}")


if __name__ == "__main__":
    main()
