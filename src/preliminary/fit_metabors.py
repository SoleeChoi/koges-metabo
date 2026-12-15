"""예비 분석 모델 적합과 교차검증.

구현된 모델
  - A      : 나이 + 성별 로지스틱 회귀(기준선)
  - B      : 대사체 135개 elastic net 로지스틱 회귀(주 MetaboRS, H1 포함)
  - B_noH1 : 위와 같고 H1(헥소스)만 뺀 134개(공복혈당과 정보가 겹치는지 보기 위한 버전)
  - C      : 대사체 135개 CatBoost(비선형 비교 모델, model_catboost.py)
  - C_noH1 : 위와 같고 H1만 뺀 134개
D는 이 틀에 이어 붙인다. 방법은 docs/preliminary_plan.md("모델 A·B·C 자세히")를 따른다.

검증
  - 층화 5-fold 교차검증을 시드 5개(1~5)로 반복한다(바깥 학습 25회).
  - 한 반복에서 모은 out-of-fold 예측값(분석 대상 전원)으로 AUC 1개를 계산하고, 반복별 AUC 5개의 평균과 표준편차를 보고한다.
  - 모델 B의 조절값(C, l1_ratio)은 바깥 학습 fold 안의 안쪽 5-fold 교차검증에서 로그 손실로 고른다.
    대사체 전처리(log1p, 결측 대치, 표준화)는 바깥 학습 fold로 적합한 뒤 안쪽 교차검증에 같이 쓴다.
    전처리는 정답(대사증후군)을 쓰지 않고, 바깥 검증 fold는 조절값 선택과 전처리 어디에도 쓰이지 않는다.

실행: python src/preliminary/fit_metabors.py (프로젝트 루트에서, build_dataset.py 다음). 전체 약 20분 걸린다.
  --models A B : 지정한 모델만 실행(공백 구분, 여러 개). 생략하면 전체. 모델 A는 몇 초, B·C 계열은 각 10분 이상.
  모델 A가 빠지면 model_A_odds_ratios.csv, B 계열이 없으면 model_B_*.csv, C 계열이 없으면 model_C_*.csv를 만들지 않는다.
  --seeds 1      : 반복 시드 지정(기본 1 2 3 4 5). 점검용 짧은 실행에 쓴다.
  --catboost-lr  : 모델 C 학습률(기본 0.03). 0.01과의 비교 점검용.
입력: data/processed/preliminary_dataset.parquet (가장 최근 빌드 사본, 빌드 ID는 같은 폴더의 .json)
산출물(results/는 git 제외). 실행할 때마다 실행 ID(실행 시각 YYYYMMDD-HHMMSS) 폴더에 새로 쌓는다.
  results/preliminary/fit_runs/<실행ID>/
    - oof_predictions.parquet      : 개인 단위 out-of-fold 예측 확률
    - auc_by_repeat.csv            : 모델·반복(시드)별 AUC
    - auc_summary.csv              : 모델별 AUC 평균±표준편차
    - model_A_odds_ratios.csv      : 전체 자료로 적합한 모델 A의 오즈비(해석용)
    - model_B_choices.csv          : 바깥 fold별로 고른 C, l1_ratio, 0이 아닌 대사체 수, 반복 횟수
    - model_B_coefficients.csv     : 바깥 fold별 대사체 점수(표준화 척도)
    - model_B_selection.csv        : 대사체별 선택 빈도(25회 중 점수가 0이 아닌 횟수)와 점수 방향
    - model_B_inner_scores.csv     : 조절값 조합별 안쪽 교차검증 로그 손실(후보 범위 점검용)
    - model_C_choices.csv          : 바깥 fold별로 고른 depth, l2_leaf_reg, 나무 수, 범위 끝·최대 나무 수 도달 여부
    - model_C_inner_scores.csv     : 바깥 fold별 조합×안쪽 fold의 최적 나무 수와 안쪽 검증 로그 손실
    - model_C_importance.csv       : 바깥 fold별 대사체 중요도(LossFunctionChange, SHAP 절댓값 평균·방향), 바깥 검증 fold에서 계산
    - model_C_importance_summary.csv: 대사체별 25회 집계(평균 중요도, 상위 10위 안에 든 횟수, 방향)
    - fit_info.json                : 빌드 ID, 시드, fold 수, 조절값 후보, 입력·스크립트 지문, 패키지 버전
  results/preliminary/fit_log.csv  : 모든 실행의 모델별 한 줄 요약이 누적됨

시드는 실행 ID와 별개로 기본 1~5에 고정한다. 시드를 실행마다 바꾸면 fold 나눔이 달라져 실행 사이 결과를 비교할 수 없다.
주의: 개인별 값은 화면에 출력하지 않는다.
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from sklearn.linear_model import LogisticRegression, LogisticRegressionCV
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

import model_catboost as mc
import run_record as rr
from metabolite_preprocess import SERUM_CREATININE, MetaboliteImputer

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "processed" / "preliminary_dataset.parquet"
DATA_INFO = ROOT / "data" / "processed" / "preliminary_dataset.json"
RESULTS = ROOT / "results" / "preliminary"
FIT_RUNS = RESULTS / "fit_runs"
FIT_LOG = RESULTS / "fit_log.csv"

DEFAULT_SEEDS = [1, 2, 3, 4, 5]  # 반복별 fold 나눔 시드(고정). 반복 번호와 같게 둔다
N_FOLDS = 5
OUTCOME = "mets"

# 모델 B 조절값 후보(docs/preliminary_plan.md "조절값 후보와 그 이유")
B_CS = np.logspace(-3, 2, 20)
B_L1_RATIOS = [0.1, 0.3, 0.5, 0.7, 0.9]
B_INNER_FOLDS = 5
B_MAX_ITER = 5000


# ---------- 입력 변수 ----------
def basic_features(d: pd.DataFrame) -> pd.DataFrame:
    """나이(세)와 여자 여부(AS3_SEX: 1=남자, 2=여자)."""
    return pd.DataFrame({"age": d["AS3_AGE"].astype(float),
                         "female": (d["AS3_SEX"] == 2).astype(float)}, index=d.index)


def metabolite_columns(d: pd.DataFrame) -> list[str]:
    cols = list(d.columns[-135:])  # build_dataset.py가 대사체 135개를 맨 뒤에 둔다
    assert "H1" in cols and "Creatinine" in cols and "DIST_ID" not in cols
    return cols


# ---------- 모델 ----------
def model_a(seed: int):
    """모델 A: 나이 + 성별 로지스틱 회귀(벌점 없음). 표준화는 학습 fold 안에서 적합된다."""
    # C=np.inf는 벌점 없음(sklearn 1.8부터 penalty=None 대신 권장되는 표기)
    return make_pipeline(StandardScaler(), LogisticRegression(C=np.inf, max_iter=1000))


def model_b_factory(metabolites: list[str]):
    def build(seed: int):
        inner = StratifiedKFold(B_INNER_FOLDS, shuffle=True, random_state=seed)
        return make_pipeline(
            MetaboliteImputer(metabolites),
            StandardScaler(),
            LogisticRegressionCV(Cs=B_CS, l1_ratios=B_L1_RATIOS, solver="saga", cv=inner,
                                 scoring="neg_log_loss", max_iter=B_MAX_ITER, n_jobs=-1,
                                 random_state=seed, use_legacy_attributes=False),
        )
    return build


def describe_b(fitted, metabolites: list[str], X_test=None, y_test=None) -> dict:
    """바깥 fold 하나에서 고른 조절값, 대사체 점수, 안쪽 점수."""
    clf = fitted[-1]
    # scores_: (안쪽 fold, l1_ratio, C) 순서의 음의 로그 손실. 고른 값과 맞는지 확인한다
    mean_scores = clf.scores_.mean(axis=0)
    i, j = np.unravel_index(np.argmax(mean_scores), mean_scores.shape)
    assert np.isclose(clf.l1_ratio_, B_L1_RATIOS[i]) and np.isclose(clf.C_, B_CS[j]), "scores_ 축 해석 오류"
    coef = clf.coef_.ravel()
    return {
        "choice": {"C": float(clf.C_), "l1_ratio": float(clf.l1_ratio_),
                   "C_at_edge": bool(j in (0, len(B_CS) - 1)),
                   "l1_at_edge": bool(i in (0, len(B_L1_RATIOS) - 1)),
                   "n_nonzero": int((coef != 0).sum()), "n_features": len(coef),
                   "max_n_iter": int(np.max(clf.n_iter_)),
                   "hit_max_iter": bool(np.max(clf.n_iter_) >= B_MAX_ITER)},
        "tables": {
            "coefficients": pd.DataFrame({"metabolite": metabolites, "coef": coef}),
            "inner_scores": pd.DataFrame([{"l1_ratio": B_L1_RATIOS[a], "C": B_CS[b], "inner_log_loss": -mean_scores[a, b]}
                                          for a in range(len(B_L1_RATIOS)) for b in range(len(B_CS))]),
        },
    }


def make_models(d: pd.DataFrame, catboost_lr: float = mc.C_LEARNING_RATE) -> dict:
    mets = metabolite_columns(d)
    mets_noh1 = [m for m in mets if m != "H1"]

    def with_serum(cols):
        return lambda df: df[cols + [SERUM_CREATININE]]  # 혈청 크레아티닌은 대치에만 쓰임

    return {
        "A": {"family": "A", "features": basic_features, "build": model_a, "describe": None},
        "B": {"family": "B", "features": with_serum(mets), "build": model_b_factory(mets),
              "describe": lambda f, X, y: describe_b(f, mets)},
        "B_noH1": {"family": "B", "features": with_serum(mets_noh1), "build": model_b_factory(mets_noh1),
                   "describe": lambda f, X, y: describe_b(f, mets_noh1)},
        "C": {"family": "C", "features": with_serum(mets),
              "build": lambda seed: mc.CatBoostCV(mets, seed=seed, learning_rate=catboost_lr),
              "describe": mc.describe_c},
        "C_noH1": {"family": "C", "features": with_serum(mets_noh1),
                   "build": lambda seed: mc.CatBoostCV(mets_noh1, seed=seed, learning_rate=catboost_lr),
                   "describe": mc.describe_c},
    }


# ---------- 교차검증 ----------
def cross_validate(d: pd.DataFrame, models: dict, seeds: list[int]) -> dict:
    y = d[OUTCOME].astype(int).to_numpy()
    preds, aucs = [], []
    choices, tables = {}, {}  # 계열별 조절값 선택 / (계열, 표 이름)별 표
    for seed in seeds:
        folds = list(StratifiedKFold(N_FOLDS, shuffle=True, random_state=seed).split(d, y))
        for name, spec in models.items():
            X = spec["features"](d)
            oof = np.full(len(d), np.nan)
            t0 = time.time()
            for k, (train, test) in enumerate(folds, start=1):
                fitted = spec["build"](seed).fit(X.iloc[train], y[train])
                oof[test] = fitted.predict_proba(X.iloc[test])[:, 1]
                if spec["describe"]:
                    info = spec["describe"](fitted, X.iloc[test], y[test])
                    key = {"model": name, "seed": seed, "fold": k}
                    fam = spec["family"]
                    choices.setdefault(fam, []).append({**key, **info["choice"]})
                    for tname, tdf in info["tables"].items():
                        tables.setdefault((fam, tname), []).append(tdf.assign(**key))
            assert not np.isnan(oof).any(), "예측값을 받지 못한 사람이 있음"
            auc = roc_auc_score(y, oof)
            aucs.append({"model": name, "seed": seed, "n": len(d), "n_mets": int(y.sum()), "auc": auc})
            preds.append(pd.DataFrame({"DIST_ID": d["DIST_ID"], "model": name, "seed": seed, "prob": oof}))
            print(f"  시드 {seed} 모델 {name}: AUC {auc:.4f} ({time.time() - t0:.0f}초)", flush=True)

    return {"preds": pd.concat(preds, ignore_index=True), "aucs": pd.DataFrame(aucs),
            "choices": {f: pd.DataFrame(v) for f, v in choices.items()},
            "tables": {k: pd.concat(v, ignore_index=True) for k, v in tables.items()}}


def summarize_auc(aucs: pd.DataFrame, seeds: list[int]) -> pd.DataFrame:
    s = aucs.groupby("model", sort=False)["auc"].agg(["mean", "std", "min", "max", "count"]).reset_index()
    s = s.rename(columns={"count": "n_repeats"})
    s["n_folds"] = N_FOLDS
    s["seeds"] = " ".join(map(str, seeds))
    return s


def selection_table(coefs: pd.DataFrame) -> pd.DataFrame:
    """대사체별 선택 빈도와 점수 방향(모델·대사체 단위 집계)."""
    g = coefs.groupby(["model", "metabolite"])["coef"]
    t = pd.DataFrame({
        "n_fits": g.size(),
        "n_selected": g.apply(lambda c: int((c != 0).sum())),
        "n_positive": g.apply(lambda c: int((c > 0).sum())),
        "n_negative": g.apply(lambda c: int((c < 0).sum())),
        "mean_coef": g.mean(),
    }).reset_index()
    t["selection_rate"] = t["n_selected"] / t["n_fits"]
    t["abs_mean_coef"] = t["mean_coef"].abs()
    t = t.sort_values(["model", "selection_rate", "abs_mean_coef"], ascending=[True, False, False])
    return t.drop(columns="abs_mean_coef")


def importance_summary(imp: pd.DataFrame) -> pd.DataFrame:
    """모델 C 대사체 중요도의 25회(바깥 fold × 시드) 집계. 순위는 fold마다 SHAP 절댓값 평균 기준."""
    imp = imp.copy()
    imp["rank"] = imp.groupby(["model", "seed", "fold"])["shap_mean_abs"].rank(ascending=False, method="first")
    g = imp.groupby(["model", "metabolite"])
    t = pd.DataFrame({
        "n_fits": g.size(),
        "mean_shap_abs": g["shap_mean_abs"].mean(),
        "mean_lfc": g["lfc"].mean(),
        "mean_rank": g["rank"].mean(),
        "n_top10": g["rank"].apply(lambda r: int((r <= 10).sum())),
        "mean_direction": g["shap_direction"].mean(),
        "n_positive_direction": g["shap_direction"].apply(lambda s: int((s > 0).sum())),
    }).reset_index()
    return t.sort_values(["model", "mean_shap_abs"], ascending=[True, False])


def model_a_odds_ratios(d: pd.DataFrame) -> pd.DataFrame:
    """해석용: 전체 분석 대상으로 적합한 모델 A의 오즈비. 성능 평가에는 쓰지 않는다."""
    X = sm.add_constant(basic_features(d))
    fit = sm.Logit(d[OUTCOME].astype(int), X).fit(disp=0)
    ci = fit.conf_int()
    out = pd.DataFrame({"term": ["나이(1세 증가)", "여자(남자 대비)"],
                        "odds_ratio": np.exp(fit.params[["age", "female"]]).to_numpy(),
                        "ci_low": np.exp(ci.loc[["age", "female"], 0]).to_numpy(),
                        "ci_high": np.exp(ci.loc[["age", "female"], 1]).to_numpy(),
                        "p_value": fit.pvalues[["age", "female"]].to_numpy()})
    out["n"] = len(d)
    return out


def fit_info(run_id: str, build_id: str, d: pd.DataFrame, models: dict, available: list[str],
             seeds: list[int], catboost_lr: float) -> dict:
    """같은 결과를 다시 만들 때 필요한 정보. 개인 값은 넣지 않는다."""
    return {
        "run_id": run_id,
        "build_id": build_id,
        "script": rr.file_record(Path(__file__)),
        "helpers": [rr.file_record(Path(__file__).with_name(n))
                    for n in ("metabolite_preprocess.py", "model_catboost.py", "run_record.py")],
        "data": rr.file_record(DATA),
        "n": len(d),
        "n_mets": int(d[OUTCOME].sum()),
        "models_run": list(models),       # 이번 실행에서 돌린 모델
        "models_available": available,    # 스크립트에 구현된 전체 모델
        "seeds": seeds,
        "n_folds": N_FOLDS,
        "model_B": {"Cs": B_CS.tolist(), "l1_ratios": B_L1_RATIOS, "inner_folds": B_INNER_FOLDS,
                    "scoring": "neg_log_loss", "solver": "saga", "max_iter": B_MAX_ITER},
        "model_C": mc.settings(catboost_lr),
        **rr.environment(),
    }


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="예비 분석 모델 적합과 교차검증")
    p.add_argument("--models", nargs="+", metavar="모델",
                   help="실행할 모델 이름(공백 구분). 생략하면 구현된 모델 전체. 예: --models A B")
    p.add_argument("--seeds", nargs="+", type=int, default=DEFAULT_SEEDS, metavar="시드",
                   help="반복 시드(기본 1 2 3 4 5). 예: --seeds 1")
    p.add_argument("--catboost-lr", type=float, default=mc.C_LEARNING_RATE, metavar="학습률",
                   help=f"모델 C 학습률(기본 {mc.C_LEARNING_RATE})")
    return p.parse_args()


def select_models(all_models: dict, names: list[str] | None) -> dict:
    """요청한 모델만 남긴다. 모르는 이름이면 학습 전에 멈춘다. 순서는 구현 순서를 따른다."""
    if not names:
        return all_models
    unknown = [n for n in names if n not in all_models]
    if unknown:
        sys.exit(f"알 수 없는 모델: {', '.join(unknown)}. 사용 가능한 모델: {', '.join(all_models)}")
    return {k: v for k, v in all_models.items() if k in names}


def main() -> None:
    args = parse_args()
    d = pd.read_parquet(DATA)
    data_info = rr.read_json(DATA_INFO)
    assert rr.sha256(DATA) == data_info["sha256"], "데이터 사본이 기록된 빌드와 다름. build_dataset.py를 다시 실행할 것"
    build_id = data_info["build_id"]
    assert d[OUTCOME].notna().all() and d["AS3_AGE"].notna().all() and d["AS3_SEX"].notna().all()

    all_models = make_models(d, args.catboost_lr)
    models = select_models(all_models, args.models)
    seeds = list(args.seeds)
    families = {spec["family"] for spec in models.values()}
    has_a, has_b, has_c = "A" in models, "B" in families, "C" in families
    print(f"실행할 모델: {', '.join(models)} / 시드: {seeds}"
          + (f" / CatBoost 학습률: {args.catboost_lr}" if has_c else ""), flush=True)
    out = cross_validate(d, models, seeds)
    summary = summarize_auc(out["aucs"], seeds)
    ors = model_a_odds_ratios(d) if has_a else None
    selection = selection_table(out["tables"][("B", "coefficients")]) if has_b else None
    imp_summary = importance_summary(out["tables"][("C", "importance")]) if has_c else None

    run_id, run_dir = rr.new_run_dir(FIT_RUNS)
    out["preds"].to_parquet(run_dir / "oof_predictions.parquet", index=False)

    def csv(df, name):
        df.to_csv(run_dir / name, index=False, encoding="utf-8-sig")

    csv(out["aucs"], "auc_by_repeat.csv")
    csv(summary, "auc_summary.csv")
    if has_a:
        csv(ors, "model_A_odds_ratios.csv")
    for fam in sorted(out["choices"]):
        csv(out["choices"][fam], f"model_{fam}_choices.csv")
    for (fam, tname), tdf in out["tables"].items():
        csv(tdf, f"model_{fam}_{tname}.csv")
    if has_b:
        csv(selection, "model_B_selection.csv")
    if has_c:
        csv(imp_summary, "model_C_importance_summary.csv")
    info = fit_info(run_id, build_id, d, models, list(all_models), seeds, args.catboost_lr)
    rr.write_json(run_dir / "fit_info.json", info)

    # 실행 기록 누적: 실행 ID별 모델 한 줄씩
    log = summary[["model", "mean", "std", "n_repeats", "n_folds", "seeds"]].copy()
    log.insert(0, "build_id", build_id)
    log.insert(0, "run_id", run_id)
    log["n"] = info["n"]
    log["data_sha256"] = info["data"]["sha256"][:12]
    log["script_sha256"] = info["script"]["sha256"][:12]
    rr.append_log(FIT_LOG, log)

    with pd.option_context("display.width", 200, "display.float_format", "{:.4f}".format):
        print("\n[AUC 요약]\n", summary.to_string(index=False))
        if has_a:
            print("\n[모델 A 오즈비, 전체 자료 적합(해석용)]\n", ors.to_string(index=False))
        if has_b:
            ch = out["choices"]["B"]
            print("\n[모델 B 조절값 선택 요약]")
            print(ch.groupby("model").agg(C_median=("C", "median"), C_min=("C", "min"), C_max=("C", "max"),
                                          C_edge=("C_at_edge", "sum"), l1_edge=("l1_at_edge", "sum"),
                                          nonzero_median=("n_nonzero", "median"),
                                          hit_max_iter=("hit_max_iter", "sum")).to_string())
            print(ch.groupby(["model", "l1_ratio"]).size().rename("횟수").to_string())
        if has_c:
            ch = out["choices"]["C"]
            print("\n[모델 C 조절값 선택 요약]")
            print(ch.groupby("model").agg(trees_median=("n_trees", "median"), trees_min=("n_trees", "min"),
                                          trees_max=("n_trees", "max"), depth_edge=("depth_at_edge", "sum"),
                                          l2_edge=("l2_at_edge", "sum"),
                                          chosen_hit_max=("chosen_hit_max_trees", "sum"),
                                          any_hit_max=("any_hit_max_trees", "sum")).to_string())
            print(ch.groupby(["model", "depth", "l2_leaf_reg"]).size().rename("횟수").to_string())
            print("\n[모델 C 중요도 상위 10(SHAP 절댓값 평균, 25회 평균)]")
            for m, g in imp_summary.groupby("model"):
                print(m)
                print(g.head(10)[["metabolite", "mean_shap_abs", "n_top10", "mean_direction"]].to_string(index=False))
    print(f"\n실행 ID: {run_id} (빌드 ID: {build_id})")
    print(f"저장: {rr.rel(run_dir)}/ , 기록 추가: {rr.rel(FIT_LOG)}")


if __name__ == "__main__":
    main()
