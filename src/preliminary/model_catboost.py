"""모델 C: 대사체 CatBoost(그래디언트 부스팅) + 바깥 학습 fold 안의 조절값 선택.

방법은 docs/preliminary_plan.md "모델 C 자세히"를 따른다.
- 결측 대치는 모델 B와 같은 MetaboliteImputer를 바깥 학습 fold로 적합해 쓴다(출력은 log1p 척도, 표준화 안 함).
- 조절값: depth × l2_leaf_reg 조합마다 안쪽 5-fold에서, 안쪽 검증 그룹의 로그 손실이
  od_wait개 나무 동안 나아지지 않으면 멈추고 가장 좋았던 나무 수와 로그 손실을 기록한다.
  평균 로그 손실이 가장 작은 조합을 고르고, 나무 수는 그 조합의 안쪽 5개 값 평균으로 정한다.
- 고른 값으로 바깥 학습 fold 전체에 다시 학습한다. 바깥 검증 fold는 조절값·나무 수 선택에 쓰지 않는다.
"""
import numpy as np
import pandas as pd
from catboost import CatBoostClassifier, Pool
from joblib import Parallel, delayed
from scipy.stats import spearmanr
from sklearn.base import BaseEstimator, ClassifierMixin
from sklearn.model_selection import StratifiedKFold

from metabolite_preprocess import MetaboliteImputer

C_DEPTHS = [2, 3, 4, 6]  # 1차(4,6,8)에서 4가 대부분 골라져 아래로 넓힘(2026-12-04)
C_L2S = [1.0, 3.0, 10.0, 30.0]  # 1차에서 10이 자주 골라져 위로 넓힘
C_LEARNING_RATE = 0.03
C_MAX_TREES = 3000
C_OD_WAIT = 100
C_INNER_FOLDS = 5
C_THREADS_PER_FIT = 2   # 학습 하나가 쓰는 스레드 수(재현성을 위해 고정)
C_PARALLEL_FITS = 6     # 안쪽 학습을 동시에 몇 개 돌릴지(결과에는 영향 없음)


def _catboost(seed, lr, depth, l2, iterations, od=True):
    params = dict(loss_function="Logloss", learning_rate=lr, depth=depth, l2_leaf_reg=l2,
                  iterations=iterations, random_seed=seed, thread_count=C_THREADS_PER_FIT,
                  verbose=0, allow_writing_files=False)
    if od:
        params.update(od_type="Iter", od_wait=C_OD_WAIT, use_best_model=False)
    return CatBoostClassifier(**params)


def _inner_fit(Z, y, tr, va, seed, lr, depth, l2):
    """안쪽 학습 하나: 조기 멈춤으로 가장 좋았던 나무 수와 그때의 검증 로그 손실."""
    m = _catboost(seed, lr, depth, l2, C_MAX_TREES)
    m.fit(Z[tr], y[tr], eval_set=(Z[va], y[va]))
    return {"depth": depth, "l2_leaf_reg": l2,
            "best_trees": m.get_best_iteration() + 1,
            "logloss": m.get_best_score()["validation"]["Logloss"],
            "hit_max": m.tree_count_ >= C_MAX_TREES}


class CatBoostCV(BaseEstimator, ClassifierMixin):
    def __init__(self, metabolites, seed=1, learning_rate=C_LEARNING_RATE):
        self.metabolites = metabolites
        self.seed = seed
        self.learning_rate = learning_rate

    def fit(self, X: pd.DataFrame, y):
        y = np.asarray(y)
        self.imputer_ = MetaboliteImputer(self.metabolites).fit(X)
        Z = self.imputer_.transform(X)
        inner = list(StratifiedKFold(C_INNER_FOLDS, shuffle=True, random_state=self.seed).split(Z, y))
        jobs = [(k, tr, va, d, l2) for d in C_DEPTHS for l2 in C_L2S for k, (tr, va) in enumerate(inner, 1)]
        res = Parallel(n_jobs=C_PARALLEL_FITS)(
            delayed(_inner_fit)(Z, y, tr, va, self.seed, self.learning_rate, d, l2) for _, tr, va, d, l2 in jobs)
        for (k, *_), r in zip(jobs, res):
            r["inner_fold"] = k
        self.inner_results_ = pd.DataFrame(res)
        grid = (self.inner_results_.groupby(["depth", "l2_leaf_reg"])
                .agg(inner_log_loss=("logloss", "mean"), mean_best_trees=("best_trees", "mean"),
                     any_hit_max=("hit_max", "any")).reset_index())
        self.grid_ = grid
        best = grid.loc[grid["inner_log_loss"].idxmin()]
        self.depth_ = int(best["depth"])
        self.l2_leaf_reg_ = float(best["l2_leaf_reg"])
        self.n_trees_ = int(round(best["mean_best_trees"]))
        self.model_ = _catboost(self.seed, self.learning_rate, self.depth_, self.l2_leaf_reg_,
                                self.n_trees_, od=False)
        self.model_.set_params(thread_count=C_THREADS_PER_FIT * C_PARALLEL_FITS)
        self.model_.fit(Z, y)
        self.classes_ = np.array([0, 1])
        return self

    def predict_proba(self, X: pd.DataFrame):
        return self.model_.predict_proba(self.imputer_.transform(X))

    def importance(self, X: pd.DataFrame, y) -> pd.DataFrame:
        """바깥 검증 fold에서 계산한 대사체 중요도(집계만 반환).
        - lfc: LossFunctionChange(그 대사체를 못 쓰면 로그 손실이 얼마나 나빠지나)
        - shap_mean_abs: SHAP 값 절댓값 평균(점수를 얼마나 움직이나)
        - shap_direction: 대사체 값과 SHAP 값의 Spearman 상관(+면 값이 높을수록 위험 쪽으로 밀어 올림)
        """
        Z = self.imputer_.transform(X)
        pool = Pool(Z, np.asarray(y))
        lfc = self.model_.get_feature_importance(pool, type="LossFunctionChange")
        shap = self.model_.get_feature_importance(pool, type="ShapValues")[:, :-1]
        direction = []
        for j in range(Z.shape[1]):
            if np.ptp(shap[:, j]) == 0 or np.ptp(Z[:, j]) == 0:
                direction.append(np.nan)
            else:
                direction.append(spearmanr(Z[:, j], shap[:, j])[0])
        return pd.DataFrame({"metabolite": list(self.metabolites), "lfc": lfc,
                             "shap_mean_abs": np.abs(shap).mean(axis=0), "shap_direction": direction})


def describe_c(fitted: CatBoostCV, X_test: pd.DataFrame, y_test) -> dict:
    """바깥 fold 하나의 고른 조절값, 안쪽 점수, 중요도."""
    g = fitted.grid_
    chosen = g[(g["depth"] == fitted.depth_) & (g["l2_leaf_reg"] == fitted.l2_leaf_reg_)].iloc[0]
    return {
        "choice": {"depth": fitted.depth_, "l2_leaf_reg": fitted.l2_leaf_reg_, "n_trees": fitted.n_trees_,
                   "learning_rate": fitted.learning_rate,
                   "depth_at_edge": fitted.depth_ in (C_DEPTHS[0], C_DEPTHS[-1]),
                   "l2_at_edge": fitted.l2_leaf_reg_ in (C_L2S[0], C_L2S[-1]),
                   "chosen_hit_max_trees": bool(chosen["any_hit_max"]),
                   "any_hit_max_trees": bool(g["any_hit_max"].any()),
                   "inner_log_loss": float(chosen["inner_log_loss"])},
        "tables": {"inner_scores": fitted.inner_results_, "importance": fitted.importance(X_test, y_test)},
    }


def settings(learning_rate: float) -> dict:
    return {"depths": C_DEPTHS, "l2_leaf_regs": C_L2S, "learning_rate": learning_rate,
            "max_trees": C_MAX_TREES, "od_type": "Iter", "od_wait": C_OD_WAIT,
            "inner_folds": C_INNER_FOLDS, "selection": "안쪽 평균 로그 손실 최소, 나무 수는 안쪽 최적 나무 수 평균",
            "threads_per_inner_fit": C_THREADS_PER_FIT, "parallel_inner_fits": C_PARALLEL_FITS,
            "final_fit_threads": C_THREADS_PER_FIT * C_PARALLEL_FITS,
            "importance": "바깥 검증 fold에서 LossFunctionChange, SHAP(집계만 저장)"}
