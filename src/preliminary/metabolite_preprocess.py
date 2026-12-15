"""대사체 전처리: log1p 변환과 결측 대치(docs/variables.md 5-4·5-5절, docs/preliminary_plan.md).

학습 fold로만 적합(fit)하고, 검증 fold에는 학습 fold에서 만든 규칙을 그대로 적용(transform)한다.
- Creatinine 결측: 학습 fold에서 "log(혈청 AS3_CREATININE) → log1p(대사체 Creatinine)" 선형회귀를 만들어 예측
- Spermine 결측: 학습 fold에서 "다른 대사체(log1p, 표준화) → log1p(Spermine)" ridge 회귀를 만들어 예측
- 그 밖의 결측: 학습 fold의 중앙값(log1p 척도)
출력은 log1p 척도의 대사체 행렬(numpy)이고, 혈청 크레아티닌 열은 대치에만 쓰고 출력하지 않는다.
"""
import numpy as np
import pandas as pd
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.linear_model import LinearRegression, RidgeCV
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

SERUM_CREATININE = "AS3_CREATININE"


class MetaboliteImputer(BaseEstimator, TransformerMixin):
    def __init__(self, metabolites, ridge_alphas=tuple(np.logspace(-2, 3, 20))):
        self.metabolites = metabolites
        self.ridge_alphas = ridge_alphas

    # 내부 단계: fit과 transform이 같은 순서로 채우도록 한곳에 둔다
    def _fill_creatinine(self, L, serum):
        if self.crea_model_ is None:
            return L
        miss = L["Creatinine"].isna() & serum.notna()
        if miss.any():
            L.loc[miss, "Creatinine"] = self.crea_model_.predict(np.log(serum[miss]).to_frame())
        return L

    def _fill_median(self, L, skip=()):
        cols = [c for c in L.columns if c not in skip]
        L[cols] = L[cols].fillna(self.medians_[cols])
        return L

    def fit(self, X: pd.DataFrame, y=None):
        L = np.log1p(X[list(self.metabolites)].astype(float))
        serum = X[SERUM_CREATININE].astype(float)
        self.medians_ = L.median()

        self.crea_model_ = None
        if "Creatinine" in L.columns:
            both = L["Creatinine"].notna() & serum.notna()
            self.crea_model_ = LinearRegression().fit(np.log(serum[both]).to_frame(), L.loc[both, "Creatinine"])
            self.crea_r2_ = self.crea_model_.score(np.log(serum[both]).to_frame(), L.loc[both, "Creatinine"])

        self.sperm_model_ = None
        if "Spermine" in L.columns:
            filled = self._fill_median(self._fill_creatinine(L.copy(), serum), skip=("Spermine",))
            predictors = [c for c in L.columns if c != "Spermine"]
            obs = filled["Spermine"].notna()
            self.sperm_predictors_ = predictors
            self.sperm_model_ = make_pipeline(StandardScaler(), RidgeCV(alphas=self.ridge_alphas)).fit(
                filled.loc[obs, predictors], filled.loc[obs, "Spermine"])
        return self

    def transform(self, X: pd.DataFrame):
        L = np.log1p(X[list(self.metabolites)].astype(float))
        serum = X[SERUM_CREATININE].astype(float)
        L = self._fill_creatinine(L, serum)
        L = self._fill_median(L, skip=("Spermine",))
        if self.sperm_model_ is not None:
            miss = L["Spermine"].isna()
            if miss.any():
                L.loc[miss, "Spermine"] = self.sperm_model_.predict(L.loc[miss, self.sperm_predictors_])
        L = self._fill_median(L)  # 남은 결측(혈청 값까지 없는 경우 등)은 중앙값
        assert not L.isna().any().any(), "대치 후에도 결측이 남음"
        return L.to_numpy()
