# 예비 분석 모델에 쓰는 방법의 표준 출처

작성일: 2026-12-03

확인 방법: 각 출처를 Crossref API(`https://api.crossref.org/works/<DOI>`)의 서지 메타데이터, 출판사·학회 원문 페이지(NeurIPS proceedings, JMLR), arXiv API, scikit-learn 공식 문서, 도서관 목록 검색 결과로 대조했다. PDF는 내려받지 않았다.

| 방법 | 이 프로젝트에서의 쓰임 | 출처(저자, 제목, 학술지, 연도;권:쪽) | DOI | 확인한 곳(URL) | 상태 |
|---|---|---|---|---|---|
| 로지스틱 회귀 | 모델 A·D | Hosmer DW Jr, Lemeshow S, Sturdivant RX. *Applied Logistic Regression*, 3rd ed. Hoboken, NJ: Wiley; 2013. (Wiley Series in Probability and Statistics) | 10.1002/9781118548387 | https://api.crossref.org/works/10.1002/9781118548387 | 수정함(3판 저자에 Sturdivant 추가, 판·연도 명시) |
| Elastic net | 모델 B(주 MetaboRS) | Zou H, Hastie T. Regularization and variable selection via the elastic net. *J R Stat Soc Series B Stat Methodol*. 2005;67(2):301–320. | 10.1111/j.1467-9868.2005.00503.x | https://api.crossref.org/works/10.1111/j.1467-9868.2005.00503.x | 확인 |
| 의사결정나무(CART) | 배경 설명용 | Breiman L, Friedman JH, Olshen RA, Stone CJ. *Classification and Regression Trees*. Belmont, CA: Wadsworth; 1984. (ISBN 0-534-98053-8) | 원판(1984)은 DOI 없음. 재간행본(Routledge/CRC, 2017): 10.1201/9781315139470 | https://api.crossref.org/works/10.1201/9781315139470 ; https://dblp.org/rec/books/wa/BreimanFOS84.html (검색 결과 요약으로 확인) ; https://search.library.wisc.edu/catalog/999532945802121/cite | 확인(DOI는 재간행본 것임을 명시) |
| Random forest | 배경 설명용 | Breiman L. Random forests. *Mach Learn*. 2001;45(1):5–32. | 10.1023/A:1010933404324 | https://api.crossref.org/works/10.1023/A:1010933404324 | 확인 |
| Gradient boosting | 모델 C | Friedman JH. Greedy function approximation: a gradient boosting machine. *Ann Stat*. 2001;29(5):1189–1232. | 10.1214/aos/1013203451 | https://api.crossref.org/works/10.1214/aos/1013203451 | 확인 |
| CatBoost | 모델 C | Prokhorenkova L, Gusev G, Vorobev A, Dorogush AV, Gulin A. CatBoost: unbiased boosting with categorical features. In: *Advances in Neural Information Processing Systems 31 (NeurIPS 2018)*. 2018. 쪽: 미확인. arXiv:1706.09516 | 없음(학회 논문집에 DOI 없음) | https://proceedings.neurips.cc/paper/2018/hash/14491b756b3a51daac41c24863285549-Abstract.html ; https://export.arxiv.org/api/query?id_list=1706.09516 | 확인(쪽 번호만 미확인) |
| CatBoost 공식 문서(조절값 기본값·권장 범위) | 모델 C 조절값 근거 | CatBoost documentation: Parameter tuning; Training parameters (common, quantization, overfitting detection). 페이지에 버전 표기 없음(2026-12-04 확인) | 없음 | https://catboost.ai/docs/en/concepts/parameter-tuning ; https://catboost.ai/docs/en/references/training-parameters/common ; https://catboost.ai/docs/en/references/training-parameters/quantization ; https://catboost.ai/docs/en/references/training-parameters/overfitting-detection | 확인(기본값은 설치 패키지 1.2.10으로도 대조) |
| XGBoost | 배경 설명용 | Chen T, Guestrin C. XGBoost: a scalable tree boosting system. In: *Proceedings of the 22nd ACM SIGKDD International Conference on Knowledge Discovery and Data Mining (KDD '16)*. ACM; 2016:785–794. | 10.1145/2939672.2939785 | https://api.crossref.org/works/10.1145/2939672.2939785 | 확인 |
| LightGBM | 배경 설명용 | Ke G, Meng Q, Finley T, Wang T, Chen W, Ma W, Ye Q, Liu TY. LightGBM: a highly efficient gradient boosting decision tree. In: *Advances in Neural Information Processing Systems 30 (NIPS 2017)*. 2017. 쪽: 미확인 | 없음(학회 논문집에 DOI 없음) | https://proceedings.neurips.cc/paper/2017/hash/6449f44a102fde848669bdd9eb6b76fa-Abstract.html | 확인(쪽 번호만 미확인) |
| scikit-learn HistGradientBoosting | CatBoost가 없을 때 대체 | Pedregosa F, Varoquaux G, Gramfort A, et al. Scikit-learn: machine learning in Python. *J Mach Learn Res*. 2011;12(85):2825–2830. + scikit-learn 공식 문서 1.11.1.1 "Histogram-Based Gradient Boosting": 0.21 버전에서 도입된 HistGradientBoostingClassifier/Regressor가 "inspired by LightGBM"이라고 적혀 있음(확인 시점 문서 버전 1.9.1) | 없음(JMLR은 DOI 없음) | https://jmlr.org/papers/v12/pedregosa11a.html ; https://scikit-learn.org/stable/modules/ensemble.html | 확인 |
| Stacking(OOF 예측을 2단계 입력으로 사용) | 모델 D | Wolpert DH. Stacked generalization. *Neural Netw*. 1992;5(2):241–259. | 10.1016/S0893-6080(05)80023-1 | https://api.crossref.org/works/10.1016/S0893-6080(05)80023-1 | 확인 |
| 중첩 교차검증(nested CV) | 모델 D(중첩 OOF), 전체 성능 추정 | Varma S, Simon R. Bias in error estimation when using cross-validation for model selection. *BMC Bioinformatics*. 2006;7:91. | 10.1186/1471-2105-7-91 | https://api.crossref.org/works/10.1186/1471-2105-7-91 | 확인 |
| Bootstrap 신뢰구간(일반 이론) | AUC 95% CI | Efron B, Tibshirani RJ. *An Introduction to the Bootstrap*. New York: Chapman & Hall; 1993. (Springer US DOI 등록) | 10.1007/978-1-4899-4541-9 | https://api.crossref.org/works/10.1007/978-1-4899-4541-9 | 확인 |
| Bootstrap 신뢰구간(의학통계 실무 지침) | AUC 95% CI | Carpenter J, Bithell J. Bootstrap confidence intervals: when, which, what? A practical guide for medical statisticians. *Stat Med*. 2000;19(9):1141–1164. | 10.1002/(SICI)1097-0258(20000515)19:9<1141::AID-SIM479>3.0.CO;2-F | https://api.crossref.org/works?query.bibliographic=Carpenter+Bithell+Bootstrap+confidence+intervals | 확인 |
| ROC/AUC bootstrap CI 구현(참고) | AUC 95% CI(R pROC 방식 참고 시) | Robin X, Turck N, Hainard A, Tiberti N, Lisacek F, Sanchez JC, Müller M. pROC: an open-source package for R and S+ to analyze and compare ROC curves. *BMC Bioinformatics*. 2011;12:77. | 10.1186/1471-2105-12-77 | https://api.crossref.org/works/10.1186/1471-2105-12-77 | 확인 |

비고
- NeurIPS 논문집 웹페이지에는 쪽 번호가 나와 있지 않다. 흔히 인용되는 쪽 번호(LightGBM 3146–3154, CatBoost 6638–6648)는 원문 페이지에서 확인하지 못해 표에 넣지 않았다. dblp는 봇 확인 화면이 떠서 조회하지 않았다.
- Varma & Simon(2006), Robin 외(2011)는 BMC 저널이라 쪽 대신 논문 번호(각각 91, 77)를 쓴다.
- BMC·Wiley 등 원문 페이지는 직접 열지 않고 Crossref 메타데이터(출판사가 등록한 값)로 확인했다.

## 기억과 달랐던 점

1. 로지스틱 회귀: "Hosmer & Lemeshow, Applied Logistic Regression"은 2판(2000)까지의 저자 표기다. 현행 3판(Wiley, 2013, DOI 10.1002/9781118548387)은 Hosmer, Lemeshow, **Sturdivant** 세 명이 저자다. 3판을 인용하면 세 명을 모두 적는다.
2. CART: 저자·연도(1984)·제목은 맞다. 다만 1984년 Wadsworth 원판에는 DOI가 없고, Crossref의 DOI(10.1201/9781315139470)는 2017년 Routledge/CRC 재간행본에 붙은 것이다. 원판을 인용할 때 이 DOI를 원판 것처럼 쓰지 않는다.
3. LightGBM: 학회명은 2017년 당시 "NIPS"(Advances in Neural Information Processing Systems 30)였다. "NeurIPS"는 2018년부터 쓰인 이름이다. 내용상 같은 학회라 큰 오류는 아니지만 인용에는 NIPS 2017로 적는 것이 정확하다.
4. scikit-learn HistGradientBoosting: Pedregosa 외(2011) JMLR 12:2825–2830 확인. JMLR 쪽 정보로는 12권 85번 논문이다. 공식 문서에 "inspired by LightGBM" 문구가 있고, 이 추정기는 scikit-learn **0.21**에서 도입되었다고 적혀 있다.
5. 그 밖의 항목(Elastic net, Random forest, Gradient boosting, CatBoost, XGBoost, Wolpert 1992, Varma & Simon 2006)은 기억한 저자·연도·학술지가 모두 맞았다.
