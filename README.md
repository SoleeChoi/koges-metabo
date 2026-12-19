# koges-metabors

KoGES 안산·안성 코호트 3기(2차 추적) 대사체(Biocrates MetIDQ p180, QC 후 135개, 2,580명)로 대사증후군 위험점수(MetaboRS)를 계산하는 프로젝트입니다. MetaboLM(Nature Communications, 2025)을 한국형으로 바꾸는 것이 최종 목표이고, 지금은 그 전 단계인 **예비 분석**, **STITCH 지식 행렬**, 그리고 KOGO 초록을 위한 **보완 작업**(대사증후군 정의를 연구실 선행 논문과 맞추기, 대사체 135개의 STITCH 매핑) 1~4단계까지 되어 있습니다. 보완 작업의 계획은 `docs/kogo_plan.md`, 진행 기록은 `docs/kogo_results.md`에 있습니다.

> **KoGES 원자료는 자료 이용 서약 대상입니다.** 원자료, 가공 데이터, 결과물(개인 단위 예측값 포함)은 git에 올리지 않습니다. 이 저장소만 clone해서는 분석을 돌릴 수 없고, 아래 "자료 넣기"대로 파일을 직접 넣어야 합니다. 화면이나 문서에는 행 수, 결측 수, 평균 같은 집계만 적습니다.

---

## 1. 저장소가 하는 일

| 기능 | 스크립트 | 입력 | 산출물 |
|---|---|---|---|
| 분석 데이터 만들기: 대사체 2,580명에 역학 탭 6개를 붙이고, 연구실 선행 논문(Kim et al. 2025)과 같은 기준으로 대사증후군을 판정하고, 선행 논문 방식으로 113명을 빼서 주 분석 2,467명을 만듦. 판정할 수 없는 사람만 뺀 민감도 분석 표본(2,548명)도 함께 저장 | `src/preliminary/build_dataset.py` | `data/raw/` 역학 엑셀 2개, 대사체 엑셀 | `data/processed/preliminary_dataset.parquet`(주 분석, 개인 단위), `preliminary_dataset_valid.parquet`(민감도), `results/preliminary/build_runs/<빌드ID>/`(집계, 정의 단계별 유병률 `definition_steps.csv`) |
| 모델 적합과 교차검증: 모델 A(나이+성별), B(대사체 elastic net), C(대사체 CatBoost)와 H1 뺀 버전을 층화 5-fold × 시드 5개로 검증 | `src/preliminary/fit_metabors.py` | 위 parquet | `results/preliminary/fit_runs/<실행ID>/` |
| 대사체 전처리(학습 fold 안에서만 적합) | `src/preliminary/metabolite_preprocess.py` | (위 스크립트가 불러 씀) | - |
| 모델 C(CatBoost) 조절값 선택 | `src/preliminary/model_catboost.py` | (위 스크립트가 불러 씀) | - |
| 실행 기록(실행 ID, 파일 지문, 패키지 버전) | `src/preliminary/run_record.py` | (위 스크립트가 불러 씀) | `results/preliminary/build_log.csv`, `fit_log.csv` |
| STITCH 지식 행렬 만들기: 대사체 135×135 화학물질 연관 점수 행렬(예비 분석 때 번호 기준, 5단계에서 새 매핑으로 다시 만들 예정) | `src/build_knowledge_matrix.py` | `data/external/` STITCH 파일, 대사체 엑셀(열 이름만) | `resources/knowledge_matrix/KoGES_지식행렬_STITCH.csv`(git 관리) |
| STITCH 매핑(KOGO 4단계): 대사체 135개 → PubChem CID(PubChem PUG REST 이름 검색) → STITCH 5 화합물 번호, 지질 처리 방식 3가지(엄격 / class 노드 / 대표 분자종)별 매핑률 | `src/knowledge/map_stitch_ids.py` | `data/external/` STITCH 단백질–화학물질·화학물질–화학물질 파일, STRING 단백질 이름표, `resources/knowledge_matrix/KoGES_대사체_STITCH_연결표.csv` | `resources/knowledge_matrix/KoGES_STITCH_매핑_전략별.csv`(git 관리), `results/knowledge/mapping_runs/<실행ID>/` |
| 대표 분자종 방식의 상한(모든 사슬 조합 시도) | `src/knowledge/species_upper_bound.py` | 위 매핑 결과 | `results/knowledge/species_upper_bound.csv` |
| 매핑 번호 검증(PubChem 이름·분자식·InChIKey 대조) | `src/knowledge/verify_cids.py` | 위 매핑 결과 | `results/knowledge/cid_verification/` |
| MetaboLM 공개 행렬과 우리 행렬 비교(불일치 11쌍 원인 확인) | `src/knowledge/compare_metabolm_matrix.py` | `data/external/metabolm_v1.0.0/`, STITCH 화학물질–화학물질 파일 | `results/knowledge/metabolm_compare/` |
| 교수님 보고용 붙임 엑셀 | `src/knowledge/make_report_xlsx.py` | 위 결과들 | `results/knowledge/report_20261220/KOGO_중간보고_20261220.xlsx` |

모델 B·C의 전처리(log1p, 결측 대치, 표준화)와 조절값 선택은 바깥 학습 fold 안에서만 합니다. 방법의 자세한 내용은 `docs/preliminary_plan.md`, KOGO 보완 작업은 `docs/kogo_plan.md`에 있습니다. PubChem 조회 결과는 `resources/knowledge_matrix/pubchem_cache.json`, `pubchem_property_cache.json`에 캐시되어 있어 다시 실행해도 인터넷 없이 같은 결과가 나옵니다(보내는 정보는 화학물질 이름·번호뿐).

### 문서 (docs/)

| 문서 | 내용 |
|---|---|
| `docs/handoff.md` | 지금까지의 맥락: 연구 배경, 데이터 구성, 지식 행렬, MetaboLM 코드에서 확인한 것 |
| `docs/kogo_plan.md` | KOGO 초록 보완 작업 계획(교수님 지도에 따른 1~8단계) |
| `docs/kogo_results.md` | KOGO 보완 작업 진행 기록: 단계마다 보고 요약, 결과 표, 결정, 실행 ID |
| `docs/preliminary_plan.md` | 예비 분석 계획: 단계별 작업, 모델 A·B·C 자세히, 실행 순서 |
| `docs/variables.md` | 코드북으로 확인한 변수, 특수 코드, 대사증후군 판정 규칙(8절: 선행 논문 기준 추가 변수) |
| `docs/preliminary_results.md` | 실행 ID별 결과 해석(근거 종류 [집계]/[해석]/[추측]/[판단] 표시) |
| `docs/expected_qa.md` | 발표·미팅 예상 질문과 답 |
| `docs/methods_references.md` | 방법 선택의 근거 문헌 |

---

## 2. 설치해야 하는 것 (prerequisite)

- **Python 3.10 이상** (3.13.12에서 확인)
- **git**
- 파이썬 패키지: `requirements.txt` (pandas, numpy, openpyxl, scikit-learn, catboost, matplotlib, pyarrow, statsmodels)

결과를 그대로 재현했는지 확인한 패키지 버전입니다. 버전이 다르면 AUC의 소수 넷째 자리 이하가 달라질 수 있습니다.

| 패키지 | 버전 |
|---|---|
| numpy | 2.5.5 |
| pandas | 3.1.2 |
| scikit-learn | 1.9.1 (2026-12-20 KOGO 작업은 1.10.0으로 실행) |
| catboost | 1.2.10 |
| statsmodels | 0.15.0 |
| pyarrow | 26.0.1 |
| openpyxl | 3.1.5 |

```bash
git clone git@github.com:SoleeChoi/koges-metabo.git koges-metabors
```

```bash
cd koges-metabors
```

```bash
python3 -m venv .venv
```

```bash
source .venv/bin/activate
```

```bash
pip install -r requirements.txt
```

---

## 3. 자료 넣기 (git에 없는 파일)

clone 직후에는 `data/` 아래 폴더가 비어 있습니다(`.gitkeep`만 있음). 아래 파일을 **이름 그대로** 넣습니다.

| 위치 | 파일 | 구하는 곳 | 필요한 작업 |
|---|---|---|---|
| `data/raw/` | `ASAS3_역학데이터_1of2_AS3_01-AS3_19.xlsx` | KoGES 분양 자료(자료 이용 서약) | 예비 분석 |
| `data/raw/` | `ASAS3_역학데이터_2of2_AS3_19-AS3_25.xlsx` | KoGES 분양 자료 | 예비 분석 |
| `data/raw/` | `METABO_MetIDQ_2580.xlsx` | KoGES 분양 자료 | 예비 분석, 지식 행렬 |
| `resources/codebook/` | `지역사회기반_코호트_2차_추적_통합_코드북_이용_설명서.xlsx`, `codebook_AS3.csv` | KoGES 분양 자료와 함께 받은 코드북 | 변수 확인(스크립트 실행에는 필요 없음) |
| `data/external/` | `chemical_chemical.links.detailed.v5.0.tsv.gz` (약 126MB) | STITCH v5 다운로드 페이지(http://stitch.embl.de/cgi/download.pl) | 지식 행렬, STITCH 매핑 |
| `data/external/` | `9606.protein_chemical.links.detailed.v5.0.tsv.gz` (약 81MB) | STITCH v5 다운로드 페이지(사람 단백질–화학물질) | STITCH 매핑 |
| `data/external/` | `9606.protein.info.v11.0.txt.gz` (약 1.9MB) | STRING v11.0 다운로드(https://stringdb-downloads.org) | STITCH 매핑(단백질 이름 붙이기) |
| `data/external/metabolm_v1.0.0/` | `MetaboLM-v1.0.0.zip`에서 꺼낸 `metabolomic_correlation_matrix.csv` | Zenodo DOI 10.5281/zenodo.17083417 | MetaboLM 행렬 비교(`compare_metabolm_matrix.py`) |
| `resources/papers/` | 연구실 선행 논문, MetaboLM 논문 PDF | 저작권 자료라 git 제외 | 참고용 |
| 프로젝트 폴더와 **같은 위치**(`../`) | `Qiu-Shizheng-MetaboLM-494df07/` | MetaboLM v1.0.0 코드(GitHub `Qiu-Shizheng/MetaboLM`, Zenodo) | 지식 행렬을 MetaboLM 행렬과 비교할 때만. 없으면 비교를 건너뜀 |

`resources/codebook/`은 KoGES 분양 자료라서 git에서 뺐습니다. 변수의 의미, 단위, 코드값은 이 코드북에서 확인합니다.

---

## 4. 실행과 테스트

모든 명령은 프로젝트 루트에서, 가상환경을 켠 상태로 실행합니다. 실행할 때마다 실행 시각(`YYYYMMDD-HHMMSS`)을 ID로 새 폴더를 만들고, 이전 결과는 덮어쓰지 않습니다.

### 4-1. 분석 데이터 만들기 (약 1분)

```bash
python src/preliminary/build_dataset.py
```

정상이면 마지막에 다음과 같이 집계가 나옵니다(2026-12-20, 연구실 선행 논문 기준으로 정의·제외 방식 변경 후).

- 대사체 측정자 2,580명, 최종 제외 113명, 주 분석 2,467명(`preliminary_dataset.parquet (2467행)`), 대사증후군 유병률 36.8%
- 민감도 표본(판정 불가자만 제외) 2,548명, 유병률 38.2%
- 정의 단계별 표: 이전 정의 2,546명 38.8% → 공복혈당 >100 38.1% → 진단 병력 38.1% → 현재 약물 38.2% → 선행 논문 제외 방식 2,467명 36.8%
- `results/preliminary/build_log.csv` 마지막 줄의 데이터 지문(`dataset_sha256` 앞 12자리)이 `a99f5307f162`이면 같은 데이터가 만들어진 것(이전 정의의 지문은 `17445b705bd9`)

### 4-2. 짧은 점검 실행 (몇 초)

모델 A만, 시드 1개로 돌려 전체 흐름이 도는지 봅니다.

```bash
python src/preliminary/fit_metabors.py --models A --seeds 1
```

정상이면 모델 A의 AUC가 0.5934, 오즈비가 나이(1세 증가) 1.0359, 여자(남자 대비) 1.3041(n = 2,467)로 나옵니다(2026-12-20 주 분석 표본 기준. 이전 정의·표본에서는 0.6070, 1.0392, 1.3412). scikit-learn 1.10에서는 `C` 매개변수가 곧 바뀐다는 경고가 나오지만 결과에는 영향이 없습니다.

### 4-3. 전체 실행 (약 20분 이상)

```bash
python src/preliminary/fit_metabors.py
```

- `--models A B` : 지정한 모델만 실행(A, B, B_noH1, C, C_noH1)
- `--seeds 1 2` : 반복 시드 지정(기본 1~5)
- `--catboost-lr 0.01` : 모델 C 학습률(기본 0.03)

참고로 이전 정의·표본(2,546명)에서 시드 1~5, 층화 5-fold로 얻은 AUC 평균은 A 0.6069, B 0.8654, B_noH1 0.8507, C 0.8533, C_noH1 0.8375입니다(`docs/preliminary_results.md`). 새 표본(2,467명)으로 시드 1~10 재실행은 KOGO 7단계에서 할 예정입니다.

### 4-4. 지식 행렬 다시 만들기 (약 10초)

```bash
python src/build_knowledge_matrix.py
```

- 정상이면 `linked metabolites: 41 pairs: 498`, MetaboLM 저장소가 있으면 `MetaboLM overlap exact: 44 / 55`가 나옵니다.
- 이 스크립트는 git이 관리하는 `resources/knowledge_matrix/KoGES_지식행렬_STITCH.csv`를 다시 씁니다. 아래 명령에서 아무것도 나오지 않으면 저장된 행렬과 똑같이 재현된 것입니다.

```bash
git diff --stat resources/knowledge_matrix/
```

### 4-5. STITCH 매핑과 검증 (KOGO 4단계)

순서대로 실행합니다. PubChem 조회는 캐시를 쓰므로 인터넷 없이도 같은 결과가 나옵니다(캐시에 없는 이름만 새로 조회).

```bash
python src/knowledge/map_stitch_ids.py
```

- 처음 실행할 때 STITCH 파일 두 개를 읽어 `data/processed/stitch_chemical_degree.parquet` 색인을 만듭니다(약 1분). 그다음부터는 몇 초입니다.
- 정상이면 매핑률 합계가 엄격 `60 56 40 45`, class `99 97 92 95`, 대표 분자종 `100 65 43 48`(① PubChem CID ② STITCH에 있음 ③ 단백질 ≥700 ④ ≥400 순)로 나옵니다.
- `resources/knowledge_matrix/KoGES_STITCH_매핑_전략별.csv`를 다시 씁니다. `git diff --stat resources/knowledge_matrix/`에 아무것도 나오지 않으면 같은 결과가 재현된 것입니다.

```bash
python src/knowledge/species_upper_bound.py
```

```bash
python -I src/knowledge/verify_cids.py
```

- 정상이면 판정이 문제 없음 256행, 확인 필요 3행(lysoPC a C18:0 한 대사체의 세 방식)으로 나옵니다.

```bash
python -I src/knowledge/compare_metabolm_matrix.py
```

- `data/external/metabolm_v1.0.0/`가 있어야 합니다. 정상이면 55쌍 중 44쌍 일치, 불일치 11쌍이 모두 "글리신 값이 글루타민 칸에 덮어써진" 규칙으로 재현됩니다.

```bash
python src/knowledge/make_report_xlsx.py
```

---

## 5. 결과물 보는 법

`results/`는 git에서 뺐으므로, 위 스크립트를 실행한 컴퓨터에만 있습니다.

| 파일 | 내용 |
|---|---|
| `results/preliminary/build_log.csv` | 데이터 빌드마다 한 줄: 인원, 제외 수, 유병률, 원자료·스크립트 지문 |
| `results/preliminary/build_runs/<빌드ID>/dataset_summary.csv` | 대상자 수, 제외 사유별 인원, 특수 코드를 결측으로 바꾼 수 등 집계 |
| `results/preliminary/fit_log.csv` | 모델 실행마다 모델별 한 줄: AUC 평균·표준편차, 시드, fold 수 |
| `results/preliminary/fit_runs/<실행ID>/auc_summary.csv` | 모델별 AUC 평균±표준편차 |
| `results/preliminary/fit_runs/<실행ID>/auc_by_repeat.csv` | 모델·시드별 AUC |
| `results/preliminary/fit_runs/<실행ID>/model_A_odds_ratios.csv` | 모델 A 오즈비 |
| `results/preliminary/fit_runs/<실행ID>/model_B_selection.csv` | 대사체별 선택 빈도(25회 중)와 방향 |
| `results/preliminary/fit_runs/<실행ID>/model_C_importance_summary.csv` | 대사체별 CatBoost 중요도 집계 |
| `results/preliminary/fit_runs/<실행ID>/fit_info.json` | 빌드 ID, 시드, 조절값 후보, 입력·스크립트 지문, 패키지 버전 |
| `results/preliminary/fit_runs/<실행ID>/oof_predictions.parquet` | **개인 단위** out-of-fold 예측 확률. 외부로 보내지 않음 |

CSV는 UTF-8(BOM 포함)이라 엑셀에서 바로 열립니다. 터미널에서 가장 최근 실행의 AUC 요약을 보려면:

```bash
python -c "import pandas as pd,glob; f=sorted(glob.glob('results/preliminary/fit_runs/*/auc_summary.csv'))[-1]; print(f); print(pd.read_csv(f).to_string(index=False))"
```

| `results/knowledge/mapping_runs/<실행ID>/mapping_rate.csv` | 계열 × 방식 × 단계별 매핑 대사체 수 |
| `results/knowledge/mapping_runs/<실행ID>/class_node_links.csv` | 지질 class 노드의 단백질 연결과 근거 종류 |
| `results/knowledge/mapping_runs/<실행ID>/matrix_preview.csv` | 방식·기준별 대사체×단백질 행렬 크기 |
| `results/knowledge/cid_verification/cid_verification.csv` | 매핑 번호 검증 판정과 이유 |
| `results/knowledge/report_20261220/KOGO_중간보고_20261220.xlsx` | 교수님 중간 보고 붙임(집계만) |

숫자의 뜻과 해석은 `docs/preliminary_results.md`(예비 분석)와 `docs/kogo_results.md`(KOGO 보완 작업)에 실행 ID와 함께 정리되어 있습니다.

---

## 6. 폴더 구조

```
data/raw/            KoGES 원자료(git 제외)
data/processed/      분석용 데이터(git 제외)
data/external/       STITCH 원본(git 제외)
resources/codebook/  KoGES 코드북(git 제외)
resources/knowledge_matrix/  STITCH 지식 행렬, 대사체-CID 연결표, 매핑표, PubChem 조회 캐시(개인정보 없음, git 관리)
resources/papers/    논문 PDF(저작권 자료, git 제외)
src/                 분석 코드(src/preliminary/ 예비 분석, src/knowledge/ STITCH 매핑)
results/             표, 그림(git 제외)
docs/                인수인계, 계획, 결과 해석
```

## 7. 작업 규칙

`CLAUDE.md`에 있습니다. 요점: 한국어로 쓰기, 개인별 값 출력 금지, 변수는 코드북에서 확인, 전처리는 학습 fold 안에서만, 시드와 반복 횟수 기록, 결과 해석은 실행 ID와 근거 종류를 붙여 작업 단위의 결과 문서(`docs/preliminary_results.md`, `docs/kogo_results.md`)에 누적.
