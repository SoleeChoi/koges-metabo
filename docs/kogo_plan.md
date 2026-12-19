# KOGO 초록 보완 계획: STITCH 지식 통합 (2026-12-19 작성, 12-19 밤 1차 수정)

근거: 신다연 교수님 지도 메일(작업 1·2 질의에 대한 답변). **진행 기록과 결과는 docs/kogo_results.md**(단계마다 보고 요약 포함). 지금까지의 맥락은 docs/handoff.md, 예비 분석(작업 1)은 docs/preliminary_plan.md·docs/preliminary_results.md.
논문: resources/papers/Kim2025_NutrJ_metabolomics_MetS.pdf(Kim et al. Nutr J 2025;24:128), resources/papers/Qiu2025_NatCommun_MetaboLM.pdf(MetaboLM, Nat Commun 2025;16:11272). PDF는 git 제외.

## 0. 요약
- 초록의 핵심을 "대사체 단독 예측"(작업 1, Kim et al. 재현으로 읽힘)에서 **"STITCH 지식 통합이 대사체 기반 대사증후군 판별에 무엇을 더하는가"**(작업 2)로 옮긴다.
- 작업 1(나이·성별 / Elastic Net / CatBoost)은 기준선으로 쓰고, 정의를 맞춘 뒤 다시 돌린다.
- **무작위로 섞은 지식행렬(연결 수 유지)** 대조군으로 "지식 내용의 기여"와 "feature가 늘어난 효과"를 구분한다.

## 1. 일정과 결정 사항 (2026-12-19 기준)
- 매핑률·행렬 크기 공유: **12/20(일)까지**(사용자 결정, 교수님 원래 기한 12/18에서 연기). 초록 초안: 12/21(월) 오전.
- 혼자 진행(김수빈 학생과 분담 안 함). KOGO 초록 양식 확인은 나중에.
- 우선순위: P1(초록에 꼭 필요) 1~7단계의 기본 분석, P2(가능하면) CatBoost 지식 모델·그래프 정규화(6-B), P3(초록 이후) 최신 DB 비교, GNN.

| 언제 | 단계 | 산출물 |
|---|---|---|
| 12/19(토) 밤 | 준비, 1단계 정의 대조 (완료) | 정의 대조표, 유병률 비교 |
| 12/20(일) 오전 | 4단계 매핑, 5단계 행렬 → **교수님께 매핑률·행렬 크기 공유** | 매핑률 표, 행렬 크기 표 |
| 12/20(일) 오후~밤 | 기준선 재실행(백그라운드), 6-A 지식 feature, 무작위 대조, 7단계 평가 | AUC 비교표 |
| 12/21(월) 새벽~오전 | 6-B(시간 되면), 결과 해석, 초록 초안 → 교수님 송부 | 초록 초안 |

## 2. 준비물과 위치
| 무엇 | 어디에 | 쓰는 단계 | 상태 |
|---|---|---|---|
| METABO_MetIDQ_2580.xlsx(대사체) | data/raw/ | 1, 4, 6, 7 | 사용자가 넣음 |
| ASAS3_역학데이터_1of2_AS3_01-AS3_19.xlsx, 2of2_AS3_19-AS3_25.xlsx | data/raw/ | 1, 7 | 사용자가 넣음 |
| 코드북 xlsx, codebook_AS3.csv | resources/codebook/ | 1(병력 변수 확인) | 사용자가 넣음 |
| STITCH 9606.protein_chemical.links.detailed.v5.0.tsv.gz(85MB) | data/external/ | 4, 5 | 받음(2026-12-19, gzip 확인) |
| STITCH chemical_chemical.links.detailed.v5.0.tsv.gz(132MB) | data/external/ | 5 | 받음(2026-12-19, gzip 확인) |
| STITCH chemicals.v5.0(2.3GB), chemical.aliases.v5.0(1.5GB) | data/external/ | 4(지질 class 화합물 찾기) | 받지 않음. PubChem 검색으로 먼저 찾고 안 되면 상의 |
| 단백질 ID(ENSP) → 유전자 이름 표(STRING v10 protein.info 등) | data/external/ | 6-A 해석 | 필요할 때 받음 |
| 파이썬 환경(.venv, requirements.txt) | 프로젝트 루트 | 전부 | 만들어야 함 |
| 기존 결과(results/preliminary/) | results/ | 비교 참고 | 선택. 어차피 재실행 |

## 3. 단계별 계획

### 1단계. 대사증후군 정의 불일치 확인 (P1, 가장 먼저)
Kim et al.(2025) 원문 확인 결과와 우리 정의 비교 [Kim et al. 원문 p3, p6]

| 항목 | Kim et al. | 우리 주 정의 | 차이 |
|---|---|---|---|
| 기준 | NCEP ATP III + 대한비만학회 허리둘레 | 같음 | 없음 |
| 허리둘레 | 남 ≥90, 여 ≥85 cm | 같음 | 없음 |
| 중성지방 | ≥150 mg/dL | 같음 | 없음 |
| HDL | 남 <40, 여 <50 mg/dL | 같음 | 없음 |
| 혈압 | 수축기 ≥130, 이완기 ≥85, **고혈압 병력**, 고혈압약, 고혈압 치료 | ≥130/85 또는 고혈압 치료(AS3_TRTHT=2) | Kim은 진단 병력도 포함 |
| 혈당 | 공복혈당 **>100**, **당뇨 진단**, 당뇨 치료, 인슐린, 경구약 | **≥100** 또는 당뇨 치료(AS3_TRTDM=2) | 부등호(정확히 100인 사람), 진단 병력 포함 여부 |
| 고지혈증 약 | 반영 안 함 | 반영 안 함 | 없음 |
| 대상자 | 3기 7,515명 − 대사체 없음 5,085 − 식이 결측 14 − MetS 구성요소 불완전 101 − 성·나이·BMI 결측 9 = **2,306명**(MetS 838, 36.3%) | 대사체 2,580명 − 판정 불가 34 = **2,546명**(MetS 989, 38.8%) | 아래 |

- 대상자 차이에서 보이는 것
  - 7,515 − 5,085 = 2,430명. 우리 대사체 파일은 2,580명이라 **출발 인원이 150명 다르다.** 자료 배포 시점이 달랐을 가능성이 있다. [추측] 수빈 학생이나 교수님께 확인할 거리.
  - Kim의 "MetS 구성요소 불완전 101명"은 우리 집계의 공복혈당 결측 91 + 허리둘레 결측 9 + 중성지방 결측 1과 합이 같다. Kim은 당뇨 치료 중이라 공복혈당이 없는 69명까지 뺐을 가능성이 있다. [추측] 이들은 대부분 대사증후군이라, 빼면 유병률이 내려간다.
  - Kim은 식이 결측 14명, BMI 결측도 뺐다(우리는 식이·BMI를 쓰지 않아 빼지 않음).
- **완료(2026-12-20). 결과와 결정은 docs/kogo_results.md 1단계.** 요점: 판정 기준을 Kim과 같게(공복혈당 >100, 진단 병력·현재 약물 포함) 바꾸고, 주 분석 표본은 Kim 제외 방식(2,467명, 36.8%), 이전 제외 방식(2,548명, 38.2%)은 민감도 분석.
- 참고(비교 설계용, Kim 원문 p6~7): 입력은 대사체 135개(공변량 보정 없음), z-score 표준화, caret createDataPartition으로 70/30 층화 분할, SGD = glmnet Lasso(α=1, λ=0.01 고정, 조절값 탐색 없음), 시험셋 AUC 0.84(95% CI 0.81~0.87, DeLong), 분류 기준 0.5.

### 2단계. MetaboLM의 STITCH 버전 확인 (완료)
- MetaboLM 원문 Methods "Metabolite interaction matrix"는 STITCH의 **chemical–chemical links**를 썼다고 적고, 참고문헌 46~48로 STITCH 5(Szklarczyk et al. NAR 2016;44:D380–D384), STITCH 1(2008), STITCH 4(2014)를 인용한다. 신뢰점수(0~999)를 0~1로 바꿔 썼다. [MetaboLM 원문 p9, 참고문헌]
- 본문에 "v5.0"이라는 파일 버전은 직접 적혀 있지 않다. 다만 인용한 가장 최신 판이 STITCH 5이고, 우리가 v5.0 상세 파일로 만든 행렬이 MetaboLM 공개 행렬과 겹치는 55쌍 중 44쌍에서 값이 정확히 같았다(docs/handoff.md 3절). → **STITCH 5(v5.0)로 판단.** [판단]
- 주의: MetaboLM은 대사체×대사체(chemical–chemical)만 썼고, 단백질 연결(chemical–protein)은 쓰지 않았다. 5단계 (a) 대사체×단백질 행렬은 MetaboLM에서 한 걸음 더 나간 부분이다.

### 3단계. 미연결 94개와 교수님이 말한 78개의 관계 (완료)
- 78개 = glycerophospholipid = PC aa 34 + PC ae 36 + lysoPC 8. Kim et al. 원문에도 "78 glycerophospholipids, 12 sphingolipids"로 나온다.
- 94개(기존 행렬에서 0인 대사체)의 구성

  | 계열 | 개수 | 78개에 포함 |
  |---|---|---|
  | PC aa | 34 | 포함 |
  | PC ae | 36 | 포함 |
  | lysoPC(C16:1, C17:0, C18:1, C18:2, C20:3, C20:4) | 6 | 포함 |
  | SM 7 + SM(OH) 5(sphingolipid) | 12 | 아님 |
  | 아실카르니틴(C14:1, C14:2, C18, C18:1, C18:2, C7-DC) | 6 | 아님 |
  | 합계 | 94 | 76 |
- 즉 **94개는 78개 중 76개를 포함**한다. 나머지 2개(lysoPC a C16:0, lysoPC a C18:0)는 이미 연결돼 있다. 94개에는 78개 밖의 sphingolipid 12개, 아실카르니틴 6개가 더 있다.
- 이미 연결된 lysoPC 2개 확인(PubChem, 2026-12-19): lysoPC a C18:0 → CID 497299 "1-Stearoyl-sn-glycero-3-phosphocholine"(정확히 그 분자). lysoPC a C16:0 → CID 86554, 구조는 16:0 lysoPC지만 PubChem 대표 이름이 "Lysolecithin"(lysoPC 전체를 부르는 일반명)이라, STITCH의 문헌 근거에 lysoPC 일반 지식이 섞였을 수 있다. [추측] lysoPC는 사슬이 하나라 단일 물질에 가깝고, 연결이 안 되는 핵심은 사슬 2개의 합인 PC aa·PC ae 70개다.
- 주의: 기존 연결표의 "미반영"은 "CID를 못 찾음"과 "CID는 있는데 다른 135개 대사체와 연결이 없음"이 섞여 있다(예: C18은 후보 CID가 STITCH에 없음, C18:1·C18:2는 후보 CID가 카르니틴과 연결 없음). 단백질 연결은 다른 기준이라, 4단계에서 대사체마다 단계별로 다시 센다.

### 4단계. 미연결 대사체의 세 가지 매핑 전략과 매핑률 (P1)
- **완료(2026-12-20, 실행 20261220-023950, CID 검증 반영). 결과는 docs/kogo_results.md 4단계.** 요점: ≥700 연결 대사체 엄격 40, class 92(PC aa 노드가 COX 구조 연결이라 검토 필요, 빼면 58), 대표 분자종 43(어떤 조합을 골라도 최대 46). PC ae는 class 화합물이 STITCH에 없음. lysoPC a C16:0은 엄격 방식에서 16:0 고유 번호 사용. CID 검증: 대사체 113개 중 문제 없음 112, 확인 필요 1(lysoPC a C18:0).
- 대상: 94개 전부(78개 중 76개 + SM 12 + 아실카르니틴 6). 이미 연결된 41개도 STITCH ID 확인 단계부터 다시 센다.
- 단계별로 센다: ① PubChem CID 확보 ② STITCH에 그 화합물이 있음(CIDm 또는 CIDs) ③ 단백질 연결 ≥700 ④ ≥400 ⑤ 다른 대사체와 chemical–chemical 연결 ≥150
- 세 전략(계열 × 전략 × 단계 표로 보고)
  1. 엄격: 단일 화합물로 대응되는 것만. 아실카르니틴 6개와 lysoPC 6개는 CID 재탐색(사슬 하나라 단일 물질에 가까움), SM은 d18:1 골격 가정 시 단일 물질로 볼 수 있는지 확인.
  2. class 노드: PC aa → phosphatidylcholine, PC ae → ether PC(plasmalogen), lysoPC → lysophosphatidylcholine, SM·SM(OH) → sphingomyelin의 STITCH 화합물에 연결. 같은 class 대사체는 같은 단백질 집합을 갖는다.
  3. 대표 분자종: 탄소·이중결합 합에 해당하는 가장 흔한 조합 하나(예: PC aa C36:2 → PC(18:1/18:1) 또는 PC(18:0/18:2))에 연결. 조합 선택에 근거 문헌이 필요하다.
- class 노드와 대표 분자종 CID는 PubChem 이름 검색으로 찾고, 받은 STITCH 단백질 파일에 그 CID가 있는지로 확인한다. 안 되면 chemicals.v5.0(2.3GB)을 받을지 상의.
- 주 전략은 매핑률과 해석 가능성을 보고 정하되, 교수님께 공유할 때 세 전략 숫자를 모두 보여 준다. [판단] class 노드가 매핑률이 가장 높을 것으로 예상한다.
- 탐색 결과(2026-12-19, 기존 41개 CID만, CIDm·CIDs 합침): 단백질 연결 ≥700에서 대사체 40/41개(C5만 없음), 단백질 1,721개, 연결 4,519개. ≥400에서 41/41개, 단백질 3,221개, 연결 7,554개. [집계: 탐색용 스크립트, 정식 숫자는 4단계 스크립트로 다시 냄]

### 5단계. 지식행렬 만들기 (P1)
- (a) 대사체 × 단백질: 매핑된 대사체 행 × 사람 단백질(ENSP) 열, 값 = combined_score/1000(0~1). ≥700(주), ≥400(민감도). 보고: 대사체 수, 단백질 수, 연결 수, 대사체당·단백질당 연결 수.
- (b1) 대사체 × 대사체, chemical–chemical: 지금 있는 행렬(MetaboLM 방식). 4단계에서 새로 CID를 찾은 대사체가 생기면 같은 스크립트로 다시 만든다. class 노드 전략에서는 같은 class 대사체끼리 같은 화합물이 되므로 그 쌍의 값을 어떻게 둘지(0 또는 1) 정해야 한다.
- (b2) 대사체 × 대사체, 공유 단백질 Jaccard: (a)에서 두 대사체가 연결된 단백질 집합의 겹침 비율 = 공통 단백질 수 ÷ 합집합 단백질 수(0~1). 같은 효소·수송체를 공유할수록 가깝다. (a)가 있으면 바로 계산된다.
- 산출물은 개인정보가 없으므로 resources/knowledge_matrix/에 두고 git으로 관리한다.

### 6단계. 지식을 모델에 넣는 방법
- **A안. 지식 기반 feature 집계 (P1)**
  - 단백질마다 "그 단백질에 연결된 대사체들의 z-score 가중 평균"을 새 변수로 만든다. f_p = Σ_m w_mp·z_m / Σ_m w_mp(w = (a)의 점수).
  - 예: 단백질 BCAT2가 Leu, Ile, Val과 연결돼 있으면 "BCAT2 점수" = 그 사람의 Leu·Ile·Val z-score 가중 평균. [예시, 실제 연결은 (a)로 확인]
  - 연결 대사체가 1개뿐인 단백질은 그 대사체의 복사본이라 빼고, 연결 대사체 집합이 똑같은 단백질은 하나로 묶는다. [판단]
  - 입력: (A1) 대사체 135개 + 단백질 점수 (A2) 단백질 점수 + 연결 안 된 대사체(해석용). 모델: Elastic Net(주), CatBoost(P2).
  - z-score와 단백질 점수는 학습 fold 안에서 적합한 전처리로 만든다(누수 방지).
  - 해석: Elastic Net에서 살아남은 단백질 점수 = "어떤 효소·단백질 축이 기여했는가".
- **B안. 그래프 정규화 로지스틱 회귀 (P2)**
  - 여기서 "정규화"는 값을 0~1로 맞추는 normalization이 아니라, Elastic Net의 "벌점(regularization)"과 같은 뜻이다. 행렬값이 0~1인 것과는 관계없다.
  - 모델 자체는 지금 모델 B와 같은 로지스틱 회귀다(대사체 × 계수의 합 → 확률). 바뀌는 것은 벌점이다.
    - Elastic Net 벌점: 계수 하나하나를 0 쪽으로 당긴다.
    - 그래프 벌점 추가: Σ C_ij(β_i − β_j)². 지식행렬에서 강하게 연결된 두 대사체(C_ij가 큼)의 계수가 서로 다르면 벌점을 준다 → 연결된 대사체끼리 계수가 비슷해진다. 이 식을 행렬로 쓴 것이 Laplacian(L = D − C, D는 연결 강도 합의 대각 행렬)이다.
  - 예: Leu와 Ile가 0.9로 연결돼 있으면, Elastic Net은 하나만 남기기 쉽지만(Leu 0.5, Ile 0) 그래프 벌점은 둘을 비슷하게 만든다(Leu 0.3, Ile 0.25). [예시]
  - 장점: 입력 변수 수가 135개 그대로라 "feature가 늘어난 효과"가 애초에 없다. 무작위 대조는 C만 섞으면 된다.
  - 구현: sklearn에 없어 numpy/scipy로 직접 짠다(근위 경사법). λ(Elastic Net 세기)·λ_g(그래프 벌점 세기)는 안쪽 CV 로그 손실로 고른다. 그래프는 (b1)과 (b2) 둘 다 시도. 근거 문헌 Li & Li 2008(network-constrained regularization) 서지 확인 필요.
- C안(GNN, transformer 임베딩 초기화): 초록 이후.

### 무작위 지식행렬 대조군 (P1, 6단계 공통)
- (a)는 대사체–단백질 연결을 교환(edge swap)해, 대사체마다·단백질마다 연결 수를 유지한 채 섞는다. 가중치는 연결과 함께 이동한다.
- (b)는 대사체마다 연결 수를 유지하는 edge swap(Maslov–Sneppen 방식, 서지 확인 필요).
- 무작위 행렬 R개(계산 시간에 따라 20~100)로 같은 파이프라인을 돌려 "실제 − 무작위 분포"와 경험적 p(무작위가 실제 이상인 비율)를 보고한다. 시드 고정·기록.

### 7단계. 비교 설계와 평가 (P1)
| 팔 | 입력 | 모델 | 상태 |
|---|---|---|---|
| M0 | 나이 + 성별 | 로지스틱 회귀 | 기존. 정의 맞춘 뒤 재실행 |
| M1 | 대사체 135개 | Elastic Net | 기존. 재실행 |
| M2 | 대사체 135개 | CatBoost | 기존. 재실행 |
| M3 | 대사체 + STITCH 지식(6-A, 6-B) | Elastic Net / CatBoost / 그래프 정규화 | 새로 |
| M4 | 대사체 + 무작위 지식행렬(연결 수 유지) | M3과 같음 | 새로 |
| (선택) MK | 대사체 135개 | Kim 방식 Lasso(λ=0.01 고정) | 70/30에서 선행연구 재현 확인용 |
- 주 평가: 층화 5-fold × 10회 반복(시드 1~10). 반복마다 OOF 예측 전체로 AUC 1개, 10개의 평균±SD. 같은 반복 안의 짝 차이(M3 − M1, M3 − M4) 평균±SD.
- DeLong 검정: 반복마다 같은 2,546명의 OOF 예측으로 상관된 두 ROC를 비교. 반복끼리 같은 사람을 공유하므로 p를 합치지 않고 중앙값 p와 p<0.05 반복 수를 보고한다. [판단] DeLong 1988 서지 확인 필요.
- 70/30 층화 분할(선행논문 비교용): 시드 고정 1회 + 분할 10회(안정성). 70%에서 5-fold로 조절값을 고르고 30%에서 AUC, DeLong 95% CI, DeLong p.
- 기존 결과가 시드 5회라 M0~M2를 시드 1~10으로 다시 돌린다(CatBoost는 버전당 약 40분 추정, 백그라운드).
- 주 분석 H1 포함 135개(Kim과 같은 조건), H1 제외는 민감도. 그 밖의 민감도: ≥400, 지질 전략, 정의 버전(1단계).
- 결과표에는 시드, 반복 횟수, 실행 ID를 함께 적는다.

### 8단계. 초록 방향
- 시나리오 1(지식으로 AUC가 의미 있게 오르고 무작위보다 높음): "STITCH 기반 지식 통합이 대사체 기반 MetS 판별을 개선한다."
- 시나리오 2(비슷하거나 소폭): "성능은 유지하면서 단백질/경로 수준 해석이 가능한 지식 통합 프레임워크." 무작위 대조와 상위 단백질 축을 근거로.
- [판단] 6-A의 단백질 점수는 대사체의 선형 결합이라 Elastic Net에서 AUC가 크게 오르지 않을 수 있다. 시나리오 2 가능성도 열어 둔다.
- 공통 포함: 매핑률(지질 처리 포함), 행렬 크기, 기준선, 선행연구와 정의 일치 여부, 단면 분석 한계, STITCH 5(2016)가 약 10년 된 지식이라는 한계.
- Introduction: MetaboLM(지식 행렬을 attention에 더함), MetaboLLM 프리프린트(서지 확인 필요)로 "지식 통합" 흐름 소개.

### 최신 DB 보완 비교 (P3)
- HMDB(대사체–효소/수송체), KEGG·Reactome 반응, 필요시 ChEMBL/BindingDB로 (a)를 보완해 커버리지와 AUC를 "STITCH만"과 비교. 초록 이후.

## 4. 코드와 산출물 배치 (작업 단위: knowledge)
| 순서 | 스크립트 | 하는 일 | 산출물 |
|---|---|---|---|
| 1 | src/preliminary/build_dataset.py(수정) | Kim 정의·제외 기준 열 추가, 단계별 유병률 | data/processed/, results/preliminary/build_runs/ |
| 2 | src/knowledge/map_stitch_ids.py | 135 → CID → STITCH ID, 전략별 단계별 매핑률 | resources/knowledge_matrix/ 연결표, results/knowledge/mapping_rate.csv |
| 3 | src/knowledge/build_matrices.py | (a) ≥700·≥400, (b1) 재생성, (b2) Jaccard | resources/knowledge_matrix/, results/knowledge/matrix_size.csv |
| 4 | src/knowledge/randomize_matrix.py | 연결 수 유지 무작위 행렬 R개 | results/knowledge/random_matrices/ |
| 5 | src/knowledge/fit_knowledge.py | M0~M4, 5-fold × 10회, 70/30 | results/knowledge/fit_runs/<실행ID>/ |
| 6 | src/knowledge/evaluate.py | AUC 표, ΔAUC, DeLong, 상위 단백질 | results/knowledge/ |
- 실행 기록(실행 ID, 지문, 패키지 버전)은 src/preliminary/run_record.py를 재사용한다. 해석은 docs/preliminary_results.md에 새 절로 누적(근거 표시 포함).

## 5. 위험과 대처
| 위험 | 대처 |
|---|---|
| 지질 class 화합물이 STITCH에 없거나 단백질 연결이 적음 | 엄격 전략으로 보고하고 미연결 비율을 한계로 명시. 교수님께 바로 연락(교수님 요청) |
| Kim 정의를 적용해도 인원·유병률이 맞지 않음 | 출발 인원(2,430 vs 2,580) 차이를 밝히고, 정의는 같게 맞췄다고 쓴다 |
| 계산 시간 부족 | 무작위 행렬 수·반복 수를 줄이되 실제와 같은 조건 비교 유지. CatBoost 지식 모델과 6-B는 P2 |
| 단백질 1,700여 개로 feature가 너무 많음 | 연결 대사체 2개 이상, 같은 집합 묶기로 줄이고 줄인 뒤 수를 보고 |
