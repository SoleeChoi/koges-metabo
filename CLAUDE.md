# KoGES 대사체 기반 MetaboRS 프로젝트

과제명: 다중 오믹스 자료를 활용한 영양유전학/대사체 기반 대사증후군 발생 시점 예측
목표: KoGES 안산·안성 코호트 3기(2차 추적) 대사체로 MetaboLM(Nature Communications, 2025)을 한국형으로 바꿔 대사증후군 위험점수(MetaboRS)를 계산하고 고·중·저위험군으로 나눈다.

## 작업 규칙
- 답변과 문서, 코드 주석은 한국어로 쓴다.
- 지금까지의 맥락은 docs/handoff.md, 예비 분석 계획은 docs/preliminary_plan.md에 있다. 지금 진행 중인 KOGO 초록 보완 작업은 계획 docs/kogo_plan.md, 진행 기록 docs/kogo_results.md다. 작업 전에 읽는다.
- **KoGES 원자료는 자료 이용 서약 대상이다.** data/ 아래 파일은 git에 올리지 않고(.gitignore 처리됨), 화면에 개인별 값을 출력하지 않는다. 확인은 행 수, 결측 수, 평균 같은 집계로만 한다.
- **역학 변수의 의미, 단위, 코드값은 추측하지 말고 resources/codebook/codebook_AS3.csv에서 확인한다.** 열 이름은 대소문자가 다를 수 있으니 `변수명_대문자` 열로 찾는다. 코드북 원본(xlsx)의 'Creatinine 장비 및 검사방법 변경내용' 시트도 참고한다.
- 전처리(로그 변환, 표준화, 결측 대치, 변수 선택)는 반드시 학습용 fold 안에서만 적합한다(누수 방지).
- 난수 시드는 고정하고, 결과 표에는 사용한 시드와 반복 횟수를 함께 적는다.
- 스크립트는 src/ 아래 작업 단위 폴더에 번호 없이 둔다(예: src/preliminary/build_dataset.py). 실행 순서는 해당 계획 문서에 적는다. 산출물은 results/<작업 단위>/에 저장한다.
- 결과 해석은 작업 단위의 결과 문서(예비 분석: docs/preliminary_results.md, KOGO 보완: docs/kogo_results.md)에 실행 ID와 함께 누적하고, 문장마다 근거 종류([집계]/[해석]/[추측]/[판단])를 표시한다. KOGO 작업은 단계가 끝날 때마다 kogo_results.md에 '보고 요약'과 함께 덧붙인다.
- 커밋은 작업 단위로 작게 나누고, 메시지는 한국어로 무엇을 왜 바꿨는지 쓴다.

## 폴더 구조
- data/raw/: KoGES 원자료(역학 엑셀 2개, 대사체 엑셀). 사용자가 직접 넣는다. git 제외.
- resources/codebook/: 코드북 원본(xlsx)과 변수 목록 CSV(codebook_AS3.csv). KoGES 분양 자료라 git 제외(.gitignore 처리됨). 사용자가 직접 넣는다
- data/external/: STITCH v5 원본 파일(chemical_chemical.links.detailed, 9606.protein_chemical.links.detailed), STRING 단백질 이름표(9606.protein.info.v11.0), MetaboLM v1.0.0 행렬(metabolm_v1.0.0/). git 제외
- data/processed/: 분석용으로 합친 데이터
- resources/knowledge_matrix/: STITCH로 만든 135×135 지식 행렬과 대사체-CID 연결표(개인정보 없음, git 관리)
- resources/knowledge_matrix/KoGES_STITCH_매핑_전략별.csv, pubchem_cache.json, pubchem_property_cache.json: KOGO 4단계 매핑표와 PubChem 조회 캐시(git 관리)
- resources/papers/: 연구실 선행 논문, MetaboLM 논문 PDF(저작권 자료, git 제외)
- src/: 분석 코드(src/preliminary/ 예비 분석, src/knowledge/ STITCH 매핑·검증·보고 엑셀)
- results/: 표, 그림
- docs/: 인수인계 문서와 분석 계획
