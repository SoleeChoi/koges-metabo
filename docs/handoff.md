# 인수인계: 지금까지 정리된 내용 (2026-12-03 기준)

## 1. 연구 배경
- 데이터사이언스학과 교수님 팀이 진행하던 Diet Transformer(FT-Transformer 변형, KNHANES 2015~2024로 혈액지표 6개 회귀)를 이어받음.
  - 구조: FT-Transformer + 주효과 경로 + 경로별 변수 게이트(attention 게이트는 softmax 직전 bias, 주효과 게이트는 주효과 경로에 적용).
  - 결과: 10년 풀링 weighted R² 0.10~0.16. FT-Transformer와 비슷한 수준.
- 지도교수님 방향: KoGES 3기 대사체(QC 후 135개, 2,580명)로 MetaboLM을 한국형으로 변형해 대사증후군 등 질환 예측, 고·중·저위험군 분류.
- 교수님 요청(원문): "혹시 가능하다면 수빈학생에게 전달받은 KoGES 3기 자료로 metaboRS를 계산해볼 수 있을까요? preliminary data가 있으면, 다음주 미팅때 논의해도 좋을 것 같습니다."

## 2. 데이터 (역학·대사체는 data/raw/, 코드북은 resources/codebook/)
| 파일 | 내용 |
|---|---|
| METABO_MetIDQ_2580.xlsx | 대사체. ID 열 + 대사체 135개, 2,580명. Biocrates MetIDQ(p180 키트) 측정 |
| ASAS3_역학데이터_1of2_AS3_01-AS3_19.xlsx | 3기 탭 01~19 (기본정보, 일반, 음주흡연, 신체활동, 질병력, 치료, 약물, 식사습관, FFQ 등) |
| ASAS3_역학데이터_2of2_AS3_19-AS3_25.xlsx | 3기 탭 19~25 (FFQ 영양소, 생화학, 신체계측, 폐기능, 심전도, X-ray) |
| 지역사회기반_코호트_2차_추적_통합_코드북_이용_설명서.xlsx | 코드북(resources/codebook/). "공개 코드북" 시트에 변수 2,506개의 설명·코드값·단위. 같은 내용을 codebook_AS3.csv로 변환해 둠 |

- 연결 키: 대사체 파일 `ID` = 역학 파일 `DIST_ID` (13자리 문자열). 2,580명 전원이 3기 참여자 7,515명 안에 있음.
- 역학 파일 열 이름은 코드북과 대소문자가 다를 수 있음(코드북 `AS3_Sex`, 파일 `AS3_SEX`). 대문자로 맞춰 읽을 것.
- 특수 코드(조사안함, 해당없음, 미상/무응답/미측정 등)는 변수마다 코드북의 변수값 설명을 보고 결측 처리한다. 코드북 머리글에는 66666=조사안함, 77777=해당없음, 99999=미상/무응답/미측정으로 안내돼 있으나 변수별로 확인할 것.
- 기본 코드: AS3_SEX 1=남, 2=여 / AS3_AREA 1=안성, 2=안산.
- 대상자(2,580명): 남 1,218, 여 1,362, 나이 43~74세, 안성 1,468, 안산 1,112.
- 코드북의 'Creatinine 장비 및 검사방법 변경내용' 시트에 기반조사~8차 추적까지의 회차가 나옴 → 코호트 자체는 3기 이후에도 추적이 진행됐음.
- **3기 자료만 있음. 4기 이후 추적 자료가 없어 "발생" 예측은 불가.** 지금은 3기 시점 대사증후군 판별(단면, MetaboLM의 current 과제에 해당)만 가능. 추적 자료 확보 여부는 교수님께 확인 중.

### 대사체 구성(135개)
아실카르니틴 13, 아미노산 21, 생체아민 등 10, PC aa 34, PC ae 36, lysoPC 8, SM 7, SM(OH) 5, 헥소스(H1) 1.
결측: Creatinine 81명, Spermine 38명, Putrescine 1명. 나머지 132개는 결측 없음(결측이 하나라도 있는 사람 111명).
주의: H1(헥소스)은 대부분 포도당이라 공복혈당 기준과 정보가 겹침 → 넣은 버전과 뺀 버전을 모두 분석.

### 대사증후군 관련 변수
| 구성요소 | 변수 | 탭 |
|---|---|---|
| 허리둘레 | AS3_WAIST1~3 (cm) | AS3_21_ANTHRO |
| 혈압 | AS3_BPSIT2S/2D, AS3_BPSIT3S/3D (sys.이 높은 팔 2·3회) | AS3_21_ANTHRO |
| 공복혈당 | AS3_GLU0 (mg/dL) | AS3_20_BIOCHEM |
| 중성지방 | AS3_TG | AS3_20_BIOCHEM |
| HDL | AS3_HDL | AS3_20_BIOCHEM |
| 치료 여부 | AS3_TRTHT(고혈압), AS3_TRTDM(당뇨), AS3_TRTLP(고지혈증): 1=아니오, 2=예 | AS3_07_TREAT |

참고 계산(대략): NCEP-ATP III 수정 + 한국인 허리둘레(남 90, 여 85), 혈압·혈당 치료자 충족 처리 시 2,580명 중 1,004명(38.9%) 대사증후군. 결측(공복혈당 91, 허리둘레 9)을 미충족으로 둔 값이라 판정 가능자만 쓰면 달라짐.

## 3. 지식 행렬 (resources/knowledge_matrix/)
- KoGES_지식행렬_STITCH.csv: 135×135. 행·열 이름 = 대사체 파일 열 이름. STITCH v5 `chemical_chemical.links.detailed.v5.0.tsv.gz`의 combined_score/1000, 0.15 미만 버림, 대각선 0.
- 연결된 대사체 41개, 498쌍. 나머지 94개(PC, SM 전부, lysoPC 6개, 일부 아실카르니틴)는 0.
- 규칙: MetaboLM과 같이 입체이성질체를 합친 번호(CIDm)끼리의 점수. 단 C0, C4, C5, Ac-Orn, ADMA, lysoPC a C18:0은 STITCH에 CIDs로만 있어 그 번호의 점수로 보완(58쌍).
- 검증: MetaboLM 행렬과 겹치는 55쌍 중 44쌍 정확히 일치. 나머지 11쌍은 MetaboLM 행렬의 오류로 확인(2026-12-20): 글리신 값 일부(상대 CID가 750보다 큰 쌍)가 글루타민 칸에 덮어써지고 글리신 칸은 0. 우리 값은 55쌍 모두 STITCH 원본과 같음. 자세한 내용은 docs/kogo_results.md 2단계.
- KoGES_대사체_STITCH_연결표.csv: 대사체별 PubChem CID, 반영 여부, 비고.
- (2026-12-20) KOGO 보완 작업에서 135개 전체를 다시 매핑하고 CID를 검증했다: resources/knowledge_matrix/KoGES_STITCH_매핑_전략별.csv, docs/kogo_results.md 4단계. 위 행렬과 연결표는 그 전 번호(예: C0 CIDs00010917)로 만든 것이며, 5단계에서 새 매핑으로 다시 만든다.
- 재현 스크립트: src/build_knowledge_matrix.py (2026-12-15 경로 수정. 다시 만든 행렬이 저장된 파일과 똑같음을 확인).
- STITCH는 2015년 이후 업데이트 없음(unsupported). 학술 이용은 무료. 한계로 명시하고, 추후 KEGG 기반 행렬로 교차 확인 예정.

## 4. MetaboLM 코드에서 확인한 것
- 논문 버전(v1.0.0, 2025년 9월, Zenodo): ../Qiu-Shizheng-MetaboLM-494df07
  - 지식 행렬 파일 Pre-training/metabolomic_correlation_matrix.csv (168×168, 연결 24개, 나머지 0)
  - attention 점수 + α·C, α 초기값 0.01, 모든 층·헤드 공유, CLS 행·열 0
  - MetaboRS = 미세조정 모델의 예측 확률. 위험군: >0.66 고, 0.33~0.66 중, <0.33 저
  - 평가: Cox 모델 + Harrell C-index(bootstrap 1,000), ΔC-index, 10분위 보정 곡선
- 최신 버전(Metabolome-Transformer, 약 7개월 전 커밋): ../Metabolome-Transformer
  - STITCH 행렬을 쓰지 않음. 대사체별 의미 임베딩(249×768)을 FiLM 방식으로 토큰에 섞음
  - 입력 249개(NMR) 고정 → 우리 135개 데이터에 사전학습 가중치 재사용 불가
  - 미세조정 코드(finetune.py)는 참고용으로 유용(task current/future, pos_weight, 80:20 분할)

## 5. 열린 질문 (미팅에서 확인)
- 4기 이후 추적 자료를 쓸 수 있는지 (발생 예측 가능 여부)
- 대사증후군 정의: 고지혈증 치료자를 중성지방/HDL 기준 충족으로 볼지
- 결과 변수가 대사증후군 하나인지, 당뇨·고혈압 등 여러 질환인지
- GPU 서버 사양과 접근 방법, Diet Transformer 코드 인수 여부
- 발표 계획 문서(Claude Docs): https://claude.ai/artifact/UhGatck39DiSXup4R8qte6
