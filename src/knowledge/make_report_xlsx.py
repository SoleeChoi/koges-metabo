"""중간 보고(2026-12-20) 붙임 엑셀 만들기: 1~4단계(보고 문서에서는 매핑이 3절이라 매핑 시트 이름이 3_로 시작) 집계 결과를 시트별로 모은다(개인별 값 없음).
실행: .venv/bin/python src/knowledge/make_report_xlsx.py (프로젝트 루트에서)
입력: 빌드 20261220-001142, 매핑 실행 20261220-023950의 집계 파일, 주 분석 표본(기본 특성 집계용)
산출물: results/knowledge/report_20261220/KOGO_중간보고_20261220.xlsx
"""
import pandas as pd, numpy as np
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter
R="results/knowledge/mapping_runs/20261220-023950/"; B="results/preliminary/build_runs/20261220-001142/"
OUT="results/knowledge/report_20261220/KOGO_중간보고_20261220.xlsx"
F=Font(name="Arial",size=10); FB=Font(name="Arial",size=10,bold=True); FT=Font(name="Arial",size=12,bold=True)
HF=PatternFill("solid",fgColor="DDE6F0"); thin=Side(style="thin",color="BBBBBB")
wb=Workbook(); wb.remove(wb.active)
def sheet(name,title,df,note=None,pct=None,widths=None):
    ws=wb.create_sheet(name); ws["A1"]=title; ws["A1"].font=FT
    r0=3
    if note: ws["A2"]=note; ws["A2"].font=Font(name="Arial",size=9,italic=True); 
    cols=list(df.columns)+([p[0] for p in pct] if pct else [])
    for j,c in enumerate(cols,1):
        cell=ws.cell(r0,j,c); cell.font=FB; cell.fill=HF; cell.alignment=Alignment(wrap_text=True,vertical="center"); cell.border=Border(bottom=thin)
    for i,row in enumerate(df.itertuples(index=False),r0+1):
        for j,v in enumerate(row,1):
            if isinstance(v,(np.integer,)): v=int(v)
            elif isinstance(v,(np.floating,)): v=None if np.isnan(v) else float(v)
            elif isinstance(v,(np.bool_,)): v=bool(v)
            ws.cell(i,j,v).font=F
        if pct:
            for k,(h,num,den) in enumerate(pct):
                j=len(df.columns)+k+1
                nc=get_column_letter(list(df.columns).index(num)+1); dc=get_column_letter(list(df.columns).index(den)+1)
                c=ws.cell(i,j,f"=IF({dc}{i}=0,\"\",{nc}{i}/{dc}{i})"); c.number_format="0.0%"; c.font=F
    for j,c in enumerate(cols,1):
        w=(widths or {}).get(c, min(50,max(10,len(str(c))*1.6, *(len(str(x))*1.1 for x in df.iloc[:,j-1].head(200)) ) if j<=len(df.columns) else 12))
        ws.column_dimensions[get_column_letter(j)].width=w
    ws.freeze_panes=ws.cell(r0+1,1)
    return ws

# 안내
ws=wb.create_sheet("안내"); rows=[
("KOGO 초록 보완 작업 중간 보고 — 붙임 세부 결과",""),
("작성일","2026-12-20"),
("내용","모든 값은 집계값이며 개인별 값은 없습니다. 각 시트 2행에 원자료 출처(빌드·실행 ID)를 적었습니다."),
("",""),
("시트","내용"),
("1_정의단계별_유병률","대사증후군 정의를 연구실 선행 논문 기준으로 한 단계씩 바꿨을 때 인원·유병률 (빌드 20261220-001142)"),
("1_제외사유","대상자 제외 사유별 인원: 주 분석(선행 논문 방식)과 민감도 분석(판정 불가자만 제외)"),
("1_기본특성","주 분석 표본의 군별 나이·성별과 연구실 선행 논문 Table 1 비교"),
("1_판정변수","대사증후군 판정에 쓴 KoGES 3기 변수와 판정 규칙"),
("3_매핑률","대사체 계열 × 매핑 방식 × 단계별 대사체 수와 비율 (실행 20261220-023950)"),
("3_대사체별_매핑","대사체 135개 각각의 방식별 PubChem CID, STITCH 번호, 사람 단백질 연결 수"),
("3_class노드_후보","지질 class 노드 후보 화합물과 STITCH 연결 수"),
("3_class노드_연결","선택한 class 노드의 사람 단백질 연결(점수 ≥400)과 근거 종류별 점수"),
("3_대표분자종_상한","PC aa·PC ae의 가능한 모든 사슬 조합을 시도했을 때 STITCH에 있는 분자 수(상한)"),
("3_행렬크기","방식·기준별 대사체×단백질 행렬 크기 미리보기"),
("3_CID검증","매핑에 쓴 PubChem CID·STITCH 번호를 PubChem 이름·분자식·InChIKey로 대조한 판정(문제 없음/확인 필요/잘못됨)"),
("",""),
("용어","combined score: STITCH가 실험·DB·문헌·예측 근거를 합쳐 매긴 연결 신뢰점수(0~999). ≥700 높은 신뢰, ≥400 중간 신뢰"),
("","CIDm: 입체이성질체를 합친 STITCH 번호 / CIDs: 입체를 구분한 STITCH 번호(뒤 8자리가 PubChem CID)"),
("","엄격: 단일 화합물만 연결 / class 노드: 지질을 그 종류를 대표하는 화합물에 연결 / 대표 분자종: 사슬 합에 맞는 분자 하나에 연결"),
]
for i,(a,b) in enumerate(rows,1):
    ws.cell(i,1,a).font=FT if i==1 else (FB if a in ("시트","용어") or i in (2,3) else F); ws.cell(i,2,b).font=FB if a=="시트" else F
ws.column_dimensions["A"].width=24; ws.column_dimensions["B"].width=110

# 1. 정의 단계
ds=pd.read_csv(B+"definition_steps.csv").drop(columns=["항목","유병률(%)"])
lab={"v1":"이전 정의(공복혈당 ≥100, 치료 중만)","v2":"+ 공복혈당 >100","v3":"+ 고혈압·당뇨 진단 병력","main":"+ 현재 약물 복용(최종 정의)"}
ds["단계"]=[lab.get(s.split(":")[0], "최종 정의 + 선행 논문 제외 방식(주 분석)") for s in ds["세부"]]
ds=ds[["단계","인원","대사증후군"]]
ds.loc[len(ds)]=["참고: 연구실 선행 논문 보고값",2306,838]
sheet("1_정의단계별_유병률","정의 단계별 인원과 유병률",ds,"출처: results/preliminary/build_runs/20261220-001142/definition_steps.csv, 선행 논문 값은 원문",pct=[("유병률","대사증후군","인원")],widths={"단계":48})

# 1. 제외 사유
sm=pd.read_csv(B+"dataset_summary.csv")
ex=sm[sm["항목"].str.startswith("제외 사유")].copy()
ex["구분"]=ex["항목"].str.replace("제외 사유","").str.strip("()").str.replace("주 분석, Kim 방식","주 분석(연구실 선행 논문 방식)")
ex=ex.rename(columns={"세부":"사유","값":"인원(2,580명 중)"})[["구분","사유","인원(2,580명 중)"]]
ex["인원(2,580명 중)"]=ex["인원(2,580명 중)"].astype(int)
sheet("1_제외사유","대상자 제외 사유별 인원(사유는 겹칠 수 있음)",ex,"출처: results/preliminary/build_runs/20261220-001142/dataset_summary.csv",widths={"구분":34,"사유":60})

# 1. 기본 특성
d=pd.read_parquet("data/processed/preliminary_dataset.parquet")
g=d.groupby("mets")
bc=pd.DataFrame([
 ["인원",len(d),2306],["남자 수",int((d.AS3_SEX==1).sum()),1109],["여자 수",int((d.AS3_SEX==2).sum()),1197],
 ["대사증후군 수",int(d.mets.sum()),838],
 ["나이 평균, 대사증후군군(세)",round(d.loc[d.mets==1,"AS3_AGE"].mean(),2),58.33],["나이 표준편차, 대사증후군군",round(d.loc[d.mets==1,"AS3_AGE"].std(),2),8.81],
 ["나이 평균, 비대사증후군군(세)",round(d.loc[d.mets==0,"AS3_AGE"].mean(),2),55.62],["나이 표준편차, 비대사증후군군",round(d.loc[d.mets==0,"AS3_AGE"].std(),2),8.91],
 ["남자 수, 대사증후군군",int(((d.mets==1)&(d.AS3_SEX==1)).sum()),371],["남자 수, 비대사증후군군",int(((d.mets==0)&(d.AS3_SEX==1)).sum()),738],
],columns=["항목","현재 주 분석","연구실 선행 논문"])
ws=sheet("1_기본특성","주 분석 표본 기본 특성과 연구실 선행 논문 Table 1 비교",bc,"출처: 빌드 20261220-001142 주 분석 표본 집계, 선행 논문 원문 Table 1",widths={"항목":34,"현재 주 분석":16,"연구실 선행 논문":18})
n=ws.max_row+2
for k,(lab_,num,den) in enumerate([("대사증후군 비율",7,4),("남자 비율, 대사증후군군",12,7),("남자 비율, 비대사증후군군",13,None)]):
    r=n+k; ws.cell(r,1,lab_).font=F
    for col in "BC":
        if den: f=f"={col}{num}/{col}{den}"
        else: f=f"={col}13/({col}4-{col}7)"
        c=ws.cell(r,"BC".index(col)+2,f); c.number_format="0.0%"; c.font=F

# 1. 판정 변수
pv=pd.DataFrame([
 ["허리둘레","AS3_WAIST1~3 (AS3_21_ANTHRO)","3회 평균, 남 ≥90 / 여 ≥85 cm"],
 ["혈압","AS3_BPSIT2S/2D, AS3_BPSIT3S/3D (AS3_21_ANTHRO)","2·3회 평균, 수축기 ≥130 또는 이완기 ≥85"],
 ["혈압","AS3_TRTHT (AS3_07_TREAT)","고혈압 현재 치료 = 예(2)"],
 ["혈압","AS3_PDFHT (AS3_06_DISEASE)","1차 추적 이후 지난 2년간 고혈압 진단 = 예(2)"],
 ["혈압","AS3_DRUGHT·AS3_DRUGHTCU(안성), AS3_DRUGFHT·AS3_DRUGFHTCU(안산) (AS3_09_DRUG)","혈압약 복용 = 예 그리고 현재 지속 = 예"],
 ["혈당","AS3_GLU0 (AS3_20_BIOCHEM)","공복혈당 >100 mg/dL"],
 ["혈당","AS3_TRTDM (AS3_07_TREAT)","당뇨 현재 치료 = 예(2)"],
 ["혈당","AS3_PDFDM (AS3_06_DISEASE)","1차 추적 이후 지난 2년간 당뇨 진단 = 예(2)"],
 ["혈당","AS3_DRUGDM(CU)·AS3_DRUGINS(CU)(안성), AS3_DRUGFDM(CU)·AS3_DRUGFINS(CU)(안산) (AS3_09_DRUG)","경구 당뇨약 또는 인슐린 복용 = 예 그리고 현재 지속 = 예"],
 ["중성지방","AS3_TG (AS3_20_BIOCHEM)","≥150 mg/dL"],
 ["HDL","AS3_HDL (AS3_20_BIOCHEM)","남 <40 / 여 <50 mg/dL"],
 ["제외 기준","AS3_BMI (AS3_21_ANTHRO)","결측이면 제외(선행 논문 방식)"],
],columns=["구성요소","변수(탭)","판정 규칙"])
sheet("1_판정변수","대사증후군 판정에 쓴 변수와 규칙(5개 중 3개 이상이면 대사증후군)",pv,"변수 설명·코드값은 KoGES 3기 코드북 '공개 코드북' 시트로 확인. 특수 코드(66666, 77777, 99999)는 결측 처리",widths={"구성요소":12,"변수(탭)":70,"판정 규칙":50})

# 4. 매핑률
mr=pd.read_csv(R+"mapping_rate.csv")
mr["전략"]=mr["전략"].map({"strict":"엄격","class":"class 노드","species":"대표 분자종"})
mr=mr.rename(columns={"전략":"방식","①CID":"① PubChem CID","②STITCH":"② STITCH에 있음","③단백질≥700":"③ 단백질 ≥700","④단백질≥400":"④ 단백질 ≥400"})
sheet("3_매핑률","계열 × 방식 × 단계별 대사체 수",mr,"출처: results/knowledge/mapping_runs/20261220-023950/mapping_rate.csv. 비율 = ③ ÷ 대사체 수",pct=[("③ 비율","③ 단백질 ≥700","대사체 수"),("④ 비율","④ 단백질 ≥400","대사체 수")],widths={"방식":14,"계열":18})

# 4. 대사체별 매핑 (wide)
mm=pd.read_csv("resources/knowledge_matrix/KoGES_STITCH_매핑_전략별.csv")
mm["stitch_id"]=mm["stitch_id"].fillna("")
lbl={"strict":"엄격","class":"class","species":"대표분자종"}
parts=[]
for st in ["strict","class","species"]:
    s=mm[mm["전략"]==st].set_index(["대사체","계열"])[["pubchem_cid","stitch_id","n400","n700","note"]]
    s.columns=[f"{lbl[st]}_{c}" for c in ["PubChem CID","STITCH 번호","단백질≥400","단백질≥700","메모"]]
    parts.append(s)
wide=pd.concat(parts,axis=1).reset_index()
wide=wide.fillna("")
sheet("3_대사체별_매핑","대사체 135개의 방식별 매핑 결과",wide,"출처: resources/knowledge_matrix/KoGES_STITCH_매핑_전략별.csv(실행 20261220-023950). PubChem CID = 검색으로 얻은 후보(여러 개면 ';'로 구분). 단백질≥400·단백질≥700 = 그 STITCH 화합물과 신뢰점수(combined score) 400·700 이상으로 연결된 사람 단백질의 개수(0이면 연결 없음). 메모 = 번호를 정한 근거(검색어, class 종류, 대표 분자종 규칙)",widths={c:(28 if "메모" in c else 16) for c in wide.columns}|{"대사체":16,"계열":16})

# 4. class 후보/연결
cc=pd.read_csv(R+"class_candidates.csv")[["계열","후보 이름","pubchem_cid","stitch_id","n_all","n400","n700"]].fillna("")
cc.columns=["계열","후보 이름(PubChem 검색어)","PubChem CID","STITCH 번호","단백질 연결(전체)","단백질 ≥400","단백질 ≥700"]
sheet("3_class노드_후보","지질 class 노드 후보(계열마다 ≥700 연결이 가장 많은 후보를 선택)",cc,"출처: class_candidates.csv(실행 20261220-023950). STITCH 번호가 비어 있으면 STITCH에 없음",widths={"후보 이름(PubChem 검색어)":44})
cl=pd.read_csv(R+"class_node_links.csv").fillna("")
cl.columns=["노드","STITCH 번호","단백질(Ensembl)","유전자","실험(experimental)","예측(prediction)","DB(database)","문헌(textmining)","combined score"]
sheet("3_class노드_연결","선택한 class 노드의 사람 단백질 연결(combined score ≥400)",cl,"출처: class_node_links.csv(실행 20261220-023950). 유전자 이름은 STRING v11.0 이름표(빈칸은 이름 없음)",widths={"단백질(Ensembl)":24})

# 4. 상한
ub=pd.read_csv("results/knowledge/species_upper_bound.csv").fillna("")
sheet("3_대표분자종_상한","PC 사슬 합마다 가능한 모든 사슬 조합을 시도한 결과(대표 분자종 방식의 상한)",ub,"출처: results/knowledge/species_upper_bound.csv(src/knowledge/species_upper_bound.py). '예' 열: 조합(STITCH 번호, ≥700 연결 수)",widths={"예":80})

# 4. 행렬 크기
mp=pd.read_csv(R+"matrix_preview.csv")
mp["전략"]=mp["전략"].map({"strict":"엄격","class":"class 노드","class(PC aa 제외)":"class 노드(PC aa 제외)","species":"대표 분자종"})
mp=mp.rename(columns={"전략":"방식"})
sheet("3_행렬크기","대사체×단백질 행렬 크기 미리보기",mp,"출처: matrix_preview.csv(실행 20261220-023950). 연결 칸 수 = 점수 기준을 넘는 (대사체, 단백질) 쌍의 수",widths={"방식":24})
# 4. CID 검증
cv=pd.read_csv("results/knowledge/cid_verification/cid_verification.csv").fillna("")
keep=["대사체","계열","전략","기대_화합물","기대_분자식","chosen_cid","chosen_Title","chosen_분자식","stitch_id","stitch_Title","stitch_분자식","chosen_stitch_관계","n700","n400","판정","판정_이유"]
cv=cv[keep].rename(columns={"기대_화합물":"기대 화합물","기대_분자식":"기대 분자식","chosen_cid":"고른 CID","chosen_Title":"고른 CID의 PubChem 이름",
    "chosen_분자식":"고른 CID 분자식","stitch_id":"STITCH 번호","stitch_Title":"STITCH 번호 CID의 PubChem 이름","stitch_분자식":"STITCH 번호 분자식",
    "chosen_stitch_관계":"두 번호의 관계","n700":"단백질≥700","n400":"단백질≥400","판정_이유":"판정 이유"})
keep=list(cv.columns)
sheet("3_CID검증","매핑에 쓴 CID·STITCH 번호 검증(PubChem 이름·분자식·InChIKey·동의어 대조)",cv,
      "출처: results/knowledge/cid_verification/cid_verification.csv(src/knowledge/verify_cids.py, 2026-12-20 매핑 수정 후 재실행). 판정은 자동 점검 위에 화학적 검토를 덮은 것",
      widths={"판정 이유":90,"고른 CID의 PubChem 이름":40,"STITCH 번호 CID의 PubChem 이름":40,"기대 화합물":30})
wb.save(OUT); print(OUT)
