"""STITCH v5 detailed 파일로 KoGES 대사체 135×135 지식 행렬을 만든다 (MetaboLM v1.0.0 방식 재현).
실행: python src/build_knowledge_matrix.py (어느 폴더에서 실행해도 프로젝트 루트 기준 경로를 쓴다)
입력: data/external/chemical_chemical.links.detailed.v5.0.tsv.gz (STITCH v5 원본 파일 이름 그대로)
      data/raw/METABO_MetIDQ_2580.xlsx (대사체 열 이름만 읽는다)
비교(선택): 프로젝트 폴더와 같은 위치에 MetaboLM 저장소가 있으면 겹치는 대사체 쌍의 점수를 비교해 출력하고, 없으면 건너뛴다.
"""
import gzip, itertools, numpy as np, pandas as pd, openpyxl, csv
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
# 예전에는 "chemical_chemical_links_detailed_v5_0_tsv.gz"로 적혀 있어 STITCH에서 받은 원본 이름과 맞지 않았다
STITCH = ROOT / "data/external/chemical_chemical.links.detailed.v5.0.tsv.gz"
METABO = ROOT / "data/raw/METABO_MetIDQ_2580.xlsx"
OUT = ROOT / "resources/knowledge_matrix/KoGES_지식행렬_STITCH.csv"
METABOLM_C = ROOT.parent / "Qiu-Shizheng-MetaboLM-494df07/Pre-training/metabolomic_correlation_matrix.csv"
# (flat CID used as CIDm, extra stereo-specific CIDs)
ids = {"Ala":(602,[5950]),"Arg":(232,[6322]),"Asn":(236,[6267]),"Asp":(424,[5960]),"Cit":(833,[9750]),"Gln":(738,[5961]),
"Glu":(611,[33032]),"Gly":(750,[]),"His":(773,[6274]),"Ile":(791,[6306]),"Leu":(857,[6106]),"Lys":(866,[5962]),
"Met":(876,[6137]),"Orn":(389,[6262]),"Phe":(994,[6140]),"Pro":(614,[145742]),"Ser":(617,[5951]),"Thr":(205,[6288]),
"Trp":(1148,[6305]),"Tyr":(1153,[6057]),"Val":(1182,[6287]),"Creatinine":(588,[]),"Taurine":(1123,[]),
"Sarcosine":(1088,[]),"Putrescine":(1045,[]),"Spermidine":(1102,[]),"Spermine":(1103,[]),"Serotonin":(5202,[]),
"Kynurenine":(846,[161166]),"H1":(206,[]),"C2":(1,[]),"C3":(107738,[]),"C8":(123701,[]),"C16":(461,[]),
"lysoPC a C16:0":(86554,[]),
"C0":(None,[10917]),"C4":(None,[213144]),"C5":(None,[6426851]),"Ac-Orn":(None,[439232]),"ADMA":(None,[123831]),
"lysoPC a C18:0":(None,[497299])}
num2 = {}
for n,(f,ex) in ids.items():
    for c in ([f] if f else []) + ex: num2.setdefault(c, set()).add(n)
mm = {}; anyp = {}   # CIDm-CIDm scores ; any-prefix scores
with gzip.open(STITCH,"rt") as fh:
    next(fh)
    for line in fh:
        p = line.rstrip("\n").split("\t"); a,b = int(p[0][4:]), int(p[1][4:])
        if a not in num2 or b not in num2: continue
        s = int(p[6])
        if s < 150: continue
        for x in num2[a]:
            for y in num2[b]:
                if x == y: continue
                k = tuple(sorted((x,y)))
                anyp[k] = max(anyp.get(k,0), s)
                if p[0][:4]=="CIDm" and p[1][:4]=="CIDm" and a==ids[x][0] and b==ids[y][0]:
                    mm[k] = max(mm.get(k,0), s)
wb = openpyxl.load_workbook(METABO, read_only=True)
names = [c for c in next(wb.worksheets[0].iter_rows(max_row=1, values_only=True)) if c][1:]
M = pd.DataFrame(0.0, index=names, columns=names)
src = {}
for k in anyp:
    x,y = k
    if ids[x][0] and ids[y][0]: s = mm.get(k,0); how="CIDm"
    else: s = anyp[k]; how="보완"
    if s: M.loc[x,y]=M.loc[y,x]=s/1000; src[k]=how
M.to_csv(OUT)
v=M.values; off=v[~np.eye(len(v),dtype=bool)]; deg=(M>0).sum(axis=1)
print("linked metabolites:", int((deg>0).sum()), "pairs:", int((off>0).sum()/2), "range:", off[off>0].min(), off.max(), "| 보완 pairs:", sum(1 for h in src.values() if h=="보완"))
# compare with MetaboLM overlap (MetaboLM 저장소가 없으면 비교를 건너뛴다)
if not METABOLM_C.exists():
    print("MetaboLM 행렬이 없어 비교를 건너뜀:", METABOLM_C); raise SystemExit(0)
R = pd.read_csv(METABOLM_C, index_col=0)
ov = {"Alanine":"Ala","Glutamine":"Gln","Glycine":"Gly","Histidine":"His","Isoleucine":"Ile","Leucine":"Leu","Phenylalanine":"Phe","Tyrosine":"Tyr","Valine":"Val","Creatinine":"Creatinine","Glucose":"H1"}
eq=tot=0; diff=[]
for (a,ka),(b,kb) in itertools.combinations(ov.items(),2):
    tot+=1; r=round(R.loc[a,b]*1000); o=round(M.loc[ka,kb]*1000)
    if r==o: eq+=1
    else: diff.append((a,b,r,o))
print("MetaboLM overlap exact:", eq, "/", tot); [print(d) for d in diff]
print(deg[deg>0].sort_values(ascending=False).to_dict())
