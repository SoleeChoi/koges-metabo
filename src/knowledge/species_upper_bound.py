"""4단계 보조: 대표 분자종 방식의 상한 확인.

PC aa·PC ae의 사슬 합(예: C36:2)마다 map_stitch_ids.py의 지방산 목록으로 만들 수 있는 모든 사슬 조합을
PubChem에서 찾고, STITCH 5에 있는 분자가 있는지 센다. "어떤 조합을 대표로 골라도 최대 몇 개가 연결되는가"를
보기 위한 것이다(대표 분자종을 문헌 존재비로 고를지 판단하는 근거).
실행: .venv/bin/python src/knowledge/species_upper_bound.py (map_stitch_ids.py를 먼저 실행한 뒤. STITCH 색인과 class 노드 번호를 거기서 가져온다)
산출물: results/knowledge/species_upper_bound.csv
"""
import sys, re, pandas as pd
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src/knowledge")); sys.path.insert(0, str(ROOT / "src/preliminary"))
import map_stitch_ids as M
pc = M.PubChem(M.CACHE)
deg = M.stitch_degree()
link = pd.read_csv(M.LINK_TABLE, encoding="utf-8-sig")
mapping = pd.read_csv(M.OUT_MAP, encoding="utf-8-sig")  # map_stitch_ids.py를 먼저 실행해야 함
class_ids = set(mapping.loc[mapping["note"].fillna("").str.startswith("class 노드:"), "stitch_id"].dropna())
rows=[]
for m, fam in zip(link["대사체(KoGES 열 이름)"], link["계열"]):
    if fam not in ("PC (diacyl)", "PC (acyl-alkyl)"): continue
    c, d = map(int, re.search(r"C(\d+):(\d+)", m).groups())
    combos=[]
    if fam=="PC (diacyl)":
        for a in M.FA:
            b=(c-a[0], d-a[1])
            if b in M.FA:
                names=[f"1-{M.acyl(*a, paren=False) if 'Z' not in M.FA[a] else '('+M.FA[a]+')'}-2-{M.acyl(*b)}-sn-glycero-3-phosphocholine"]
                if a==b:  # 두 사슬이 같으면 PubChem이 '1,2-di…' 이름으로만 등록한 경우가 있음(예: DPPC)
                    n=M.FA[a]; names.append(f"1,2-di-({n})-sn-glycero-3-phosphocholine" if "Z" in n else f"1,2-di{n}-sn-glycero-3-phosphocholine")
                combos.append((names, f"{a[0]}:{a[1]}/{b[0]}:{b[1]}"))
    else:
        for a,alk in M.ALKYL.items():
            b=(c-a[0], d-a[1])
            if b in M.FA:
                al=f"({alk})" if "Z" in alk else alk
                combos.append(([f"1-{al}-2-{M.acyl(*b)}-sn-glycero-3-phosphocholine"], f"O-{a[0]}:{a[1]}/{b[0]}:{b[1]}"))
    n_cid=0; hits=[]
    for names, ch in combos:
        cids, _ = M.first_found(names, pc)
        if not cids: continue
        n_cid+=1
        b=M.best_stitch_id(cids, pc, deg)
        # class 노드와 같은 번호(종류 일반명으로 등록)는 분자종 고유 번호가 아니므로 세지 않는다(map_stitch_ids.py와 같은 규칙)
        if b and b[4] not in class_ids: hits.append((ch, b[4], b[1], b[2]))
    rows.append({"대사체":m,"계열":fam,"조합 수":len(combos),"PubChem 있는 조합":n_cid,"STITCH 있는 조합":len(hits),
                 "≥700 있는 조합":sum(h[2]>0 for h in hits),"예":"; ".join(f"{h[0]}({h[1]}, ≥700 {h[2]})" for h in hits)})
pc.save()
df=pd.DataFrame(rows)
out = ROOT / "results/knowledge/species_upper_bound.csv"; out.parent.mkdir(parents=True, exist_ok=True)
df.to_csv(out, index=False, encoding="utf-8-sig")
print(df.groupby("계열")[["조합 수","PubChem 있는 조합","STITCH 있는 조합","≥700 있는 조합"]].sum())
print("STITCH에 조합이 하나라도 있는 대사체:", df.groupby("계열").apply(lambda g:(g["STITCH 있는 조합"]>0).sum()).to_dict())
print("≥700 조합이 하나라도 있는 대사체:", df.groupby("계열").apply(lambda g:(g["≥700 있는 조합"]>0).sum()).to_dict())
print(df[df["STITCH 있는 조합"]>0][["대사체","예"]].to_string(index=False))
print("PubChem 요청", pc.n_requests)
