"""4단계: KoGES 대사체 135개 → PubChem CID → STITCH 5 화합물 ID 매핑과 전략별 매핑률.

실행: .venv/bin/python src/knowledge/map_stitch_ids.py (어느 폴더에서 실행해도 프로젝트 루트 기준)
입력
  - resources/knowledge_matrix/KoGES_대사체_STITCH_연결표.csv : 대사체 135개의 계열(기존 연결표)
  - data/external/9606.protein_chemical.links.detailed.v5.0.tsv.gz : STITCH 5 사람 단백질–화학물질 연결
  - data/external/chemical_chemical.links.detailed.v5.0.tsv.gz : STITCH 5 화학물질–화학물질 연결
  - data/external/9606.protein.info.v11.0.txt.gz : STRING v11.0 단백질 이름표(해석용)
  - PubChem PUG REST(이름 → CID, CID → 같은 연결 구조 CID). 화학물질 이름만 보낸다(개인정보 없음)
산출물
  - resources/knowledge_matrix/pubchem_cache.json : PubChem 조회 결과 캐시(다시 실행하면 네트워크 없이 같은 결과)
  - resources/knowledge_matrix/KoGES_STITCH_매핑_전략별.csv : 대사체 × 전략별 PubChem CID, STITCH ID, 단백질 연결 수
  - results/knowledge/mapping_runs/<실행ID>/mapping_rate.csv : 계열 × 전략 × 단계별 대사체 수(매핑률)
  - results/knowledge/mapping_runs/<실행ID>/class_candidates.csv : 지질 class 노드 후보와 연결 수
  - results/knowledge/mapping_runs/<실행ID>/class_node_links.csv : class 노드의 단백질 연결(≥400)과 근거 종류
  - results/knowledge/mapping_runs/<실행ID>/mapping_info.json : 입력·스크립트 지문, 패키지 버전

전략(docs/kogo_plan.md 4단계)
  - strict(엄격): 단일 화합물로 대응되는 것만. 기존 41개 + 아실카르니틴·lysoPC·SM(d18:1 골격 가정)을 이름으로 새로 찾음.
                  PC aa·PC ae(사슬 2개의 합)와 SM(OH)은 단일 화합물이 없어 연결하지 않는다.
  - class(class 노드): strict 결과에 더해, strict로 주 기준(≥700) 단백질 연결을 얻지 못한 지질을 지질 class 화합물에 연결.
                  PC aa → phosphatidylcholine, PC ae → ether PC(plasmalogen), lysoPC → lysophosphatidylcholine,
                  SM·SM(OH) → sphingomyelin
  - species(대표 분자종): strict 결과에 더해, strict로 주 기준(≥700) 단백질 연결을 얻지 못한 PC aa·PC ae를 탄소·이중결합 합에 맞는 분자 하나에 연결.
                  고르는 규칙은 REPRESENTATIVE_RULE 주석 참고(문헌 기반이 아닌 규칙, [판단])

매핑 단계(대사체마다)
  ① PubChem CID 확보 ② STITCH에 있음(단백질 또는 화학물질 연결 파일에 한 번이라도 나옴)
  ③ 사람 단백질 연결 combined_score ≥700이 1개 이상 ④ ≥400이 1개 이상

STITCH ID 고르기: 후보 CID마다 PubChem의 '같은 연결 구조(입체이성질체만 다름)' CID를 모두 모으고,
그중 STITCH에 있는 ID를 고른다. CIDm(입체이성질체를 합친 ID, MetaboLM과 같은 규칙)을 CIDs보다 우선하고,
같은 종류 안에서는 ≥700 연결 수, ≥400 연결 수, 전체 연결 수가 많은 순으로 고른다. [판단]
"""
import gzip
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src" / "preliminary"))
import run_record as rr  # noqa: E402  (실행 ID·지문·패키지 버전 기록 공통 함수)

LINK_TABLE = ROOT / "resources/knowledge_matrix/KoGES_대사체_STITCH_연결표.csv"
PROT = ROOT / "data/external/9606.protein_chemical.links.detailed.v5.0.tsv.gz"
CHEMCHEM = ROOT / "data/external/chemical_chemical.links.detailed.v5.0.tsv.gz"
CACHE = ROOT / "resources/knowledge_matrix/pubchem_cache.json"
DEGREE_CACHE = ROOT / "data/processed/stitch_chemical_degree.parquet"
# 단백질 ID(ENSP) → 유전자 이름. STITCH 5는 STRING v10 단백질을 쓰지만 v10 파일은 더 이상 배포되지 않아
# STRING v11.0 이름표를 쓴다(해석용 이름만 가져옴. 일부 ID는 이름이 없을 수 있다).
PROTEIN_INFO = ROOT / "data/external/9606.protein.info.v11.0.txt.gz"
OUT_MAP = ROOT / "resources/knowledge_matrix/KoGES_STITCH_매핑_전략별.csv"
RUNS = ROOT / "results/knowledge/mapping_runs"

STRATEGIES = ["strict", "class", "species"]
# 같은 연결 구조(입체이성질체) 묶음으로 넓히지 않는 대사체(위 EXISTING 주석 참고)
NO_EXPAND = {"lysoPC a C16:0"}
LIPID_FAMILIES = ["PC (diacyl)", "PC (acyl-alkyl)", "lysoPC", "SM", "SM (hydroxy)"]

# ---------------------------------------------------------------------------
# 1. 후보 CID와 이름
# ---------------------------------------------------------------------------
# 기존 41개: src/build_knowledge_matrix.py에서 확인한 CID(입체 구분 없는 번호, 입체 구분 번호).
# 기존 행렬과 같은 번호에서 출발한다.
EXISTING = {
    "Ala": (602, [5950]), "Arg": (232, [6322]), "Asn": (236, [6267]), "Asp": (424, [5960]),
    "Cit": (833, [9750]), "Gln": (738, [5961]), "Glu": (611, [33032]), "Gly": (750, []),
    "His": (773, [6274]), "Ile": (791, [6306]), "Leu": (857, [6106]), "Lys": (866, [5962]),
    "Met": (876, [6137]), "Orn": (389, [6262]), "Phe": (994, [6140]), "Pro": (614, [145742]),
    "Ser": (617, [5951]), "Thr": (205, [6288]), "Trp": (1148, [6305]), "Tyr": (1153, [6057]),
    "Val": (1182, [6287]), "Creatinine": (588, []), "Taurine": (1123, []), "Sarcosine": (1088, []),
    "Putrescine": (1045, []), "Spermidine": (1102, []), "Spermine": (1103, []), "Serotonin": (5202, []),
    "Kynurenine": (846, [161166]), "H1": (206, []), "C2": (1, []), "C3": (107738, []),
    "C8": (123701, []), "C16": (461, []),
    # lysoPC a C16:0: 기존 CID 86554는 구조는 16:0 lysoPC지만 PubChem 대표 이름이 "Lysolecithin"(lysoPC 전체의
    # 일반명)이라 STITCH 문헌 근거에 lysoPC 일반 지식이 모인다(2026-12-20 확인, docs/kogo_results.md 4단계).
    # 엄격 방식에서는 16:0만 가리키는 고유 번호 460602(1-palmitoyl-sn-glycero-3-phosphocholine)를 쓰고,
    # 같은 연결 구조 묶음으로 넓히지 않는다(넓히면 86554로 되돌아감). [결정 2026-12-20]
    "lysoPC a C16:0": (None, [460602]),
    "C0": (None, [10917]), "C4": (None, [213144]), "C5": (None, [6426851]), "Ac-Orn": (None, [439232]),
    "ADMA": (None, [123831]), "lysoPC a C18:0": (None, [497299]),
}

# 새로 찾는 단일 화합물(strict). 앞의 이름부터 시도하고 처음 찾힌 이름을 쓴다.
# SM Cx:y는 Biocrates 표기상 스핑고신 d18:1 골격에 붙은 N-아실 사슬로 본다(기존 연결표 메모와 같은 가정).
STRICT_NAMES = {
    # C14:1·C14:2: 일반명("tetradecenoylcarnitine" 등)으로 찾으면 분자식만 같고 아실카르니틴이 아닌 구조가 나와
    # (CID 129631631 등, 2026-12-20 CID 검증) 이중결합 위치를 밝힌 이름을 쓴다.
    "C14:1": ["cis-5-tetradecenoylcarnitine"],
    "C14:2": ["(5Z,8Z)-tetradecadienoylcarnitine"],
    "C18": ["stearoylcarnitine"],
    "C18:1": ["oleoylcarnitine"],
    "C18:2": ["linoleoylcarnitine"],
    "C7-DC": ["pimelylcarnitine"],
    "lysoPC a C16:1": ["1-(9Z-hexadecenoyl)-sn-glycero-3-phosphocholine", "LysoPC(16:1)"],
    "lysoPC a C17:0": ["1-heptadecanoyl-sn-glycero-3-phosphocholine", "LysoPC(17:0)"],
    "lysoPC a C18:1": ["1-(9Z-octadecenoyl)-sn-glycero-3-phosphocholine", "1-oleoyl-sn-glycero-3-phosphocholine"],
    "lysoPC a C18:2": ["1-(9Z,12Z-octadecadienoyl)-sn-glycero-3-phosphocholine", "LysoPC(18:2)"],
    "lysoPC a C20:3": ["1-(8Z,11Z,14Z-eicosatrienoyl)-sn-glycero-3-phosphocholine", "LysoPC(20:3)"],
    "lysoPC a C20:4": ["1-(5Z,8Z,11Z,14Z-eicosatetraenoyl)-sn-glycero-3-phosphocholine", "LysoPC(20:4)"],
    "SM C16:0": ["N-hexadecanoylsphingosine-1-phosphocholine", "N-palmitoylsphingomyelin"],
    "SM C16:1": ["N-(9Z-hexadecenoyl)-sphingosine-1-phosphocholine", "N-(9Z-hexadecenoyl)-sphing-4-enine-1-phosphocholine"],
    "SM C18:0": ["N-octadecanoylsphingosine-1-phosphocholine", "N-stearoylsphingomyelin"],
    "SM C18:1": ["N-(9Z-octadecenoyl)-sphingosine-1-phosphocholine", "N-oleoylsphingomyelin"],
    "SM C24:0": ["N-tetracosanoylsphingosine-1-phosphocholine", "N-lignoceroylsphingomyelin"],
    "SM C24:1": ["N-(15Z-tetracosenoyl)-sphingosine-1-phosphocholine", "N-nervonoylsphingomyelin",
                 "N-(15Z-tetracosenoyl)-sphing-4-enine-1-phosphocholine"],
    "SM C26:1": ["N-(17Z-hexacosenoyl)-sphingosine-1-phosphocholine", "N-(17Z-hexacosenoyl)-sphing-4-enine-1-phosphocholine"],
}

# 지질 class 노드 후보 이름(PubChem 이름 검색). 후보 중 STITCH 단백질 연결이 가장 많은 것을 class 노드로 쓴다.
CLASS_NAMES = {
    "PC (diacyl)": ["1,2-diacyl-sn-glycero-3-phosphocholine", "lecithin", "phosphatidylcholines"],
    "PC (acyl-alkyl)": ["plasmenylcholine", "1-O-alkyl-2-acyl-sn-glycero-3-phosphocholine",
                        "1-(1Z-alkenyl)-2-acyl-sn-glycero-3-phosphocholine", "plasmalogen"],
    "lysoPC": ["lysophosphatidylcholines", "lysolecithin", "1-acyl-sn-glycero-3-phosphocholine"],
    "SM": ["sphingomyelins", "sphingomyelin"],
    "SM (hydroxy)": ["sphingomyelins", "sphingomyelin"],
}

# 대표 분자종 규칙(REPRESENTATIVE_RULE). [판단] 문헌의 실제 존재비가 아니라, 사람 혈장 PC의 sn-1에 흔한
# 포화 사슬(16:0, 18:0)을 먼저 놓고 남는 사슬이 아래 지방산 목록에 있으면 그 조합을 쓰는 단순 규칙이다.
#   PC aa Cx:y: sn-1 = 16:0 → 18:0 → 18:1 → 14:0 순서로 시도, sn-2 = 나머지(목록에 있어야 함)
#   PC ae Cx:y: sn-1 = O-16:0(헥사데실 에테르) → O-18:0 → O-18:1, sn-2 = 나머지
#   SM(OH): 대표 분자종을 정하지 않음(수산화 위치 정보가 없음)
FA = {
    (12, 0): "dodecanoyl", (14, 0): "tetradecanoyl", (14, 1): "9Z-tetradecenoyl",
    (16, 0): "hexadecanoyl", (16, 1): "9Z-hexadecenoyl", (18, 0): "octadecanoyl", (18, 1): "9Z-octadecenoyl",
    (18, 2): "9Z,12Z-octadecadienoyl", (18, 3): "9Z,12Z,15Z-octadecatrienoyl", (20, 0): "eicosanoyl",
    (20, 1): "11Z-eicosenoyl", (20, 2): "11Z,14Z-eicosadienoyl", (20, 3): "8Z,11Z,14Z-eicosatrienoyl",
    (20, 4): "5Z,8Z,11Z,14Z-eicosatetraenoyl", (20, 5): "5Z,8Z,11Z,14Z,17Z-eicosapentaenoyl",
    (22, 0): "docosanoyl", (22, 1): "13Z-docosenoyl", (22, 4): "7Z,10Z,13Z,16Z-docosatetraenoyl",
    (22, 5): "7Z,10Z,13Z,16Z,19Z-docosapentaenoyl", (22, 6): "4Z,7Z,10Z,13Z,16Z,19Z-docosahexaenoyl",
    (24, 0): "tetracosanoyl", (24, 1): "15Z-tetracosenoyl", (26, 0): "hexacosanoyl",
}
ALKYL = {(16, 0): "hexadecyl", (18, 0): "octadecyl", (18, 1): "9Z-octadecenyl"}


def acyl(c, d, paren=True):
    n = FA[(c, d)]
    return f"({n})" if paren and ("Z" in n) else n


def representative_name(metabolite: str, family: str):
    """대표 분자종의 체계명 후보 목록과 사슬 조합(예: '16:0/20:4'). 규칙으로 못 정하면 ([], None).

    두 사슬이 같으면(예: 16:0/16:0) PubChem이 '1,2-di…' 형식으로만 등록한 경우가 있어 그 이름도 후보에 넣는다
    (예: DPPC = 1,2-dihexadecanoyl-sn-glycero-3-phosphocholine, 2026-12-20 CID 검증에서 발견).
    """
    m = re.search(r"C(\d+):(\d+)", metabolite)
    if not m or family not in ("PC (diacyl)", "PC (acyl-alkyl)"):
        return [], None
    c, d = int(m.group(1)), int(m.group(2))
    if family == "PC (diacyl)":
        for s1 in [(16, 0), (18, 0), (18, 1), (14, 0)]:
            s2 = (c - s1[0], d - s1[1])
            if s2 in FA:
                names = [f"1-{acyl(*s1, paren=False)}-2-{acyl(*s2)}-sn-glycero-3-phosphocholine"]
                if s1 == s2:
                    n = FA[s1]
                    names.append(f"1,2-di-({n})-sn-glycero-3-phosphocholine" if "Z" in n
                                 else f"1,2-di{n}-sn-glycero-3-phosphocholine")
                return names, f"{s1[0]}:{s1[1]}/{s2[0]}:{s2[1]}"
    else:
        for s1 in [(16, 0), (18, 0), (18, 1)]:
            s2 = (c - s1[0], d - s1[1])
            if s2 in FA:
                alk = ALKYL[s1]
                alk = f"({alk})" if "Z" in alk else alk
                return ([f"1-{alk}-2-{acyl(*s2)}-sn-glycero-3-phosphocholine"],
                        f"O-{s1[0]}:{s1[1]}/{s2[0]}:{s2[1]}")
    return [], None


# ---------------------------------------------------------------------------
# 2. PubChem 조회(캐시)
# ---------------------------------------------------------------------------
class PubChem:
    BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"

    def __init__(self, path: Path):
        self.path = path
        self.cache = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {"name": {}, "family": {}}
        self.n_requests = 0

    def _get(self, url):
        time.sleep(0.25)  # PubChem 안내: 초당 5회 이하
        self.n_requests += 1
        try:
            with urllib.request.urlopen(url, timeout=30) as r:
                return r.read().decode()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            raise

    def cids(self, name: str) -> list[int]:
        if name not in self.cache["name"]:
            t = self._get(f"{self.BASE}/name/{urllib.parse.quote(name)}/cids/TXT")
            self.cache["name"][name] = [int(x) for x in t.split()] if t else []
        return self.cache["name"][name]

    def family(self, cid: int) -> list[int]:
        """같은 분자의 PubChem 레코드 묶음: 같은 연결 구조(입체이성질체) + 같은 부모 화합물 연결 구조(전하 형태 등).

        same_connectivity만 쓰면 전하 형태가 다른 CID(예: 카르니틴 CID 85, 1-oleoyl-LPC CID 440164)가 빠져
        STITCH에 그 번호로 있는 대사체를 놓친다(2026-12-20 CID 검증에서 발견). 그래서 두 묶음을 합친다.
        """
        k = str(cid)
        if k not in self.cache["family"]:
            t = self._get(f"{self.BASE}/cid/{cid}/cids/TXT?cids_type=same_connectivity")
            self.cache["family"][k] = sorted({int(x) for x in t.split()} | {cid}) if t else [cid]
        self.cache.setdefault("parent_family", {})
        if k not in self.cache["parent_family"]:
            t = self._get(f"{self.BASE}/cid/{cid}/cids/TXT?cids_type=same_parent_connectivity")
            self.cache["parent_family"][k] = sorted({int(x) for x in t.split()}) if t else []
        return sorted(set(self.cache["family"][k]) | set(self.cache["parent_family"][k]))

    def save(self):
        self.path.write_text(json.dumps(self.cache, ensure_ascii=False, indent=1, sort_keys=True), encoding="utf-8")


# ---------------------------------------------------------------------------
# 3. STITCH 화합물별 연결 수 색인
# ---------------------------------------------------------------------------
def stitch_degree() -> pd.DataFrame:
    """화합물 ID(CIDm/CIDs + 8자리) → 사람 단백질 연결 수(전체, ≥400, ≥700)와 화학물질 파일 등장 여부.

    원본 파일 두 개를 한 번 읽어 data/processed/에 캐시한다(원본이 바뀌면 지문이 달라져 다시 만든다).
    """
    key = {"prot": rr.sha256(PROT), "chemchem": rr.sha256(CHEMCHEM)}
    meta = DEGREE_CACHE.with_suffix(".json")
    if DEGREE_CACHE.exists() and meta.exists() and json.loads(meta.read_text()) == key:
        return pd.read_parquet(DEGREE_CACHE)
    from collections import Counter
    n_all, n400, n700 = Counter(), Counter(), Counter()
    with gzip.open(PROT, "rt") as fh:
        next(fh)
        for line in fh:
            c = line[:12]
            s = int(line.rsplit("\t", 1)[1])
            n_all[c] += 1
            if s >= 400:
                n400[c] += 1
                if s >= 700:
                    n700[c] += 1
    in_chem = set()
    with gzip.open(CHEMCHEM, "rt") as fh:
        next(fh)
        for line in fh:
            in_chem.add(line[:12])
            in_chem.add(line[13:25])
    idx = sorted(set(n_all) | in_chem)
    df = pd.DataFrame({"n_all": [n_all.get(i, 0) for i in idx], "n400": [n400.get(i, 0) for i in idx],
                       "n700": [n700.get(i, 0) for i in idx], "in_chemchem": [i in in_chem for i in idx]},
                      index=pd.Index(idx, name="chemical"))
    DEGREE_CACHE.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(DEGREE_CACHE)
    meta.write_text(json.dumps(key))
    return df


def best_stitch_id(cids: list[int], pc: PubChem, deg: pd.DataFrame, expand: bool = True):
    """후보 CID들의 같은 연결 구조 묶음에서 STITCH ID 하나를 고른다. 없으면 None.
    expand=False면 후보 CID 자체만 본다."""
    found = []
    for cid in cids:
        for f in (pc.family(cid) if expand else [cid]):
            for p in ("CIDm", "CIDs"):
                sid = f"{p}{f:08d}"
                if sid in deg.index:
                    r = deg.loc[sid]
                    found.append((p == "CIDm", int(r.n700), int(r.n400), int(r.n_all), sid, cid))
    if not found:
        return None
    found.sort(reverse=True)
    return found[0]


# ---------------------------------------------------------------------------
# 4. 대사체 × 전략 매핑
# ---------------------------------------------------------------------------
def map_one(cids: list[int], pc, deg, note="", expand=True):
    rec = {"pubchem_cid": ";".join(map(str, cids)) if cids else "", "stitch_id": "", "chosen_cid": "",
           "n_all": 0, "n400": 0, "n700": 0, "in_chemchem": False, "note": note}
    if not cids:
        return rec
    b = best_stitch_id(cids, pc, deg, expand)
    if b:
        _, n700, n400, n_all, sid, cid = b
        rec.update(stitch_id=sid, chosen_cid=cid, n_all=n_all, n400=n400, n700=n700,
                   in_chemchem=bool(deg.loc[sid, "in_chemchem"]))
    return rec


def first_found(names, pc):
    for n in names:
        c = pc.cids(n)
        if c:
            return c, n
    return [], None


def node_links(nodes: dict, min_score: int = 400) -> pd.DataFrame:
    """class 노드 등 일부 화합물의 단백질 연결 목록(근거 종류별 점수, 유전자 이름). 매핑 품질 확인용."""
    names = pd.read_csv(PROTEIN_INFO, sep="\t", usecols=[0, 1]).set_index("protein_external_id")["preferred_name"]
    rows = []
    with gzip.open(PROT, "rt") as fh:
        next(fh)
        for line in fh:
            if line[:12] in nodes:
                p = line.rstrip("\n").split("\t")
                if int(p[6]) >= min_score:
                    rows.append({"노드": nodes[p[0]], "stitch_id": p[0], "단백질": p[1],
                                 "유전자": names.get(p[1], ""), "experimental": int(p[2]),
                                 "prediction": int(p[3]), "database": int(p[4]),
                                 "textmining": int(p[5]), "combined_score": int(p[6])})
    return pd.DataFrame(rows).sort_values(["노드", "combined_score"], ascending=[True, False])


def main():
    link = pd.read_csv(LINK_TABLE, encoding="utf-8-sig")
    metabolites = link["대사체(KoGES 열 이름)"].tolist()
    family = dict(zip(metabolites, link["계열"]))
    assert len(metabolites) == 135

    pc = PubChem(CACHE)
    deg = stitch_degree()

    # class 노드 고르기: 후보 이름마다 PubChem CID → STITCH ID, 단백질 ≥700 연결이 가장 많은 후보
    class_rows, class_node = [], {}
    for fam, names in CLASS_NAMES.items():
        best = None
        for n in names:
            cids = pc.cids(n)
            r = map_one(cids, pc, deg, note=n)
            class_rows.append({"계열": fam, "후보 이름": n, **r})
            if r["stitch_id"] and (best is None or (r["n700"], r["n400"], r["n_all"]) >
                                   (best["n700"], best["n400"], best["n_all"])):
                best = r
        class_node[fam] = best

    # 메모(근거) 작성용: 기존 연결표의 영문 이름, class 종류 이름
    eng = dict(zip(metabolites, link["연결할 화학물질 이름(영문)"]))
    # 연결표 영문 이름이 검색어로 쓸 수 없는 형태인 경우(설명이 붙었거나 PubChem에 없는 약칭)만 바꿔 검색한다
    eng.update({"H1": "D-Glucose",  # 연결표 표기 'D-Glucose (대표)'
                "lysoPC a C18:0": "1-octadecanoyl-sn-glycero-3-phosphocholine"})  # 연결표 표기 'LysoPC(18:0)'는 검색 결과 없음
    CLASS_LABEL = {
        "PC (diacyl)": "phosphatidylcholine(diacyl PC) 종류",
        "PC (acyl-alkyl)": "ether PC(plasmalogen) 종류",
        "lysoPC": "lysophosphatidylcholine 종류",
        "SM": "sphingomyelin 종류",
        "SM (hydroxy)": "sphingomyelin 종류",
    }
    NO_SINGLE = {
        "PC (diacyl)": "단일 화합물 없음: 사슬 2개의 탄소·이중결합 합으로 측정된 값(여러 분자의 합)",
        "PC (acyl-alkyl)": "단일 화합물 없음: 사슬 2개(에테르 1, 에스터 1)의 탄소·이중결합 합으로 측정된 값(여러 분자의 합)",
        "SM (hydroxy)": "단일 화합물 없음: 수산화 위치가 정해지지 않은 수산화 SM",
    }

    def where(rec):
        """후보 CID는 있는데 STITCH ID가 없으면 그 사실을 메모 끝에 붙인다."""
        return "" if rec["stitch_id"] or not rec["pubchem_cid"] else " → 이 CID(와 입체이성질체)가 STITCH에 없음"

    class_ids = {r["stitch_id"] for r in class_node.values() if r}
    rows = []
    for m in metabolites:
        fam = family[m]
        # strict
        if m in NO_EXPAND:
            flat, extra = EXISTING[m]
            s = map_one(extra, pc, deg, expand=False,
                        note="16:0 고유 CID 460602(1-palmitoyl-sn-glycero-3-phosphocholine)를 묶음 확장 없이 사용. "
                             "기존 연결표 CID 86554는 PubChem 대표 이름이 'Lysolecithin'(lysoPC 종류 일반명)이라 제외")
        elif m in EXISTING:
            # 기존 연결표의 영문 이름으로 PubChem 이름 검색을 다시 해서(2026-12-20) 그 결과와 연결표 CID를 함께 후보로 쓴다
            flat, extra = EXISTING[m]
            old = ([flat] if flat else []) + extra
            found = pc.cids(eng[m])
            same = bool(found) and bool(set(pc.family(found[0])) & set().union(*(set(pc.family(c)) for c in old)))
            cids = list(dict.fromkeys(found + old))
            if not found:
                how = f"PubChem 이름 검색어: '{eng[m]}' → 검색 결과 없음. 기존 연결표 CID {', '.join(map(str, old))} 사용"
            elif same:
                how = (f"PubChem 이름 검색어: '{eng[m]}' → CID {', '.join(map(str, found))}"
                       f"(기존 연결표 CID {', '.join(map(str, old))}와 같은 분자)")
            else:
                how = (f"PubChem 이름 검색어: '{eng[m]}' → CID {', '.join(map(str, found))}"
                       f"(기존 연결표 CID {', '.join(map(str, old))}와 다른 분자. 둘 다 후보로 사용)")
            s = map_one(cids, pc, deg, note=how + ". 이 번호들과 같은 분자의 다른 레코드 중에서 STITCH ID 선택")
        elif m in STRICT_NAMES:
            names = STRICT_NAMES[m]
            cids, used = first_found(names, pc)
            if used:
                s = map_one(cids, pc, deg, note=f"PubChem 이름 검색어: '{used}'")
                s["note"] += where(s)
            else:
                s = map_one([], pc, deg, note="PubChem 이름 검색 실패(시도한 이름: "
                                              + ", ".join(f"'{n}'" for n in names) + ")")
        else:
            s = map_one([], pc, deg, note=NO_SINGLE.get(fam, "단일 화합물 없음"))
        rows.append({"대사체": m, "계열": fam, "전략": "strict", **s})
        # class·species에서 strict 결과를 그대로 쓰는 조건: 주 기준(≥700) 단백질 연결이 하나라도 있음.
        # STITCH에는 있지만 ≥700 연결이 없는 지질(예: SM C18:0, lysoPC a C16:0 고유 번호)은
        # class·대표 분자종으로 바꾼다. [판단]
        strict_ok = bool(s["stitch_id"]) and s["n700"] > 0

        # class: strict로 ≥700 연결을 얻은 대사체와 비지질은 그대로, 나머지 지질만 class 노드
        if fam not in LIPID_FAMILIES:
            c = dict(s); c["note"] = "엄격 결과 사용(지질이 아니라 class 노드 대상 아님) | " + s["note"]
        elif strict_ok:
            c = dict(s); c["note"] = "엄격 결과 사용(단일 화합물에 ≥700 단백질 연결이 있음) | " + s["note"]
        elif class_node.get(fam):
            node = class_node[fam]
            c = dict(node)
            c["note"] = (f"class 노드: {CLASS_LABEL[fam]}로 취급. PubChem 검색어: '{node['note']}'. 찾은 "
                         f"CID {node['chosen_cid']} → {node['stitch_id']}(이 계열 후보 중 ≥700 단백질 연결이 가장 많음)")
        else:
            c = map_one([], pc, deg, note=f"class 노드 없음: {CLASS_LABEL[fam]}를 나타내는 검색어("
                                          + ", ".join(f"'{n}'" for n in CLASS_NAMES[fam]) + ") 중 STITCH에 있는 화합물 없음")
        rows.append({"대사체": m, "계열": fam, "전략": "class", **c})

        # species: strict로 ≥700 연결을 얻지 못한 PC aa·PC ae만 대표 분자종(그 밖의 계열은 strict 그대로)
        if fam not in ("PC (diacyl)", "PC (acyl-alkyl)"):
            sp = dict(s); sp["note"] = "엄격 결과 사용(대표 분자종은 PC aa·PC ae에만 적용) | " + s["note"]
        elif strict_ok:
            sp = dict(s)
        else:
            names, chains = representative_name(m, fam)
            rule = ("규칙: sn-1에 16:0→18:0→18:1→14:0 순으로 놓고 나머지 사슬이 지방산 목록에 있으면 선택"
                    if fam == "PC (diacyl)" else
                    "규칙: sn-1 에테르 사슬을 O-16:0→O-18:0→O-18:1 순으로 놓고 나머지 사슬이 지방산 목록에 있으면 선택")
            if names:
                cids, used = first_found(names, pc)
                tried = used or " / ".join(names)
                sp = map_one(cids, pc, deg, note=f"대표 분자종 {chains}({rule}). PubChem 검색어(체계명): '{tried}'"
                                                 + ("" if cids else " → PubChem에서 찾지 못함"))
                sp["note"] += where(sp)
                # 대표 분자종으로 찾은 번호가 class 노드와 같으면(PubChem이 종류 일반명으로 등록한 번호)
                # 그 분자만의 지식이 아니므로 고유 번호 없음으로 처리한다. [결정 2026-12-20]
                if sp["stitch_id"] and sp["stitch_id"] in class_ids:
                    sp = map_one([], pc, deg, note=f"대표 분자종 {chains}: 찾은 번호 {sp['stitch_id']}가 class 노드와 같아"
                                                   "(종류 일반명으로 등록된 번호) 분자종 고유 번호 없음으로 처리")
            else:
                sp = map_one([], pc, deg, note=f"대표 분자종을 정할 수 없음({rule}. 맞는 조합 없음)")
        rows.append({"대사체": m, "계열": fam, "전략": "species", **sp})

    pc.save()
    out = pd.DataFrame(rows)
    out.to_csv(OUT_MAP, index=False, encoding="utf-8-sig")

    # 매핑률 표: 계열 × 전략 × 단계
    out["①CID"] = out["pubchem_cid"].ne("")
    out["②STITCH"] = out["stitch_id"].ne("")
    out["③단백질≥700"] = out["n700"] > 0
    out["④단백질≥400"] = out["n400"] > 0
    stages = ["①CID", "②STITCH", "③단백질≥700", "④단백질≥400"]
    order = list(dict.fromkeys(link["계열"]))
    rate = (out.groupby(["전략", "계열"], sort=False)[stages].sum()
            .join(out.groupby(["전략", "계열"], sort=False).size().rename("대사체 수")))
    total = out.groupby("전략", sort=False)[stages].sum().join(out.groupby("전략", sort=False).size().rename("대사체 수"))
    total["계열"] = "합계"
    rate = pd.concat([rate.reset_index(), total.reset_index()], ignore_index=True)
    rate["계열"] = pd.Categorical(rate["계열"], order + ["합계"])
    rate["전략"] = pd.Categorical(rate["전략"], STRATEGIES)
    rate = rate.sort_values(["전략", "계열"])[["전략", "계열", "대사체 수"] + stages]

    # 단백질 행렬 크기 미리보기(5단계에서 정식으로 만듦): 전략·기준별 연결 대사체 수, 서로 다른 STITCH 화합물 수,
    # 단백질 수, 대사체×단백질 연결 칸 수. class 방식은 PC aa 노드(COX 구조 연결)를 뺀 버전도 함께 센다.
    chosen = set(out["stitch_id"]) - {""}
    prot_links = {}
    with gzip.open(PROT, "rt") as fh:
        next(fh)
        for line in fh:
            c = line[:12]
            if c in chosen:
                p = line.split("\t")
                prot_links.setdefault(c, []).append((p[1], int(p[6])))
    preview = []
    variants = [(st, out[out["전략"] == st]) for st in STRATEGIES]
    variants.insert(2, ("class(PC aa 제외)", out[(out["전략"] == "class") & (out["계열"] != "PC (diacyl)")]))
    for name, sub in variants:
        for th in (700, 400):
            ok = sub[sub[f"n{th}"] > 0]
            prots, cells = set(), 0
            for sid in ok["stitch_id"]:
                ps = {pr for pr, sc in prot_links.get(sid, []) if sc >= th}
                prots |= ps
                cells += len(ps)
            preview.append({"전략": name, "기준": f"≥{th}", "연결 대사체 수": len(ok),
                            "서로 다른 STITCH 화합물 수": ok["stitch_id"].nunique(),
                            "단백질 수": len(prots), "연결 칸 수": cells})

    run_id, run_dir = rr.new_run_dir(RUNS)
    rate.to_csv(run_dir / "mapping_rate.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(class_rows).to_csv(run_dir / "class_candidates.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(preview).to_csv(run_dir / "matrix_preview.csv", index=False, encoding="utf-8-sig")
    # class 노드의 단백질 연결(≥400)과 근거 종류: 매핑이 그 지질 class의 생물학을 담는지 확인
    nodes = {}
    for fam, r in class_node.items():
        if r:  # 같은 노드를 여러 계열이 쓰면 이름을 합친다(SM과 SM(OH))
            nodes[r["stitch_id"]] = f"{nodes[r['stitch_id']]} / {fam}" if r["stitch_id"] in nodes else fam
    links = node_links(nodes)
    links.to_csv(run_dir / "class_node_links.csv", index=False, encoding="utf-8-sig")
    channel = (links.assign(근거=lambda x: x[["experimental", "database", "textmining"]].idxmax(axis=1),
                            높은신뢰=lambda x: x["combined_score"] >= 700)
               .groupby(["노드", "높은신뢰", "근거"]).size().unstack(fill_value=0))
    rr.write_json(run_dir / "mapping_info.json", {
        "run_id": run_id,
        "script": rr.file_record(Path(__file__)),
        "inputs": [rr.file_record(p) for p in (LINK_TABLE, PROT, CHEMCHEM, CACHE, PROTEIN_INFO)],
        "output": rr.file_record(OUT_MAP),
        "pubchem_requests_this_run": pc.n_requests,
        **rr.environment(),
    })

    with pd.option_context("display.width", 200, "display.max_rows", 200):
        print(rate.to_string(index=False))
        print("\n[class 노드로 고른 화합물]")
        for fam, r in class_node.items():
            desc = f"{r['stitch_id']} ({r['note']}, 단백질 ≥700 {r['n700']}개)" if r else "없음"
            print(f"  {fam}: {desc}")
        print("\n[class 노드 연결의 주된 근거(연결 수)]")
        print(channel.to_string())
        print("\n[class 노드의 ≥700 연결 유전자]")
        for n, g in links[links["combined_score"] >= 700].groupby("노드"):
            print(f"  {n}: {', '.join(g['유전자'].replace('', '?').tolist())}")
        print("\n[단백질 행렬 크기 미리보기]")
        print(pd.DataFrame(preview).to_string(index=False))
    print(f"\n실행 ID: {run_id}, PubChem 요청 {pc.n_requests}회")
    print(f"저장: {rr.rel(OUT_MAP)}, {rr.rel(run_dir)}/")


if __name__ == "__main__":
    main()
