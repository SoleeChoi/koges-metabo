"""KoGES 대사체 → PubChem CID → STITCH ID 매핑 검증표.

목적
  map_stitch_ids.py가 만든 매핑표(대사체 × 전략)의 PubChem CID와 STITCH ID가 Biocrates p180 키트에서
  그 대사체가 뜻하는 화합물과 화학적으로 맞는지 한 행씩 확인한다. PubChem에서 대표 이름(Title), 분자식,
  IUPAC 이름, InChIKey, 대표 동의어를 받아 아래를 따진다.
    - 분자식이 기대 분자식(계열·사슬 길이로 계산)과 같은가
    - chosen_cid(후보 CID)와 STITCH ID의 숫자 CID가 같은 분자의 입체이성질체 관계인가
      (InChIKey 앞 14자 = 원자 연결 구조가 같은가)
    - STITCH ID의 대표 이름이 종류 일반명(Lysolecithin, Sphingomyelin 등)이라 지식이 섞일 위험이 있는가
    - class 노드 행은 "종류 대표로서 적절한가"
  자동 점검 결과에 사람이 화학적으로 검토한 판정(MANUAL)을 덮어 최종 판정(문제 없음/확인 필요/잘못됨)을 낸다.
  매핑 자체는 고치지 않는다. 첫 검증(2026-12-20)의 제안은 map_stitch_ids.py에 반영했고, 그 상태에 맞춰 MANUAL 판정을 갱신했다.

실행
  .venv/bin/python -I src/knowledge/verify_cids.py   (어느 폴더에서 실행해도 프로젝트 루트 기준)
  처음 실행할 때만 PubChem PUG REST를 조회하고(초당 5회 이하), 결과를 캐시에 저장한다.
  다시 실행하면 캐시만 읽어 네트워크 없이 같은 결과가 나온다.

입력
  - resources/knowledge_matrix/KoGES_STITCH_매핑_전략별.csv : 대사체 × 전략별 pubchem_cid, chosen_cid, stitch_id, 연결 수
  - resources/knowledge_matrix/KoGES_대사체_STITCH_연결표.csv : 기존 연결표(영문 이름, 사용한 CID, 연결 수준, 메모)
  - data/processed/stitch_chemical_degree.parquet : map_stitch_ids.py가 STITCH 5 공개 파일로 만든 화합물별 사람 단백질
    연결 수 색인(개인정보 없음). 없으면 대안 STITCH ID 점검과 고칠 후보 표의 STITCH 열을 건너뛴다
  - PubChem PUG REST: /compound/cid/{cids}/property/Title,MolecularFormula,IUPACName,InChIKey,Charge/JSON,
                      /compound/cid/{cids}/synonyms/JSON,
                      /compound/cid/{cid}/cids/JSON?cids_type=same_parent_connectivity (전하·염 형태 포함 묶음)
                      (화학물질 번호만 보낸다. 개인정보 없음)

산출물
  - resources/knowledge_matrix/pubchem_property_cache.json : PubChem 속성·동의어 캐시
  - results/knowledge/cid_verification/cid_verification.csv : (대사체, 전략) 행별 검증표
  - results/knowledge/cid_verification/cid_verification_summary.md : 판정별 개수, 확인 필요·잘못됨 목록, 고칠 후보
  - results/knowledge/cid_verification/cid_suggestions.csv : 매핑을 고칠 때 검토할 CID 후보와 STITCH ID(제안만)
"""
import json
import re
import time
import urllib.error
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
MAP = ROOT / "resources/knowledge_matrix/KoGES_STITCH_매핑_전략별.csv"
LINK_TABLE = ROOT / "resources/knowledge_matrix/KoGES_대사체_STITCH_연결표.csv"
PROP_CACHE = ROOT / "resources/knowledge_matrix/pubchem_property_cache.json"
OUT_DIR = ROOT / "results/knowledge/cid_verification"

BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid"
PROPS = "Title,MolecularFormula,IUPACName,InChIKey,Charge"
N_SYN_KEEP = 30   # 캐시에 남길 동의어 수(PubChem 순서 = 대표성 순)
N_SYN_SHOW = 5    # 검증표에 보일 동의어 수
BATCH = 50


# ---------------------------------------------------------------------------
# 1. PubChem 속성·동의어 조회(캐시)
# ---------------------------------------------------------------------------
class PropertyCache:
    def __init__(self, path: Path):
        self.path = path
        self.data = (json.loads(path.read_text(encoding="utf-8")) if path.exists()
                     else {"property": {}, "synonyms": {}})
        self.n_requests = 0

    def _get(self, url):
        time.sleep(0.3)  # PubChem 안내: 초당 5회 이하
        self.n_requests += 1
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return json.loads(r.read().decode())
        except urllib.error.HTTPError as e:
            if e.code in (400, 404):
                return None
            raise

    def fetch(self, cids):
        cids = sorted({int(c) for c in cids})
        for kind in ("property", "synonyms"):
            todo = [c for c in cids if str(c) not in self.data[kind]]
            for i in range(0, len(todo), BATCH):
                chunk = todo[i:i + BATCH]
                got = self._fetch_chunk(kind, chunk)
                if got is None and len(chunk) > 1:  # 묶음 조회 실패 → 하나씩
                    got = {}
                    for c in chunk:
                        got.update(self._fetch_chunk(kind, [c]) or {})
                got = got or {}
                for c in chunk:
                    self.data[kind][str(c)] = got.get(c, {} if kind == "property" else [])
        self.save()

    def _fetch_chunk(self, kind, chunk):
        ids = ",".join(map(str, chunk))
        if kind == "property":
            j = self._get(f"{BASE}/{ids}/property/{PROPS}/JSON")
            if j is None:
                return None
            return {int(p["CID"]): {k: p.get(k) for k in PROPS.split(",")}
                    for p in j.get("PropertyTable", {}).get("Properties", [])}
        j = self._get(f"{BASE}/{ids}/synonyms/JSON")
        if j is None:
            return None
        return {int(p["CID"]): p.get("Synonym", [])[:N_SYN_KEEP]
                for p in j.get("InformationList", {}).get("Information", [])}

    def prop(self, cid):
        return self.data["property"].get(str(cid), {}) if cid else {}

    def syn(self, cid):
        return self.data["synonyms"].get(str(cid), []) if cid else []

    def save(self):
        self.path.write_text(json.dumps(self.data, ensure_ascii=False, indent=1, sort_keys=True), encoding="utf-8")

    def parent_family(self, cid):
        """같은 '부모 화합물 연결 구조' CID 묶음(전하·염 형태까지 포함). map_stitch_ids.py의 same_connectivity
        묶음은 전하 형태가 다른 CID(예: 카르니틴 CID 85, C7H16NO3+)를 놓치므로 대안 STITCH ID를 찾는 데 쓴다."""
        k = str(cid)
        fam = self.data.setdefault("parent_family", {})
        if k not in fam:
            time.sleep(0.3)
            self.n_requests += 1
            try:
                with urllib.request.urlopen(f"{BASE}/{cid}/cids/JSON?cids_type=same_parent_connectivity",
                                            timeout=60) as r:
                    ids = json.loads(r.read().decode()).get("IdentifierList", {}).get("CID", [])
            except urllib.error.HTTPError as e:
                if e.code not in (400, 404):
                    raise
                ids = []
            fam[k] = sorted(set(ids) | {int(cid)})
        return fam[k]


# ---------------------------------------------------------------------------
# 2. Biocrates p180 표기 → 기대 화합물·분자식
# ---------------------------------------------------------------------------
FIXED = {  # 대사체: (기대 화합물, 분자식)
    "C0": ("L-카르니틴", "C7H15NO3"), "C2": ("아세틸카르니틴", "C9H17NO4"),
    "C3": ("프로피오닐카르니틴", "C10H19NO4"), "C4": ("부티릴/이소부티릴카르니틴", "C11H21NO4"),
    "C5": ("이소발레릴/2-메틸부티릴/발레릴카르니틴", "C12H23NO4"), "C7-DC": ("피멜릴카르니틴", "C14H25NO6"),
    "Ala": ("L-알라닌", "C3H7NO2"), "Arg": ("L-아르기닌", "C6H14N4O2"), "Asn": ("L-아스파라긴", "C4H8N2O3"),
    "Asp": ("L-아스파르트산", "C4H7NO4"), "Cit": ("L-시트룰린", "C6H13N3O3"), "Gln": ("L-글루타민", "C5H10N2O3"),
    "Glu": ("L-글루탐산", "C5H9NO4"), "Gly": ("글리신", "C2H5NO2"), "His": ("L-히스티딘", "C6H9N3O2"),
    "Ile": ("L-이소류신", "C6H13NO2"), "Leu": ("L-류신", "C6H13NO2"), "Lys": ("L-라이신", "C6H14N2O2"),
    "Met": ("L-메티오닌", "C5H11NO2S"), "Orn": ("L-오르니틴", "C5H12N2O2"), "Phe": ("L-페닐알라닌", "C9H11NO2"),
    "Pro": ("L-프롤린", "C5H9NO2"), "Ser": ("L-세린", "C3H7NO3"), "Thr": ("L-트레오닌", "C4H9NO3"),
    "Trp": ("L-트립토판", "C11H12N2O2"), "Tyr": ("L-티로신", "C9H11NO3"), "Val": ("L-발린", "C5H11NO2"),
    "Ac-Orn": ("N-아세틸오르니틴", "C7H14N2O3"), "ADMA": ("비대칭 디메틸아르기닌", "C8H18N4O2"),
    "Creatinine": ("크레아티닌", "C4H7N3O"), "Kynurenine": ("L-키누레닌", "C10H12N2O3"),
    "Putrescine": ("푸트레신", "C4H12N2"), "Sarcosine": ("사르코신", "C3H7NO2"),
    "Serotonin": ("세로토닌", "C10H12N2O"), "Spermidine": ("스페르미딘", "C7H19N3"),
    "Spermine": ("스페르민", "C10H26N4"), "Taurine": ("타우린", "C2H7NO3S"),
    "H1": ("헥소스 합(포도당으로 대신)", "C6H12O6"),
}


def chain(m):
    r = re.search(r"C(\d+):(\d+)", m)
    if r:
        return int(r.group(1)), int(r.group(2))
    r = re.fullmatch(r"C(\d+)", m)
    return (int(r.group(1)), 0) if r else None


def expected(m: str, fam: str):
    """(기대 화합물 설명, 기대 분자식). 계열·사슬 길이로 계산한다."""
    if m in FIXED:
        return FIXED[m]
    cd = chain(m)
    if cd is None:
        return "", ""
    c, d = cd
    if fam == "아실카르니틴":
        return f"{c}:{d} 아실카르니틴(O-아실 에스터)", f"C{7 + c}H{13 + 2 * c - 2 * d}NO4"
    if fam == "lysoPC":
        return f"LPC {c}:{d}(사슬 1개)", f"C{8 + c}H{18 + 2 * c - 2 * d}NO7P"
    if fam == "SM":
        return f"SM d18:1/{c}:{d}(스핑고신에 N-아실)", f"C{23 + c}H{47 + 2 * c - 2 * d}N2O6P"
    if fam == "SM (hydroxy)":
        return f"수산화 SM(사슬 합 {c}:{d})", f"C{23 + c}H{47 + 2 * c - 2 * d}N2O7P"
    if fam == "PC (diacyl)":
        return f"다이아실 PC(두 사슬 합 {c}:{d})", f"C{8 + c}H{16 + 2 * c - 2 * d}NO8P"
    if fam == "PC (acyl-alkyl)":
        return f"알킬-아실 PC(두 사슬 합 {c}:{d})", f"C{8 + c}H{18 + 2 * c - 2 * d}NO7P"
    return "", ""


def parse_formula(f):
    """'C7H16NO3+' → ({'C':7,'H':16,'N':1,'O':3}, +1)"""
    if not f:
        return None, 0
    charge = 0
    m = re.search(r"([+-])(\d*)$", f)
    if m:
        charge = (1 if m.group(1) == "+" else -1) * int(m.group(2) or 1)
        f = f[:m.start()]
    cnt = {}
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", f):
        cnt[el] = cnt.get(el, 0) + int(n or 1)
    return cnt, charge


def formula_match(actual, exp):
    """같으면 '같음', 양성자 수만 전하만큼 다르면 '같음(전하 형태)', 아니면 '다름'."""
    a, q = parse_formula(actual)
    e, _ = parse_formula(exp)
    if a is None or not e:
        return ""
    if a == e:
        return "같음"
    a2 = dict(a)
    a2["H"] = a2.get("H", 0) - q
    return "같음(전하 형태)" if a2 == e else "다름"


GENERIC = re.compile(r"^(lysolecithins?|lecithins?|sphingomyelins?|phosphatidylcholines?|lysophosphatidylcholines?|"
                     r"[12]-lysophosphatidylcholines?|plasmalogens?|asolectin|hexoses?|hexopyranoses?|"
                     r"lecithins?,\s*soya|phosphatidylcholines?,\s*soya|soybean phosphatidylcholine|"
                     r"1,2-diacyl-sn-glycero-3-phosphocholine)$", re.I)


def generic_names(prop, syns):
    """대표 이름(Title)과 앞쪽 동의어 중 종류 일반명."""
    names = [prop.get("Title") or ""] + syns[:N_SYN_SHOW]
    return [n for n in dict.fromkeys(names) if n and GENERIC.match(n.strip())]


def structure_check(fam, iupac):
    """IUPAC 이름으로 본 골격 점검. 문제가 있으면 이유 문자열."""
    if not iupac:
        return ""
    if fam == "아실카르니틴" and "(trimethylazaniumyl)methyl" in iupac and "oxo" in iupac:
        return "O-아실 에스터가 아닌 C-아실(케톤) 구조로 등록된 레코드"
    if fam == "PC (acyl-alkyl)" and "enoxy" in iupac.split("propyl")[0] and "hexadecoxy" not in iupac \
            and "octadecoxy" not in iupac:
        return "알킬 에테르가 아님(비닐 에테르 등)"
    return ""


# ---------------------------------------------------------------------------
# 3. 사람이 검토한 판정(자동 점검보다 우선). 키: (대사체, 전략) 또는 (대사체, "*")
#    근거: PubChem Title·IUPAC·InChIKey·동의어(2026-12-20 조회), STITCH 5 단백질 연결 수, Biocrates p180 표기
# ---------------------------------------------------------------------------
MANUAL = {
    ("C14:1", "*"): ("문제 없음",
                     "CID 22833575(cis-5-tetradecenoylcarnitine, 카르니틴 O-아실 에스터)로 맞다. 2026-12-20 수정 전에는 "
                     "일반명 'tetradecenoylcarnitine' 검색으로 분자식만 같은 잘못된 구조(CID 129631631·145391111)를 썼다. "
                     "STITCH CIDm22833575는 화학물질 파일에만 있고 사람 단백질 연결은 0"),
    ("C14:2", "*"): ("문제 없음",
                     "CID 71464539((5Z,8Z)-tetradecadienoylcarnitine)로 맞다. 2026-12-20 수정 전에는 분자식만 같은 잘못된 "
                     "구조(CID 129691756·156963709)를 썼다. STITCH에는 없음"),
    ("C0", "*"): ("문제 없음",
                  "CID 10917(L-카르니틴)에서 출발해 같은 부모 화합물 묶음의 전하 형태 CID 85 → 입체 합친 ID CIDm00000085를 "
                  "썼다(2026-12-20 수정. 수정 전 CIDs00010917은 ≥700 16개, 지금 25개)"),
    ("C4", "*"): ("문제 없음",
                  "연결표 CID 213144(Butyryl-L-carnitine, 3R)와 STITCH 번호 213114(현재 PubChem에서는 3S, "
                  "Butyryl-D-carnitine)는 InChIKey 앞 14자(QWYFHHGCZUCMBN)가 같은 입체이성질체다. CIDm은 입체를 합친 "
                  "ID라 번호가 어느 거울상의 CID든 '부티릴카르니틴' 하나를 뜻한다. 같은 묶음의 CIDs00213144(L형)·"
                  "CIDs00439829(입체 미지정)와 연결 수도 거의 같다(전체 54~57, ≥700 1). C4의 다른 구성 성분 "
                  "이소부티릴카르니틴(CIDm00168379)은 ≥400 연결이 0이라 바꿀 이유가 없다"),
    ("C5", "*"): ("문제 없음",
                  "이소발레릴카르니틴(대표 물질). 후보 6426851(입체 미지정)과 STITCH 번호 169235(3R)는 같은 원자 연결. "
                  "C5의 다른 구성 성분(발레릴 CIDm06426903, 2-메틸부티릴 CIDm06426901)은 ≥400 연결 0"),
    ("H1", "*"): ("문제 없음",
                  "CID 206의 대표 이름 'Hexose'는 종류 일반명이지만, H1 자체가 헥소스 합이라 뜻이 맞다. "
                  "CIDm00000206은 입체를 합친 ID라 포도당·갈락토스·만노스 등 헥소피라노스가 모두 한 노드에 모인다"),
    ("lysoPC a C18:0", "*"): ("확인 필요",
                              "구조는 맞다(497299 = 1-stearoyl-sn-GPC, STITCH CIDm00086556 = 같은 원자 연결). "
                              "다만 86556의 앞쪽 동의어에 '2-Lysophosphatidylcholine'(종류 일반명)이 있어 lysoPC 일반 지식이 "
                              "섞였을 수 있다. 사람 단백질 ≥400 연결 7개 중 6개가 텍스트마이닝(GJA1·GJC2 등 간극 연접)이고 "
                              "실험 근거는 GM2A 1개. 86554(Lysolecithin)보다 위험은 작음"),
    ("lysoPC a C16:0", "strict"): ("문제 없음",
                                   "CID 460602(1-palmitoyl-sn-GPC)는 LPC 16:0 고유 레코드로 맞다. 같은 원자 연결 묶음에 "
                                   "CIDm00086554('Lysolecithin', ≥700 13)가 있지만 이름이 lysoPC 일반명이라 일부러 넓히지 않은 "
                                   "결정(2026-12-20)과 맞다"),
    ("lysoPC a C16:0", "species"): ("문제 없음", "strict와 같음(대표 분자종 대상 아님). CID 460602는 LPC 16:0 고유 레코드"),
    ("lysoPC a C18:1", "*"): ("문제 없음",
                              "CID 16081932(1-oleoyl-sn-GPC)에서 출발해 같은 분자의 전하 형태 CID 440164 → CIDm00440164를 "
                              "썼다(2026-12-20 수정. 사람 단백질 ≥700 4개·≥400 8개, PubChem 동의어가 없어 일반명 위험 낮음)"),
    ("PC aa C34:2", "species"): ("문제 없음",
                                 "대표 분자종 16:0/18:2(CID 5287971)로 찾은 STITCH ID CIDm00122218이 PC class 노드와 같은 ID"
                                 "(대표 이름 '1,2-Diacyl-sn-glycero-3-phosphocholine')라, 분자종 고유 번호 없음으로 처리한 결정"
                                 "(2026-12-20)과 맞다"),
}
def class_verdict(m, fam, stitch_prop):
    title = (stitch_prop or {}).get("Title", "")
    if fam == "PC (diacyl)":
        return ("문제 없음", "class 노드: STITCH CIDm00122218(PubChem 대표 이름 '1,2-Diacyl-sn-glycero-3-phosphocholine', "
                "동의어 Lecithin/Phosphatidylcholine). 구조상 PC 16:0/18:2의 입체 미지정 레코드지만 이름이 PC 일반명이라 "
                "PC 종류 전체 지식이 모인 노드로 종류 대표로 적절")
    if fam == "lysoPC":
        return ("문제 없음", "class 노드: CID 86554 'Lysolecithin'(구조는 LPC 16:0, 이름은 lysoPC 일반명). "
                "lysoPC 종류 대표로 적절")
    if fam == "SM":
        return ("문제 없음", "class 노드: CID 44176376 'Sphingomyelins'(N-포밀 골격으로 그린 SM 일반 레코드, 분자식 "
                "C24H50N2O6P+는 사슬을 생략한 자리표시). STITCH CIDm24848925는 같은 원자 연결(입체만 다름). SM 종류 대표로 적절")
    if fam == "SM (hydroxy)":
        return ("문제 없음", "class 노드: 수산화 SM 전용 노드가 없어 상위 종류 SM 일반 노드(CIDm24848925, 'Sphingomyelins')를 씀. "
                "수산화 SM도 스핑고미엘린의 하위 종류라 종류 대표로는 허용 범위([판단])")
    return ("확인 필요", f"class 노드 '{title}'")


# 첫 검증(2026-12-20)에서 제안해 map_stitch_ids.py에 반영한 CID. 대사체: (CID, 이유). 표의 '현재 strict' 열로 반영 여부를 확인한다
SUGGEST = {
    "C0": (85, "카르니틴 전하 형태 CID. STITCH 입체 합친 ID CIDm00000085"),
    "C14:1": (22833575, "cis-5-tetradecenoylcarnitine(O-아실 에스터). 현재 후보는 잘못된 구조"),
    "C14:2": (71464539, "(5Z,8Z)-tetradecadienoylcarnitine(O-아실 에스터). 현재 후보는 잘못된 구조"),
    "C18": (5282, "stearoylcarnitine 전하 형태 CID. 현재 'STITCH에 없음'"),
    "C18:2": (3082451, "linoleoylcarnitine 전하 형태 CID. 현재 CIDs06450015 대신 CIDm"),
    "lysoPC a C18:1": (440164, "1-oleoyl-LPC 전하 형태 CID. 현재 'STITCH에 없음'"),
    "SM C16:0": (4195689, "SM d18:1/16:0 전하 형태 CID. 현재 'STITCH에 없음'"),
    "SM C16:1": (52931145, "N-(9Z-hexadecenoyl)-sphing-4-enine-1-phosphocholine. 현재 이름 검색 실패"),
    "SM C24:0": (5283595, "SM d18:1/24:0 전하 형태 CID. 현재 'STITCH에 없음'"),
    "SM C24:1": (44260126, "SM(d18:1/24:1(15Z)). 현재 이름 검색 실패"),
    "PC aa C32:0": (452110, "대표 분자종 16:0/16:0 = DPPC(colfosceril palmitate). 규칙의 체계명으로는 PubChem 이름 검색이 "
                            "실패해 'PubChem에 없음'으로 처리됨"),
}


# ---------------------------------------------------------------------------
# 4. 검증표
# ---------------------------------------------------------------------------
def ints(s, sep=";"):
    if not isinstance(s, str) or not s.strip():
        return []
    return [int(float(x)) for x in s.replace(",", sep).split(sep) if x.strip()]


def describe(pc, cid):
    p = pc.prop(cid)
    return {"Title": p.get("Title") or "", "분자식": p.get("MolecularFormula") or "",
            "IUPAC": p.get("IUPACName") or "", "InChIKey": p.get("InChIKey") or "",
            "동의어": " | ".join(pc.syn(cid)[:N_SYN_SHOW])}


def best_alt(pc, deg, cids):
    """후보 CID들의 부모 연결 구조 묶음에서 map_stitch_ids.py와 같은 규칙(CIDm 우선, ≥700, ≥400, 전체 순)으로
    STITCH ID 하나를 고른다."""
    found = []
    for cid in cids:
        for f in pc.parent_family(cid):
            for pre in ("CIDm", "CIDs"):
                sid = f"{pre}{f:08d}"
                if sid in deg.index:
                    r = deg.loc[sid]
                    found.append((pre == "CIDm", int(r.n700), int(r.n400), int(r.n_all), sid,
                                  bool(r.in_chemchem)))
    return max(found) if found else None


def main():
    mp = pd.read_csv(MAP, dtype=str, encoding="utf-8-sig")
    link = pd.read_csv(LINK_TABLE, dtype=str, encoding="utf-8-sig").set_index("대사체(KoGES 열 이름)")
    rows = mp[mp["pubchem_cid"].notna() | mp["stitch_id"].notna()].copy()
    for c in ("n_all", "n400", "n700"):
        rows[c] = rows[c].astype(int)

    # STITCH 화합물별 연결 수 색인(map_stitch_ids.py가 STITCH 5 공개 파일에서 만든 캐시. 개인정보 없음)
    deg_path = ROOT / "data/processed/stitch_chemical_degree.parquet"
    deg = pd.read_parquet(deg_path) if deg_path.exists() else None

    pc = PropertyCache(PROP_CACHE)
    need = set()
    for _, r in rows.iterrows():
        need |= set(ints(r.pubchem_cid)) | set(ints(r.chosen_cid))
        if isinstance(r.stitch_id, str):
            need.add(int(r.stitch_id[4:]))
    for s in link["사용한 PubChem CID"].dropna():
        need |= set(ints(s, ","))
    pc.fetch(need)

    # 대안 STITCH ID(부모 연결 구조 묶음): class 노드가 아닌 행만
    alt = {}
    if deg is not None:
        for _, r in rows.iterrows():
            if str(r.note).startswith("class 노드"):
                continue
            base = ints(r.chosen_cid) or ints(r.pubchem_cid)
            key = tuple(base)
            if key not in alt:
                alt[key] = best_alt(pc, deg, base)
        pc.fetch({int(b[4][4:]) for b in alt.values() if b})
    pc.save()

    out = []
    for _, r in rows.iterrows():
        m, fam, strat = r["대사체"], r["계열"], r["전략"]
        is_class = str(r.note).startswith("class 노드")
        exp_desc, exp_f = expected(m, fam)
        cands = ints(r.pubchem_cid)
        chosen = (ints(r.chosen_cid) or [None])[0]
        sid = r.stitch_id if isinstance(r.stitch_id, str) else ""
        scid = int(sid[4:]) if sid else None
        ch, st = describe(pc, chosen), describe(pc, scid)

        if chosen and scid:
            if chosen == scid:
                rel = "같은 CID"
            elif ch["InChIKey"][:14] and ch["InChIKey"][:14] == st["InChIKey"][:14]:
                rel = "같은 원자 연결(입체·동위원소·전하만 다름)"
            else:
                rel = "원자 연결이 다름"
        else:
            rel = ""

        # 자동 점검
        flags = []
        target = [chosen] if chosen else cands
        if not is_class and exp_f:
            for c in target:
                fm = formula_match(pc.prop(c).get("MolecularFormula"), exp_f)
                if fm == "다름":
                    flags.append(f"분자식 다름(CID {c}: {pc.prop(c).get('MolecularFormula')} ≠ 기대 {exp_f})")
            if scid:
                fm = formula_match(st["분자식"], exp_f)
                if fm == "다름":
                    flags.append(f"STITCH CID 분자식 다름({st['분자식']} ≠ 기대 {exp_f})")
        if rel == "원자 연결이 다름":
            flags.append("chosen_cid와 STITCH CID의 원자 연결이 다름(잘못된 확장)")
        for c in target:
            sc = structure_check(fam, pc.prop(c).get("IUPACName"))
            if sc:
                flags.append(f"CID {c}: {sc}")
        if scid and not is_class:
            g = generic_names(pc.prop(scid), pc.syn(scid))
            if g:
                flags.append("STITCH CID 이름이 종류 일반명: " + ", ".join(g))
        a = alt.get(tuple(ints(r.chosen_cid) or cands)) if not is_class else None
        alt_txt = ""
        if a:
            a_m, a700, a400, aall, asid, achem = a
            alt_txt = (f"{asid}(≥700 {a700}, ≥400 {a400}, 전체 {aall}, 화학물질 파일 {'있음' if achem else '없음'}; "
                       f"{pc.prop(int(asid[4:])).get('Title', '')})")
            if asid != sid:
                if not sid:
                    flags.append(f"매핑표에는 STITCH ID가 없지만 같은 분자의 전하 형태 CID로 STITCH에 있음: {asid}"
                                 f"(사람 단백질 ≥700 {a700}, ≥400 {a400}, 전체 {aall}; 화학물질-화학물질 파일 "
                                 f"{'있음' if achem else '없음'}). 같은 원자 연결 묶음이 전하 형태를 빼서 놓침")
                elif (a700, a400) > (r.n700, r.n400):
                    flags.append(f"부모 연결 구조 묶음에 연결이 더 많은 STITCH ID 있음: {asid}(≥700 {a700}, ≥400 {a400})")
                elif a_m and sid.startswith("CIDs"):
                    flags.append(f"입체 구분 ID(CIDs)를 썼지만 입체 합친 ID {asid}가 있음(≥700 {a700}, ≥400 {a400})")

        # 판정
        # class 노드 행은 (대사체, "class")로 따로 적은 것만 MANUAL을 쓰고, 나머지는 종류 대표로서 판정한다
        key = (m, strat) if (m, strat) in MANUAL else (None if is_class else (m, "*"))
        if key in MANUAL:
            verdict, why = MANUAL[key]
        elif is_class:
            verdict, why = class_verdict(m, fam, pc.prop(scid))
        elif flags:
            verdict, why = "확인 필요", "; ".join(flags)
        else:
            parts = ["분자식·구조가 기대 화합물과 맞음"]
            if not sid:
                parts.append("STITCH에 없어 지식 행렬 영향 없음")
            elif rel.startswith("같은 원자 연결"):
                parts.append("STITCH ID는 같은 분자의 입체 합친(또는 입체 미지정) 레코드")
            verdict, why = "문제 없음", "; ".join(parts)

        lk = link.loc[m] if m in link.index else None
        out.append({
            "대사체": m, "계열": fam, "전략": strat,
            "연결표_영문이름": "" if lk is None or pd.isna(lk["연결할 화학물질 이름(영문)"]) else lk["연결할 화학물질 이름(영문)"],
            "연결표_CID": "" if lk is None or pd.isna(lk["사용한 PubChem CID"]) else lk["사용한 PubChem CID"],
            "기대_화합물": exp_desc, "기대_분자식": exp_f,
            "후보_CID": r.pubchem_cid if isinstance(r.pubchem_cid, str) else "",
            "후보_정보": " ; ".join(f"{c}: {pc.prop(c).get('Title', '')} [{pc.prop(c).get('MolecularFormula', '')}]"
                                  for c in cands),
            "chosen_cid": chosen or "",
            "chosen_Title": ch["Title"], "chosen_분자식": ch["분자식"], "chosen_IUPAC": ch["IUPAC"],
            "chosen_InChIKey": ch["InChIKey"], "chosen_동의어": ch["동의어"],
            "stitch_id": sid, "stitch_CID": scid or "",
            "stitch_Title": st["Title"] if scid != chosen else "(chosen과 같음)",
            "stitch_분자식": st["분자식"] if scid != chosen else "",
            "stitch_IUPAC": st["IUPAC"] if scid != chosen else "",
            "stitch_InChIKey": st["InChIKey"] if scid != chosen else "",
            "stitch_동의어": st["동의어"] if scid != chosen else "",
            "chosen_stitch_관계": rel,
            "n_all": r.n_all, "n400": r.n400, "n700": r.n700, "note": r.note,
            "부모연결구조_최선_STITCH": alt_txt,
            "자동점검": "; ".join(flags),
            "판정": verdict, "판정_이유": why,
        })

    # 고칠 후보 표
    pc.fetch({c for c, _ in SUGGEST.values()})
    sug = []
    for m, (c, why) in SUGGEST.items():
        a = best_alt(pc, deg, [c]) if deg is not None else None
        cur = mp[(mp["대사체"] == m) & (mp["전략"] == "strict")].iloc[0]
        sug.append({"대사체": m, "제안_CID": c, "Title": pc.prop(c).get("Title"),
                    "분자식": pc.prop(c).get("MolecularFormula"),
                    "기대_분자식": expected(m, cur["계열"])[1],
                    "분자식_일치": formula_match(pc.prop(c).get("MolecularFormula"), expected(m, cur["계열"])[1]),
                    "제안_STITCH": a[4] if a else "", "제안_n700": a[1] if a else 0, "제안_n400": a[2] if a else 0,
                    "제안_n_all": a[3] if a else 0, "제안_화학물질파일": a[5] if a else False,
                    "현재_strict_CID": cur["pubchem_cid"] if isinstance(cur["pubchem_cid"], str) else "",
                    "현재_strict_STITCH": cur["stitch_id"] if isinstance(cur["stitch_id"], str) else "",
                    "현재_strict_n700": cur["n700"], "이유": why})
    pc.save()
    sug = pd.DataFrame(sug)

    res = pd.DataFrame(out)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    res.to_csv(OUT_DIR / "cid_verification.csv", index=False, encoding="utf-8-sig")
    sug.to_csv(OUT_DIR / "cid_suggestions.csv", index=False, encoding="utf-8-sig")
    write_summary(res, sug)
    print(f"PubChem 요청 {pc.n_requests}회, 행 {len(res)}개")
    print(res["판정"].value_counts().to_string())


def write_summary(res, sug):
    order = ["문제 없음", "확인 필요", "잘못됨"]
    by_row = res["판정"].value_counts().reindex(order, fill_value=0)
    by_met = res.groupby("대사체")["판정"].agg(lambda s: max(s, key=order.index)).value_counts().reindex(order, fill_value=0)
    L = ["# CID·STITCH ID 검증 요약", "",
         "스크립트: src/knowledge/verify_cids.py. 입력: resources/knowledge_matrix/KoGES_STITCH_매핑_전략별.csv. "
         "PubChem 속성은 resources/knowledge_matrix/pubchem_property_cache.json(2026-12-20 조회)에서 읽음. "
         "난수 없음(결정적).", "",
         f"검증 대상: PubChem CID나 STITCH ID가 하나라도 있는 (대사체, 전략) 행 {len(res)}개, "
         f"대사체 {res['대사체'].nunique()}개.", "",
         "## 판정별 개수", "", "| 판정 | (대사체, 전략) 행 | 대사체(가장 나쁜 판정 기준) |", "|---|---|---|"]
    L += [f"| {k} | {by_row[k]} | {by_met[k]} |" for k in order]
    for k in ["잘못됨", "확인 필요"]:
        sub = res[res["판정"] == k]
        if sub.empty:
            continue
        g = (sub.groupby(["대사체", "후보_CID", "stitch_id", "판정_이유"], dropna=False)["전략"]
             .agg(lambda s: ",".join(s)).reset_index())
        L += ["", f"## {k}", "", "| 대사체 | 전략 | 후보 CID | STITCH ID | 이유 |", "|---|---|---|---|---|"]
        L += [f"| {x.대사체} | {x.전략} | {x.후보_CID} | {x.stitch_id or '-'} | {x.판정_이유} |"
              for x in g.itertuples()]
    L += ["", "## 첫 검증에서 제안한 CID와 반영 여부(현재 strict STITCH 열 = 지금 매핑)", "",
          "| 대사체 | 제안 CID | PubChem 이름 | 분자식 일치 | 제안 STITCH ID | ≥700 | ≥400 | 전체 | 현재 strict STITCH | 이유 |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    L += [f"| {x.대사체} | {x.제안_CID} | {x.Title} | {x.분자식_일치} | {x.제안_STITCH or '-'} | {x.제안_n700} | "
          f"{x.제안_n400} | {x.제안_n_all} | {x.현재_strict_STITCH or '-'} | {x.이유} |" for x in sug.itertuples()]
    (OUT_DIR / "cid_verification_summary.md").write_text("\n".join(L) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
