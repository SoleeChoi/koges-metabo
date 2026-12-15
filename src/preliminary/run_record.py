"""실행 기록용 공통 함수.

예비 분석 스크립트는 실행할 때마다 실행 시각(YYYYMMDD-HHMMSS)을 실행 ID로 삼아
결과를 새 폴더에 저장하고, 한 줄 요약을 누적 기록 CSV에 덧붙인다. 결과는 덮어쓰지 않는다.
기록에는 개인 값을 넣지 않는다(파일 지문, 집계, 설정, 패키지 버전만).
"""
import hashlib
import json
import platform
from datetime import datetime
from importlib.metadata import version
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PACKAGES = ["numpy", "pandas", "scikit-learn", "statsmodels", "pyarrow", "openpyxl", "catboost"]


def new_run_dir(base: Path) -> tuple[str, Path]:
    """실행 ID 폴더를 만든다. 같은 이름이 이미 있으면 덮어쓰지 않고 멈춘다."""
    run_id = datetime.now().strftime("%Y%m%d-%H%M%S")
    run_dir = base / run_id
    run_dir.mkdir(parents=True, exist_ok=False)
    return run_id, run_dir


def sha256(path: Path) -> str:
    """파일 지문. 파일이 한 바이트만 달라져도 값이 바뀐다."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def file_record(path: Path) -> dict:
    return {"path": rel(path), "sha256": sha256(path), "bytes": path.stat().st_size}


def environment() -> dict:
    return {"python": platform.python_version(),
            "packages": {p: version(p) for p in PACKAGES}}


def rel(path: Path) -> str:
    return str(path.resolve().relative_to(ROOT))


def write_json(path: Path, obj: dict) -> None:
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding="utf-8")


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def append_log(path: Path, rows: pd.DataFrame) -> None:
    """누적 기록 CSV에 행을 덧붙인다. 열 구성이 기존 기록과 다르면 멈춘다."""
    if path.exists():
        existing = pd.read_csv(path, nrows=0, encoding="utf-8-sig").columns.tolist()
        assert existing == rows.columns.tolist(), f"{path.name}의 열 구성이 바뀌었음: {existing}"
    rows.to_csv(path, mode="a", header=not path.exists(), index=False, encoding="utf-8-sig")
