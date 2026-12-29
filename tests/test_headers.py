# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / tests/test_headers.py
# 입력 (Input): 없음 (python -m pytest tests)
# 출력 (Output): 시험 결과(통과 또는 실패)
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""모든 Python 파일의 머리말에 항목이 빠짐없고 파일 이름과 버전이 맞는지."""
from pathlib import Path

import pytest

from particleoptics import __version__

ROOT = Path(__file__).resolve().parent.parent
FILES = [f for d in (".", "particleoptics", "pypov", "tests", "tools") for f in sorted((ROOT / d).glob("*.py"))]


@pytest.mark.parametrize("file", FILES, ids=lambda f: f.relative_to(ROOT).as_posix())
def test_header(file):
    items = {}
    for line in file.read_text(encoding="utf-8").splitlines():
        if not line.startswith("#"):
            break
        name, _, value = line[2:].partition(": ")
        items[name] = value.strip()
    for name in ("입력 (Input)", "출력 (Output)", "작성일 (Created)", "배포일 (Released)", "작성자 (Author)", "라이선스 (License)"):
        assert items.get(name), name
    assert items["코드명 (Name)"] == "pyPOV / " + file.relative_to(ROOT).as_posix()
    assert items["버전 (Version)"] == __version__
