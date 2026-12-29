# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / particleoptics/library.py
# 입력 (Input): 사용자 물질(Material), ~/.particleoptics/materials.json
# 출력 (Output): 불러온 물질 목록, 고친 materials.json
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""사용자가 입력한 물질을 홈 폴더의 파일에 저장하고 불러온다."""
from __future__ import annotations

import json
import os
from dataclasses import asdict
from pathlib import Path

from .aerosol import Material, material_from_dict
from .i18n import tr
from .locale_en import ENGLISH
from .opac import MATERIALS

USER_FILE = Path.home() / ".particleoptics" / "materials.json"


def load_user(path: Path | None = None) -> dict[str, Material]:
    path = path or USER_FILE
    if not path.exists():
        return {}
    try:
        items = json.loads(path.read_text(encoding="utf-8"))
        return {m.name: m for m in map(material_from_dict, items)}
    except (ValueError, TypeError, AttributeError) as e:
        raise ValueError(tr("내 물질 파일을 읽을 수 없습니다 ({}): {}", path, e)) from None


def _write(items: dict[str, Material], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")  # 쓰다가 멈춰도 기존 파일이 남도록 한다
    tmp.write_text(json.dumps([asdict(m) for m in items.values()], ensure_ascii=False, indent=1),
                   encoding="utf-8")
    os.replace(tmp, path)


def save_user(mat: Material, path: Path | None = None) -> None:
    """이름이 같은 내 물질은 바꾼다. 기본 물질의 이름은 쓸 수 없다."""
    path = path or USER_FILE
    if not mat.name.strip() or mat.name in MATERIALS or mat.name in ("custom", "직접 입력", ENGLISH["직접 입력"], "Index table"):
        raise ValueError(tr("이름이 비었거나 이미 쓰이는 기본 이름입니다. 다른 이름을 쓰십시오."))
    _write({**load_user(path), mat.name: mat}, path)


def delete_user(name: str, path: Path | None = None) -> None:
    path = path or USER_FILE
    items = load_user(path)
    items.pop(name, None)
    _write(items, path)
