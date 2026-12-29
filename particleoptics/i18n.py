# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / particleoptics/i18n.py
# 입력 (Input): 한글 원문, 언어 이름(ko, en)
# 출력 (Output): 고른 언어의 글, 언어 설정 파일 ~/.particleoptics/settings.json
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""화면과 안내문의 언어. 원문은 한글이고 영문은 locale_en.py 에 있다."""
from __future__ import annotations

import json
from pathlib import Path

from .locale_en import ENGLISH

LANGUAGES = {"ko": "한국어", "en": "English"}
SETTINGS = Path.home() / ".particleoptics" / "settings.json"
_language = "ko"


def tr(text: str, *values) -> str:
    """지금 언어의 글. values 를 주면 {} 자리에 넣는다. 번역이 없으면 원문을 쓴다."""
    text = ENGLISH.get(text, text) if _language == "en" else text
    return text.format(*values) if values else text


def language() -> str:
    return _language


def use(name: str) -> None:
    global _language
    if name not in LANGUAGES:
        raise ValueError(f"language: {', '.join(LANGUAGES)}")
    _language = name


def load_language() -> str:
    """저장해 둔 언어. 없거나 읽을 수 없으면 한글."""
    try:
        name = json.loads(SETTINGS.read_text(encoding="utf-8"))["language"]
    except (OSError, ValueError, KeyError, TypeError):
        return "ko"
    return name if name in LANGUAGES else "ko"


def save_language(name: str) -> None:
    SETTINGS.parent.mkdir(parents=True, exist_ok=True)
    SETTINGS.write_text(json.dumps({"language": name}), encoding="utf-8")
