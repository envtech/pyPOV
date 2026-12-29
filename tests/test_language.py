# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / tests/test_language.py
# 입력 (Input): 없음 (python -m pytest tests)
# 출력 (Output): 시험 결과(통과 또는 실패)
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""한글과 영문 화면: 번역이 빠짐없고 {} 자리가 맞는지, 언어를 바꿔도 값이 같은지."""
import ast
import json
import re
import string
import tkinter as tk
from pathlib import Path

import pytest

import particleoptics
from particleoptics import i18n, library
from particleoptics.__main__ import main
from particleoptics.locale_en import ENGLISH

HANGUL = re.compile("[가-힣]")
SOURCES = [f for f in Path(particleoptics.__file__).parent.glob("*.py") if f.name != "locale_en.py"]


@pytest.fixture(autouse=True)
def korean_again(tmp_path, monkeypatch):
    monkeypatch.setattr(i18n, "SETTINGS", tmp_path / "settings.json")
    yield
    i18n.use("ko")


def _texts():
    """설명글을 뺀 코드의 한글 문자열."""
    for f in SOURCES:
        tree = ast.parse(f.read_text(encoding="utf-8"))
        parents = {id(c): n for n in ast.walk(tree) for c in ast.iter_child_nodes(n)}
        for n in ast.walk(tree):
            if isinstance(n, ast.Constant) and isinstance(n.value, str) and HANGUL.search(n.value):
                if not isinstance(parents[id(n)], ast.Expr):
                    yield f.name, n, parents[id(n)]


def test_every_text_has_an_english_version():
    known = {"한국어", "언어/Language"}  # 어느 언어에서나 같은 글
    used = {n.value for _, n, _ in _texts()} - known
    assert not used - set(ENGLISH), "번역이 없는 글"
    assert not set(ENGLISH) - used, "쓰이지 않는 번역"
    assert not [v for v in ENGLISH.values() if HANGUL.search(v)]


def test_no_f_string_hides_korean():
    """f-문자열은 번역 표에서 찾을 수 없으므로 tr("... {}", 값) 으로 써야 한다."""
    assert not [(f, n.value) for f, n, parent in _texts() if isinstance(parent, ast.JoinedStr)]


@pytest.mark.parametrize("korean, english", ENGLISH.items())
def test_placeholders_match(korean, english):
    fields = [[(name, spec, conv) for _, name, spec, conv in string.Formatter().parse(t) if name is not None]
              for t in (korean, english)]
    assert fields[0] == fields[1]
    assert korean.count("%%") == english.count("%%")


def test_saved_language(tmp_path):
    assert i18n.load_language() == "ko"
    i18n.save_language("en")
    assert i18n.load_language() == "en"
    i18n.SETTINGS.write_text("broken", encoding="utf-8")
    assert i18n.load_language() == "ko"
    with pytest.raises(ValueError):
        i18n.use("fr")


def test_command_line_language(capsys):
    values = []
    for lang, word in (("ko", "주의:"), ("en", "Note:")):
        main(["--lang", lang, "--value", "--shape", "aggregate", "--material", "Black carbon"])
        out = capsys.readouterr()
        assert word in out.err
        values.append(out.out)
    assert values[0] == values[1] and not HANGUL.search(out.err)
    with pytest.raises(SystemExit):
        main(["--lang", "en", "--help"])
    assert not HANGUL.search(capsys.readouterr().out)
    with pytest.raises(SystemExit):
        main(["--lang", "en", "--value", "--rh", "50"])
    assert "--rh is only for" in capsys.readouterr().err


def _labels(widget):
    """창 안의 모든 글: 이름표, 단추, 고르기 칸의 값, 차림표, 표의 머리글."""
    if isinstance(widget, tk.Menu):
        for i in range(0 if widget.index("end") is None else widget.index("end") + 1):
            if widget.type(i) not in ("separator", "tearoff"):
                yield str(widget.entrycget(i, "label"))
    for option in ("text", "values"):
        try:
            yield str(widget.cget(option))
        except tk.TclError:
            pass
    if widget.winfo_class() == "Treeview":
        yield from (widget.heading(c, "text") for c in widget["columns"])
    if isinstance(widget, (tk.Toplevel, tk.Tk)):
        yield widget.title()
    for w in widget.winfo_children():
        yield from _labels(w)


def test_gui_switches_language(tmp_path, monkeypatch):
    from particleoptics.app import App
    monkeypatch.setattr(library, "USER_FILE", tmp_path / "materials.json")
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("화면이 없습니다")
    errors = []
    root.report_callback_exception = lambda *a: errors.append(a)
    try:
        app = App(root)
        app.shape.set(i18n.tr("비구형 (회전타원체)"))
        app.vars["n"].set("1.6")
        app.vars["aspect"].set("1.8")
        app.sweep.set(i18n.tr("파장 λ [µm]"))
        root.update()
        before = app.scene()
        korean = list(_labels(root))
        app.set_language("en")
        root.update()
        assert app.scene() == before
        assert app.sweep.get() == "Wavelength λ [µm]" and app.shape.get() == "Spheroid"
        allowed = {"한국어", "언어/Language"}
        assert not [t for t in _labels(root) if HANGUL.search(t) and t not in allowed]
        assert not HANGUL.search(app.msg.get())
        for open_window in (app.edit_index, app.edit_sizes, app.edit_mixture, app.edit_internal, app.open_aeronet,
                            app.open_uncertainty):
            app.window = app.editor = None
            open_window()
            root.update()
            w = app.window or app.editor
            assert not [t for t in _labels(w) if HANGUL.search(t)]
            assert not HANGUL.search(w.status.get())
            app.set_language("ko")           # 딸린 창이 열려 있으면 바꾸지 않는다
            assert i18n.language() == "en" and app.lang.get() == "en"
            w.destroy()
        app.set_language("ko")
        root.update()
        assert app.scene() == before and list(_labels(root)) == korean
        assert json.loads(i18n.SETTINGS.read_text())["language"] == "ko"
        assert not errors
    finally:
        root.destroy()
