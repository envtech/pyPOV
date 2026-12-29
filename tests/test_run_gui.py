# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / tests/test_run_gui.py
# 입력 (Input): 없음 (python -m pytest tests)
# 출력 (Output): 시험 결과(통과 또는 실패)
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""run_gui.py 는 다른 폴더의 이전 판이 먼저 잡혀 있어도 자기 폴더의 코드를 실행한다."""
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent

CODE = """
import os, sys
sys.path[0] = ''
os.chdir(sys.argv[2])
if sys.argv[1] == 'loaded':
    import particleoptics.__main__
f = sys.argv[3]
ns = {'__name__': 'run', '__file__': f}
exec(compile(open(f, encoding='utf-8').read(), f, 'exec'), ns)
ns['use_this_folder']()
import particleoptics, particleoptics.__main__
print(particleoptics.__version__, particleoptics.__file__)
"""


@pytest.mark.parametrize("state", ["cwd", "loaded"])
def test_own_folder_wins(tmp_path, state):
    old = tmp_path / "particleoptics"
    old.mkdir()
    (old / "__init__.py").write_text('__version__ = "0.old"\n')
    (old / "__main__.py").write_text("def main(a): pass\n")
    r = subprocess.run([sys.executable, "-c", CODE, state, str(tmp_path), str(ROOT / "run_gui.py")],
                       capture_output=True, text=True, check=True)
    assert "0.old" not in r.stdout
    assert str(ROOT / "particleoptics") in r.stdout
