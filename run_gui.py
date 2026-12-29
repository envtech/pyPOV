# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / run_gui.py
# 입력 (Input): 없음 (Spyder 에서 F5)
# 출력 (Output): GUI 창, 콘솔에 버전과 실행된 폴더
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""pyPOV 실행. Spyder 에서 이 파일을 열고 실행(F5)하십시오.

영문 화면: 차림표의 언어/Language > English, 또는 아래를 main(["--lang", "en"]) 으로 바꾼다.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def use_this_folder(here=HERE):
    """이 파일과 같은 폴더의 particleoptics 를 쓰게 한다.

    Spyder 콘솔에는 다른 폴더의 이전 판이 먼저 잡혀 있을 수 있다(작업 폴더, PYTHONPATH, 이미 불러온 모듈).
    """
    here = Path(here)
    sys.path.insert(0, str(here))
    old = sys.modules.get("particleoptics")
    if old is not None and Path(old.__file__).resolve().parent.parent != here:
        for name in [m for m in sys.modules if m.split(".")[0] == "particleoptics"]:
            del sys.modules[name]


if __name__ == "__main__":
    use_this_folder()
    import particleoptics
    from particleoptics.__main__ import main

    print(f"pyPOV {particleoptics.__version__}: {Path(particleoptics.__file__).parent}")
    main([])
