# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / particleoptics/sizes.py
# 입력 (Input): 측정한 입경분포 표의 줄(지름 또는 반지름, 값), 값의 종류, 단위 배수
# 출력 (Output): 입경분포(SizeTable)
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""측정한 입경분포 표 읽기."""
from __future__ import annotations

import re

import numpy as np

from .aerosol import SizeTable, TableError
from .i18n import tr

LN10 = float(np.log(10))
# 이름: (설명, 부피 분포인가, dX/dlnD 로 바꾸는 배수. None 이면 구간별 값)
KINDS = {"dN/dlogD": ("dN/dlogD [cm⁻³]", False, 1 / LN10), "dN/dlnD": ("dN/dlnD [cm⁻³]", False, 1.0),
         "dN": ("구간별 개수 dN [cm⁻³]", False, None), "dV/dlogD": ("dV/dlogD [µm³ cm⁻³]", True, 1 / LN10),
         "dV/dlnD": ("dV/dlnD 또는 dV/dlnr [µm³ cm⁻³]", True, 1.0), "dV": ("구간별 부피 dV [µm³ cm⁻³]", True, None)}


def parse_size_table(lines, kind: str = "dN/dlogD", scale: float = 1.0, radius: bool = False,
                     name: str = "measured") -> SizeTable:
    """줄마다 (지름, 값). scale 은 지름을 um 로 바꾸는 배수, radius 이면 첫 열이 반지름이다.

    구간별 값(dN, dV)은 이웃 지름의 기하 평균을 구간의 경계로 보고 ln D 의 폭으로 나눈다.
    """
    _, volume, factor = KINDS[kind]
    rows: dict[float, float] = {}
    for i, text in enumerate(lines, 1):
        if not text.strip() or text.lstrip().startswith("#"):
            continue
        cells = [c for c in re.split(r"[\s,;]+", text.strip()) if c]
        try:
            d, v = float(cells[0]), float(cells[1])
        except (ValueError, IndexError):
            if not rows:
                continue  # 머리글
            raise TableError(tr("지름과 값, 두 숫자가 필요합니다."), i) from None
        if not (np.isfinite([d, v]).all() and d > 0 and v >= 0):
            raise TableError(tr("지름은 0보다 크고 값은 0 이상이어야 합니다."), i)
        d = float(f"{d * scale * (2 if radius else 1):.10g}")
        if d in rows:
            raise TableError(tr("같은 지름이 두 번 나옵니다."), i)
        rows[d] = v
    if len(rows) < 2:
        raise TableError(tr("지름과 값, 두 열이 두 줄 이상 필요합니다."))
    d = np.array(sorted(rows))
    v = np.array([rows[x] for x in d])
    if v.max() <= 0:
        raise TableError(tr("값이 모두 0 입니다."))
    if factor is None:
        ln = np.log(d)
        middle = (ln[1:] + ln[:-1]) / 2
        edges = np.concatenate([[2 * ln[0] - middle[0]], middle, [2 * ln[-1] - middle[-1]]])
        v = v / np.diff(edges)
    else:
        v = v * factor
    return SizeTable(tuple(d.tolist()), tuple(v.tolist()), volume, name)
