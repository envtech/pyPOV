# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / particleoptics/mixing.py
# 입력 (Input): 성분의 복소굴절률과 부피 분율, 혼합 규칙
# 출력 (Output): 유효 복소굴절률, 혼합 물질(Material)
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""내부 혼합: 여러 물질이 한 입자 안에 섞였을 때의 유효 굴절률.

외부 혼합(성분마다 다른 입자)은 aerosol.Mixture 를 쓴다.
"""
from __future__ import annotations

import numpy as np

from .aerosol import Material
from .i18n import tr

RULES = {"volume": "부피 평균", "mg": "Maxwell-Garnett (첫 성분이 바탕)", "bruggeman": "Bruggeman"}


def effective_index(indices, fractions, rule: str = "volume") -> np.ndarray:
    """성분의 복소굴절률 (성분, 파장)과 부피 분율로 구한 유효 굴절률 (파장)."""
    m = np.atleast_2d(np.asarray(indices, complex))
    f = np.asarray(fractions, float)
    if f.size != len(m) or (f < 0).any() or f.sum() <= 0:
        raise ValueError(tr("부피 분율은 0 이상이고 합이 0보다 커야 합니다."))
    f = (f / f.sum())[:, None]
    if rule == "volume":
        return (f * m).sum(0)
    e = m**2
    if rule == "mg":
        host = e[0]
        b = (f[1:] * (e[1:] - host) / (e[1:] + 2 * host)).sum(0)
        out = host * (1 + 2 * b) / (1 - b)
    elif rule == "bruggeman":  # sum f (e_i - e)/(e_i + 2e) = 0 을 고정점 반복으로 푼다
        out = (f * e).sum(0)
        for _ in range(500):
            w = f / (e + 2 * out)
            new = (w * e).sum(0) / w.sum(0)
            done = (abs(new - out) < 1e-13 * abs(new)).all()
            out = new
            if done:
                break
    else:
        raise ValueError(tr("알 수 없는 혼합 규칙: {}", rule))
    root = np.sqrt(out)
    return root.real + 1j * np.maximum(root.imag, 0)


def internal_mixture(parts, rule: str, name: str) -> Material:
    """[(물질, 부피 분율)] 의 유효 물질. 파장별 표가 있는 성분이 있으면 겹치는 파장 범위의 표를 만든다."""
    parts = [(m, float(f)) for m, f in parts]
    if len(parts) < 2:
        raise ValueError(tr("성분이 둘 이상 필요합니다."))
    fractions = [f for _, f in parts]
    tables = [np.array(m.table)[:, 0] for m, _ in parts if m.table]
    wl = np.array([0.55])
    if tables:
        lo, hi = max(t[0] for t in tables), min(t[-1] for t in tables)
        if lo >= hi:
            raise ValueError(tr("성분들의 굴절률 표에 겹치는 파장 범위가 없습니다."))
        wl = np.unique(np.concatenate([[lo, hi], *tables]))
        wl = wl[(wl >= lo) & (wl <= hi)]
    eff = effective_index([m.index(wl) for m, _ in parts], fractions, rule)
    density = sum(m.density * f for m, f in parts) / sum(fractions)
    i = int(np.argmin(abs(wl - 0.55)))
    table = tuple(zip(wl.tolist(), eff.real.tolist(), eff.imag.tolist())) if tables else ()
    return Material(name, float(eff[i].real), float(eff[i].imag), density, table)
