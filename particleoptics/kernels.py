# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / particleoptics/kernels.py
# 입력 (Input): 복소굴절률, 크기 파라미터, 종횡비, 산란각 [도], data/spheroid_table.npz, data/spheroid_phase.npz
# 출력 (Output): 회전타원체의 효율, g, 후방산란, 위상함수 (표의 보간값)
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""미리 계산한 회전타원체 T-행렬 표. 굴절률, 종횡비, 크기를 보간해 바로 답한다.

표는 tools/make_spheroid_table.py 가 만든다. 표에 없는 큰 입자는 부피와 표면적이 같은 구의
소산, 산란, g 를 쓰고, 후방산란의 비율과 편광소멸도는 표의 끝부분 평균을 이어 쓴다(외삽).

위상함수도 같은 격자점에서 구한 표를 쓴다. 표에 없는 큰 입자의 위상함수는 phase 의 설명을 보라.
"""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import numpy as np

from .i18n import tr
from .mie import efficiencies as mie_efficiencies
from .mie import intensities
from .spheroid import interpolate, surface_ratio

FILE = Path(__file__).parent / "data" / "spheroid_table.npz"
PHASE_FILE = FILE.with_name("spheroid_phase.npz")
PHASE_STEP = 1e-3  # 위상함수 표는 ln P 를 이 간격의 정수로 저장한다
# 표의 산란각 [deg]. 앞쪽 회절 봉우리와 180도 근처를 촘촘히 둔다
ANGLES = np.concatenate([np.arange(0, 5, 0.5), np.arange(5, 20, 1.0), np.arange(20, 160, 2.0), np.arange(160, 181, 1.0)])


@lru_cache(maxsize=1)
def _table():
    with np.load(FILE) as f:
        return {k: f[k].astype(float) for k in ("aspect", "n", "k", "x", "q")}


def limits() -> str:
    """표가 덮는 굴절률과 종횡비."""
    t = _table()
    return tr("n {:g}-{:g}, k 0-{:g}, 종횡비 {:g}-{:g}", t['n'][0], t['n'][-1], t['k'][-1], t['aspect'][0], t['aspect'][-1])


def _bracket(grid, v) -> list[tuple[int, float]]:
    """v 를 둘러싼 격자점의 번호와 가중치."""
    i = int(np.clip(np.searchsorted(grid, v) - 1, 0, grid.size - 2))
    u = float((v - grid[i]) / (grid[i + 1] - grid[i]))
    return [(j, w) for j, w in ((i, 1 - u), (i + 1, u)) if w > 1e-9]


def _cubic(grid, v) -> list[tuple[int, float]]:
    """v 에 가까운 네 격자점의 번호와 Lagrange 보간 가중치."""
    i = int(np.clip(np.searchsorted(grid, v) - 2, 0, grid.size - 4))
    near = range(i, i + 4)
    out = [(a, float(np.prod([(v - grid[b]) / (grid[a] - grid[b]) for b in near if b != a]))) for a in near]
    return [(a, w) for a, w in out if abs(w) > 1e-12]


@lru_cache(maxsize=256)
def _nodes(ia: int, m: complex) -> tuple[np.ndarray, np.ndarray]:
    """종횡비 하나에서 굴절률 m 으로 보간한 표: 크기 x 와 (qabs, qsca, qback, qcross, g).

    n 은 선형, k 는 ln(k + 0.03) 의 3차식으로 잇는다. 흡수가 커지면 투과해 되돌아오는 빛이 지수적으로 줄므로
    후방산란은 로그로, 흡수는 포화하는 꼴(-ln(1 - Q/2))로 바꾸어 잇는다.
    """
    t = _table()
    ks = _cubic(np.log(t["k"] + 0.03), np.log(m.imag + 0.03))
    ns = _bracket(t["n"], m.real)
    corner = t["q"][ia][np.ix_([i for i, _ in ns], [j for j, _ in ks])]
    top = int(np.isfinite(corner[..., 0]).sum(-1).min())   # 모든 격자점에 자료가 있는 크기까지
    total = np.zeros((top, 5))
    for q, (_, wn) in zip(corner[:, :, :top], ns):
        w = np.array([v for _, v in ks])
        qabs, qsca, back, cross, g = np.moveaxis(q, -1, 0)
        ext = w @ (qabs + qsca)
        absorb = np.clip(2 * (1 - np.exp(w @ np.log1p(-np.minimum(qabs / 2, 0.99)))), 0, ext)
        sca = ext - absorb
        logs = [np.exp(w @ np.log(v / qsca + 1e-12)) * sca for v in (back, cross)]
        total += wn * np.column_stack([absorb, sca, *logs, sca * (w @ g)])
    total[:, 4] /= total[:, 1]
    return t["x"][:top], total


def inside(m: complex, aspect: float) -> bool:
    t = _table()
    return bool(t["n"][0] <= m.real <= t["n"][-1] and 0 <= m.imag <= t["k"][-1]
                and t["aspect"][0] * 0.999 <= aspect <= t["aspect"][-1] * 1.001)


def efficiencies(m: complex, x, aspect: float) -> dict[str, np.ndarray] | None:
    """효율 qext, qsca, qabs, qback, qcross 와 g, direct (표 안이면 1). 표가 덮지 않는 조건이면 None."""
    m, x = complex(m), np.asarray(x, float)
    if not inside(m, aspect):
        return None
    t = _table()
    # 종횡비 1 은 구이므로 Mie 로 구한다
    grid = np.insert(t["aspect"], np.searchsorted(t["aspect"], 1.0), 1.0)
    sums, direct = np.zeros((5, x.size)), np.ones(x.size)
    for ia, wa in _bracket(np.log(grid), np.clip(np.log(aspect), np.log(grid[0]), np.log(grid[-1]))):
        if grid[ia] == 1:
            q = mie_efficiencies(np.full(x.shape, m), x)
            sums += wa * np.array([q["qabs"], q["qsca"], q["qback"], np.zeros(x.size), q["qsca"] * q["g"]])
            continue
        nodes, q = _nodes(int(np.flatnonzero(t["aspect"] == grid[ia])[0]), m)
        small = x <= nodes[-1]
        direct[~small] = 0
        part = interpolate(x[small], nodes, q)
        part[4] *= part[1]
        sums[:, small] += wa * part
        if not small.all():
            s = surface_ratio(grid[ia])
            big = mie_efficiencies(np.full((~small).sum(), m), x[~small] / s)
            end = nodes >= 0.6 * nodes[-1]
            back, cross = q[end, 2:4].sum(0) / q[end, 1].sum()
            sca = s * big["qsca"]
            sums[:, ~small] += wa * np.array([s * big["qabs"], sca, back * sca, cross * sca, sca * big["g"]])
    qabs, qsca, back, cross, forward = sums
    return {"qext": qabs + qsca, "qsca": qsca, "qabs": qabs, "qback": back, "qcross": cross,
            "g": forward / qsca, "direct": direct}


def pack_phase(moments) -> np.ndarray:
    """Legendre 계수 (..., l) 를 ANGLES 의 ln P 로 바꾸고, 잘 압축되도록 정수의 차분으로 만든다."""
    l = np.arange(moments.shape[-1])
    p = moments @ (np.polynomial.legendre.legvander(np.cos(np.radians(ANGLES)), l[-1]) * (2 * l + 1)).T
    code = np.where(moments[..., :1] > 0, np.round(np.log(np.maximum(p, 1e-9)) / PHASE_STEP), 0).astype(np.int32)
    return np.diff(np.diff(code, axis=-1, prepend=0), axis=-2, prepend=0).astype(np.int16)


@lru_cache(maxsize=1)
def _log_phase() -> np.ndarray:
    """ln P, 모양 (종횡비, n, k, x, 각도). 자료가 없는 크기는 0."""
    with np.load(PHASE_FILE) as f:
        code = f["code"].astype(np.int32)
    return (code.cumsum(-2, dtype=np.int32).cumsum(-1, dtype=np.int32) * PHASE_STEP).astype(np.float32)


def _phase_nodes(ia: int, m: complex, rows=slice(None)) -> tuple[np.ndarray, np.ndarray]:
    """굴절률 m 으로 보간한 표의 Qsca 와 Qsca P(ANGLES). 180도에서는 _nodes 의 qback 과 같다."""
    t, logp = _table(), _log_phase()
    ks = _cubic(np.log(t["k"] + 0.03), np.log(m.imag + 0.03))
    w = np.array([v for _, v in ks])
    qsca = shape = 0.0
    for i, wn in _bracket(t["n"], m.real):
        q = t["q"][ia, i][[j for j, _ in ks]][:, rows]
        ext = w @ (q[..., 0] + q[..., 1])
        sca = ext - np.clip(2 * (1 - np.exp(w @ np.log1p(-np.minimum(q[..., 0] / 2, 0.99)))), 0, ext)
        p = np.exp(np.tensordot(w, logp[ia, i][[j for j, _ in ks]][:, rows], 1))
        qsca, shape = qsca + wn * sca, shape + wn * sca[:, None] * p
    return qsca, shape


def _at_angles(values, angles) -> np.ndarray:
    """ANGLES 에서 준 양수 값 (..., 각도) 을 로그의 3차식으로 보간한다."""
    angles = np.clip(np.asarray(angles, float), 0, 180)
    i = np.clip(np.searchsorted(ANGLES, angles) - 2, 0, ANGLES.size - 4)[:, None] + np.arange(4)
    g, out = ANGLES[i], 0.0
    logs = np.log(np.maximum(values, 1e-30))
    for a in range(4):
        w = np.prod([(angles - g[:, b]) / (g[:, a] - g[:, b]) for b in range(4) if b != a], axis=0)
        out = out + w * logs[..., i[:, a]]
    return np.exp(out)


def _large(ia: int, m: complex, x, weight, limit: int, angles) -> np.ndarray:
    """표에 없는 큰 회전타원체들의 sum(weight P). weight 는 산란량이고, 표는 limit 번째 크기 앞까지 있다.

    앞쪽(산란각 약 30도까지)의 회절은 등가 구의 것이 잘 맞는다. 그 뒤쪽의 반사와 투과는 크기에 거의 무관하고
    x k (빛이 지나는 길의 흡수)에만 달리므로, 표의 끝부분에서 x k 가 같은 회전타원체의 모양을 쓰고 크기는 등가 구의
    산란량에 맞춘다. 흡수가 강해 투과한 빛이 없어지면 무작위 방향의 볼록한 입자는 구와 같은 반사 무늬를 가지므로
    뒤쪽도 등가 구로 바꾼다. x k = 1.05 (흡수 두께 약 4)를 중심으로 이어 붙인다.
    """
    t, s = _table(), surface_ratio(_table()["aspect"][ia])
    absorb = np.maximum(x * m.imag, 1e-6)
    theta, w = _quadrature()
    every = np.append(np.asarray(angles, float), theta)
    i1, i2 = intensities(m, x / s, every)
    sphere = 2 * (i1 + i2) / (mie_efficiencies(np.full(x.shape, m), x / s)["qsca"] * (x / s) ** 2)[:, None]
    tail = np.flatnonzero((t["x"] >= 0.6 * t["x"][limit - 1]) & (np.arange(t["x"].size) < limit))
    grid = np.geomspace(absorb.min(), absorb.max() * 1.0001, 9 if m.imag else 1)
    shapes = []
    for a in grid:
        parts = [_phase_nodes(ia, complex(m.real, min(a / t["x"][i], t["k"][-1])), slice(i, i + 1)) for i in tail]
        shapes.append(np.mean([p[0] for q, p in parts if np.isfinite(q[0])], axis=0))
    place = np.interp(np.log(absorb), np.log(grid), np.arange(grid.size))
    i = np.minimum(place.astype(int), max(grid.size - 2, 0))
    shapes = _at_angles(np.array(shapes), every)
    u = (place - i)[:, None]
    shape = shapes[i] * (1 - u) + shapes[np.minimum(i + 1, grid.size - 1)] * u
    back = 1 / (1 + np.exp((30 - every) / 5))
    scale = (sphere * back)[:, -w.size:] @ w / ((shape * back)[:, -w.size:] @ w)
    clear = (1 / (1 + (absorb / 1.05) ** 3))[:, None] * back
    return (weight @ (sphere * (1 - clear) + shape * scale[:, None] * clear))[:-w.size]


@lru_cache(maxsize=1)
def _quadrature():
    """산란각 [deg] 의 Gauss-Legendre 점과 가중치 (cos 에 대한 적분)."""
    mu, w = np.polynomial.legendre.leggauss(400)
    return np.degrees(np.arccos(mu)), w


def phase(m: complex, x, area, aspect: float, angles) -> tuple[np.ndarray, float, float] | None:
    """단면적의 합이 area 인 회전타원체들의 (sum(area Qsca P), sum(area Qsca), 그중 표 안의 몫).

    P 는 전 입체각 평균이 1 인 위상함수. 표가 덮지 않는 조건이면 None.
    """
    m, x, area = complex(m), np.asarray(x, float), np.asarray(area, float)
    if not inside(m, aspect):
        return None
    t = _table()
    grid = np.insert(t["aspect"], np.searchsorted(t["aspect"], 1.0), 1.0)
    total, scatter, direct = 0.0, 0.0, 0.0
    for ia, wa in _bracket(np.log(grid), np.clip(np.log(aspect), np.log(grid[0]), np.log(grid[-1]))):
        if grid[ia] == 1:
            i1, i2 = intensities(m, x, angles)
            sca = wa * (area @ mie_efficiencies(np.full(x.shape, m), x)["qsca"])
            total, scatter, direct = total + wa * (2 * area / x**2) @ (i1 + i2), scatter + sca, direct + sca
            continue
        ja = int(np.flatnonzero(t["aspect"] == grid[ia])[0])
        nodes, q = _nodes(ja, m)
        qsca, shape = _phase_nodes(ja, m, slice(nodes.size))
        on = x <= nodes[-1]
        # interpolate 와 같은 규칙: x >= 1 에서는 Qsca P 를, 그 아래에서는 P 를 ln x 로 선형 보간한다
        sca = area[on] * interpolate(x[on], nodes, q)[1]
        place = np.interp(np.log(x[on]), np.log(nodes), np.arange(nodes.size))
        i = np.minimum(place.astype(int), nodes.size - 2)
        weight = np.zeros(nodes.size)
        for j, u in ((i, 1 - (place - i)), (i + 1, place - i)):
            np.add.at(weight, j, u * np.where(x[on] < 1, sca / qsca[j], area[on]))
        total, scatter, direct = total + wa * _at_angles(weight @ shape, angles), scatter + wa * sca.sum(), direct + wa * sca.sum()
        if not on.all():
            s = surface_ratio(grid[ia])
            far = area[~on] * s * mie_efficiencies(np.full((~on).sum(), m), x[~on] / s)["qsca"]
            total, scatter = total + wa * _large(ja, m, x[~on], far, nodes.size, angles), scatter + wa * far.sum()
    return total, float(scatter), float(direct)
