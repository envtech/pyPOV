# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / particleoptics/spheroid.py
# 입력 (Input): 복소굴절률, 크기 파라미터, 종횡비, 산란각 [도]
# 출력 (Output): T-행렬, 방향 평균 효율과 g, 후방산란, 위상함수
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""무작위 방향 회전타원체의 T-행렬(EBCM)과 넓은 크기 범위용 등가 구 근사.

T-행렬: Mishchenko, Travis, Lacis (2002), Scattering, Absorption, and Emission of Light by
Small Particles, 5장. 배정밀도라 큰 입자에서는 수렴하지 않으므로 수렴 여부를 직접 확인한다.
등가 구: Grenfell & Warren (1999), J. Geophys. Res. 104, 31697. 부피와 표면적이 같은 구들의 모음.

aspect = 회전축 길이 / 적도 지름. 1보다 크면 길쭉한(prolate), 작으면 납작한(oblate) 모양.
x 는 부피 등가 구의 크기 파라미터.
"""
from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache

import numpy as np

X_LIMIT = 15.0  # T-행렬을 시도하는 부피 등가 크기 파라미터의 상한


def surface_ratio(aspect: float) -> float:
    """회전타원체의 표면적 / 부피 등가 구의 표면적."""
    if abs(aspect - 1) < 1e-6:
        return 1.0
    a, c = aspect ** (-1 / 3), aspect ** (2 / 3)  # 적도, 축 방향 반지름 (부피 등가 반지름 = 1)
    if aspect > 1:
        e = np.sqrt(1 - (a / c) ** 2)
        s = 0.5 * a * a * (1 + c / (a * e) * np.arcsin(e))
    else:
        e = np.sqrt(1 - (c / a) ** 2)
        s = 0.5 * a * a * (1 + (1 - e * e) / e * np.arctanh(e))
    return float(s)


def _angular(m: int, nmax: int, theta):
    """n = max(m,1)..nmax 의 Wigner d^n_{0m}, pi = m d / sin, tau = d'(theta). 모양 (n, theta)."""
    c, s = np.cos(theta), np.sin(theta)
    d = np.zeros((nmax + 1, theta.size))
    a = 1.0
    for i in range(1, m + 1):
        a *= np.sqrt((2 * i - 1) / (2 * i))
    d[m] = a * s**m
    prev = np.zeros_like(theta)
    for n in range(m, nmax):
        below = d[n - 1] if n > m else prev
        d[n + 1] = ((2 * n + 1) * c * d[n] - np.sqrt(n * n - m * m) * below) / np.sqrt((n + 1) ** 2 - m * m)
    n = np.arange(max(m, 1), nmax + 1)
    dn, below = d[n], np.where((n > m)[:, None], d[n - 1], 0)
    tau = (n[:, None] * c * dn - np.sqrt(n * n - m * m)[:, None] * below) / s
    return n, dn, m * dn / s, tau


def _bessel(z, nmax: int):
    """j_n(z), [z j_n]'/z, n = 1..nmax. 하향 점화식 (모양 (n, z))."""
    start = int(max(nmax, np.abs(z).max()) + 8 * np.cbrt(np.abs(z).max()) + 25)
    r = np.zeros(z.size, complex)
    ratio = np.zeros((nmax + 1, z.size), complex)
    for n in range(start, 0, -1):  # r_n = j_n / j_{n-1}
        r = 1 / ((2 * n + 1) / z - r)
        if n <= nmax:
            ratio[n] = r
    j = np.zeros((nmax + 1, z.size), complex)
    j[0] = np.sin(z) / z
    for n in range(1, nmax + 1):
        j[n] = ratio[n] * j[n - 1]
    n = np.arange(1, nmax + 1)[:, None]
    return j[1:], j[:-1] - n * j[1:] / z


def _hankel(x, nmax: int):
    j, dj = _bessel(x.astype(complex), nmax)
    y = np.zeros((nmax + 1, x.size))
    y[0], y[1] = -np.cos(x) / x, -np.cos(x) / x**2 - np.sin(x) / x
    for n in range(1, nmax):
        y[n + 1] = (2 * n + 1) / x * y[n] - y[n - 1]
    n = np.arange(1, nmax + 1)[:, None]
    return j, dj, j + 1j * y[1:], dj + 1j * (y[:-1] - n * y[1:] / x)


def _t_matrix(m_rel: complex, x: float, aspect: float, nmax: int) -> list[np.ndarray]:
    """m = 0..nmax 별 T 블록. 각 블록의 순서는 [M(n), N(n)]."""
    a, c = x * aspect ** (-1 / 3), x * aspect ** (2 / 3)
    ng = int(1.5 * nmax + abs(m_rel) * max(a, c)) + 20
    mu, w = np.polynomial.legendre.leggauss(2 * ng)
    mu, w = mu[ng:], w[ng:] * 2  # 적도면 대칭이라 반구만 적분
    th = np.arccos(mu)
    st = np.sin(th)
    r = 1 / np.sqrt((st / a) ** 2 + (mu / c) ** 2)
    dr = r**3 * st * mu * (1 / c**2 - 1 / a**2)
    j1, dj1 = _bessel(m_rel * r, nmax)
    j, dj, h, dh = _hankel(r, nmax)
    blocks = []
    for m in range(nmax + 1):
        n, d, pi, tau = _angular(m, nmax, th)
        k = n - 1
        nn, g = n * (n + 1.0), np.sqrt((2 * n + 1) / (n * (n + 1.0)))[:, None]
        # M = f C, N = nn f/(kr) P + f' B;  B = (0, tau, i pi), C = (0, i pi, -tau), P = (d, 0, 0)
        def fields(f, df, z, sign):
            f, df = g * f[k], g * df[k]
            M = (0, sign * 1j * pi * f, -tau * f)
            N = (nn[:, None] * d * f / z, tau * df, sign * 1j * pi * df)
            return M, N
        inner = fields(j1, dj1, m_rel * r, 1)
        even = (n[:, None] + n[None, :]) % 2 == 0

        def q_matrix(f, df):
            outer = fields(f, df, r, -1)

            def J(A, B):  # 바깥 함수(행) x 안쪽 함수(열) 의 면적분 n . (A x B)
                wr, wt = w * r**2, w * r * dr
                val = (B[2] * wr) @ A[1].T - (B[1] * wr) @ A[2].T
                if not np.isscalar(B[0]):
                    val = val - (B[0] * wt) @ A[2].T
                if not np.isscalar(A[0]):
                    val = val + (B[2] * wt) @ A[0].T
                return val
            (Mi, Ni), (Mo, No) = inner, outer
            J11, J12, J21, J22 = J(Mi, Mo), J(Mi, No), J(Ni, Mo), J(Ni, No)
            return np.block([[np.where(even, m_rel * J21 + J12, 0), np.where(even, 0, m_rel * J11 + J22)],
                             [np.where(even, 0, m_rel * J22 + J11), np.where(even, m_rel * J12 + J21, 0)]])
        Q, R = q_matrix(h, dh), q_matrix(j, dj)
        s = np.abs(Q).max(0)
        blocks.append(-np.linalg.solve((Q / s).T, (R / s).T).T)
    return blocks


def _cross_sections(T, x):
    ext = sca = 0.0
    for m, t in enumerate(T):
        f = 1 if m == 0 else 2
        ext -= f * np.trace(t).real
        sca += f * (abs(t) ** 2).sum()
    return 2 * ext / x**2, 2 * sca / x**2  # pi r_v^2 로 나눈 효율


@lru_cache(maxsize=256)
def t_matrix(m_rel: complex, x: float, aspect: float):
    """수렴한 T-행렬 블록. 크기 상한을 넘거나 수렴하지 않으면 None."""
    if x > X_LIMIT:
        return None
    big = x * max(aspect ** (-1 / 3), aspect ** (2 / 3))
    base = int(big + 4.05 * np.cbrt(big)) + 3
    last = None
    with np.errstate(all="ignore"):
        for nmax in (base, base + 3, base + 6):
            try:
                T = _t_matrix(m_rel, x, aspect, nmax)
            except np.linalg.LinAlgError:
                return None
            q = np.array(_cross_sections(T, x))
            if not np.isfinite(q).all():
                return None
            if last is not None and (abs(q / last - 1) < 1e-3).all() and q[1] <= q[0] * (1 + 1e-3):
                return tuple(T)
            last = q
    return None


def cross_sections(m_rel: complex, x: float, aspect: float) -> tuple[float, float] | None:
    """(Qext, Qsca). g 를 구하지 않아 efficiencies 보다 빠르다."""
    T = t_matrix(complex(m_rel), float(x), float(aspect))
    if T is None:
        return None
    qext, qsca = _cross_sections(T, x)
    return float(qsca if complex(m_rel).imag == 0 else qext), float(qsca)


def efficiencies(m_rel: complex, x: float, aspect: float) -> dict[str, float] | None:
    """T-행렬의 방향 평균 효율(부피 등가 구의 단면적 기준, qback 은 레이더 정의)과 g. 수렴하지 않으면 None."""
    q = cross_sections(m_rel, x, aspect)
    if q is None:
        return None
    g = _moments(complex(m_rel), float(x), float(aspect))
    p180 = phase_function(m_rel, x, aspect, 180.0)
    return {"qext": q[0], "qsca": q[1], "qabs": max(q[0] - q[1], 0.0), "qback": float(q[1] * p180),
            "qcross": _backscatter(t_matrix(complex(m_rel), float(x), float(aspect)), x)[1], "g": float(g[1])}


def _amplitudes(t, n, pi_s, tau_s, pi_i, tau_i):
    """차수 m 의 산란 진폭 네 성분, 모양 (입사각, 산란각)."""
    g = np.sqrt((2 * n + 1) / (n * (n + 1.0)))
    al, ar = g * (-1j) ** n, g * 1j ** n
    k = n.size
    s_p, s_t = pi_s * al[:, None], tau_s * al[:, None]
    i_p, i_t = pi_i * ar[:, None], tau_i * ar[:, None]
    t11, t12, t21, t22 = t[:k, :k], t[:k, k:], t[k:, :k], t[k:, k:]
    return [i_p.T @ (t11.T @ s_p + t21.T @ s_t) + i_t.T @ (t12.T @ s_p + t22.T @ s_t),
            i_t.T @ (t11.T @ s_p + t21.T @ s_t) + i_p.T @ (t12.T @ s_p + t22.T @ s_t),
            i_p.T @ (t11.T @ s_t + t21.T @ s_p) + i_t.T @ (t12.T @ s_t + t22.T @ s_p),
            i_t.T @ (t11.T @ s_t + t21.T @ s_p) + i_p.T @ (t12.T @ s_t + t22.T @ s_p)]


def _wigner(k: int, lmax: int, mu) -> np.ndarray:
    """l = k..lmax 의 Wigner d^l_{0k}. 모양 (l, mu)."""
    d = np.zeros((lmax + 1, mu.size))
    d[k] = np.prod([np.sqrt((2 * i - 1) / (2 * i)) for i in range(1, k + 1)]) * np.sqrt(1 - mu**2) ** k
    for l in range(k, lmax):
        below = d[l - 1] if l > k else 0
        d[l + 1] = ((2 * l + 1) * mu * d[l] - np.sqrt(l * l - k * k) * below) / np.sqrt((l + 1) ** 2 - k * k)
    return d[k:]


def _legendre(T) -> np.ndarray:
    """방향 평균한 위상함수의 Legendre 계수 g_l = <P_l>, l = 0..2 nmax.

    산란 세기를 방위각의 cos(k phi) 급수로 나누면 구면조화함수의 덧셈 정리에 따라 P_l 의 적분이
    입사각과 산란각의 적분으로 나뉜다. 모든 적분이 유한 급수라 구적 오차가 없다.
    """
    nmax = len(T) - 1
    mu_i, w_i = np.polynomial.legendre.leggauss(2 * nmax + 2)
    mu_i, w_i = mu_i[nmax + 1:], w_i[nmax + 1:]            # 입사각, 적도면 대칭으로 반구만
    mu_s, w_s = np.polynomial.legendre.leggauss(2 * nmax + 2)
    A = np.zeros((4, nmax + 1, mu_i.size * mu_s.size), complex)
    for m, t in enumerate(T):
        n, _, pi_s, tau_s = _angular(m, nmax, np.arccos(mu_s))
        _, _, pi_i, tau_i = _angular(m, nmax, np.arccos(mu_i))
        for q, v in enumerate(_amplitudes(t, n, pi_s, tau_s, pi_i, tau_i)):
            A[q, m] = (1 if m == 0 else 2) * v.ravel()
    lmax = 2 * nmax
    phi = np.pi * np.arange(lmax + 2) / (lmax + 1)         # 세기는 phi 의 우함수라 반 바퀴면 된다
    w_phi = np.full(phi.size, 1 / (lmax + 1))
    w_phi[[0, -1]] /= 2
    # -m 항은 pi 의 부호만 바뀐다: 대각 성분은 cos, 비대각 성분은 sin 이 된다
    waves = np.outer(phi, np.arange(nmax + 1))
    intensity = sum((b @ a.real) ** 2 + (b @ a.imag) ** 2
                    for a, b in zip(A, (np.cos(waves), np.sin(waves), np.sin(waves), np.cos(waves))))
    series = (np.cos(np.outer(np.arange(lmax + 1), phi)) * w_phi) @ intensity
    series = series.reshape(lmax + 1, mu_i.size, mu_s.size) * w_i[:, None] * w_s
    out = np.zeros(lmax + 1)
    for k, part in enumerate(series):
        out[k:] += (1 if k == 0 else 2) * ((_wigner(k, lmax, mu_i) @ part) * _wigner(k, lmax, mu_s)).sum(1)
    return out / out[0]


@lru_cache(maxsize=256)
def _moments(m_rel, x, aspect) -> np.ndarray:
    return _legendre(t_matrix(m_rel, x, aspect))


def _backscatter(T, x: float) -> tuple[float, float]:
    """방향 평균한 180도 후방산란 효율과 그중 교차 편광의 몫 (레이더 정의, 부피 등가 구의 단면적 기준).

    선형 편광의 입사광에 대해 나란한 편광으로 돌아오는 몫과 직각인 편광으로 돌아오는 몫의 합이 후방산란이다.
    """
    nmax = len(T) - 1
    mu, w = np.polynomial.legendre.leggauss(2 * nmax + 2)
    mu, w = mu[nmax + 1:], w[nmax + 1:]                    # 적도면 대칭으로 반구만
    th = np.arccos(mu)
    s1, s2 = np.zeros(mu.size, complex), np.zeros(mu.size, complex)
    for m, t in enumerate(T):
        n, _, pi, tau = _angular(m, nmax, th)
        g = np.sqrt((2 * n + 1) / (n * (n + 1.0)))[:, None]
        # 산란 방향은 (pi - theta, phi + pi): pi_n 과 tau_n 의 부호가 n+m 의 짝홀에 따라 바뀐다
        sign = (-1.0) ** (n + m)[:, None]
        al, ar = g * ((-1j) ** n)[:, None], g * (1j ** n)[:, None]
        s_p, s_t, i_p, i_t = pi * sign * al, -tau * sign * al, pi * ar, tau * ar
        k = n.size
        t11, t12, t21, t22 = t[:k, :k], t[:k, k:], t[k:, :k], t[k:, k:]
        f = (1 if m == 0 else 2) * (-1) ** m
        s1 += f * ((i_p * (t11.T @ s_p + t21.T @ s_t)).sum(0) + (i_t * (t12.T @ s_p + t22.T @ s_t)).sum(0))
        s2 += f * ((i_t * (t11.T @ s_t + t21.T @ s_p)).sum(0) + (i_p * (t12.T @ s_t + t22.T @ s_p)).sum(0))
    # s1, s2 는 입자의 자오면에 나란하거나 직각인 편광의 진폭. 구에서는 s1 = -s2 이다.
    # 자오면과 편광 사이의 각에 대해 평균하면 교차 편광은 |s1 + s2|^2 / 8 이다 (전체는 (|s1|^2 + |s2|^2) / 2)
    total = 2 * ((abs(s1) ** 2 + abs(s2) ** 2) @ w) / x**2
    return float(total), float((abs(s1 + s2) ** 2 @ w) / 2 / x**2)


def _asymmetry(T) -> float:
    """방향 평균한 비대칭 인자 g. 방위각 적분은 cos(m phi) 급수의 직교성으로 한다."""
    nmax = len(T) - 1
    mu_i, w_i = np.polynomial.legendre.leggauss(2 * nmax + 2)
    mu_i, w_i = mu_i[nmax + 1:], w_i[nmax + 1:]
    mu_s, w_s = np.polynomial.legendre.leggauss(2 * nmax + 2)
    W = w_i[:, None] * w_s
    along, across = mu_i[:, None] * mu_s, np.sqrt(1 - mu_i**2)[:, None] * np.sqrt(1 - mu_s**2)
    flux = moment = 0.0
    before = None
    for m, t in enumerate(T):
        n, _, pi_s, tau_s = _angular(m, nmax, np.arccos(mu_s))
        _, _, pi_i, tau_i = _angular(m, nmax, np.arccos(mu_i))
        A = np.array(_amplitudes(t, n, pi_s, tau_s, pi_i, tau_i)) * (1 if m == 0 else 2)
        # 순서는 cos, sin, sin, cos. m = 0 에서는 sin 항이 없다
        power = (abs(A) ** 2).sum(0) if m else abs(A[0]) ** 2 + abs(A[3]) ** 2
        share = 0.5 if m else 1.0                           # <cos^2(m phi)>
        flux += share * (W * power).sum()
        moment += share * (W * along * power).sum()
        if m:                                               # <cos(m) cos(m-1) cos> 등
            cross = (A * before.conj()).real
            term = cross.sum(0) / 4 if m > 1 else cross[0] / 2 + cross[3] / 2
            moment += 2 * (W * across * term).sum()
        before = A
    return float(moment / flux)


# 입경분포로 평균할 때 쓰는 크기 파라미터의 격자
GRID = np.concatenate([np.geomspace(0.1, 1, 14)[:-1], np.geomspace(1, 50, 60)])


def _solve(m_rel: complex, x: float, aspect: float):
    """격자점 하나의 T-행렬과 (Qext, Qsca, Qback). 두 차수의 결과가 비슷하지 않으면 None.

    입경분포로 평균하면 점마다의 오차가 줄어들므로 t_matrix 보다 느슨한 기준을 써서 더 큰 입자까지 구한다.
    """
    big = x * max(aspect ** (-1 / 3), aspect ** (2 / 3))
    base = int(big + 4.05 * np.cbrt(big)) + 3
    last = None
    with np.errstate(all="ignore"):
        for nmax in (base, base + 3):
            try:
                T = _t_matrix(m_rel, x, aspect, nmax)
            except np.linalg.LinAlgError:
                return None
            q = np.array([*_cross_sections(T, x), _backscatter(T, x)[0]])
            if last is not None and (abs(q / last - 1) < (5e-3, 5e-3, 0.1)).all():
                return T, q
            last = q
    return None


@lru_cache(maxsize=20000)
def _node(m_rel: complex, x: float, aspect: float):
    """격자점 하나의 (Qabs, Qsca, Qback, 교차 편광의 Qback, g). 구하지 못하면 None."""
    solved = _solve(m_rel, x, aspect)
    if solved is None:
        return None
    T, (qext, qsca, back) = solved
    return max(qext - qsca, 0.0) if m_rel.imag else 0.0, qsca, back, _backscatter(T, x)[1], _asymmetry(T)


def table(m_rel: complex, aspect: float, x_max: float) -> tuple[np.ndarray, np.ndarray]:
    """격자 x 와 (Qabs, Qsca, Qback, 교차 Qback, g) 표. x_max 를 덮거나 T-행렬이 불안정해지는 곳에서 끝난다."""
    m_rel, aspect = complex(m_rel), float(aspect)
    nodes = GRID[:min(np.searchsorted(GRID, x_max) + 1, GRID.size)]
    rows, step = [], max(2, os.cpu_count() or 2)
    with ThreadPoolExecutor(step) as pool:
        for i in range(0, nodes.size, step):
            rows += pool.map(lambda x: _node(m_rel, float(x), aspect), nodes[i:i + step])
            if None in rows:
                rows = rows[:rows.index(None)]
                break
    return nodes[:len(rows)], np.array(rows).reshape(-1, 5)


def interpolate(x, nodes, q) -> np.ndarray:
    """표를 보간한 (Qabs, Qsca, Qback, 교차 Qback, g), 모양 (5, len(x)). 표보다 작은 x 는 Rayleigh 법칙으로 잇는다.

    x < 1 은 거듭제곱 꼴이라 로그로, 그 위는 진동하므로 평균이 치우치지 않게 선형으로 보간한다.
    """
    lx, ln = np.log(x), np.log(nodes)
    out = []
    for i, power in enumerate((1, 4, 4, 4, 2)):
        y = np.interp(lx, ln, np.log(np.maximum(q[:, i], 1e-300)))
        small = np.exp(y + power * np.minimum(lx - ln[0], 0))
        out.append(np.where(lx < 0, small, np.interp(lx, ln, q[:, i])))
    return np.array(out)


def phase_function(m_rel, x, aspect, angles) -> np.ndarray | None:
    """T-행렬의 위상함수 (전 입체각 평균 1). 수렴하지 않으면 None."""
    if t_matrix(complex(m_rel), float(x), float(aspect)) is None:
        return None
    g = _moments(complex(m_rel), float(x), float(aspect))
    l = np.arange(g.size)
    return np.polynomial.legendre.legval(np.cos(np.radians(angles)), (2 * l + 1) * g)
