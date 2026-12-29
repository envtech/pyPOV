# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / particleoptics/mie.py
# 입력 (Input): 복소굴절률, 크기 파라미터, 산란각 [도], 선택: 코팅된 구의 중심 입자
# 출력 (Output): 효율 Qext, Qsca, Qabs, Qback 과 g, 산란 세기, 위상함수
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""균질 구와 코팅된 구의 Mie 산란 (Bohren & Huffman 1983, 4장과 8장).

굴절률은 m = n + ik (k >= 0, 매질에 대한 상대값), 크기 파라미터는 x = pi D / lambda 이다.
여러 x 를 한 번에 계산하도록 벡터화했다.
"""
from __future__ import annotations

import numpy as np

from .i18n import tr

X_MAX = 6500.0


def _log_derivative(z, nmax: int, start: int) -> np.ndarray:
    """D_n(z) = psi_n'(z)/psi_n(z), n = 0..nmax. 하향 점화식."""
    out = np.zeros((nmax + 1, z.size), z.dtype)
    d = np.zeros(z.size, z.dtype)
    for n in range(start, 0, -1):
        d = n / z - 1 / (d + n / z)
        if n - 1 <= nmax:
            out[n - 1] = d
    return out


def _check(m, x):
    if not ((x > 0) & (x <= X_MAX)).all():
        raise ValueError(tr("크기 파라미터는 0 초과 {:g} 이하여야 합니다.", X_MAX))
    if not ((m.real > 0) & (m.imag >= 0)).all():
        raise ValueError(tr("굴절률은 n > 0, k >= 0 이어야 합니다."))


def _shell_derivatives(m1, m2, x1, x2, D11, nmax: int, start: int):
    """코팅 입자의 유효 로그 미분 H^a, H^b (Yang 2003, Appl. Opt. 42, 1710, 식 7-8 의 2층)."""
    z1, z2 = m2 * x1, m2 * x2
    D1a, D1b = _log_derivative(z1, nmax, start), _log_derivative(z2, nmax, start)
    # D^(3)_n 은 zeta_n 의 로그 미분. psi_n zeta_n 곱의 상향 점화식으로 구한다
    pz = [0.5 * (1 - np.exp(2j * z)) for z in (z1, z2)]
    D3 = [np.full(z.shape, 1j) for z in (z1, z2)]
    q = (np.exp(-2 * (z2.imag - z1.imag)) * (np.exp(-2 * z1.imag) - np.exp(-2j * z1.real))
         / (np.exp(-2 * z2.imag) - np.exp(-2j * z2.real)))
    Ha, Hb = np.zeros_like(D1a), np.zeros_like(D1a)
    for n in range(1, nmax + 1):
        for i, (z, D1) in enumerate(((z1, D1a), (z2, D1b))):
            pz[i] = pz[i] * (n / z - D1[n - 1]) * (n / z - D3[i])
            D3[i] = D1[n] + 1j / pz[i]
        q = q * (D3[0] + n / z1) / (D1a[n] + n / z1) * (D1b[n] + n / z2) / (D3[1] + n / z2)
        g1, g2 = m2 * D11[n] - m1 * D1a[n], m2 * D11[n] - m1 * D3[0]
        Ha[n] = (g2 * D1b[n] - q * g1 * D3[1]) / (g2 - q * g1)
        g1, g2 = m1 * D11[n] - m2 * D1a[n], m1 * D11[n] - m2 * D3[0]
        Hb[n] = (g2 * D1b[n] - q * g1 * D3[1]) / (g2 - q * g1)
    return Ha, Hb


def coefficients(m, x, core=None) -> tuple[np.ndarray, np.ndarray]:
    """산란 계수 a_n, b_n. 모양은 (n_max, len(x)), 수렴 차수를 넘는 항은 0.

    core = (중심 입자의 굴절률, 중심 입자의 지름 / 전체 지름)을 주면 m 은 코팅층의 굴절률이다.
    """
    x = np.atleast_1d(np.asarray(x, float)).ravel()
    m = np.broadcast_to(np.asarray(m, complex), x.shape)
    _check(m, x)
    stop = np.ceil(x + 4.05 * np.cbrt(x) + 2).astype(int)  # Wiscombe (1980)
    nmax = int(stop.max())
    zmax = float(np.abs(m * x).max())
    if core is not None:
        m1 = np.broadcast_to(np.asarray(core[0], complex), x.shape)
        x1 = x * np.broadcast_to(np.asarray(core[1], float), x.shape)
        _check(m1, x1)
        zmax = max(zmax, float(np.abs(m1 * x1).max()))
    # |z| 보다 충분히 위에서 시작해야 흡수가 없는 큰 입자에서도 초기값의 영향이 사라진다
    start = int(max(nmax, zmax + 8 * np.cbrt(zmax))) + 16

    a = np.zeros((nmax, x.size), complex)
    b = np.zeros_like(a)
    with np.errstate(all="ignore"):
        Dx = _log_derivative(x, nmax, start)
        if core is None:
            Ha = Hb = _log_derivative(m * x, nmax, start)
        else:
            Ha, Hb = _shell_derivatives(m1, m, x1, x, _log_derivative(m1 * x1, nmax, start), nmax, start)
        # chi 는 상향 점화식이 안정하고, psi 는 Wronskian 으로 구한다
        chi0, chi1 = -np.sin(x), np.cos(x)  # chi_{-1}, chi_0
        psi_prev = np.sin(x)
        for n in range(1, nmax + 1):
            chi = (2 * n - 1) / x * chi1 - chi0
            chi0, chi1 = chi1, chi
            psi = 1 / ((Dx[n] + n / x) * chi - chi0)
            xi, xi_prev = psi - 1j * chi, psi_prev - 1j * chi0
            ta, tb = Ha[n] / m + n / x, Hb[n] * m + n / x
            on = n <= stop
            a[n - 1, on] = ((ta * psi - psi_prev) / (ta * xi - xi_prev))[on]
            b[n - 1, on] = ((tb * psi - psi_prev) / (tb * xi - xi_prev))[on]
            psi_prev = psi
    return a, b


def efficiencies(m, x, core=None) -> dict[str, np.ndarray]:
    """효율 인자 Qext, Qsca, Qabs, Qback(레이더 정의)과 비대칭 인자 g."""
    shape = np.shape(x)
    x = np.atleast_1d(np.asarray(x, float)).ravel()
    m = np.broadcast_to(np.asarray(m, complex), shape).ravel()
    if core is not None:
        core = (np.broadcast_to(np.asarray(core[0], complex), shape).ravel(),
                np.broadcast_to(np.asarray(core[1], float), shape).ravel())
    # 비슷한 크기끼리 묶으면 작은 입자에 필요 없는 고차 항을 계산하지 않는다
    parts = np.array_split(np.argsort(x), max(1, x.size // 200))
    out = {k: np.empty(x.size) for k in ("qext", "qsca", "qabs", "qback", "g")}
    for idx in parts:
        for k, v in _efficiencies(m[idx], x[idx], core and (core[0][idx], core[1][idx])).items():
            out[k][idx] = v
    return {k: v.reshape(shape) for k, v in out.items()}


def _efficiencies(m, x, core):
    a, b = coefficients(m, x, core)
    n = np.arange(1, len(a) + 1)[:, None]
    qext = 2 / x**2 * ((2 * n + 1) * (a + b).real).sum(0)
    qsca = 2 / x**2 * ((2 * n + 1) * (abs(a) ** 2 + abs(b) ** 2)).sum(0)
    clear = (m.imag == 0) & (True if core is None else core[0].imag == 0)
    qext = np.where(clear, qsca, qext)  # 흡수가 없으면 같다. 반올림 차이를 없앤다
    n1 = n[:-1]
    g = 4 / (x**2 * qsca) * (
        (n1 * (n1 + 2) / (n1 + 1) * (a[:-1] * a[1:].conj() + b[:-1] * b[1:].conj()).real).sum(0)
        + ((2 * n + 1) / (n * (n + 1)) * (a * b.conj()).real).sum(0))
    qback = abs(((2 * n + 1) * (-1.0) ** n * (a - b)).sum(0)) ** 2 / x**2
    return {"qext": qext, "qsca": qsca, "qabs": np.maximum(qext - qsca, 0), "qback": qback, "g": g}


def intensities(m, x, angles, core=None) -> tuple[np.ndarray, np.ndarray]:
    """|S1|^2 (수직 편광)과 |S2|^2 (평행 편광). 모양은 (len(x), len(angles)), 각도는 deg."""
    a, b = coefficients(m, x, core)
    mu = np.cos(np.radians(np.asarray(angles, float)))
    nmax = len(a)
    pi, tau = np.zeros((nmax, mu.size)), np.zeros((nmax, mu.size))
    p0, p1 = np.zeros_like(mu), np.ones_like(mu)
    for n in range(1, nmax + 1):
        pi[n - 1], tau[n - 1] = p1, n * mu * p1 - (n + 1) * p0
        p0, p1 = p1, ((2 * n + 1) * mu * p1 - (n + 1) * p0) / n
    n = np.arange(1, nmax + 1)[:, None]
    f = (2 * n + 1) / (n * (n + 1))
    s1 = (f * a).T @ pi + (f * b).T @ tau
    s2 = (f * a).T @ tau + (f * b).T @ pi
    return abs(s1) ** 2, abs(s2) ** 2


def phase_function(m, x: float, angles, core=None) -> np.ndarray:
    """비편광 입사광의 위상함수 P. 전 입체각 평균이 1이 되도록 규격화한다."""
    i1, i2 = intensities(m, x, angles, core)
    return 2 * (i1 + i2)[0] / (x**2 * efficiencies(m, float(x), core)["qsca"])
