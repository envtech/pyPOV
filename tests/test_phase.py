# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / tests/test_phase.py
# 입력 (Input): 없음 (python -m pytest tests)
# 출력 (Output): 시험 결과(통과 또는 실패)
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""0.9 에서 더한 기능: 회전타원체 입경분포의 T-행렬 위상함수와 복사전달 입력 파일."""
import csv

import numpy as np
import pytest

from particleoptics import Material, Particle, Population, bulk, kernels, spheroid
from particleoptics.__main__ import main
from particleoptics.aerosol import PRESETS, Component, Mixture, legendre_moments, phase, save_phase

DUST = Material("dust", 1.53, 0.003, 2.6)
MIX = Particle("spheroid", aspect=2.0, mirror=20.0, sphericity=10.0)
FINE = Population(100, 0.4, 1.6)


# Mishchenko 의 Fortran 코드 (pytmatrix 의 ampld, 80비트 연산)로 방향 평균한 Qsca P
@pytest.mark.parametrize("aspect, x, m, expected", [
    (2.0, 3.0, 1.535 + 0.003j, (26.952723, 0.784289, 0.254734)),
    (0.5, 5.0, 1.435, (38.876612, 0.721579, 0.338785)),
    (1.5, 8.0, 1.535 + 0.01j, (6.470702, 0.467809, 0.719306))])
def test_single_spheroid_matches_fortran(aspect, x, m, expected):
    p = spheroid.phase_function(m, x, aspect, [20, 90, 150]) * spheroid.cross_sections(m, x, aspect)[1]
    np.testing.assert_allclose(p, expected, rtol=1e-3)


def test_table_matches_direct_t_matrix():
    m, aspect, area = 1.52 + 0.005j, 1.7, np.exp(-np.linspace(-2, 2, 60) ** 2)
    x, angles = np.geomspace(1, 7, 60), np.array([0, 10, 30, 90, 120, 150, 175, 180.0])
    direct = scatter = 0.0
    for v, a in zip(x, area):
        T, (_, qsca, _) = spheroid._solve(m, float(v), aspect)
        chi = spheroid._legendre(T)
        l = np.arange(chi.size)
        direct = direct + a * qsca * np.polynomial.legendre.legval(np.cos(np.radians(angles)), (2 * l + 1) * chi)
        scatter += a * qsca
    total, sca, inside = kernels.phase(m, x, area, aspect, angles)
    assert inside == pytest.approx(sca) and sca == pytest.approx(scatter, rel=0.005)
    np.testing.assert_allclose(total / sca, direct / scatter, rtol=0.05)


@pytest.mark.parametrize("pop, wl", [(FINE, 0.532), (Population(1, 1.0, 2.0), 1.02)])
def test_population_phase_agrees_with_g_and_lidar_ratio(pop, wl):
    r = bulk(pop, wl, DUST, MIX, 480)
    p, method = phase(pop, wl, DUST, [180.0], MIX)
    assert method.startswith("T-matrix") and r["coverage"] > 0.95
    assert 4 * np.pi / (r["ssa"] * p[0]) == pytest.approx(r["lidar"], rel=0.01)
    assert legendre_moments(pop, wl, DUST, MIX)[1] == pytest.approx(r["g"], abs=0.002)


@pytest.mark.parametrize("k", [0.0, 0.003, 0.05])
def test_sizes_beyond_the_table(k):
    """표보다 큰 입자: 규격화되고, 실제로는 표에 있는 크기로 시험하면 등가 구보다 옆과 뒤가 잘 맞는다."""
    m, x = complex(1.535, k), np.geomspace(20, 60, 40)
    mu, w = np.polynomial.legendre.leggauss(300)
    total, sca, inside = kernels.phase(m, x * 2, np.ones(40), 2.0, np.degrees(np.arccos(mu)))
    assert inside == 0 and (total > 0).all() and total @ w / 2 / sca == pytest.approx(1, abs=0.01)
    ia = 5  # 종횡비 1.5
    nodes, _ = kernels._nodes(ia, m)
    cut = int(np.searchsorted(nodes, 20))
    qsca, shape = kernels._phase_nodes(ia, m, slice(cut, nodes.size))
    angles = np.arange(60, 175, 5.0)
    true = kernels._at_angles(shape.sum(0), angles)
    new = kernels._large(ia, m, nodes[cut:], qsca, cut, angles)
    s = spheroid.surface_ratio(1.5)
    q = kernels.mie_efficiencies(np.full(qsca.size, m), nodes[cut:] / s)["qsca"]
    old = (qsca * 2 / (q * (nodes[cut:] / s) ** 2)) @ sum(kernels.intensities(m, nodes[cut:] / s, angles))
    error, before = (np.abs(np.log(v / true)).mean() for v in (new, old))
    assert error < 0.3 and error < before + 0.01  # 흡수가 강하면 둘 다 3% 안팎이다


def test_index_outside_the_table_falls_back_to_spheres():
    p, method = phase(FINE, 0.55, Material("x", 1.9, 0.5), [0.0, 90.0], MIX)
    assert method == "equal-V/S spheres" and np.isfinite(p).all()


def test_phase_file(tmp_path):
    f = tmp_path / "p.csv"
    mix = Mixture((Component(DUST, FINE, MIX), Component(PRESETS["Ammonium sulfate"], Population(1000, 0.15, 1.6))))
    for target, mat, part in ((FINE, DUST, MIX), (mix, None, MIX), (0.5, DUST, Particle())):
        save_phase(f, target, 0.55, mat, part)
        with open(f, encoding="utf-8") as fh:
            rows = [r for r in csv.reader(fh) if not r[0].startswith("#")]
        assert rows[0] == ["angle_deg", "phase_function", "l", "legendre_chi_l"]
        table = np.array([[float(v or "nan") for v in r] for r in rows[1:]])
        assert table[0, 3] == 1 and np.isfinite(table[:, 1]).all()
        chi = table[np.isfinite(table[:, 3]), 3]
        l = np.arange(chi.size)
        at = np.isin(table[:, 0], (30, 90, 150))
        series = np.polynomial.legendre.legval(np.cos(np.radians(table[at, 0])), (2 * l + 1) * chi)
        np.testing.assert_allclose(series, table[at, 1], rtol=0.01)
    main(["--population", "--shape", "spheroid", "--n", "1.5", "--k", "0.01", "--phase-out", str(f)])
    assert "T-matrix" in f.read_text(encoding="utf-8")
