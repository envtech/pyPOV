# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / tests/test_optics.py
# 입력 (Input): 없음 (python -m pytest tests)
# 출력 (Output): 시험 결과(통과 또는 실패)
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 비교에 쓴 OPAC 의 출력값은 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
import io

import numpy as np
import pytest
from matplotlib.figure import Figure

from particleoptics import Material, Particle, Population, bulk, efficiencies, phase_function, single
from particleoptics import spheroid
from particleoptics.aerosol import PRESETS, SHAPES, load_index_table, load_state, phase, save_state
from particleoptics.aerosol import exact_spheroid, parse_index_table, spheroid_lidar
from particleoptics.library import delete_user, load_user, save_user
from particleoptics.opac import COMPONENTS, split_name
from particleoptics.plots import MAPS, VIEWS, Scene, draw, save_gif

BC = PRESETS["Black carbon"]
OPAC_CASES = [
    ("waso", 0, 0.55, 3.905e-06, 3.755e-06, 0.614),
    ("waso", 80, 0.55, 9.584e-06, 9.434e-06, 0.704),
    ("soot", 0, 0.55, 5.54e-07, 1.157e-07, 0.336),
    ("inso", 0, 10.0, 0.007206, 0.004181, 0.658),
    ("ssam", 80, 0.55, 0.003743, 0.003743, 0.784),
    ("sscm", 0, 10.0, 0.06544, 0.0589, 0.69),
    ("miam", 0, 0.55, 0.003121, 0.002741, 0.734),
    ("micm", 0, 10.0, 0.09894, 0.05106, 0.687),
    ("suso", 90, 0.55, 0.0003652, 0.0003652, 0.79),
]


# Bohren & Huffman (1983) 부록 A 의 예제, Wiscombe (1979) 의 표
@pytest.mark.parametrize("m, x, qext, qsca, g", [
    (1.55, 5.21282, 3.10543, 3.10543, 0.63314),
    (1.5 + 1j, 100, 2.097502, 1.283697, 0.850252),
    (0.75, 10, 2.232265, 2.232265, 0.896473),
    (1.33 + 1e-5j, 100, 2.101321, 2.096594, 0.868959),
])
def test_published_values(m, x, qext, qsca, g):
    q = efficiencies(m, x)
    assert q["qext"] == pytest.approx(qext, abs=2e-5)
    assert q["qsca"] == pytest.approx(qsca, abs=2e-5)
    assert q["g"] == pytest.approx(g, abs=2e-5)


def test_rayleigh_limit():
    m, x = 1.5 + 0.1j, 1e-3
    a = (m**2 - 1) / (m**2 + 2)
    q = efficiencies(m, x)
    assert q["qsca"] == pytest.approx(8 / 3 * x**4 * abs(a) ** 2, rel=1e-5)
    assert q["qabs"] == pytest.approx(4 * x * a.imag, rel=1e-5)


def test_batch_equals_scalar():
    x = np.geomspace(1e-3, 800, 450)
    q = efficiencies(1.6 + 0.01j, x)
    np.testing.assert_allclose(q["qext"][::50], [efficiencies(1.6 + 0.01j, v)["qext"] for v in x[::50]], rtol=1e-10)


@pytest.mark.parametrize("m, x", [(1.33, 0.1), (1.53, 6), (1.95 + 0.79j, 12)])
def test_phase_function_normalised_and_consistent_with_g(m, x):
    mu, w = np.polynomial.legendre.leggauss(200)
    p = phase_function(m, x, np.degrees(np.arccos(mu)))
    assert (w * p).sum() / 2 == pytest.approx(1, rel=1e-8)
    assert (w * p * mu).sum() / 2 == pytest.approx(float(efficiencies(m, x)["g"]), abs=1e-8)


def test_monodisperse_bulk_is_single_particle():
    b, s = bulk(Population(1000, 0.3, 1.0), 0.55, BC), single(0.3, 0.55, BC)
    assert b["babs"] == pytest.approx(1000 * s["cabs"])          # cm^-3 um^2 = Mm^-1
    assert b["mass"] == pytest.approx(1000 * np.pi / 6 * 0.027 * 1.8)
    assert b["mabs"] == pytest.approx(b["babs"] / b["mass"])


def test_bulk_matches_dense_quadrature():
    p, s = Population(1000, 0.2, 1.6), np.log(1.6)
    u = np.linspace(-7 * s, 8 * s, 4000)
    d = 0.2 * np.exp(u)
    f = 1000 * np.exp(-u**2 / 2 / s**2) / s / np.sqrt(2 * np.pi) * single(d, 0.55, BC)["cext"]
    assert bulk(p, 0.55, BC)["bext"] == pytest.approx(((f[1:] + f[:-1]) / 2 * np.diff(u)).sum(), rel=1e-4)


def test_population_phase_reduces_to_single():
    a = np.linspace(0, 180, 19)
    np.testing.assert_allclose(phase(Population(10, 0.5, 1.0), 0.55, BC, a)[0], phase(0.5, 0.55, BC, a)[0])


def test_index_table(tmp_path):
    f = tmp_path / "m.csv"
    f.write_text("wavelength,n,k\n0.4,1.5,0.1\n0.8,1.7,0.3\n")
    m = Material(table=load_index_table(f))
    assert complex(m.index(0.6)) == pytest.approx(1.6 + 0.2j)
    with pytest.raises(ValueError):
        m.index(0.3)
    f.write_text("0.4,1.5\n0.8,1.7\n")
    with pytest.raises(ValueError):
        load_index_table(f)


def test_state_roundtrip(tmp_path):
    m = Material("t", 1.5, 0.1, 1.2, ((0.4, 1.5, 0.1), (0.8, 1.7, 0.3)))
    save_state(tmp_path / "s", 0.3, 0.5, Population(5, 0.1, 1.5), m, {"view": "map"})
    assert load_state(tmp_path / "s") == (0.3, 0.5, Population(5, 0.1, 1.5), m, {"view": "map"}, Particle())
    p = Particle("coated", coating=m, coating_fraction=0.2)
    save_state(tmp_path / "s", 0.3, 0.5, Population(), m, {}, p)
    assert load_state(tmp_path / "s")[-1] == p


def test_bad_input():
    for f in (lambda: efficiencies(1.5, 0), lambda: efficiencies(1.5 - 0.1j, 1),
              lambda: Population(sigma_g=0.9), lambda: Material(k=-1)):
        with pytest.raises(ValueError):
            f()


# Bohren & Huffman 식 (8.2)를 mpmath 로 고정밀 계산한 값: 중심 입자 m, 코팅층 m, x, 중심 입자/전체 지름비, Qext, Qsca
@pytest.mark.parametrize("m1, m2, x, f, qext, qsca", [
    (1.95 + 0.79j, 1.53, 0.5, 0.7, 0.29140645196913745, 0.030139151064679116),
    (1.95 + 0.79j, 1.33 + 0.5j, 60, 0.5, 2.1163964690634693, 1.1756724932230285),
    (1.5, 1.33, 120, 0.6, 2.048803647949221, 2.048803647949221),
    (1.8 + 0.7j, 1.33 + 1e-3j, 300, 0.3, 2.046360210709477, 1.3816258067578326),
])
def test_coated_sphere_reference(m1, m2, x, f, qext, qsca):
    q = efficiencies(m2, x, (m1, f))
    assert (q["qext"], q["qsca"]) == (pytest.approx(qext, rel=1e-9), pytest.approx(qsca, rel=1e-9))


def test_coated_with_same_material_is_homogeneous():
    x = np.geomspace(0.05, 3000, 60)
    np.testing.assert_allclose(efficiencies(1.5 + 0.1j, x, (1.5 + 0.1j, 0.6))["qext"],
                               efficiencies(1.5 + 0.1j, x)["qext"], rtol=1e-9)


# pytmatrix 0.3.3 (Mishchenko 의 Fortran 코드) 로 방향 평균한 Qext 와 P(60도)/P(0도)
@pytest.mark.parametrize("aspect, x, m, qext, p60", [
    (2, 3, 1.53 + 0.005j, 3.493138, 0.0478135), (0.5, 8, 1.53 + 0.005j, 2.762508, 0.00733319),
    (3, 5, 1.4 + 0.1j, 3.355688, 0.00615983), (0.4, 3, 1.8 + 0.5j, 3.203505, 0.0182158),
])
def test_spheroid_t_matrix_reference(aspect, x, m, qext, p60):
    assert spheroid.efficiencies(m, x, aspect)["qext"] == pytest.approx(qext, rel=2e-4)
    p = spheroid.phase_function(m, x, aspect, [0.0, 60.0])
    assert p[1] / p[0] == pytest.approx(p60, rel=5e-4)


def test_spheroid_limits():
    assert spheroid.efficiencies(1.5 + 0.02j, 8.0, 1.0)["qsca"] == pytest.approx(
        float(efficiencies(1.5 + 0.02j, 8.0)["qsca"]), rel=1e-9)
    assert spheroid.efficiencies(1.5, 50.0, 1.5) is None  # 상한을 넘으면 값을 내지 않는다
    # 등가 구는 작은 입자에서 부피(흡수)를, 큰 입자에서 투영 면적(소산)을 보존한다
    p = Particle("spheroid", aspect=2.0)
    s = spheroid.surface_ratio(2.0)
    small = [single(1e-3, 0.55, BC, q)["qabs"] for q in (p, Particle())]
    assert small[0] == pytest.approx(small[1], rel=1e-3)
    assert single(100, 0.55, BC, p)["qext"] == pytest.approx(2 * s, rel=0.03)


def test_aggregate_limits():
    p = Particle("aggregate", primary_d=0.03)
    one, many = single(0.03, 0.55, BC, p), single(0.3, 0.55, BC, p)
    assert one["qabs"] == pytest.approx(single(0.03, 0.55, BC)["qabs"])
    assert many["cabs"] == pytest.approx(1000 * one["cabs"])               # N 에 비례하는 흡수
    long = [float(single(d, 20, PRESETS["Carbon film (0.1-20 um)"], p)["csca"]) for d in (0.03, 0.06)]
    assert long[1] / long[0] == pytest.approx(64, rel=0.02)                # 긴 파장에서 N^2


@pytest.mark.parametrize("shape", ["aggregate", "coated", "spheroid"])
@pytest.mark.parametrize("target", [0.3, Population(1000, 0.2, 1.6)])
def test_shape_phase_functions_are_normalised(shape, target):
    mu, w = np.polynomial.legendre.leggauss(300)
    p, _ = phase(target, 0.55, BC, np.degrees(np.arccos(mu)), Particle(shape))
    assert (w * p).sum() / 2 == pytest.approx(1, rel=1e-3)


def test_full_requested_range_is_finite():
    d, wl = np.array([0.1, 1, 10, 100])[:, None], np.array([0.1, 0.55, 10, 20])
    for shape in SHAPES:
        r = single(d, wl, PRESETS["Carbon film (0.1-20 um)"], Particle(shape))
        for q in ("qext", "qsca", "qabs", "g"):
            assert np.isfinite(r[q]).all() and (r[q] >= -0.05).all()


@pytest.mark.parametrize("view", VIEWS)
@pytest.mark.parametrize("pop", [False, True])
def test_views_draw(view, pop):
    fig = Figure(figsize=(4, 4), layout="constrained")
    for m in list(PRESETS.values())[:6]:
        draw(fig, view, Scene(material=m, use_population=pop))
    for shape in SHAPES:
        draw(fig, view, Scene(material=BC, use_population=pop, particle=Particle(shape)))
    if view == "map":
        for q in MAPS:
            draw(fig, view, Scene(), quantity=q)
    fig.savefig(io.BytesIO(), dpi=50)


def test_gif(tmp_path):
    save_gif(tmp_path / "a.gif", "phase2d", Scene(), "d", count=3, dpi=40)
    assert (tmp_path / "a.gif").read_bytes()[:3] == b"GIF"


# OPAC 의 optdat 파일에 실린 값(광물은 구로 계산한 3.1, 나머지는 3.1 과 4.0 이 같다): 수농도 1 cm^-3 의 소산과 산란 계수 [km^-1], 비대칭 인자
@pytest.mark.parametrize("code, rh, wl, ext, sca, g", OPAC_CASES)
def test_opac_coefficients(code, rh, wl, ext, sca, g):
    c = next(c for c in COMPONENTS.values() if c.code == code)
    b = bulk(c.populations[rh], wl, c.materials[rh])
    assert b["bext"] / 1000 == pytest.approx(ext, rel=5e-3)
    assert b["bsca"] / 1000 == pytest.approx(sca, rel=5e-3)
    assert b["g"] == pytest.approx(g, abs=5e-3)


def test_opac_components():
    assert len(COMPONENTS) == 9 and sum(len(c.humidities) for c in COMPONENTS.values()) == 37
    for label, c in COMPONENTS.items():
        for rh, m in c.materials.items():
            assert split_name(m.name) == (label, rh) and len(m.table) == 61


def test_index_input_formats():
    want = ((0.4, 1.5, 0.1), (0.55, 1.6, 0.2))
    for text in ("0.4,1.5,0.1\n0.55,1.6,0.2", "wl\tn\tk\n0.55\t1.6\t0.2\n\n0.4\t1.5\t0.1\n",
                 "# note\n 0.4  1.5 0.1\n0.55; 1.6; 0.2"):
        assert parse_index_table(text.splitlines()) == want
    assert parse_index_table(["400 1.5 0.1", "550 1.6 0.2"], 1e-3) == want


@pytest.mark.parametrize("bad, line", [
    ("0.4 1.5 0.1\n0.5 1.6", 2), ("0.4 1.5 0.1\n0.5 x 0", 2), ("0.4 1.5 -0.1\n0.5 1.5 0", 1),
    ("0.4 1.5 0.1\n0.4 1.6 0", 2), ("0.4 1.5 0.1\nabc", 2), ("0.4 l.5 0.1\n0.5 1.5 0\n0.6 1.5 0", 1),
    ("0 1.5 0\n1 1.5 0", 1), ("0.4 1.5 0.1", None), ("", None)])
def test_index_input_errors_name_the_line(bad, line):
    with pytest.raises(ValueError) as e:
        parse_index_table(bad.splitlines())
    assert e.value.line == line


def test_user_library(tmp_path):
    f = tmp_path / "a" / "m.json"
    m = Material("황사 시료", 1.5, 0.1, 2.6, ((0.4, 1.5, 0.1), (0.8, 1.7, 0.3)))
    assert load_user(f) == {}
    save_user(m, f)
    assert load_user(f) == {m.name: m}
    with pytest.raises(ValueError):
        save_user(BC, f)                     # 기본 물질의 이름은 막는다
    delete_user(m.name, f)
    assert load_user(f) == {}
    f.write_text("{broken")
    with pytest.raises(ValueError):
        save_user(m, f)                      # 손상된 파일을 덮어쓰지 않는다
    assert f.read_text() == "{broken"


def test_lidar_ratio_rayleigh_and_phase_function():
    assert single(0.001, 0.55, PRESETS["Ammonium sulfate"])["lidar"] == pytest.approx(8 * np.pi / 3, rel=1e-4)
    for part in (Particle(), Particle("coated"), Particle("aggregate"), Particle("spheroid", aspect=1.5)):
        s = single(0.5, 0.532, BC, part)
        p = phase(0.5, 0.532, BC, [180.0], part)[0][0]
        ssa = s["ssa"]
        if part.shape == "spheroid":
            t = spheroid.efficiencies(BC.index(0.532), np.pi * 0.5 / 0.532, 1.5)
            ssa = t["qsca"] / t["qext"]
        assert s["lidar"] == pytest.approx(4 * np.pi / (ssa * p), rel=1e-6)


# pytmatrix 0.3.3 으로 방향 평균한 소산 / 180도 미분 산란 단면적
@pytest.mark.parametrize("aspect, x, m, want", [
    (2, 3, 1.53 + 0.005j, 112.282), (0.5, 8, 1.53 + 0.005j, 26.4565), (3, 5, 1.4 + 0.1j, 655.531)])
def test_spheroid_lidar_ratio_reference(aspect, x, m, want):
    q = spheroid.efficiencies(m, x, aspect)
    assert 4 * np.pi * q["qext"] / q["qback"] == pytest.approx(want, rel=5e-4)


def test_bulk_lidar_ratio():
    r = bulk(Population(), 0.532, BC)
    assert r["lidar"] == pytest.approx(r["bext"] / r["beta"])
    # 근사로는 구하지 않는 경우 값을 내지 않는다
    assert np.isnan(bulk(Population(), 0.532, BC, Particle("spheroid"))["lidar"])
    assert np.isnan(single(20.0, 0.532, BC, Particle("spheroid"))["lidar"])


def test_spheroid_backscatter_matches_phase_function():
    T = spheroid.t_matrix(1.53 + 0.005j, 6.0, 1.7)
    q = spheroid.efficiencies(1.53 + 0.005j, 6.0, 1.7)
    assert spheroid._backscatter(T, 6.0)[0] == pytest.approx(q["qback"], rel=1e-9)


# Mishchenko 의 Fortran 코드를 80비트 실수로 컴파일해 같은 격자에서 구한 라이다 비 (532 nm, m = 1.53+0.003i)
@pytest.mark.parametrize("aspect, want", [(2.0, 56.99), (0.5, 40.71)])
def test_spheroid_population_lidar_ratio(aspect, want):
    d, n = Population(dg=0.5, sigma_g=1.8).bins(960)
    r = spheroid_lidar(d, n, 0.532, 1.53 + 0.003j, aspect)
    assert r["lidar"] == pytest.approx(want, rel=3e-3) and r["coverage"] > 0.99
    assert r["lidar"] == pytest.approx(r["bext"] / r["beta"])


def test_spheroid_lidar_mixture_and_limits():
    d, n = Population(dg=0.3, sigma_g=1.4).bins(200)
    one, two, mix = (spheroid_lidar(d, n, 1.064, 1.5 + 0.01j, a) for a in (1.0, 1.5, {1.0: 1, 1.5: 3}))
    assert mix["beta"] == pytest.approx((one["beta"] + 3 * two["beta"]) / 4)
    sphere = bulk(Population(dg=0.3, sigma_g=1.4), 1.064, Material("x", 1.5, 0.01))
    assert one["lidar"] == pytest.approx(sphere["lidar"], rel=0.01)
    tiny = spheroid_lidar([0.001], [1.0], 0.55, 1.5 + 0j, 1.0)
    assert tiny["lidar"] == pytest.approx(8 * np.pi / 3, rel=1e-2)
    assert spheroid_lidar([1.0, 20.0], [1.0, 1.0], 0.532, 1.5 + 0.01j, 3.0)["coverage"] < 0.01


def test_sphericity():
    pop, mat = Population(dg=0.3, sigma_g=1.4), Material("x", 1.5, 0.01)
    wl, m = 1.064, 1.5 + 0.01j
    parts = [Particle("spheroid", aspect=1.6, sphericity=f) for f in (0, 30, 100)]
    none, some, full = (bulk(pop, wl, mat, p) for p in parts)
    sphere = bulk(pop, wl, mat)
    for k in ("bext", "bsca", "g", "lidar"):  # 100% 는 구와 같다
        assert full[k] == pytest.approx(sphere[k], rel=1e-12)
    for k in ("bext", "bsca"):
        assert some[k] == pytest.approx(0.7 * none[k] + 0.3 * sphere[k])
    d, n = pop.bins(1920)
    a, b, c = (spheroid_lidar(d, n, wl, m, 1.6, f) for f in (0, 30, 100))
    assert c["lidar"] == pytest.approx(sphere["lidar"]) and c["coverage"] == 1
    assert b["beta"] == pytest.approx(0.7 * a["beta"] + 0.3 * sphere["beta"])
    for p in parts:  # 위상함수의 규격화와 라이다 비의 일치 (T-행렬과 근사)
        u, w = np.polynomial.legendre.leggauss(300)
        for target in (0.8, pop):
            assert (phase(target, wl, mat, np.degrees(np.arccos(u)), p)[0] * w).sum() / 2 == pytest.approx(1, abs=2e-3)
        s, t = single(0.8, wl, mat, p), exact_spheroid(0.8, wl, mat, p)
        p180 = phase(0.8, wl, mat, [180.0], p)[0][0]
        assert s["lidar"] == pytest.approx(4 * np.pi * t["qext"] / (t["qsca"] * p180))
    both = Particle("spheroid", aspect=2.0, mirror=25, sphericity=20).aspects
    assert both == pytest.approx({1.0: 0.2, 2.0: 0.6, 0.5: 0.2})
    with pytest.raises(ValueError):
        Particle("spheroid", sphericity=101)


def test_spheroid_lidar_extends_to_missing_sizes():
    # 종횡비 3 은 1.6 um 까지만 계산된다. 구가 섞이면 구는 끝까지 더한다
    r = spheroid_lidar([1.0, 3.0], [1.0, 0.1], 0.532, 1.53 + 0.003j, {3.0: 1}, 99)
    s = spheroid_lidar([1.0, 3.0], [1.0, 0.1], 0.532, 1.53 + 0.003j, 1.0)
    assert r["coverage"] > 0.98 and r["bext"] == pytest.approx(s["bext"], rel=0.02)
