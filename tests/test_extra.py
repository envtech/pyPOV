# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / tests/test_extra.py
# 입력 (Input): 없음 (python -m pytest tests)
# 출력 (Output): 시험 결과(통과 또는 실패)
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 비교에 쓴 OPAC 의 출력값은 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""0.8 에서 더한 기능: 편광소멸도, 표 보간, 혼합, 실측 입경분포, AERONET, 불확실도."""
import numpy as np
import pytest
from matplotlib.figure import Figure

from particleoptics import Material, Particle, Population, bulk, kernels, spheroid
from particleoptics import aeronet, figures
from particleoptics.__main__ import main
from particleoptics.aerosol import (PRESETS, Component, Mixture, SizeTable, load_state, phase, save_spectrum, save_state,
                                    spheroid_lidar)
from particleoptics.analysis import compare_shapes, monodisperse, relevant_inputs, uncertainty
from particleoptics.mixing import RULES, effective_index, internal_mixture
from particleoptics.opac import COMPONENTS, TYPES, aerosol_type
from particleoptics.spheroid import surface_ratio
from particleoptics.plots import VIEWS, Scene, draw
from particleoptics.sizes import parse_size_table

DUST = Material("dust", 1.53, 0.005, 2.6)
MIX = Particle("spheroid", aspect=2.0, mirror=20.0, sphericity=10.0)
POP = Population(100, 0.6, 1.7)


# Mishchenko 의 Fortran 코드 (ampld, 방향 평균)로 구한 선형 편광소멸도
@pytest.mark.parametrize("aspect, x, m, expected", [
    (2.0, 3.0, 1.53 + 0.005j, 0.29914), (0.5, 5.0, 1.50 + 0.003j, 0.47410),
    (1.5, 6.0, 1.45 + 0.01j, 0.55529), (0.7, 4.0, 1.56 + 0j, 0.13989)])
def test_depolarization_reference(aspect, x, m, expected):
    q = spheroid.efficiencies(m, x, aspect)
    assert q["qcross"] / (q["qback"] - q["qcross"]) == pytest.approx(expected, abs=2e-4)


def test_sphere_does_not_depolarize():
    r = bulk(POP, 0.532, DUST)
    assert r["depol"] == 0 and r["coverage"] == pytest.approx(1)
    near = spheroid_lidar(*POP.bins(200), 0.532, 1.53 + 0.005j, 1.0)
    assert near["depol"] == 0


@pytest.mark.parametrize("m, aspect", [(1.53 + 0.005j, 2.0), (1.48 + 0.002j, 0.6), (1.42 + 0.02j, 1.35)])
def test_table_agrees_with_direct_t_matrix(m, aspect):
    pop = Population(1, 0.4, 1.5)
    a = bulk(pop, 0.532, Material("x", m.real, m.imag), Particle("spheroid", aspect=aspect))
    b = spheroid_lidar(*pop.bins(1920), 0.532, m, aspect)
    for q, tol in (("bext", 0.01), ("ssa", 0.003), ("g", 0.01), ("lidar", 0.06)):
        assert a[q] == pytest.approx(b[q], rel=tol), q
    assert a["depol"] == pytest.approx(b["depol"], abs=0.03)  # 종횡비 사이의 보간 오차


def test_outside_table_has_no_lidar_but_finite_extinction():
    r = bulk(POP, 0.55, PRESETS["Black carbon"], Particle("spheroid", aspect=1.5))
    assert np.isnan(r["lidar"]) and np.isnan(r["depol"]) and r["coverage"] == 0 and r["bext"] > 0
    assert kernels.efficiencies(1.53 + 0j, np.array([1.0]), 3.0) is None


# ---- 혼합 ----
def test_external_mixture_adds_components():
    a, b = Component(DUST, POP, MIX), Component(PRESETS["Ammonium sulfate"], Population(1000, 0.15, 1.6))
    ra, rb = (bulk(c.population, 0.55, c.material, c.particle) for c in (a, b))
    r = bulk(Mixture((a, b)), 0.55)
    for q in ("bext", "bsca", "beta", "mass"):
        assert r[q] == pytest.approx(ra[q] + rb[q])
    assert ra["depol"] > r["depol"] > 0
    angles = np.linspace(0, 180, 1801)
    p, _ = phase(Mixture((a, b)), 0.55, DUST, angles)
    t = np.radians(angles)
    assert np.sum((p * np.sin(t))[1:] + (p * np.sin(t))[:-1]) / 4 * (t[1] - t[0]) == pytest.approx(1, abs=0.01)


# OPAC 3.1 의 출력 opac.out (continental polluted, 0.55 um): 소산 [km^-1], SSA
@pytest.mark.parametrize("rh, ext, ssa", [(50, 0.1240, 0.849)])
def test_opac_type_matches_opac_output(rh, ext, ssa):
    r = bulk(aerosol_type("Continental polluted", rh), 0.55)
    assert r["bext"] / 1000 == pytest.approx(ext, rel=0.005)
    assert r["ssa"] == pytest.approx(ssa, abs=0.002)


# OPAC 4.0 의 mian00 (축적 모드 광물, 회전타원체): 종횡비의 비율, 파장별 소산 [km^-1], SSA, g. OPAC 의 반지름은 단면적 등가이다
def test_opac4_nonspherical_mineral():
    shares = {1.2: 0.103, 1.4: 0.234, 1.6: 0.218, 1.8: 0.157, 2.0: 0.101, 2.2: 0.065, 2.4: 0.041, 2.5: 0.081}  # 2.6~3.0 은 2.5 로
    c = next(c for c in COMPONENTS.values() if c.code == "miam")
    p, mat = c.populations[0], c.materials[0]
    for wl, ext, ssa, g in ((0.55, 0.003145, 0.8823, 0.7367), (1.0, 0.003432, 0.9471, 0.7043)):
        b = s = gs = 0.0
        for aspect, share in shares.items():
            f = surface_ratio(aspect) ** -0.5        # 단면적 등가 지름을 부피 등가 지름으로
            pop = Population(share, p.dg * f, p.sigma_g, p.d_min * f, p.d_max * f)
            r = bulk(pop, wl, mat, Particle("spheroid", aspect=aspect))
            b, s, gs = b + r["bext"], s + r["bsca"], gs + r["bsca"] * r["g"]
        assert b / 1000 == pytest.approx(ext, rel=0.005)
        assert s / b == pytest.approx(ssa, abs=0.003) and gs / s == pytest.approx(g, abs=0.004)


def test_opac_antarctic_follows_4_0():
    assert TYPES["Antarctic"] == {"ssam": 0.047, "miam": 3.993e-2, "suso": 42.9} and len(TYPES) == 10


def test_every_opac_type_runs():
    for name in TYPES:
        r = bulk(aerosol_type(name, 80, aeronet.SPHEROID), 0.55, count=240)
        assert r["bext"] > 0 and 0.5 < r["ssa"] <= 1 and 0.5 < r["g"] < 0.9
    with pytest.raises(ValueError):
        aerosol_type("Urban", 33)


def test_mixing_rules():
    m = np.array([[1.33 + 0j], [1.95 + 0.79j]])
    for rule in RULES:
        assert effective_index(m, (1, 0), rule)[0] == pytest.approx(m[0, 0])
        assert effective_index(m, (0, 1), rule)[0] == pytest.approx(m[1, 0])
        assert effective_index(m[[0, 0]], (3, 7), rule)[0] == pytest.approx(1.33)
    e = effective_index(m, (0.7, 0.3), "bruggeman")[0] ** 2
    assert abs(sum(f * (x**2 - e) / (x**2 + 2 * e) for f, x in zip((0.7, 0.3), m[:, 0]))) < 1e-10
    assert effective_index(m, (50, 50), "volume")[0] == pytest.approx(1.64 + 0.395j)
    h, i = m[0, 0] ** 2, m[1, 0] ** 2
    x = effective_index(m, (0.7, 0.3), "mg")[0] ** 2
    assert (x - h) / (x + 2 * h) == pytest.approx(0.3 * (i - h) / (i + 2 * h))
    with pytest.raises(ValueError):
        effective_index(m, (-1, 2))


def test_internal_mixture_table_covers_common_range():
    w = PRESETS["Water (0.1-20 um)"]
    r = internal_mixture([(w, 50), (PRESETS["Diesel soot (0.26-20 um)"], 50)], "volume", "mix")
    assert r.table[0][0] == pytest.approx(0.26, abs=0.01) and r.density == pytest.approx(1.4)
    with pytest.raises(ValueError):
        internal_mixture([(w, 1)], "volume", "mix")


# ---- 실측 입경분포 ----
def test_size_table_reproduces_lognormal():
    p = Population(500, 0.3, 1.6)
    d = np.geomspace(0.02, 6, 60)
    s = np.log(p.sigma_g)
    n = p.number / (s * np.sqrt(2 * np.pi)) * np.exp(-np.log(d / p.dg) ** 2 / (2 * s**2))
    want = bulk(p, 0.55, DUST)
    texts = {"dN/dlogD": n * np.log(10), "dN/dlnD": n, "dN": n * np.log(d[1] / d[0]),
             "dV/dlnD": n * np.pi / 6 * d**3, "dV/dlogD": n * np.pi / 6 * d**3 * np.log(10)}
    for kind, v in texts.items():
        t = parse_size_table([f"{a * 500},{b}" for a, b in zip(d, v)], kind, 1e-3, radius=True)  # 반지름, nm
        r = bulk(t, 0.55, DUST)
        for q in ("bext", "ssa", "g", "mass"):
            assert r[q] == pytest.approx(want[q], rel=0.01), (kind, q)


def test_size_table_errors_name_the_line():
    for text, line in (("D v\n1 2\n2 x", 3), ("1 2\n-1 3", 2), ("1 2\n1 3", 2), ("1 2\n3 -1", 2)):
        with pytest.raises(ValueError) as e:
            parse_size_table(text.splitlines())
        assert e.value.line == line
    for text in ("", "1 2", "1 0\n2 0"):
        with pytest.raises(ValueError):
            parse_size_table(text.splitlines())


# ---- 상태와 화면 ----
@pytest.mark.parametrize("pop", [SizeTable((0.1, 1.0, 5.0), (1.0, 5.0, 1.0), True, "sample", True),
                                 Mixture((Component(DUST, POP, MIX), Component(DUST, SizeTable((0.1, 1), (2, 1)))), "two")])
def test_state_round_trip_and_views(tmp_path, pop):
    save_state(tmp_path / "s.json", 1.0, 0.55, pop, DUST, {}, MIX)
    assert load_state(tmp_path / "s.json")[2] == pop
    save_spectrum(tmp_path / "s.csv", 1.0, pop, DUST, np.array([0.5, 1.0]), MIX)
    assert (tmp_path / "s.csv").read_text().count("\n") >= 5
    for view in VIEWS:
        if view not in ("map", "surface"):
            draw(Figure(figsize=(6, 5)), view, Scene(1.0, 0.55, DUST, pop, True, MIX))


def test_compare_shapes_uses_the_same_volume():
    r = compare_shapes(POP, 0.55, DUST, MIX)
    assert r["sphere"]["bext"] == bulk(POP, 0.55, DUST)["bext"]
    assert r["spheroid"]["lidar"] > 1.5 * r["sphere"]["lidar"]
    assert r["sphere"]["mass"] == pytest.approx(r["spheroid"]["mass"])
    assert np.isnan(r["aggregate"]["depol"])


# ---- 불확실도 ----
def test_uncertainty():
    r = uncertainty(POP, 0.55, DUST, Particle(), {"n": 0.03, "k": 30, "size": 0}, count=60)
    assert r.base["ssa"] == pytest.approx(bulk(POP, 0.55, DUST, count=960)["ssa"])
    assert r.alone["ssa"]["k"] > r.alone["ssa"]["n"] and "size" not in r.sigmas
    mid, lo, hi = r.interval("ssa")
    assert lo < mid < hi and lo < r.base["ssa"] < hi
    small = uncertainty(POP, 0.55, DUST, Particle(), {"k": 3}, count=60)
    assert small.alone["ssa"]["k"] == pytest.approx(r.alone["ssa"]["k"] / 10, rel=0.3)
    assert uncertainty(POP, 0.55, DUST, Particle(), {"k": 3}, stop=lambda: True) is None
    assert "sigma_g" not in relevant_inputs(monodisperse(1.0), Particle())
    for bad in ({}, {"aspect": 5}, {"n": -1}):
        with pytest.raises(ValueError):
            uncertainty(POP, 0.55, DUST, Particle(), bad)
    figures.draw_uncertainty(Figure(figsize=(9, 5)), r, "test")


# ---- AERONET ----
WLS = (440, 675, 870, 1020)
RADII = [0.05 * 15 ** (0.5 * i / 5.5) for i in range(22)]


def _file(path, sphericity, times=("05:00:00",), size=0.05):
    names = ["AERONET_Site", "Date(dd:mm:yyyy)", "Time(hh:mm:ss)"]
    values = ["Test", "01:04:2020", None]
    for q in ("Refractive_Index-Real_Part", "Refractive_Index-Imaginary_Part", "AOD_Extinction-Total",
              "Single_Scattering_Albedo", "Asymmetry_Factor-Total", "Lidar_Ratio", "Depolarization_Ratio"):
        for w in WLS:
            names.append(f"{q}[{w}nm]")
            values.append({"Refractive_Index-Real_Part": 1.5, "Refractive_Index-Imaginary_Part": 0.004}.get(q, 0.5))
    names += ["Sphericity_Factor(%)", "Extinction_Angstrom_Exponent_440-870nm-Total"] + [f"{r:.6f}" for r in RADII]
    values += [sphericity, 0.3] + [size] * len(RADII)
    rows = [",".join(str(t if v is None else v) for v in values) for t in times]
    path.write_text("AERONET Version 3\nheader\n" + ",".join(names) + "\n" + "\n".join(rows) + "\ncut,row\n")
    return path


def test_aeronet_files(tmp_path):
    level2 = _file(tmp_path / "a.ALM20", -999.0)
    level1 = _file(tmp_path / "a.ALM15", 25.0, ("04:00:00", "05:00:00"))
    alone, = aeronet.read(level2)
    assert np.isnan(alone.sphericity) and alone.wavelengths == (0.44, 0.675, 0.87, 1.02)
    r, = aeronet.read_files([level2, level1])       # Level 1.5 에만 있는 04 시 자료는 버린다
    assert r.sphericity == 25 and r.time.hour == 5
    assert aeronet.calculate(alone, MIX)["depol"][0] > aeronet.calculate(r, MIX)["depol"][0] > 0
    # 직접 적분한 값: tau = int Qext (pi D^2/4) (dV/dlnr) / (pi D^3/6) dln r
    from particleoptics import efficiencies
    d = np.geomspace(2 * RADII[0], 2 * RADII[-1], 4001)
    f = efficiencies(np.full(d.shape, 1.5 + 0.004j), np.pi * d / 0.44)["qext"] * 1.5 / d * 0.05
    assert aeronet.calculate(r)["bext"][0] == pytest.approx(((f[1:] + f[:-1]) / 2).sum() * np.log(d[1] / d[0]), rel=0.002)
    results = aeronet.calculate_all([r], progress=lambda i, n: None)
    aeronet.save_results(tmp_path / "o.csv", [r], results)
    assert len((tmp_path / "o.csv").read_text().splitlines()) == 2
    figures.draw_retrieval(Figure(figsize=(9, 6)), r, aeronet.calculate(r), aeronet.calculate(r, MIX))
    figures.draw_statistics(Figure(figsize=(9, 6)), [r], results, 0)
    (tmp_path / "bad").write_text("nothing")
    with pytest.raises(ValueError):
        aeronet.read(tmp_path / "bad")


# ---- 명령행 ----
def test_command_line(tmp_path, capsys):
    main(["--opac-type", "Desert", "--rh", "50", "--shape", "spheroid", "--value"])
    assert "depol" in capsys.readouterr().out
    (tmp_path / "d.txt").write_text("0.1 100\n0.5 50\n2 1\n")
    main(["--size-table", str(tmp_path / "d.txt"), "--uncertainty", "n=0.02"])
    assert "median" in capsys.readouterr().out
    main(["--aeronet", str(_file(tmp_path / "a", 10.0)), "--out", str(tmp_path / "o.csv")])
    assert (tmp_path / "o.csv").exists()
    with pytest.raises(SystemExit):
        main(["--uncertainty", "aspect=3"])
