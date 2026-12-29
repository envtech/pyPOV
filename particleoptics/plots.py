# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / particleoptics/plots.py
# 입력 (Input): 계산 조건(Scene), 화면 종류, 물리량
# 출력 (Output): matplotlib Figure 에 그린 그림, GIF
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""시각화. draw() 는 계산 조건(Scene)을 받아 matplotlib Figure 에 그린다."""
from __future__ import annotations

from dataclasses import dataclass, field, replace

import numpy as np
from matplotlib import colormaps, font_manager, rc_context
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LogNorm, Normalize
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

from .aerosol import (PRESETS, Material, Mixture, Particle, Population, SizeTable, angstrom, bulk, exact_spheroid,
                      phase, single)
from .analysis import SHAPE_NAMES, compare_shapes, monodisperse
from .i18n import tr

# 물질 이름에 한글을 쓸 수 있도록, 설치된 한글 글꼴이 있으면 뒤에 붙인다
_HANGUL = {"Malgun Gothic", "Apple SD Gothic Neo", "AppleGothic", "NanumGothic", "Noto Sans CJK KR"}
_FAMILY = ["DejaVu Sans", *sorted(_HANGUL & {f.name for f in font_manager.fontManager.ttflist})]
FONTS = {"font.family": _FAMILY, "font.size": 8, "axes.titlesize": 9, "legend.fontsize": 8}


def fitted(fig, width: float, height: float) -> tuple[dict, float]:
    """그림이 width x height [inch] 보다 작으면 글자를 그만큼 줄인 글꼴 설정과 그 배율."""
    w, h = fig.get_size_inches()
    f = float(np.clip(min(w / width, h / height), 0.35, 1))
    small = {"font.size": 8 * f, "axes.titlesize": 9 * f, "legend.fontsize": 8 * f, "axes.labelpad": 4 * f,
             "xtick.major.pad": 3.5 * f, "ytick.major.pad": 3.5 * f, "lines.markersize": 5 * f}
    return {**FONTS, **small}, f


STYLE = {"ext": ("#222222", "-", "extinction"), "sca": ("#1f6fb4", "--", "scattering"),
         "abs": ("#d1600a", "-.", "absorption")}
MAPS = {"qext": "$Q_{ext}$", "qsca": "$Q_{sca}$", "qabs": "$Q_{abs}$",
        "ssa": "Single-scattering albedo", "g": "Asymmetry factor g",
        "lidar": "Lidar ratio S [sr]"}
VIEWS = {"summary": "수치 요약", "size": "입경별", "spectrum": "파장별", "shapes": "모양별 비교",
         "phase2d": "위상함수 (2-D 극좌표)", "phase3d": "위상함수 (3-D)",
         "map": "지름-파장 지도 (2-D)", "surface": "지름-파장 곡면 (3-D)"}
D_RANGE, WL_RANGE = (0.1, 100.0), (0.1, 20.0)  # um


@dataclass(frozen=True)
class Scene:
    """한 화면을 결정하는 모든 입력."""

    d: float = 0.5                 # 단일 입자 지름, um
    wavelength: float = 0.55       # um
    material: Material = PRESETS["Ammonium sulfate"]
    population: Population | SizeTable | Mixture = field(default_factory=Population)
    use_population: bool = False   # True: 입경분포나 혼합, False: 단일 입자
    particle: Particle = Particle()

    def vary(self, name: str, value: float) -> "Scene":
        """변수 하나만 바꾼 Scene. name 은 d, wavelength, n, k, dg, sigma_g, number,
        coating_fraction, primary_d, df, aspect, mirror, sphericity 중 하나."""
        if name in ("n", "k"):
            return replace(self, material=replace(self.material, **{name: value}))
        if name in ("dg", "sigma_g", "number"):
            return replace(self, population=replace(self.population, **{name: value}))
        if name in ("coating_fraction", "primary_d", "df", "aspect", "mirror", "sphericity"):
            return replace(self, particle=replace(self.particle, **{name: value}))
        return replace(self, **{name: value})


def compute(view: str, s: Scene, quantity: str = "qext"):
    """화면에 그릴 값을 계산한다. matplotlib 을 쓰지 않으므로 다른 스레드에서 불러도 된다."""
    if view not in VIEWS:
        raise ValueError(tr("알 수 없는 화면: {}", view))
    if view in ("map", "surface"):
        _map_check(s, quantity)
    return {"summary": _summary_data, "size": _size_data, "spectrum": _spectrum_data, "shapes": _shapes_data,
            "phase2d": _phase_data, "phase3d": _phase_data, "map": _map_data,
            "surface": _map_data}[view](s)


def draw(fig, view: str, s: Scene, *, quantity: str = "qext", cmap: str = "viridis", data=None) -> None:
    """화면 하나를 그린다. data 는 compute 의 결과이고, 생략하면 여기서 계산한다."""
    # 계산이 실패하면 이전 그림이 남도록 먼저 계산하고 나중에 지운다
    data = compute(view, s, quantity) if data is None else data
    fig.clear()
    with rc_context(fitted(fig, 7.5, 6)[0] if view == "shapes" else FONTS):
        {"summary": _summary, "size": _size, "spectrum": _spectrum, "shapes": _shapes, "phase2d": _phase2d,
         "phase3d": _phase3d, "map": _map, "surface": _surface}[view](fig, s, data, quantity, cmap)


def used_materials(s: Scene, shape: str | None = None) -> list[Material]:
    """계산에 쓰이는 물질. shape 를 주면 모든 입자가 그 모양이라고 본다."""
    mix = s.use_population and isinstance(s.population, Mixture)
    pairs = [(c.material, c.particle) for c in s.population.components] if mix else [(s.material, s.particle)]
    if shape == "coated":
        return [*(m for m, _ in pairs), s.particle.coating]
    return [x for m, p in pairs for x in ((m, p.coating) if p.shape == "coated" else (m,))]


def wavelengths(s: Scene, count: int, shape: str | None = None) -> np.ndarray:
    """로그 간격 파장. 굴절률 표가 있으면 표가 덮는 범위로 줄인다."""
    lo, hi = WL_RANGE
    for m in used_materials(s, shape):
        if m.table:
            lo, hi = max(lo, m.table[0][0]), min(hi, m.table[-1][0])
    if lo >= hi:
        raise ValueError(tr("굴절률 표의 파장 범위가 겹치지 않습니다."))
    wl = np.geomspace(lo, hi, count)
    wl[0], wl[-1] = lo, hi
    return wl


def _dlabel(s: Scene) -> str:
    mix = s.use_population and isinstance(s.population, Mixture)
    parts = [c.particle for c in s.population.components] if mix else [s.particle]
    return "Diameter D [µm]" if all(p.shape in ("sphere", "coated") for p in parts) else "Volume-equivalent diameter D [µm]"


def _shape_text(p: Particle) -> str:
    return {"sphere": "",
            "coated": f"\ncoated with {p.coating.name} ({p.coating_fraction:.0%} vol.)",
            "aggregate": f"\naggregate: $d_p$={p.primary_d * 1000:.3g} nm, $D_f$={p.df:.2f}, $k_f$={p.kf:.2f}",
            "spheroid": f"\nspheroid, aspect ratio {p.aspect:.2f}" + (f" & {1 / p.aspect:.2f} ({100 - p.mirror:.3g}:{p.mirror:.3g})" if p.mirror else "")
                        + (f"\nwith {p.sphericity:.3g}% spheres" if p.sphericity else "")}[p.shape]


def _size_text(p) -> str:
    if isinstance(p, SizeTable):
        plain = p.name in ("measured", "") or p.name.startswith("AERONET")  # AERONET 은 물질 이름에 지점과 시각이 있다
        return ("AERONET" if p.name.startswith("AERONET") else "measured" if plain else p.name) + " size distribution"
    if isinstance(p, Mixture):
        return f"{len(p.components)} components, N={p.number:,.0f} cm$^{{-3}}$"
    return f"$D_g$={p.dg:.3g} µm, $\\sigma_g$={p.sigma_g:.2f}, N={p.number:.4g} cm$^{{-3}}$"


def _title(s: Scene, wl: bool = True, size: bool = True, shape: bool = True) -> str:
    parts = [f"λ={s.wavelength:.3g} µm"] if wl else []
    if s.use_population and isinstance(s.population, Mixture):
        return f"External mixture: {s.population.name}\n" + ", ".join([*parts, _size_text(s.population)])
    m = complex(s.material.index(s.wavelength))
    idx = f"m={m.real:.3f}+{m.imag:.3g}i" + (" (at λ)" if s.material.table else "")
    if s.use_population:
        parts.append(_size_text(s.population))
    elif size:
        parts.append(f"D={s.d:.3g} µm")
    sep = "\n" if len(s.material.name) > 16 else ", "
    return f"{s.material.name}{sep}{idx}{_shape_text(s.particle) if shape else ''}\n" + ", ".join(parts)


# ---- 수치 요약 ----
def _summary_data(s):
    wl = wavelengths(s, 2)
    a, b = np.clip((s.wavelength * 0.95, s.wavelength * 1.05), *wl)
    if s.use_population:
        r = bulk(s.population, s.wavelength, s.material, s.particle)
        e = bulk(s.population, np.array([a, b]), s.material, s.particle)
        ae = {t: angstrom(*e[f"b{t}"], a, b) for t in STYLE}
        rows = [(f"b_{t}", r[f"b{t}"], "Mm$^{-1}$") for t in STYLE]
        rows += [("SSA", r["ssa"], ""), ("g", r["g"], ""), ("mass", r["mass"], "µg m$^{-3}$")]
        rows += [("backscatter β", r["beta"], "Mm$^{-1}$ sr$^{-1}$"), ("Lidar ratio S", r["lidar"], "sr"),
                 ("Linear depolarization ratio", r["depol"], ""), ("Extinction computed directly", 100 * r["coverage"], "%")]
        rows += [(f"M{t.upper()[0]}E" if t != "abs" else "MAE", r[f"m{t}"], "m$^2$ g$^{-1}$") for t in STYLE]
        rows[-2] = ("MSE", *rows[-2][1:])
    else:
        r = single(s.d, s.wavelength, s.material, s.particle)
        e = single(np.full(2, s.d), np.array([a, b]), s.material, s.particle)
        ae = {t: angstrom(*e[f"c{t}"], a, b) for t in STYLE}
        rows = [("size parameter x", np.pi * s.d / s.wavelength, "")]
        rows += [(f"Q_{t}", r[f"q{t}"], "") for t in STYLE]
        rows += [(f"C_{t}", r[f"c{t}"], "µm$^2$") for t in STYLE]
        by = " by T-matrix" if s.particle.shape == "spheroid" else ""
        rows += [("SSA", r["ssa"], ""), ("g", r["g"], ""), ("Q_back" + by, r["qback"], ""),
                 ("Lidar ratio S" + by, r["lidar"], "sr"), ("Linear depol. ratio" + by, r["depol"], "")]
        if s.particle.shape == "spheroid":
            t = exact_spheroid(s.d, s.wavelength, s.material, s.particle)
            rows += [(f"{k} by T-matrix", t[q] if t else np.nan, "")
                     for k, q in (("Q_ext", "qext"), ("Q_abs", "qabs"), ("g", "g"))]
    rows += [(f"Angstrom exp. ({t})", ae[t], "") for t in STYLE]
    return [(n, float(v), u) for n, v, u in rows]


def _summary(fig, s, rows, q, cmap):
    fig.text(0.5, 0.98, _title(s), ha="center", va="top", fontsize=10)
    for i, (name, v, unit) in enumerate(rows):
        y = 0.81 - i * 0.045
        fig.text(0.16, y, name)
        fig.text(0.72, y, "–" if not np.isfinite(v) else f"{v:.5g}", ha="right", family="monospace")
        fig.text(0.75, y, unit)


# ---- 1-D ----
def _size_data(s):
    if s.use_population and isinstance(s.population, Mixture):
        parts = [_size_data(replace(s, material=c.material, particle=c.particle, population=c.population))
                 for c in s.population.components if getattr(c.population, "sigma_g", 2) > 1]
        if not parts:
            raise ValueError(tr("모든 성분이 단분산이면 입경별 기여도를 그릴 수 없습니다."))
        d = np.geomspace(min(p[0][0] for p in parts), max(p[0][-1] for p in parts), 500)
        return d, {t: sum(np.interp(np.log(d), np.log(p[0]), p[1][t], 0, 0) for p in parts) for t in STYLE}, [], None
    if s.use_population:
        d, n = s.population.bins()
        if d.size == 1:
            raise ValueError(tr("단분산(σ_g=1)에서는 입경별 기여도를 그릴 수 없습니다."))
        r = single(d, s.wavelength, s.material, s.particle)
        step = np.log10(d[1] / d[0])
        return d, {t: r[f"c{t}"] * n / step for t in STYLE}, [], None
    d = np.geomspace(*D_RANGE, 1000)
    r = single(d, s.wavelength, s.material, s.particle)
    dots = []
    if s.particle.shape == "spheroid":  # 등가 구 근사를 엄밀해인 T-행렬과 견주어 보여 준다
        for x in np.geomspace(0.5, 8, 8):
            size = x * s.wavelength / np.pi
            q = exact_spheroid(size, s.wavelength, s.material, s.particle) if D_RANGE[0] <= size <= D_RANGE[1] else None
            if q:
                dots.append((size, q["qext"], q["qsca"], q["qabs"], 4 * np.pi * q["qext"] / q["qback"]))
    return d, {t: r[f"q{t}"] for t in STYLE}, dots, r["lidar"]


def _curves(ax, x, y):
    for t, (c, ls, label) in STYLE.items():
        ax.plot(x, y[t], color=c, ls=ls, lw=1.8, label=label)
    ax.set_ylim(0, _nice(max(float(np.max(v)) for v in y.values())))
    ax.spines[["top", "right"]].set_visible(False)


def plain_log(axis):
    axis.set_major_locator(LogLocator(subs=(1, 2, 5)))
    axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    axis.set_minor_formatter(NullFormatter())


def _nice(v: float) -> float:
    """축 상한을 1, 2, 3, 5 단위로 올린다. 재생 중에 축이 매번 바뀌는 것을 줄인다."""
    if v <= 0:
        return 1.0
    e = 10.0 ** np.floor(np.log10(v))
    return float(next(k * e for k in (1, 1.5, 2, 3, 5, 7.5, 10.01) if k * e >= v))


def _lidar_axis(ax, x, lidar):
    ax.plot(x, lidar, color="#7a3fa0", lw=1.4)
    ax.set_yscale("log")
    ax.set_ylabel("Lidar ratio\nS [sr]")
    ax.spines[["top", "right"]].set_visible(False)


def _size(fig, s, data, q, cmap):
    d, y, dots, lidar = data
    ax = low = fig.add_subplot() if lidar is None else None
    if lidar is not None:
        ax, low = fig.subplots(2, 1, sharex=True, height_ratios=(3, 1.2))
        _lidar_axis(low, d, lidar)
        low.plot([p[0] for p in dots], [p[4] for p in dots], "o", mfc="none", ms=5, color="#7a3fa0")
        low.axvline(s.d, color="0.7", lw=1, zorder=0)
    _curves(ax, d, y)
    for i, t in enumerate(STYLE if dots else ()):
        ax.plot([p[0] for p in dots], [p[i + 1] for p in dots], "o", mfc="none", ms=5,
                color=STYLE[t][0], label="T-matrix" if t == "ext" else None)
    if s.use_population:
        ax.set_ylabel(_b_label(s, "db/dlog$_{10}$D"))
        if isinstance(s.population, Population):
            ax.axvline(s.population.dg, color="0.7", lw=1, zorder=0, label="$D_g$")
    else:
        ax.set_ylabel("Efficiency Q")
        ax.axvline(s.d, color="0.7", lw=1, zorder=0, label="D")
        ax.set_xlim(*D_RANGE)
    ax.set(xscale="log", title=_title(s, size=False))
    low.set_xlabel(_dlabel(s))
    plain_log(low.xaxis)
    ax.legend(frameon=False)


def _spectrum_data(s):
    wl = wavelengths(s, 45 if s.use_population else 181)
    if s.use_population:
        r = bulk(s.population, wl, s.material, s.particle)
        return wl, {t: r[f"b{t}"] for t in STYLE}, r["ssa"], r["lidar"], r["depol"]
    r = single(np.full(wl.shape, s.d), wl, s.material, s.particle)
    return wl, {t: r[f"q{t}"] for t in STYLE}, r["ssa"], r["lidar"], r["depol"]


def _spectrum(fig, s, data, q, cmap):
    wl, y, ssa, lidar, depol = data
    show = np.isfinite(depol).any() and np.nanmax(depol) > 1e-9  # 구만 있으면 0 이라 그리지 않는다
    rows = fig.subplots(4 if show else 3, 1, sharex=True, height_ratios=(3, 1, 1, 1)[:4 if show else 3])
    ax, bx, cx, last = *rows[:3], rows[-1]
    _curves(ax, wl, y)
    ax.set_xscale("log")
    ax.set(ylabel=_b_label(s) if s.use_population else "Efficiency Q", title=_title(s, wl=False))
    bx.plot(wl, ssa, color="#1a7f4b", lw=1.8)
    bx.set(ylim=(0, 1.05), ylabel="SSA")
    _lidar_axis(cx, wl, lidar)
    if not np.isfinite(lidar).any():
        cx.text(0.5, 0.5, "not available for this shape", transform=cx.transAxes, ha="center", va="center")
    if show:
        last.plot(wl, depol, color="#8a5a00", lw=1.6)
        last.set(ylim=(0, None), ylabel="Depol.\nratio")
        last.spines[["top", "right"]].set_visible(False)
    last.set_xlabel("Wavelength [µm]")
    plain_log(last.xaxis)
    bx.spines[["top", "right"]].set_visible(False)
    for a in rows:
        a.axvline(s.wavelength, color="0.7", lw=1, zorder=0)
    ax.legend(frameon=False)


def _b_label(s: Scene, name: str = "b") -> str:
    """입경분포가 기둥 적분값이면 광학계수는 광학두께이다."""
    if getattr(s.population, "column", False):
        return "Optical depth" if name == "b" else name.replace("b", "τ", 1)
    return f"{name} [Mm$^{{-1}}$]"


# ---- 모양별 비교 ----
SHAPE_STYLE = {"sphere": ("#222222", "-"), "coated": ("#1f6fb4", "--"), "spheroid": ("#d1600a", "-."),
               "aggregate": ("#1a7f4b", ":")}


def _shapes_data(s):
    pop = s.population if s.use_population else monodisperse(s.d)
    wl = wavelengths(s, 31, "coated")
    if not wl[0] <= s.wavelength <= wl[-1]:
        raise ValueError(tr("지금 파장이 코팅 물질의 자료 범위({:g}-{:g} µm) 밖입니다.", wl[0], wl[-1]))
    return (wl, compare_shapes(pop, wl, s.material, s.particle),
            compare_shapes(pop, s.wavelength, s.material, s.particle))


def _shapes(fig, s, data, q, cmap):
    wl, curves, now = data
    f = fitted(fig, 7.5, 6)[1]
    axes = fig.subplots(2, 3).ravel()
    ext = _b_label(s) if s.use_population else "Efficiency $Q_{ext}$"
    scale = 1.0 if s.use_population else 4 / (np.pi * s.d**2)
    panels = (("bext", f"Extinction\n{ext}"), ("ssa", "SSA"), ("g", "Asymmetry factor g"),
              ("lidar", "Lidar ratio S [sr]"), ("depol", "Linear depolarization ratio"))
    for ax, (key, label) in zip(axes, panels):
        for shape, (color, ls) in SHAPE_STYLE.items():
            y = curves[shape][key] * (scale if key == "bext" else 1)
            if np.isfinite(y).any():
                ax.plot(wl, y, color=color, ls=ls, lw=1.6, label=SHAPE_NAMES[shape])
        ax.axvline(s.wavelength, color="0.7", lw=1, zorder=0)
        ax.set(xscale="log", ylabel=label, xlabel="Wavelength [µm]")
        plain_log(ax.xaxis)
        if wl[-1] > 5 * wl[0]:
            ax.xaxis.set_major_locator(LogLocator(subs=(1, 3)))
        ax.spines[["top", "right"]].set_visible(False)
    axes[3].set_yscale("log")
    ax = axes[5]
    ax.set_axis_off()
    ax.legend(*axes[0].get_legend_handles_labels(), loc="upper left", frameon=False, bbox_to_anchor=(0, 1.02))
    lines = [f"at {s.wavelength:.3g} µm, vs. sphere", f"{'':9s}{'coat':>7s}{'sphrd':>7s}{'aggr':>7s}"]
    base = now["sphere"]
    for key, label, relative in (("bext", "ext  %", True), ("ssa", "SSA", False), ("g", "g", False),
                                 ("lidar", "lidar %", True), ("depol", "depol", False)):
        cells = []
        for shape in ("coated", "spheroid", "aggregate"):
            v = (now[shape][key] / base[key] - 1) * 100 if relative else now[shape][key] - base[key]
            cells.append(f"{v:+7.0f}" if relative and np.isfinite(v) else f"{v:+7.3f}" if np.isfinite(v) else f"{'-':>7s}")
        lines.append(f"{label:9s}" + "".join(cells))
    ax.text(0, 0.42, "\n".join(lines), transform=ax.transAxes, family="monospace", fontsize=7 * f, va="top")
    p = s.particle
    note = (f"coat: {p.coating.name[:18]}, {p.coating_fraction:.0%} vol.\n"
            f"spheroid: aspect ratio {p.aspect:.2g}"
            + (f" & {1 / p.aspect:.2g}" if p.mirror else "") + (f", {p.sphericity:.3g}% sph." if p.sphericity else "")
            + f"\naggregate: $d_p$={p.primary_d * 1000:.3g} nm, $D_f$={p.df:.2f}")
    ax.text(0, 0.0, note, transform=ax.transAxes, fontsize=6.5 * f, va="top")
    fig.suptitle("Same volume, different shapes\n" + _title(s, shape=False), fontsize=9 * f)


# ---- 위상함수 ----
def _phase_data(s):
    # 큰 입자의 좁은 전방 피크까지 보이도록 0도 근처를 촘촘히 잡는다
    ang = np.concatenate([[0], np.geomspace(0.01, 1, 40), np.arange(1.5, 180.1, 0.5)])
    return ang, *phase(s.population if s.use_population else s.d, s.wavelength, s.material, ang, s.particle)


def _decades(p):
    return np.floor(np.log10(p.min())), np.ceil(np.log10(p.max()) + 1e-9)


def _phase2d(fig, s, data, q, cmap):
    ang, p, method = data
    ax = fig.add_subplot(projection="polar")
    lo, hi = _decades(p)
    t = np.radians(np.concatenate([ang, 360 - ang[::-1]]))
    ax.plot(t, np.log10(np.concatenate([p, p[::-1]])), color="#1f6fb4", lw=1.8)
    ax.fill(t, np.log10(np.concatenate([p, p[::-1]])), color="#1f6fb4", alpha=0.12)
    ax.set_rlim(lo, hi)
    ticks = np.arange(lo, hi + 1, max(1, (hi - lo) // 5))
    ax.set_rticks(ticks, [f"$10^{{{int(k)}}}$" for k in ticks])
    ax.set_rlabel_position(112)
    ax.grid(color="0.8", lw=0.6)
    ax.set_title(_title(s) + f"\nPhase function P(Θ) by {method}, log scale; 0° = forward", pad=12)


def _phase3d(fig, s, data, q, cmap):
    ang, p, method = data
    grid = np.linspace(0, 180, 121)
    logp, ang = np.interp(grid, ang, np.log10(p)), grid
    lo, hi = _decades(p)
    az = np.radians(np.linspace(0, 360, 61))
    T, A = np.meshgrid(np.radians(ang), az, indexing="ij")
    r = np.repeat((logp - lo)[:, None], az.size, 1)
    norm = Normalize(lo, hi)
    ax = fig.add_subplot(projection="3d")
    ax.plot_surface(r * np.cos(T), r * np.sin(T) * np.cos(A), r * np.sin(T) * np.sin(A), rstride=1,
                    cstride=1, facecolors=colormaps[cmap](norm(r + lo)), shade=False)
    m = hi - lo
    ax.quiver(-1.5 * m, 0, 0, 0.45 * m, 0, 0, color="#d98200", lw=2.5, arrow_length_ratio=0.3)
    ax.text(-1.5 * m, 0, 0.12 * m, "light", color="#d98200")
    ax.set(xlim=(-1.5 * m, m), ylim=(-m, m), zlim=(-m, m))
    ax.set_box_aspect((1.25, 1, 1), zoom=1.2)
    ax.set_axis_off()
    ax.set_title(_title(s) + f"\nRadius = log$_{{10}}$ P − ({lo:.0f}), {method}")
    fig.colorbar(ScalarMappable(norm, cmap), ax=ax, label="log$_{10}$ P(Θ)", shrink=0.6)


# ---- 지름-파장 ----
def _map_check(s, q):
    if q == "lidar" and set(s.particle.aspects) != {1.0}:
        raise ValueError(tr("회전타원체의 라이다 비는 지도로 그릴 수 없습니다. '입경별' 의 T-행렬 값을 보십시오."))


def _map_data(s):
    d, wl = np.geomspace(*D_RANGE, 110), wavelengths(s, 70)
    return d, wl, single(d[:, None], wl[None, :], s.material, s.particle)


def _map_title(s, q):
    idx = "" if s.material.table else f", m={s.material.n:.3f}+{s.material.k:.4g}i"
    return f"{MAPS[q]}, single particle\n{s.material.name}{idx}{_shape_text(s.particle)}"


def _norm(v, q):
    if q == "lidar":  # 여러 자릿수에 걸치므로 로그 색상. 드문 극값이 색을 차지하지 않게 양끝 1% 는 자른다
        return LogNorm(*np.percentile(v, (1, 99)))
    lo, hi = float(np.min(v)), float(np.max(v))
    return Normalize(lo, hi if hi - lo > 1e-9 else lo + 1)


def _map(fig, s, data, q, cmap):
    d, wl, r = data
    ax = fig.add_subplot()
    im = ax.pcolormesh(d, wl, r[q].T, cmap=cmap, norm=_norm(r[q], q), shading="gouraud",
                       rasterized=True)
    if not s.use_population:
        ax.plot(s.d, s.wavelength, "o", ms=8, mfc="none", mec="white", mew=2)
        ax.plot(s.d, s.wavelength, "o", ms=10, mfc="none", mec="black", mew=1)
    ax.set(xscale="log", yscale="log", xlim=D_RANGE, ylim=(wl[0], wl[-1]),
           xlabel=_dlabel(s), ylabel="Wavelength [µm]", title=_map_title(s, q))
    plain_log(ax.xaxis)
    plain_log(ax.yaxis)
    fig.colorbar(im, ax=ax, label=MAPS[q], extend="both" if q == "lidar" else "neither")


def _surface(fig, s, data, q, cmap):
    d, wl, r = data
    D, W = np.meshgrid(np.log10(d), np.log10(wl), indexing="ij")
    norm = _norm(r[q], q)
    ax = fig.add_subplot(projection="3d")
    if q == "lidar":  # 3-D 축은 로그 눈금을 지원하지 않아 log10 값을 그린다
        z, znorm = np.log10(r[q]).clip(*np.log10((norm.vmin, norm.vmax))), Normalize(*np.log10((norm.vmin, norm.vmax)))
        ax.set_zlabel("log$_{10}$ S")
    else:
        z, znorm = r[q], norm
    ax.plot_surface(D, W, z, cmap=cmap, norm=znorm, rstride=1, cstride=2, linewidth=0)
    for axis, v, ticks in ((ax.xaxis, d, (0.1, 1, 10, 100)), (ax.yaxis, wl, (0.1, 0.3, 1, 3, 10, 20))):
        ticks = [t for t in ticks if v[0] * 0.999 <= t <= v[-1] * 1.001]
        axis.set_ticks(np.log10(ticks), [f"{t:g}" for t in ticks])
    ax.set(xlabel="D [µm]", ylabel="Wavelength [µm]", title=_map_title(s, q))
    fig.colorbar(ScalarMappable(norm, cmap), ax=ax, label=MAPS[q], shrink=0.65, pad=0.12)


# ---- 애니메이션 ----
SWEEPS = {"d": (0.1, 100.0, True), "wavelength": (0.1, 20.0, True), "n": (1.30, 2.00, False),
          "k": (0.001, 1.0, True), "dg": (0.05, 10.0, True), "sigma_g": (1.1, 2.2, False),
          "coating_fraction": (0.05, 0.95, False), "primary_d": (0.01, 0.06, False),
          "df": (1.5, 2.5, False), "aspect": (0.4, 2.5, False), "sphericity": (0.0, 100.0, False)}


def sweep_values(name: str, count: int = 40, s: Scene | None = None) -> np.ndarray:
    lo, hi, log = SWEEPS[name]
    if name == "wavelength" and s is not None:
        return wavelengths(s, count)
    return np.geomspace(lo, hi, count) if log else np.linspace(lo, hi, count)


def save_gif(path, view: str, s: Scene, name: str, *, count: int = 40, fps: int = 8,
             dpi: int = 110, **kw) -> None:
    """변수 하나를 훑는 애니메이션을 GIF 로 저장."""
    from matplotlib.animation import PillowWriter
    from matplotlib.figure import Figure
    fig = Figure(figsize=(6, 5), layout="constrained")
    writer = PillowWriter(fps=fps)
    with writer.saving(fig, path, dpi):
        for v in sweep_values(name, count, s):
            draw(fig, view, s.vary(name, float(v)), **kw)
            writer.grab_frame()
