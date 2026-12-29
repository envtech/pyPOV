# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / particleoptics/aerosol.py
# 입력 (Input): 지름 [um], 파장 [um], 물질(n, k, 밀도), 입자 모양, 입경분포, 선택: 굴절률 CSV
# 출력 (Output): 효율, 단면적 [um^2], 광학계수 [Mm^-1], SSA, g, 라이다 비 [sr], 편광소멸도, 위상함수, Legendre 계수, CSV, 상태 JSON
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""물질, 입자 모양, 입경분포, 부피 광학계수, 저장/복원.

모든 모양에서 지름은 부피 등가 지름이고, 효율 Q 는 부피 등가 구의 단면적을 기준으로 한다.

단위: 지름과 파장 um, 수농도 cm^-3, 광학계수 Mm^-1, 후방산란계수 Mm^-1 sr^-1, 라이다 비 sr, 질량농도 ug m^-3, 질량 효율 m^2 g^-1.
(1 cm^-3 * 1 um^2 = 1 Mm^-1 이므로 환산 계수가 필요 없다.)
"""
from __future__ import annotations

import csv
import json
import re
from dataclasses import asdict, dataclass, field
from importlib.resources import files

import numpy as np

from . import kernels, spheroid
from .i18n import tr
from .mie import efficiencies, intensities, phase_function

D_MAX = 100.0  # 기본 최대 지름, um
MIN_COVERAGE = 0.9  # spheroid_lidar 의 coverage 가 이보다 작으면 주의를 준다
QUANTITIES = {"ext": "extinction", "sca": "scattering", "abs": "absorption"}


@dataclass(frozen=True)
class Material:
    """굴절률 m = n + ik 와 밀도. table 이 있으면 (파장, n, k) 표를 선형 보간한다."""

    name: str = "custom"
    n: float = 1.53
    k: float = 0.0
    density: float = 1.77
    table: tuple = field(default=(), repr=False)

    def __post_init__(self):
        if not (self.n > 0 and self.k >= 0 and self.density > 0):
            raise ValueError(tr("n > 0, k >= 0, 밀도 > 0 이어야 합니다."))

    def index(self, wavelength) -> np.ndarray:
        wl = np.asarray(wavelength, float)
        if not self.table:
            return np.full(wl.shape, complex(self.n, self.k))
        t = np.array(self.table, float)
        if (wl < t[0, 0] - 1e-9).any() or (wl > t[-1, 0] + 1e-9).any():
            raise ValueError(tr("굴절률 표의 파장 범위({:g}-{:g} um)를 벗어났습니다.", t[0, 0], t[-1, 0]))
        return np.interp(wl, t[:, 0], t[:, 1]) + 1j * np.interp(wl, t[:, 0], t[:, 2])


class TableError(ValueError):
    """굴절률 표의 오류. line 은 잘못된 줄의 번호(1부터)이다."""

    def __init__(self, message: str, line: int | None = None):
        super().__init__(tr("{}번째 줄: {}", line, message) if line else message)
        self.line = line


def parse_index_table(lines, scale: float = 1.0) -> tuple:
    """줄마다 (파장, n, k). 쉼표, 세미콜론, 탭, 빈칸으로 나눈다. scale 은 파장을 um 로 바꾸는 배수.

    첫 자료 앞에서 숫자로 시작하지 않는 줄은 머리글로, # 로 시작하는 줄은 설명으로 보고 건너뛴다.
    """
    rows: dict[float, tuple] = {}
    for i, text in enumerate(lines, 1):
        if not text.strip() or text.lstrip().startswith("#"):
            continue
        cells = [c for c in re.split(r"[\s,;]+", text.strip()) if c]
        try:
            float(cells[0])
        except (ValueError, IndexError):
            if not rows:
                continue
            raise TableError(tr("숫자가 아닌 값이 있습니다."), i) from None
        if len(cells) < 3:
            raise TableError(tr("파장, n, k 세 값이 필요합니다."), i)
        try:
            wl, n, k = (float(c) for c in cells[:3])
        except ValueError:
            raise TableError(tr("숫자가 아닌 값이 있습니다."), i) from None
        if not np.isfinite([wl, n, k]).all() or wl <= 0 or n <= 0:
            raise TableError(tr("파장과 n 은 0보다 큰 유한한 수여야 합니다."), i)
        if k < 0:
            raise TableError(tr("k 는 0 이상이어야 합니다. n - ik 표기라면 부호를 빼십시오."), i)
        wl = float(f"{wl * scale:.10g}")
        if wl in rows:
            raise TableError(tr("같은 파장이 두 번 나옵니다."), i)
        rows[wl] = (wl, n, k)
    if len(rows) < 2:
        raise TableError(tr("파장, n, k 세 열이 두 줄 이상 필요합니다."))
    return tuple(rows[w] for w in sorted(rows))


def load_index_table(path) -> tuple:
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return parse_index_table(fh)


def _tabulated(name: str, stem: str, density: float) -> Material:
    text = (files(__package__) / "data" / f"{stem}.csv").read_text(encoding="utf-8")
    table = parse_index_table(text.splitlines())
    _, n, k = min(table, key=lambda t: abs(t[0] - 0.55))
    return Material(name, n, k, density, table)


# 앞의 넷은 가시광(약 550 nm)의 값 하나뿐이고, 뒤의 다섯은 파장별 표이다. 출처는 docs/methods.md 참조.
PRESETS = {m.name: m for m in (
    Material("Ammonium sulfate", 1.53, 0.0, 1.77),
    Material("Black carbon", 1.95, 0.79, 1.80),
    Material("Mineral dust", 1.555, 0.003, 2.60),
    Material("Sea salt (dry)", 1.50, 0.0, 2.20),
    _tabulated("Water (0.1-20 um)", "water", 1.00),
    _tabulated("Carbon film (0.1-20 um)", "carbon", 1.80),
    _tabulated("Diesel soot (0.26-20 um)", "diesel_soot", 1.80),
    _tabulated("NaCl (0.22-20 um)", "nacl", 2.165),
    _tabulated("Illite dust (2.5-20 um)", "illite", 2.60),
)}
WATER = PRESETS["Water (0.1-20 um)"]

SHAPES = {"sphere": "균질 구", "coated": "코팅된 구 (core-shell)",
          "aggregate": "검댕 응집체 (RDG-FA)", "spheroid": "비구형 (회전타원체)"}


@dataclass(frozen=True)
class Particle:
    """입자 모양과 그 모양에만 쓰이는 값."""

    shape: str = "sphere"
    coating: Material = WATER
    coating_fraction: float = 0.5   # 코팅층 부피 / 전체 부피
    primary_d: float = 0.03         # 응집체의 1차 입자 지름, um
    df: float = 1.78                # 프랙탈 차원
    kf: float = 1.3                 # 프랙탈 전인자, N = kf (Rg/a)^Df
    aspect: float = 1.5             # 회전타원체의 회전축/적도 길이비
    mirror: float = 0.0             # 회전타원체 가운데 종횡비가 aspect 대신 1/aspect 인 것의 비율 [%]
    sphericity: float = 0.0         # 회전타원체에 섞인 구의 비율 [%] (AERONET 의 Sphericity Factor)

    def __post_init__(self):
        if self.shape not in SHAPES:
            raise ValueError(tr("알 수 없는 입자 모양: {}", self.shape))
        if not 0 < self.coating_fraction < 1:
            raise ValueError(tr("코팅 부피 분율은 0과 1 사이여야 합니다."))
        if not (self.primary_d > 0 and 1 <= self.df <= 3 and self.kf > 0):
            raise ValueError(tr("1차 입자 지름 > 0, 1 <= Df <= 3, kf > 0 이어야 합니다."))
        if not 0.2 <= self.aspect <= 5:
            raise ValueError(tr("종횡비는 0.2 와 5 사이여야 합니다."))
        if not (0 <= self.sphericity <= 100 and 0 <= self.mirror <= 100):
            raise ValueError(tr("구형 비율과 역수 종횡비의 비율은 0 과 100 % 사이여야 합니다."))

    @property
    def aspects(self) -> dict[float, float]:
        """종횡비별 비율. 구는 종횡비 1 이다. 비율은 모든 크기에서 같아 개수 비율이자 부피 비율이다."""
        if self.shape != "spheroid":
            return {1.0: 1.0}
        mix = {self.aspect: 100 - self.mirror, 1 / self.aspect: self.mirror} if self.aspect != 1 else 1.0
        return _mixture(mix, self.sphericity)

    @property
    def core_ratio(self) -> float:
        return (1 - self.coating_fraction) ** (1 / 3)

    def density(self, mat: Material) -> float:
        """입자의 평균 밀도 (응집체는 빈 공간을 뺀 물질 밀도)."""
        if self.shape != "coated":
            return mat.density
        f = self.coating_fraction
        return f * self.coating.density + (1 - f) * mat.density


def _mixture(aspect, sphericity: float) -> dict[float, float]:
    """종횡비 하나 또는 {종횡비: 비율}에 구를 sphericity [%] 만큼 섞은 {종횡비: 비율}. 합은 1."""
    mix = aspect if isinstance(aspect, dict) else {aspect: 1.0}
    if not mix or min(mix.values()) < 0 or sum(mix.values()) <= 0:
        raise ValueError(tr("종횡비의 비율은 0 이상이고 합이 0보다 커야 합니다."))
    f, total = sphericity / 100, sum(mix.values())
    out = {1.0: f}
    for a, share in mix.items():
        out[float(a)] = out.get(float(a), 0.0) + (1 - f) * share / total
    return {a: w for a, w in out.items() if w > 0}


SPHERE = Particle()


@dataclass(frozen=True)
class Population:
    """로그정규 수농도 분포. sigma_g = 1 이면 단분산."""

    number: float = 1000.0    # cm^-3
    dg: float = 0.2           # 수 기준 기하 중앙 지름, um
    sigma_g: float = 1.6
    d_min: float = 0.001      # 적분하는 지름의 범위, um
    d_max: float = D_MAX

    def __post_init__(self):
        if not (self.number >= 0 and self.dg > 0 and self.sigma_g >= 1):
            raise ValueError(tr("수농도 >= 0, 중앙 지름 > 0, sigma_g >= 1 이어야 합니다."))
        if not 0 < self.d_min < self.d_max:
            raise ValueError(tr("0 < 최소 지름 < 최대 지름이어야 합니다."))

    def bins(self, count: int = 240) -> tuple[np.ndarray, np.ndarray]:
        """적분점 지름과 각 점의 수농도 [cm^-3]. d_min, d_max 밖의 입자는 버린다."""
        s = np.log(self.sigma_g)
        if s < 1e-6:
            return np.array([self.dg]), np.array([self.number])
        # 기여도의 중심은 D^6 (Rayleigh 산란) 가중이면 6s^2, D^2 (큰 입자) 가중이면 2s^2 이다.
        # 약 3 um 을 넘으면 효율이 포화하므로 그 위로는 D^2 기준만 채우면 된다.
        hi = min(5 * s + 6 * s**2, max(5 * s + 2 * s**2, np.log(3 / self.dg)))
        lo, hi = max(-5 * s, np.log(self.d_min / self.dg)), min(hi, np.log(self.d_max / self.dg))
        if lo >= hi:
            raise ValueError(tr("입경분포가 최소-최대 지름 범위 밖에 있습니다."))
        u = np.linspace(lo, hi, count)
        w = np.exp(-u**2 / (2 * s**2)) / (s * np.sqrt(2 * np.pi)) * (u[1] - u[0])
        w[[0, -1]] /= 2
        return self.dg * np.exp(u), self.number * w


@dataclass(frozen=True)
class SizeTable:
    """측정한 입경분포. 지름 d [um] 에서의 dN/dlnD 또는 dV/dlnD.

    그 사이는 ln D 에 대해 잇는다. 부피 분포는 선형으로, 여러 자리로 변하는 수 분포는 (0 이 아니면) 로그로 보간한다.

    단위는 cm^-3 또는 um^3 cm^-3 이다. AERONET 처럼 기둥 전체의 값(um^3 um^-2)이면 광학계수가 광학두께가 된다.
    """

    d: tuple = field(repr=False)
    values: tuple = field(repr=False)
    volume: bool = False       # False: dN/dlnD, True: dV/dlnD
    name: str = "measured"
    column: bool = False       # True: 기둥 적분값

    def __post_init__(self):
        d, v = np.array(self.d, float), np.array(self.values, float)
        if d.size < 2 or d.shape != v.shape or not (np.isfinite(d).all() and np.isfinite(v).all()):
            raise ValueError(tr("입경분포에는 지름과 값이 두 줄 이상 필요합니다."))
        if (d <= 0).any() or (np.diff(d) <= 0).any() or (v < 0).any() or v.max() <= 0:
            raise ValueError(tr("지름은 0보다 크고 차례로 커져야 하며, 분포의 값은 0 이상이어야 합니다."))

    def bins(self, count: int = 240) -> tuple[np.ndarray, np.ndarray]:
        lnd = np.log(np.array(self.d, float))
        u = np.linspace(lnd[0], lnd[-1], max(count, 2))
        v = np.array(self.values, float)
        n = np.interp(u, lnd, v)
        if not self.volume:
            right = np.clip(np.searchsorted(lnd, u, "left"), 1, lnd.size - 1)
            both = (v[right] > 0) & (v[right - 1] > 0)
            n[both] = np.exp(np.interp(u[both], lnd, np.log(np.maximum(v, 1e-300))))
        n = n * (u[1] - u[0])
        n[[0, -1]] /= 2
        d = np.exp(u)
        return d, n / (np.pi / 6 * d**3) if self.volume else n

    @property
    def number(self) -> float:
        return float(self.bins(2000)[1].sum())

    @property
    def dg(self) -> float:
        """수 기준 기하 평균 지름."""
        d, n = self.bins(2000)
        return float(np.exp((n * np.log(d)).sum() / n.sum()))

    @property
    def sigma_g(self) -> float:
        d, n = self.bins(2000)
        return float(np.exp(np.sqrt((n * np.log(d / self.dg) ** 2).sum() / n.sum())))


@dataclass(frozen=True)
class Component:
    """외부 혼합의 한 성분: 자기 물질, 입경분포, 모양을 가진 입자 무리."""

    material: Material
    population: object
    particle: Particle = SPHERE


@dataclass(frozen=True)
class Mixture:
    """외부 혼합. 성분들의 광학계수를 더한다. bulk 와 phase 에 Population 대신 줄 수 있다."""

    components: tuple[Component, ...]
    name: str = "mixture"

    def __post_init__(self):
        if not self.components:
            raise ValueError(tr("혼합에는 성분이 하나 이상 필요합니다."))

    @property
    def number(self) -> float:
        return sum(c.population.number for c in self.components)

    @property
    def dg(self) -> float:
        """가장 많은 성분의 중앙 지름."""
        return max(self.components, key=lambda c: c.population.number).population.dg


# ---- 검댕 응집체: Rayleigh-Debye-Gans 프랙탈 응집체 이론 ----
def _aggregate_geometry(d, part: Particle):
    """1차 입자 지름, 개수 N, 회전 반지름 Rg [um]. 1차 입자보다 작으면 단일 구로 본다."""
    dp = np.minimum(part.primary_d, d)
    n = (d / dp) ** 3
    return dp, n, np.where(n > 1, dp / 2 * (n / part.kf) ** (1 / part.df), 0.0)


def _structure(q2rg2, df: float):
    """구조 인자 (Dobbins & Megaridis 1991): Guinier 영역과 멱함수 영역을 잇는다."""
    with np.errstate(divide="ignore"):
        tail = (3 * df / (2 * np.e * q2rg2)) ** (df / 2)
    return np.where(q2rg2 <= 1.5 * df, np.exp(-q2rg2 / 3), tail)


def _aggregate(d, wl, mat: Material, part: Particle) -> dict[str, np.ndarray]:
    shape = d.shape
    d, wl = d.ravel(), wl.ravel()
    dp, n, rg = _aggregate_geometry(d, part)
    q1 = efficiencies(mat.index(wl), np.pi * dp / wl)  # 1차 입자는 Mie 로 계산
    # u = 1 - cos(각도) 를 로그 간격으로 적분해 좁은 전방 산란 피크를 잡는다
    lnu = np.linspace(np.log(1e-13), np.log(2), 400)
    u = np.exp(lnu)
    w = 0.375 * (1 + (1 - u) ** 2) * u * (lnu[1] - lnu[0])
    w[[0, -1]] /= 2
    s = _structure(2 * ((2 * np.pi / wl * rg) ** 2)[:, None] * u, part.df)
    mean = s @ w                             # <S> : Rayleigh 위상함수로 가중한 평균
    scale = (dp / d) ** 2                    # 1차 입자 단면적 -> 부피 등가 구 단면적
    qsca = n**2 * q1["qsca"] * mean * scale
    qabs = n * q1["qabs"] * scale
    back = 1.5 * _structure(4 * (2 * np.pi / wl * rg) ** 2, part.df) / mean
    out = {"qext": qsca + qabs, "qsca": qsca, "qabs": qabs, "qback": back * qsca,
           "g": 1 - (s * u) @ w / mean}
    return {k: v.reshape(shape) for k, v in out.items()}


def _blend(parts) -> dict:
    """(비율, 효율) 들의 평균. g 는 산란량으로 가중한다."""
    out = {k: sum(w * q.get(k, 0.0) for w, q in parts) for k in ("qext", "qsca", "qabs", "qback", "qcross")}
    return {**out, "g": sum(w * q["qsca"] * q["g"] for w, q in parts) / out["qsca"]}


def exact_spheroid(d: float, wavelength: float, mat: Material, part: Particle) -> dict[str, float] | None:
    """지름 d 인 회전타원체를 T-행렬로 구한 Q 와 g (섞인 구는 Mie). 구할 수 없으면 None."""
    m, x = complex(mat.index(wavelength)), float(np.pi * d / wavelength)
    parts = []
    for a, w in part.aspects.items():
        q = efficiencies(m, x) if a == 1 else spheroid.efficiencies(m, x, a)
        if q is None:
            return None
        parts.append((w, q))
    return {k: float(v) for k, v in _blend(parts).items()}


def optics(d, wavelength, mat: Material, part: Particle = SPHERE) -> dict[str, np.ndarray]:
    """모양에 맞는 방법으로 구한 Q 와 g."""
    d, wl = np.broadcast_arrays(np.asarray(d, float), np.asarray(wavelength, float))
    if part.shape == "aggregate":
        return _aggregate(d, wl, mat, part)
    m, x = mat.index(wl), np.pi * d / wl
    if part.shape == "coated":
        return efficiencies(part.coating.index(wl), x, (m, part.core_ratio))
    if part.shape == "spheroid":
        parts = []
        for a, w in part.aspects.items():
            s = spheroid.surface_ratio(a)  # 지름 d/s 인 구 s^3 개: 부피와 표면적 보존
            q = efficiencies(m, x / s)
            q = {k: v if k == "g" else v * s for k, v in q.items()}
            if a != 1:  # 구의 후방산란은 비구형 입자와 전혀 달라 이 근사로는 구하지 않는다
                q["qback"] = np.full(d.shape, np.nan)
            parts.append((w, q))
        return _blend(parts)
    return efficiencies(m, x)


def _lidar_ratio(ext, back):
    """소산 / 180도 후방산란 [sr]. back 은 레이더 정의(4 pi 배)의 값."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return 4 * np.pi * ext / back


def single(d, wavelength, mat: Material, part: Particle = SPHERE) -> dict[str, np.ndarray]:
    """지름 d, 파장 wavelength 인 입자 하나. Q (무차원), C [um^2], g, SSA, 라이다 비 [sr].

    depol 은 선형 편광소멸도. 회전타원체의 qback, lidar, depol 은 d 가 하나일 때만 T-행렬로 구하고, 그 밖에는 nan 이다.
    """
    q = optics(d, wavelength, mat, part)
    lidar = _lidar_ratio(q["qext"], q["qback"])
    depol = np.full(np.shape(lidar), np.nan) if part.shape == "aggregate" else 0.0 * lidar
    if part.shape == "spheroid" and np.ndim(q["qext"]) == 0:
        t = exact_spheroid(d, wavelength, mat, part)
        if t:
            q["qback"], lidar = t["qback"], _lidar_ratio(t["qext"], t["qback"])
            depol = t["qcross"] / (t["qback"] - t["qcross"])
    area = np.pi * np.asarray(d, float) ** 2 / 4
    return {**q, "ssa": q["qsca"] / q["qext"], "lidar": lidar, "depol": depol,
            **{f"c{t}": q[f"q{t}"] * area for t in QUANTITIES}}


SUMS = ("ext", "sca", "forward", "back", "cross", "direct")


def _spheroid_sums(d, n, wl: float, m: complex, part: Particle) -> np.ndarray:
    """회전타원체와 구를 섞은 입자군의 SUMS. T-행렬 표를 쓰고, 표에 없는 조건이면 등가 구 근사(후방산란은 nan)."""
    x, area = np.pi * d / wl, n * np.pi * d**2 / 4
    out = np.zeros(len(SUMS))
    for a, w in part.aspects.items():
        if a == 1:
            q = {**efficiencies(np.full(x.shape, m), x), "qcross": 0.0, "direct": 1.0}
        else:
            q = kernels.efficiencies(m, x, a)
            if q is None:
                s = spheroid.surface_ratio(a)
                q = efficiencies(np.full(x.shape, m), x / s)
                q = {**{k: v * s for k, v in q.items() if k != "g"}, "g": q["g"], "direct": 0.0,
                     "qback": np.nan, "qcross": np.nan}
        out += w * np.array([(area * v).sum() for v in (q["qext"], q["qsca"], q["qsca"] * q["g"], q["qback"],
                                                       q["qcross"], q["qext"] * q["direct"])])
    return out


def _sums(pop, wl: np.ndarray, mat: Material, part: Particle, count: int) -> tuple[np.ndarray, float]:
    """더할 수 있는 양 (SUMS x 파장) [Mm^-1] 과 질량농도. back 과 cross 는 레이더 정의(4 pi 배)."""
    if isinstance(pop, Mixture):
        parts = [_sums(c.population, wl, c.material, c.particle, count) for c in pop.components]
        return sum(p[0] for p in parts), sum(p[1] for p in parts)
    d, n = pop.bins(count)
    mass = float((n * np.pi / 6 * d**3).sum() * part.density(mat))
    if part.shape == "spheroid":
        return np.array([_spheroid_sums(d, n, float(w), complex(m), part)
                         for w, m in zip(wl, mat.index(wl))]).T, mass
    s = single(d[None, :], wl[:, None], mat, part)
    back = (s["qback"] * np.pi * d**2 / 4 * n).sum(1)
    ext = (s["cext"] * n).sum(1)
    # 구의 후방산란에는 교차 편광이 없다. RDG-FA 는 편광소멸도를 주지 않는다
    cross = np.full(back.shape, np.nan if part.shape == "aggregate" else 0.0)
    return np.array([ext, (s["csca"] * n).sum(1), (s["csca"] * s["g"] * n).sum(1), back, cross, ext]), mass


def bulk(pop, wavelength, mat: Material | None = None, part: Particle = SPHERE,
         count: int | None = None) -> dict[str, np.ndarray]:
    """입자군(Population, SizeTable, Mixture)의 광학 특성.

    광학계수 b [Mm^-1], SSA, g, 질량농도, 질량 효율 [m^2 g^-1], 180도 후방산란계수 beta [Mm^-1 sr^-1],
    라이다 비 lidar [sr], 선형 편광소멸도 depol, coverage (직접 계산한 입자가 소산에서 차지하는 비율).
    Mixture 이면 mat 와 part 를 쓰지 않는다.

    count 는 지름의 적분점 수. 큰 구의 후방산란은 지름에 따라 심하게 진동해 점이 많이 필요하다.
    생략하면 파장이 하나일 때 1920, 여럿일 때 480 을 쓴다.
    """
    wl = np.atleast_1d(np.asarray(wavelength, float))
    sums, mass = _sums(pop, wl, mat, part, count or (1920 if wl.size == 1 else 480))
    out = derive(sums)
    with np.errstate(invalid="ignore", divide="ignore"):
        for t in QUANTITIES:
            out[f"m{t}"] = out[f"b{t}"] / mass
    if np.ndim(wavelength) == 0:
        out = {k: float(v[0]) for k, v in out.items()}
    out["mass"] = float(mass)
    return out


def derive(sums) -> dict[str, np.ndarray]:
    """SUMS 에서 광학 특성을 구한다."""
    ext, sca, forward, back, cross, direct = sums
    with np.errstate(invalid="ignore", divide="ignore"):
        return {"bext": ext, "bsca": sca, "babs": np.maximum(ext - sca, 0), "g": forward / sca, "ssa": sca / ext,
                "beta": back / (4 * np.pi), "lidar": _lidar_ratio(ext, back), "depol": cross / (back - cross),
                "coverage": direct / ext}


def spheroid_lidar(d, number, wavelength: float, m: complex, aspect, sphericity: float = 0.0) -> dict[str, float]:
    """비구형 입자군의 180도 후방산란과 라이다 비를 T-행렬로 구한다. 처음 계산할 때는 수 초에서 수십 초 걸린다.

    d [um] 와 number [cm^-3] 는 구간별 지름(부피 등가)과 입자 수. aspect 는 종횡비 하나 또는 {종횡비: 개수 비율}.
    sphericity [%] 만큼은 회전타원체 대신 구로 계산한다 (AERONET 의 Sphericity Factor). 구는 모든 크기를 Mie 로 구한다.

    회전타원체는 T-행렬로 구할 수 있는 크기까지만 더하고, 빠진 큰 입자의 라이다 비와 SSA 는 더한 입자와 같다고 보고
    성분마다 전체 소산에 맞게 늘린다. coverage 는 실제로 계산한 입자가 전체 소산에서 차지하는 비율(등가 구로 추정)이며,
    1 보다 많이 작으면 결과를 믿을 수 없다. d_limit [um] 은 계산한 가장 큰 회전타원체의 지름이다.
    """
    d, number, m = np.asarray(d, float), np.asarray(number, float), complex(m)
    x, area = np.pi * d / wavelength, number * np.pi * d**2 / 4
    mix = _mixture(aspect, Particle("spheroid", sphericity=sphericity).sphericity)
    total, covered, limit = np.zeros(5), 0.0, float(d.max())  # 흡수, 산란, 후방산란, 교차 편광, 산란 x g
    everything = 0.0
    for a, share in mix.items():
        Particle("spheroid", aspect=a)  # 범위 확인
        if a == 1:
            q = efficiencies(np.full(x.shape, m), x)
            part = np.array([q["qabs"] @ area, q["qsca"] @ area, q["qback"] @ area, 0.0, (q["qsca"] * q["g"]) @ area])
            full = done = part[0] + part[1]
        else:
            nodes, q = spheroid.table(m, a, float(x.max()))
            if nodes.size == 0:
                raise ValueError(tr("이 굴절률과 종횡비({:.3g})에서는 T-행렬을 구할 수 없습니다.", a))
            on, s = x <= nodes[-1], spheroid.surface_ratio(a)
            rough = efficiencies(np.full(x.shape, m), x / s)["qext"] * s * area
            full, done = rough.sum(), rough[on].sum()
            if full > 0 and done == 0:
                raise ValueError(tr("모든 입자가 T-행렬로 구할 수 있는 크기보다 큽니다."))
            q = spheroid.interpolate(x[on], nodes, q)
            q[4] *= q[1]
            part = q @ area[on] * (full / done if done else 0.0)
            limit = min(limit, float(nodes[-1] * wavelength / np.pi))
        total += share * part
        everything, covered = everything + share * full, covered + share * done
    absorb, scatter, back, cross, forward = total
    ext = absorb + scatter
    nan = float("nan")
    return {"bext": float(ext), "bsca": float(scatter), "babs": float(absorb), "beta": float(back / (4 * np.pi)),
            "lidar": float(_lidar_ratio(ext, back)), "ssa": float(scatter / ext) if ext else nan,
            "g": float(forward / scatter) if ext else nan, "depol": float(cross / (back - cross)) if ext else nan,
            "coverage": float(covered / everything) if everything else nan, "d_limit": limit}


def angstrom(b1, b2, wl1, wl2) -> float:
    """Angstrom 지수 -dln(b)/dln(lambda)."""
    if b1 <= 0 or b2 <= 0:
        return float("nan")
    return float(-np.log(b1 / b2) / np.log(wl1 / wl2))


def phase(d_or_pop, wavelength: float, mat: Material, angles,
          part: Particle = SPHERE) -> tuple[np.ndarray, str]:
    """위상함수(전 입체각 평균 1)와 계산 방법의 이름. 지름 또는 Population 을 받는다."""
    if isinstance(d_or_pop, Mixture):  # 성분마다의 P 를 산란량으로 평균한다
        top = bottom = 0.0
        methods = []
        for c in d_or_pop.components:
            p, method = phase(c.population, wavelength, c.material, angles, c.particle)
            methods.append(method)
            sca = bulk(c.population, wavelength, c.material, c.particle, 480)["bsca"]
            top, bottom = top + sca * p, bottom + sca
        names = dict.fromkeys(m.split(" for ")[0] for m in methods)
        return top / bottom, " + ".join(names)
    pop = not np.isscalar(d_or_pop)
    d, n = d_or_pop.bins(480) if pop else (np.array([float(d_or_pop)]), np.ones(1))
    m = complex(mat.index(wavelength))
    if part.shape == "aggregate":
        q = optics(d, wavelength, mat, part)
        dp, count, rg = _aggregate_geometry(d, part)
        mu = np.cos(np.radians(np.asarray(angles, float)))
        s = _structure(2 * ((2 * np.pi / wavelength * rg) ** 2)[:, None] * (1 - mu), part.df)
        q1 = efficiencies(np.full(d.shape, m), np.pi * dp / wavelength)["qsca"]
        c = n * d**2 * q["qsca"]
        return (n * count**2 * q1 * dp**2) @ s * 0.75 * (1 + mu**2) / c.sum(), "RDG-FA"
    method, core = "Mie", None
    x, index = np.pi * d / wavelength, m
    if part.shape == "coated":
        method, core = "coated-sphere Mie", (m, part.core_ratio)
        index = complex(part.coating.index(wavelength))
    elif part.shape == "spheroid":
        if not pop:
            p = _exact_phase(d[0], wavelength, mat, part, angles)
            if p is not None:
                return p, "T-matrix"
        else:
            p = _tabulated_phase(d, n, wavelength, m, part, angles)
            if p is not None:
                return p
        return _approximate_phase(x, n, m, part, angles), "equal-V/S spheres"
    i1, i2 = intensities(index, x, angles, core)
    qsca = efficiencies(np.full(x.shape, index), x, core)["qsca"]
    return 2 * (n @ (i1 + i2)) / (n * x**2 * qsca).sum(), method


def _exact_phase(d, wavelength, mat, part, angles):
    """종횡비와 구를 섞은 위상함수: 성분마다의 P 를 산란량으로 평균한다. T-행렬로 구할 수 없으면 None."""
    m, x = complex(mat.index(wavelength)), float(np.pi * d / wavelength)
    top = bottom = 0.0
    for a, w in part.aspects.items():
        p = phase_function(m, x, angles) if a == 1 else spheroid.phase_function(m, x, a, angles)
        if p is None:
            return None
        qsca = efficiencies(m, x)["qsca"] if a == 1 else spheroid.cross_sections(m, x, a)[1]
        top, bottom = top + w * qsca * p, bottom + w * qsca
    return top / bottom


def _tabulated_phase(d, n, wavelength, m, part, angles):
    """입자군의 위상함수와 방법 이름: 구는 Mie, 회전타원체는 T-행렬 표. 표가 덮지 않는 굴절률이나 종횡비면 None."""
    x, area = np.pi * d / wavelength, n * np.pi * d**2 / 4
    total = scatter = direct = 0.0
    for a, w in part.aspects.items():
        if a == 1:
            i1, i2 = intensities(m, x, angles)
            sca = area @ efficiencies(np.full(x.shape, m), x)["qsca"]
            p = (2 * area / x**2) @ (i1 + i2), sca, sca
        else:
            p = kernels.phase(m, x, area, a, angles)
            if p is None:
                return None
        total, scatter, direct = total + w * p[0], scatter + w * p[1], direct + w * p[2]
    share = 100 * direct / scatter
    return total / scatter, "T-matrix" if share > 99.5 else f"T-matrix for {share:.0f}% of scattering"


def _approximate_phase(x, n, m, part, angles):
    """등가 구 근사의 위상함수. 크기 x, 개수 n 인 회전타원체는 크기 x/s 인 구 s^3 개이다."""
    top = bottom = 0.0
    for a, w in part.aspects.items():
        s = spheroid.surface_ratio(a)
        i1, i2 = intensities(m, x / s, angles)
        top = top + w * s**3 * (n @ (i1 + i2))
        bottom += w * s * (n * x**2 * efficiencies(np.full(x.shape, m), x / s)["qsca"]).sum()
    return 2 * top / bottom


def legendre_moments(target, wavelength: float, mat: Material | None, part: Particle = SPHERE, count: int = 256) -> np.ndarray:
    """위상함수의 Legendre 계수 chi_l = <P_l(cos)>, l = 0..count. P = sum (2l + 1) chi_l P_l 이고 chi_0 = 1, chi_1 = g."""
    edges = np.concatenate([[0, 0.05, 0.1, 0.2, 0.4, 0.8, 1.5], np.arange(3, 181, 3)])  # 앞쪽 회절 봉우리를 촘촘히
    u, w = np.polynomial.legendre.leggauss(12)
    half, middle = np.diff(edges) / 2, (edges[1:] + edges[:-1]) / 2
    angles = (middle[:, None] + half[:, None] * u).ravel()
    mu = np.cos(np.radians(angles))
    weight = (half[:, None] * w).ravel() * np.sin(np.radians(angles)) * phase(target, wavelength, mat, angles, part)[0]
    chi = weight @ np.polynomial.legendre.legvander(mu, count)
    return chi / chi[0]


def save_phase(path, target, wavelength: float, mat: Material | None = None, part: Particle = SPHERE) -> None:
    """복사전달 계산의 입력을 CSV 로 저장: 위상함수, 그 Legendre 계수, 소산과 산란, SSA, g. target 은 지름 또는 입자군."""
    angles = np.concatenate([np.arange(0, 5, 0.1), np.arange(5, 180.1, 0.5)])
    p, method = phase(target, wavelength, mat, angles, part)
    chi = legendre_moments(target, wavelength, mat, part)
    if np.isscalar(target):
        r = single(target, wavelength, mat, part)
        what = f"single particle, D={target} um"
        values = " ".join(f"{k}={float(r[k]):.8g}" for k in ("qext", "qsca", "cext", "csca", "ssa", "g")) + " (C in um2)"
    else:
        r = bulk(target, wavelength, mat, part)
        what = describe_population(target)
        unit = "column optical depth" if getattr(target, "column", False) else "Mm-1"
        values = " ".join(f"{k}={r[k]:.8g}" for k in ("bext", "bsca", "babs", "ssa", "g", "coverage")) + f" (b in {unit})"
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow([f"# {what}"])
        if not isinstance(target, Mixture):
            m = complex(mat.index(wavelength))
            w.writerow([f"# {mat.name} m={m.real:.6g}+{m.imag:.6g}i; shape: {_describe(part)}"])
        w.writerow([f"# wavelength_um={wavelength:.6g} {values}"])
        w.writerow([f"# phase function by {method}; its mean over all directions is 1. "
                    "P = sum (2l+1) chi_l P_l(cos angle), chi_0 = 1, chi_1 = g of this phase function"])
        w.writerow(["angle_deg", "phase_function", "l", "legendre_chi_l"])
        for i in range(max(angles.size, chi.size)):
            w.writerow([*((f"{angles[i]:.6g}", f"{p[i]:.8g}") if i < angles.size else ("", "")),
                        *((i, f"{chi[i]:.8g}") if i < chi.size else ("", ""))])


def cautions(d, wavelength: float, mat: Material | None = None, part: Particle = SPHERE) -> list[str]:
    """입력이 모델이나 자료의 적용 범위를 벗어날 때의 안내. d 는 지름 또는 입자군."""
    if isinstance(d, Mixture):
        return list(dict.fromkeys(t for c in d.components for t in cautions(c.population, wavelength, c.material, c.particle)))
    single_particle = np.isscalar(d)
    d = d if single_particle else d.dg
    out = []
    used = [mat] + ([part.coating] if part.shape == "coated" else [])
    fixed = [m.name for m in used if not m.table]
    if fixed and not 0.4 <= wavelength <= 0.7:
        out.append(tr("{}의 굴절률은 파장에 따라 바뀌지 않는 값입니다. 가시광 밖에서는 파장별 표를 쓰십시오.", ', '.join(fixed)))
    if part.shape == "aggregate":
        xp = np.pi * part.primary_d / wavelength
        if xp * abs(complex(mat.index(wavelength)) - 1) > 0.6 or xp > 0.5:
            out.append(tr("1차 입자가 파장에 비해 커서 RDG-FA 의 가정이 깨집니다."))
        out.append(tr("RDG-FA 는 1차 입자 사이의 다중 산란을 빼므로 흡수(6~19%)와 산란(5~15%)이 엄밀 계산보다 작습니다."))
        if d > 3:
            out.append(tr("RDG-FA 를 이 크기의 응집체에 쓰는 것은 외삽입니다."))
    if single_particle and part.shape == "spheroid" and part.sphericity < 100 and np.pi * d / wavelength > spheroid.X_LIMIT:
        out.append(tr("이 크기에서는 T-행렬 대신 등가 구 근사만 쓰며, 라이다 비는 구하지 못합니다."))
    if (part.shape in ("sphere", "coated") or part.aspects == {1.0: 1.0} and part.shape == "spheroid") and re.search("dust|mineral", mat.name, re.I):
        out.append(tr("구로 계산한 광물 먼지의 라이다 비는 실제 먼지와 크게 다릅니다."))
    return out


def _describe(p: Particle) -> str:
    c = p.coating
    return {"sphere": "sphere",
            "coated": f"coated, core = material below, shell = {c.name} n={c.n} k={c.k} table={bool(c.table)} "
                      f"density={c.density}, shell volume fraction={p.coating_fraction}",
            "aggregate": f"RDG-FA aggregate, primary D={p.primary_d} um, Df={p.df}, kf={p.kf}",
            "spheroid": f"spheroid (T-matrix; equal-V/S spheres where it is not available), aspect={p.aspect}({p.mirror}% with its reciprocal), "
                        f"spherical fraction={p.sphericity}%"}[p.shape]


def describe_population(pop) -> str:
    if isinstance(pop, Mixture):
        return "external mixture: " + "; ".join(
            f"{c.material.name} [{_describe(c.particle)}] {describe_population(c.population)}" for c in pop.components)
    unit = "um-2 (column, so b is optical depth)" if getattr(pop, "column", False) else "cm-3"
    name = f"size table {pop.name}, " if isinstance(pop, SizeTable) else ""
    return f"{name}N={pop.number:.6g} {unit} Dg={pop.dg:.6g} um sigma_g={pop.sigma_g:.6g}"


def save_spectrum(path, d: float, pop, mat: Material, wavelengths, part: Particle = SPHERE) -> None:
    """단일 입자 효율과 입자군 계수의 스펙트럼을 CSV 로 저장. 혼합이면 입자군의 값만 쓴다."""
    mix = isinstance(pop, Mixture)
    b = bulk(pop, wavelengths, mat, part, 1920)
    s = {} if mix else single(np.full(len(wavelengths), d), wavelengths, mat, part)
    keys_s = () if mix else ("qext", "qsca", "qabs", "ssa", "g", "lidar", "depol")
    keys_b = ("bext", "bsca", "babs", "ssa", "g", "mext", "msca", "mabs", "beta", "lidar", "depol", "coverage")
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        if mix:
            w.writerow([f"# {pop.name}: {describe_population(pop)}"])
        else:
            w.writerow([f"# shape: {_describe(part)}"])
            w.writerow([f"# {mat.name} n={mat.n} k={mat.k} table={bool(mat.table)} density={mat.density}; "
                        f"single D={d} um; {describe_population(pop)}"])
        w.writerow(["# beta: 180 deg backscatter coefficient in Mm-1 sr-1; lidar: extinction-to-backscatter ratio in sr; "
                    "depol: linear depolarization ratio at 180 deg; coverage: share of extinction not extrapolated; nan = not available"])
        w.writerow(["wavelength_um", *(f"single_{k}" for k in keys_s), *(f"bulk_{k}" for k in keys_b)])
        for i, wl in enumerate(wavelengths):
            w.writerow([f"{v:.8g}" for v in (wl, *(s[k][i] for k in keys_s), *(b[k][i] for k in keys_b))])


def save_state(path, d, wavelength, pop, mat: Material, view: dict, part: Particle = SPHERE) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        json.dump({"format": "particleoptics-1", "d": d, "wavelength": wavelength, "population": _population_dict(pop),
                   "material": asdict(mat), "particle": asdict(part), "view": view}, fh, indent=2)


def load_state(path):
    with open(path, encoding="utf-8") as fh:
        s = json.load(fh)
    if not isinstance(s, dict) or s.get("format") != "particleoptics-1":
        raise ValueError(tr("이 프로그램에서 저장한 파일이 아닙니다."))
    return (float(s["d"]), float(s["wavelength"]), _population_from(s["population"]),
            material_from_dict(s["material"]), s.get("view", {}), _particle_from(s.get("particle", {})))


def _population_dict(pop) -> dict:
    if isinstance(pop, Mixture):
        return {"kind": "mixture", "name": pop.name, "components": [
            {"material": asdict(c.material), "population": _population_dict(c.population),
             "particle": asdict(c.particle)} for c in pop.components]}
    return {"kind": "table" if isinstance(pop, SizeTable) else "lognormal", **asdict(pop)}


def _population_from(d: dict):
    d = dict(d)
    kind = d.pop("kind", "lognormal")
    if kind == "mixture":
        return Mixture(tuple(Component(material_from_dict(c["material"]), _population_from(c["population"]),
                                       _particle_from(c["particle"])) for c in d["components"]), d["name"])
    if kind == "table":
        return SizeTable(**{**d, "d": tuple(d["d"]), "values": tuple(d["values"])})
    return Population(**d)


def _particle_from(d: dict) -> Particle:
    d = dict(d)
    if "coating" in d:
        d["coating"] = material_from_dict(d["coating"])
    if d.get("mirror") is True:  # 0.7.0 은 반씩 섞는 것만 있었다
        d["mirror"] = 50.0
    return Particle(**d)


def material_from_dict(d: dict) -> Material:
    """저장 파일의 사전을 Material 로 바꾼다."""
    return Material(**{**d, "table": tuple(tuple(r) for r in d.get("table", ()))})
