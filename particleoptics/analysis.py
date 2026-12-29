# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / particleoptics/analysis.py
# 입력 (Input): 입자군, 파장 [um], 물질, 입자 모양, 입력값의 표준편차
# 출력 (Output): 네 가지 모양의 광학특성, 불확실도(중앙값, 5-95% 범위, 입력별 영향)
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""모양별 비교와 불확실도 계산."""
from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

from . import kernels
from .aerosol import Material, Mixture, Particle, Population, SizeTable, bulk
from .i18n import tr

OUTPUTS = ("bext", "ssa", "g", "lidar", "depol")
SHAPE_NAMES = {"sphere": "sphere", "coated": "coated sphere", "spheroid": "spheroid", "aggregate": "aggregate"}


def monodisperse(d: float) -> Population:
    """지름 d 인 입자 1 cm^-3. 단일 입자를 입자군과 같은 방법으로 계산할 때 쓴다."""
    return Population(1.0, d, 1.0, d / 2, d * 2)


def _reshape(pop, part: Particle):
    """혼합이면 모든 성분의 모양을 part 로 바꾼다."""
    if isinstance(pop, Mixture):
        return replace(pop, components=tuple(replace(c, particle=part) for c in pop.components))
    return pop


def compare_shapes(pop, wavelengths, mat: Material, part: Particle) -> dict[str, dict]:
    """같은 부피의 입자를 네 모양으로 보고 계산한 bulk 결과. 코팅, 종횡비, 응집체의 값은 part 에서 가져온다.

    회전타원체가 T-행렬 표에 없는 조건이거나 응집체이면 구할 수 없는 값은 nan 이다.
    """
    out = {}
    for shape in SHAPE_NAMES:
        p = replace(part, shape=shape)
        out[shape] = bulk(_reshape(pop, p), wavelengths, mat, p)
    return out


# ---- 불확실도 ----
@dataclass(frozen=True)
class Input:
    label: str          # 화면
    short: str          # 그림
    relative: bool      # True: 표준편차가 % (로그정규), False: 값 그대로 (정규)
    default: float
    low: float = 0.0
    high: float = np.inf


INPUTS = {"n": Input("굴절률 실수부 n (±)", "n", False, 0.04, 1.0),
          "k": Input("굴절률 허수부 k (±%)", "k", True, 30.0),
          "size": Input("입자 크기 (±%)", "size", True, 10.0),
          "sigma_g": Input("기하표준편차 σg (±)", "$\\sigma_g$", False, 0.1, 1.0),
          "coating_fraction": Input("코팅 부피 분율 (±)", "shell frac.", False, 0.1, 0.01, 0.99),
          "primary_d": Input("1차 입자 지름 (±%)", "$d_p$", True, 15.0),
          "df": Input("프랙탈 차원 (±)", "$D_f$", False, 0.1, 1.0, 3.0),
          "aspect": Input("종횡비 (±%)", "aspect ratio", True, 15.0, 0.4, 2.5),
          "mirror": Input("역수 종횡비의 비율 (±%p)", "oblate share", False, 10.0, 0.0, 100.0),
          "sphericity": Input("구형 비율 (±%p)", "sphericity", False, 10.0, 0.0, 100.0)}


def relevant_inputs(pop, part: Particle) -> list[str]:
    """이 조건에서 결과에 영향을 주는 입력."""
    names = ["n", "k", "size"]
    if isinstance(pop, Population) and pop.sigma_g > 1:
        names.append("sigma_g")
    return names + {"sphere": [], "coated": ["coating_fraction"], "aggregate": ["primary_d", "df"],
                    "spheroid": ["aspect", "mirror", "sphericity"]}[part.shape]


def _shift(name: str, value: float, sigma: float, z: float) -> float:
    i = INPUTS[name]
    v = value * np.exp(z * np.log1p(sigma / 100)) if i.relative else value + z * sigma
    return float(np.clip(v, i.low, i.high))


def _perturbed(pop, m: complex, mat: Material, part: Particle, sigmas: dict, z: dict):
    def moved(name, value):
        return _shift(name, value, sigmas[name], z[name]) if name in z else value
    material = replace(mat, n=moved("n", m.real), k=moved("k", m.imag), table=())
    size = moved("size", 1.0)
    if isinstance(pop, SizeTable):
        pop = replace(pop, d=tuple(x * size for x in pop.d))
    else:
        # 폭이 바뀌어도 지름의 적분 범위는 크기와 함께 옮긴다
        pop = replace(pop, dg=pop.dg * size, d_min=pop.d_min * size, d_max=pop.d_max * size,
                      sigma_g=moved("sigma_g", pop.sigma_g))
    shape = {n: moved(n, getattr(part, n)) for n in z if n in Particle.__dataclass_fields__}
    return pop, material, replace(part, **shape)


def _normal_quantiles(count: int) -> np.ndarray:
    """표준정규분포를 같은 확률의 구간으로 나눈 중앙값들."""
    p = (np.arange(count) + 0.5) / count
    grid = np.linspace(-6, 6, 4001)
    cdf = np.cumsum(np.exp(-grid**2 / 2))
    return np.interp(p, cdf / cdf[-1], grid)


@dataclass(frozen=True)
class Uncertainty:
    base: dict          # 물리량 -> 입력을 바꾸지 않은 값
    samples: dict       # 물리량 -> 모든 입력을 함께 흔든 값들
    alone: dict         # 물리량 -> {입력: 그 입력만 흔들었을 때의 표준편차}
    sigmas: dict
    dropped: int        # 구할 수 없어 뺀 표본 수 (라이다 비 기준)

    def interval(self, q: str, level: float = 90) -> tuple[float, float, float]:
        """중앙값과 양쪽 한계."""
        v = self.samples[q][np.isfinite(self.samples[q])]
        if not v.size:
            return (np.nan,) * 3
        return tuple(np.percentile(v, (50, 50 - level / 2, 50 + level / 2)))


def uncertainty(pop, wavelength: float, mat: Material, part: Particle, sigmas: dict, count: int = 300,
                seed: int = 0, progress=None, stop=None) -> Uncertainty | None:
    """입력의 표준편차 sigmas {이름: 값} 가 결과에 미치는 영향 (Monte Carlo).

    입력들은 서로 독립이라고 본다. 물질의 굴절률은 이 파장의 값만 흔든다. 상대 오차(%)를 주는 입력은 로그정규,
    나머지는 정규분포이며 허용 범위에서 자른다. alone 은 입력 하나씩만 흔든 결과로, 함께 흔들 때 생기는
    상호작용은 들지 않는다. stop() 이 참이면 None.
    """
    if isinstance(pop, Mixture):
        raise ValueError(tr("불확실도는 한 성분의 입경분포나 단일 입자에서만 계산합니다."))
    allowed = relevant_inputs(pop, part)
    sigmas = {k: float(v) for k, v in sigmas.items() if v}
    if not sigmas or min(sigmas.values()) < 0 or not np.isfinite(list(sigmas.values())).all():
        raise ValueError(tr("불확실도는 0 이상이어야 하고, 하나 이상은 0보다 커야 합니다."))
    if set(sigmas) - set(allowed):
        raise ValueError(tr("이 조건에서 쓰이지 않는 입력입니다: {}", ', '.join(set(sigmas) - set(allowed))))
    m = complex(mat.index(wavelength))
    names, rng = list(sigmas), np.random.default_rng(seed)
    quantiles = _normal_quantiles(15)
    total, done = 1 + count + quantiles.size * len(names), 0

    def run(z):
        nonlocal done
        if stop and stop():
            raise InterruptedError
        r = bulk(*_order(_perturbed(pop, m, mat, part, sigmas, z), wavelength), count=960)
        done += 1
        if progress:
            progress(done, total)
        return [r[q] for q in OUTPUTS]
    try:
        base = run({})
        # 라틴 방격: 입력마다 같은 확률의 구간에서 하나씩 뽑아 적은 표본으로 분포를 고르게 덮는다
        grid = np.column_stack([rng.permutation(_normal_quantiles(count)) for _ in names])
        together = np.array([run(dict(zip(names, z))) for z in grid])
        single = {n: np.array([run({n: z}) for z in quantiles]) for n in names}
    except InterruptedError:
        return None
    with np.errstate(invalid="ignore"):
        alone = {q: {n: float(np.std(v[:, i])) for n, v in single.items()} for i, q in enumerate(OUTPUTS)}
    return Uncertainty(dict(zip(OUTPUTS, base)), {q: together[:, i] for i, q in enumerate(OUTPUTS)}, alone, sigmas,
                       int((~np.isfinite(together[:, OUTPUTS.index("lidar")])).sum()))


def _order(args, wavelength):
    pop, mat, part = args
    return pop, wavelength, mat, part


def outside_table(m: complex, part: Particle) -> bool:
    """회전타원체가 T-행렬 표를 벗어나 후방산란을 구할 수 없는 조건인지."""
    return any(a != 1 and not kernels.inside(m, a) for a in part.aspects)
