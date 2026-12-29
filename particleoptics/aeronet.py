# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / particleoptics/aeronet.py
# 입력 (Input): AERONET Version 3 역산 파일 (.alm, .hyb, .all 등), 비교할 입자 모양
# 출력 (Output): 역산 목록, 구와 회전타원체의 계산값, AERONET 과 비교한 CSV
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md). AERONET 자료는 들어 있지 않으며 AERONET 의 자료 이용 정책을 따른다
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""AERONET Version 3 역산 파일(almucantar, hybrid)을 읽고 계산값과 비교한다.

파일의 입경분포 dV/dlnr [um^3 um^-2], 파장별 굴절률, 구형 비율을 입력으로 쓰고,
소산 광학두께, SSA, 비대칭 인자, 라이다 비, 편광소멸도를 AERONET 이 제공하는 값과 견준다.
"""
from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field, replace
from datetime import datetime

import numpy as np

from .aerosol import Material, Particle, SizeTable, bulk
from .i18n import tr

# 계산 결과의 이름: (AERONET 열 이름, 표시 이름, 차이를 %로 나타낼지)
QUANTITIES = {"bext": ("AOD_Extinction-Total", "소산 AOD", True),
              "ssa": ("Single_Scattering_Albedo", "SSA", False),
              "g": ("Asymmetry_Factor-Total", "비대칭 인자 g", False),
              "lidar": ("Lidar_Ratio", "라이다 비 [sr]", True),
              "depol": ("Depolarization_Ratio", "편광소멸도", False)}
# 국내 7개 지점의 AERONET 라이다 비에 맞춘 회전타원체의 종횡비 혼합 (docs/methods.md 참조)
SPHEROID = Particle("spheroid", aspect=2.0, mirror=20.0)
BINS = 841


@dataclass(frozen=True)
class Retrieval:
    """역산 한 건. 값이 없으면 nan."""

    site: str
    time: datetime
    wavelengths: tuple                       # um
    n: tuple
    k: tuple
    radii: tuple = field(repr=False)         # um
    dvdlnr: tuple = field(repr=False)        # um^3 um^-2
    sphericity: float = float("nan")         # %
    angstrom: float = float("nan")
    values: dict = field(default_factory=dict, repr=False, compare=False)

    def population(self) -> SizeTable:
        return SizeTable(tuple(2 * r for r in self.radii), self.dvdlnr, True,
                         f"AERONET {self.site} {self.time:%Y-%m-%d %H:%M}", True)

    def material(self) -> Material:
        table = tuple(zip(self.wavelengths, self.n, self.k))
        _, n, k = min(table, key=lambda t: abs(t[0] - 0.55))
        return Material(f"AERONET {self.site} {self.time:%Y-%m-%d %H:%M}", n, k, 1.5, table)


def _number(text) -> float:
    try:
        v = float(text)
    except (TypeError, ValueError):
        return float("nan")
    return float("nan") if v <= -998 else v


def read(path) -> list[Retrieval]:
    """입경분포와 굴절률이 모두 있는 역산을 시간 순서로 읽는다."""
    with open(path, encoding="latin-1", newline="") as fh:
        for line in fh:
            if line.startswith("AERONET_Site"):
                header = next(csv.reader([line]))
                break
        else:
            raise ValueError(tr("AERONET 역산 파일이 아닙니다 ('AERONET_Site' 로 시작하는 줄이 없습니다)."))
        return sorted(_records(header, csv.reader(fh)), key=lambda r: r.time)


def _records(header, rows):
    col = {name.strip(): i for i, name in enumerate(header)}
    sizes = [(float(c), i) for c, i in col.items() if re.fullmatch(r"\d+\.\d+", c)]
    pattern = re.compile(r"Refractive_Index-Real_Part\[(\d+)nm\]")
    wls = sorted(int(m[1]) for m in map(pattern.fullmatch, col) if m)
    if len(sizes) < 5 or not wls:
        raise ValueError(tr("입경분포(dV/dlnr)와 굴절률이 함께 든 파일이 필요합니다. AERONET 역산 내려받기에서 전체 산출물(ALL)을 고르십시오."))
    date = next(c for c in col if c.startswith("Date("))
    clock = next(c for c in col if c.startswith("Time("))
    for row in rows:
        if len(row) < len(header) - 2:
            continue  # 끝이 잘린 줄

        def get(name):
            i = col.get(name)
            return _number(row[i]) if i is not None and i < len(row) else float("nan")
        n = [get(f"Refractive_Index-Real_Part[{w}nm]") for w in wls]
        k = [get(f"Refractive_Index-Imaginary_Part[{w}nm]") for w in wls]
        dv = [_number(row[i]) for _, i in sizes]
        if not np.isfinite([*n, *k, *dv]).all() or max(dv) <= 0 or min(dv) < 0 or min(k) < 0:
            continue
        try:
            when = datetime.strptime(f"{row[col[date]]} {row[col[clock]]}", "%d:%m:%Y %H:%M:%S")
        except ValueError:
            continue
        values = {q: tuple(get(f"{name}[{w}nm]") for w in wls) for q, (name, _, _) in QUANTITIES.items()}
        yield Retrieval(row[col["AERONET_Site"]], when, tuple(w / 1000 for w in wls), tuple(n), tuple(k),
                        tuple(r for r, _ in sizes), tuple(dv), get("Sphericity_Factor(%)"),
                        get("Extinction_Angstrom_Exponent_440-870nm-Total"), values)


def read_files(paths) -> list[Retrieval]:
    """파일 여럿을 읽는다. 구형 비율이 없는 자료는 다른 파일의 같은 지점, 같은 시각에서 가져온다.

    Level 2.0 파일에는 구형 비율이 없으므로(-999) Level 1.5 파일을 함께 주면 채워진다. 이때 Level 1.5 에만 있는
    자료는 구형 비율을 채우는 데만 쓰고 버린다.
    """
    files = [read(p) for p in paths]
    known = {(r.site, r.time): r.sphericity for f in files for r in f if np.isfinite(r.sphericity)}
    bare = [f for f in files if f and not any(np.isfinite(r.sphericity) for r in f)]
    out = {}
    for f in bare or files:
        for r in f:
            out[r.site, r.time] = replace(r, sphericity=known.get((r.site, r.time), r.sphericity))
    return sorted(out.values(), key=lambda r: (r.site, r.time))


def calculate(r: Retrieval, part: Particle | None = None) -> dict[str, np.ndarray]:
    """한 역산의 파장별 계산값. part 를 생략하면 구. 회전타원체이면 자료의 구형 비율을 섞는다(없으면 part 의 값)."""
    part = part or Particle()
    if part.shape == "spheroid" and np.isfinite(r.sphericity):
        part = replace(part, sphericity=float(np.clip(r.sphericity, 0, 100)))
    return bulk(r.population(), np.array(r.wavelengths), r.material(), part, BINS)


def difference(quantity: str, calculated, observed) -> np.ndarray:
    """계산 - AERONET. 소산과 라이다 비는 %, 나머지는 값의 차이."""
    c, o = np.asarray(calculated, float), np.asarray(observed, float)
    return (c / o - 1) * 100 if QUANTITIES[quantity][2] else c - o


def calculate_all(records, part: Particle = SPHEROID, progress=None, stop=None) -> dict:
    """모든 역산을 구와 part 로 계산한다. {'sphere'|'model': {물리량: (자료, 파장)}}. stop() 이 참이면 거기서 멈춘다."""
    rows = {"sphere": [], "model": []}
    for i, r in enumerate(records):
        if stop and stop():
            break
        rows["sphere"].append(calculate(r))
        rows["model"].append(calculate(r, part))
        if progress:
            progress(i + 1, len(records))
    return {m: {q: np.array([v[q] for v in vs]) for q in (*QUANTITIES, "coverage")} for m, vs in rows.items()}


def save_results(path, records, results) -> None:
    """자료마다 AERONET 값과 두 계산값을 CSV 로 저장한다."""
    count = len(results["sphere"]["bext"])
    wls = records[0].wavelengths
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(["site", "time_utc", "sphericity_pct", "angstrom_440_870",
                    *(f"{q}_{x * 1000:.0f}nm_{s}" for q in QUANTITIES for x in wls for s in ("aeronet", "sphere", "model")),
                    *(f"coverage_{x * 1000:.0f}nm" for x in wls)])
        for i, r in enumerate(records[:count]):
            cells = [v for q in QUANTITIES for j in range(len(wls))
                     for v in (r.values[q][j], results["sphere"][q][i, j], results["model"][q][i, j])]
            w.writerow([r.site, r.time.isoformat(" "), f"{r.sphericity:g}", f"{r.angstrom:g}",
                        *(f"{v:.6g}" for v in (*cells, *results["model"]["coverage"][i]))])
