# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / particleoptics/opac.py
# 입력 (Input): data/opac_components.csv, data/opac_nk.csv, 혼합 유형 이름, 상대습도 [%]
# 출력 (Output): OPAC 성분별 물질과 입경분포, 혼합 유형(Mixture)
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): 코드는 MIT License (LICENSE).
#     이 파일에 적힌 혼합 유형의 수농도와 읽어 들이는 opac_*.csv 는 OPAC 4.0 자료로 MIT 가 아니며,
#     비상업적 용도로만 쓸 수 있다 (data/OPAC_NOTICE.txt)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""OPAC 4.0 의 에어로졸 성분: 상대습도별 굴절률, 밀도, 로그정규 입경분포. 비상업적 용도로만 쓴다 (data/OPAC_NOTICE.txt).

Koepke, P., J. Gasteiger, M. Hess (2015), Atmos. Chem. Phys. 15, 5947-5956, doi:10.5281/zenodo.7275005.
Hess, M., P. Koepke, I. Schult (1998), Bull. Am. Meteorol. Soc. 79, 831-844.
OPAC 은 반지름과 n - ik 를 쓰지만, 여기서는 지름과 n + ik 로 바꾼다. 파장은 0.25-40 um.
광물 성분 minm, miam, micm 은 4.0 의 MINN, MIAN, MICN 이다. 굴절률과 입경분포만 가져왔고 모양은 사용자가 고른다.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass, replace
from importlib.resources import files

from .aerosol import PRESETS, SPHERE, Material, Mixture, Particle, Population
from .aerosol import Component as Part
from .i18n import tr


@dataclass(frozen=True)
class Component:
    code: str                    # OPAC 성분 이름: waso, soot, miam, ...
    label: str
    materials: dict              # 상대습도 [%] -> Material
    populations: dict            # 상대습도 [%] -> Population (수농도 1 cm^-3)

    @property
    def humidities(self) -> tuple[int, ...]:
        return tuple(self.materials)


def _rows(name: str):
    text = (files(__package__) / "data" / name).read_text(encoding="utf-8")
    return csv.DictReader(line for line in text.splitlines() if not line.startswith("#"))


def _load() -> dict[str, Component]:
    tables: dict = {}
    for r in _rows("opac_nk.csv"):
        tables.setdefault((r["component"], int(r["rh_percent"])), []).append(
            (float(r["wavelength_um"]), float(r["n"]), float(r["k"])))
    out: dict[str, Component] = {}
    for r in _rows("opac_components.csv"):
        code, rh = r["component"], int(r["rh_percent"])
        label = f"OPAC {code.upper()} {r['name']}"
        c = out.setdefault(label, Component(code, label, {}, {}))
        table = tuple(tables[code, rh])
        _, n, k = next(t for t in table if t[0] == 0.55)
        name = label if rh == 0 else f"{label}, RH {rh}%"
        c.materials[rh] = Material(name, n, k, float(r["density_g_cm3"]), table)
        c.populations[rh] = Population(1.0, 2 * float(r["rmod_um"]), float(r["sigma_g"]),
                                       2 * float(r["rmin_um"]), 2 * float(r["rmax_um"]))
    return out


COMPONENTS = _load()  # 표시 이름 -> Component


# 화면과 명령행에서 고르는 전체 목록. OPAC 성분은 건조(0%) 상태를 넣는다
MATERIALS = {**{label: c.materials[0] for label, c in COMPONENTS.items()}, **PRESETS}


# OPAC 4.0 의 혼합 유형: 성분별 수농도 [cm^-3] (opac_40.cfg). 상대습도가 0% 일 때와 같은 수농도를 모든 습도에 쓴다
TYPES = {"Continental clean": {"inso": 0.15, "waso": 2600},
         "Continental average": {"inso": 0.4, "waso": 7000, "soot": 8300},
         "Continental polluted": {"inso": 0.6, "waso": 15700, "soot": 34300},
         "Urban": {"inso": 1.5, "waso": 28000, "soot": 130000},
         "Desert": {"waso": 2000, "minm": 269.5, "miam": 30.5, "micm": 0.142},
         "Maritime clean": {"waso": 1500, "ssam": 20, "sscm": 3.2e-3},
         "Maritime polluted": {"waso": 3800, "soot": 5180, "ssam": 20, "sscm": 3.2e-3},
         "Maritime tropical": {"waso": 590, "ssam": 10, "sscm": 1.3e-3},
         "Arctic": {"inso": 0.01, "waso": 1300, "soot": 5300, "ssam": 1.9},
         "Antarctic": {"ssam": 0.047, "miam": 3.993e-2, "suso": 42.9}}
HUMIDITIES = (0, 50, 70, 80, 90, 95, 98, 99)
MINERAL = ("minm", "miam", "micm")


def aerosol_type(name: str, rh: int = 0, mineral: Particle = SPHERE) -> Mixture:
    """OPAC 의 혼합 유형. 흡습성 성분만 상대습도를 따른다. mineral 은 광물 성분의 모양이다 (4.0 은 회전타원체)."""
    if rh not in HUMIDITIES:
        raise ValueError(tr("상대습도는 {} 중 하나입니다.", ', '.join(map(str, HUMIDITIES))))
    by_code = {c.code: c for c in COMPONENTS.values()}
    parts = []
    for code, number in TYPES[name].items():
        c = by_code[code]
        h = rh if rh in c.materials else 0
        parts.append(Part(c.materials[h], replace(c.populations[h], number=number), mineral if code in MINERAL else SPHERE))
    return Mixture(tuple(parts), f"OPAC {name}" + (f", RH {rh}%" if rh else ""))


def split_name(name: str) -> tuple[str, int]:
    """물질 이름을 성분 이름과 상대습도로 나눈다. OPAC 이름이 아니면 (이름, 0)."""
    label, _, rh = name.partition(", RH ")
    return (label, int(rh.rstrip("%"))) if label in COMPONENTS and rh else (name, 0)
