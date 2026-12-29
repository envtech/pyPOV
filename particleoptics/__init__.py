# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / particleoptics/__init__.py
# 입력 (Input): 없음 (패키지를 불러올 때 실행)
# 출력 (Output): efficiencies, phase_function, Material, Particle, Population, bulk, single, __version__
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""pyPOV (Python Particle Optics and Visualization): 대기 입자의 광학특성(산란, 흡수, 소산) 계산과 시각화."""
from .mie import efficiencies, phase_function
from .aerosol import Material, Particle, Population, bulk, single

__all__ = ["efficiencies", "phase_function", "Material", "Particle", "Population", "bulk", "single"]
__version__ = "1.0"
FULL_NAME = "Python Particle Optics and Visualization"
