# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / tools/make_spheroid_table.py
# 입력 (Input): 선택: 중간 결과를 둘 폴더
# 출력 (Output): particleoptics/data/spheroid_table.npz, spheroid_phase.npz
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""particleoptics/data/ 의 spheroid_table.npz 와 spheroid_phase.npz 를 다시 만든다.

프로그램을 쓰는 데는 필요 없다. 4코어에서 약 한 시간 걸린다. 멈추면 같은 폴더를 주어 이어서 계산한다.

사용:  python tools/make_spheroid_table.py [임시 폴더]
"""
import itertools
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np

from particleoptics import kernels, spheroid

N = (1.33, 1.365, 1.40, 1.435, 1.47, 1.50, 1.535, 1.57, 1.60, 1.65)
K = (0.0, 0.003, 0.01, 0.03, 0.055, 0.1, 0.18, 0.3)
ASPECTS = (0.4, 0.5, 0.67, 0.82, 1.22, 1.5, 2.0, 2.5)
LMAX = 200


def one(job):
    """굴절률과 종횡비 하나의 표와 위상함수의 Legendre 계수. 안정한 크기를 넘으면 nan 과 0."""
    folder, a, n, k = job
    f = Path(folder) / f"{a}_{n}_{k}.npz"
    if not f.exists():
        q, moments = np.full((spheroid.GRID.size, 5), np.nan), np.zeros((spheroid.GRID.size, LMAX + 1))
        for i, x in enumerate(spheroid.GRID):
            row = spheroid._node(complex(n, k), float(x), a)
            if row is None:
                break
            g = spheroid._legendre(spheroid._solve(complex(n, k), float(x), a)[0])
            q[i], moments[i, :g.size] = row, g
        np.savez(f, q=q, moments=moments)
    with np.load(f) as z:
        return z["q"], kernels.pack_phase(z["moments"])


if __name__ == "__main__":
    folder = Path(sys.argv[1] if len(sys.argv) > 1 else "spheroid_nodes")
    folder.mkdir(exist_ok=True)
    jobs = [(folder, *j) for j in itertools.product(ASPECTS, N, K)]
    with ProcessPoolExecutor() as pool:
        q, code = (np.array(v).reshape(len(ASPECTS), len(N), len(K), spheroid.GRID.size, -1)
                   for v in zip(*pool.map(one, jobs)))
    np.savez_compressed(kernels.FILE, aspect=ASPECTS, n=N, k=K, x=spheroid.GRID, q=q.astype(np.float32))
    np.savez_compressed(kernels.PHASE_FILE, code=code)
