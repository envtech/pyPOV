# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / tools/check_aggregates.py
# 입력 (Input): 결과 파일 이름, 선택: 조건마다 만들 응집체 수
# 출력 (Output): RDG-FA 와 MSTM 을 비교한 CSV
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). pymstm(MSTM)은 들어 있지 않으며 따로 설치한다
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""검댕 응집체의 RDG-FA 를 엄밀한 다중구 T-행렬 (MSTM, Mackowski) 과 견준다. 프로그램을 쓰는 데는 필요 없다.

준비:  pip install pymstm        (Linux, Python 3.11 이상)
사용:  python tools/check_aggregates.py 결과.csv [응집체 수]
"""
import csv
import itertools
import os
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np

ANGLES = np.linspace(0, 180, 361)


def _rotation(rng):
    q, r = np.linalg.qr(rng.normal(size=(3, 3)))
    q = q * np.sign(np.diag(r))
    return q * np.linalg.det(q)


def _axis_rotation(axis, t):
    k = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(t) * k + (1 - np.cos(t)) * k @ k


def gyration(p):
    """중심점들의 회전 반지름."""
    return np.sqrt(((p - p.mean(0)) ** 2).sum(1).mean())


def _join(p, q, df, kf, rng):
    """두 응집체를, 합친 것의 회전 반지름이 a (N/kf)^(1/Df) 가 되는 거리에서 닿게 붙인다. 안 되면 None."""
    n1, n2 = len(p), len(q)
    n = n1 + n2
    want = (n / kf) ** (2 / df)
    gap2 = n**2 / (n1 * n2) * (want - (n1 * gyration(p) ** 2 + n2 * gyration(q) ** 2) / n)
    if gap2 <= 0:
        return None
    p, q = p - p.mean(0), q - q.mean(0)
    shift = np.array([0, 0, np.sqrt(gap2)])
    for _ in range(300):
        a, b = p @ _rotation(rng), q @ _rotation(rng)
        axis = rng.normal(size=3)
        axis /= np.linalg.norm(axis)

        def nearest(t):
            c = a @ _axis_rotation(axis, t).T
            return np.sqrt(((c[:, None] - b[None] - shift) ** 2).sum(-1).min()) - 2
        ts = np.linspace(0, 2 * np.pi, 25)
        v = [nearest(t) for t in ts]
        for i in range(24):
            if v[i] * v[i + 1] < 0:
                lo, hi = (ts[i], ts[i + 1]) if v[i] > 0 else (ts[i + 1], ts[i])
                for _ in range(45):
                    mid = (lo + hi) / 2
                    lo, hi = (mid, hi) if nearest(mid) > 0 else (lo, mid)
                return np.concatenate([a @ _axis_rotation(axis, lo).T, b + shift])
    return None


def aggregate(n, df, kf, rng):
    """반지름 1 인 구 n 개가 점으로 닿은 응집체 (Filippov et al. 2000 의 군집-군집 방법).

    구 셋을 한 줄로 세워도 정한 회전 반지름에 못 미치는 구조(예: Df 1.6, kf 1.3)는 만들 수 없다.
    """
    if n > 2 and (3 / kf) ** (2 / df) > 8 / 3:
        raise ValueError("이 Df 와 kf 로는 응집체를 만들 수 없습니다.")
    if n == 1:
        return np.zeros((1, 3))
    if n == 2:
        return np.array([[0, 0, -1.0], [0, 0, 1.0]])
    while True:
        half = n // 2 if n > 3 else 1
        out = _join(aggregate(n - half, df, kf, rng), aggregate(half, df, kf, rng), df, kf, rng)
        if out is not None:
            return out


def exact(points, x, m, eps=1e-6):
    """무작위 방향 평균. 1차 입자의 크기 파라미터 x. 단면적은 pi a^2 로 나눈 전체 값.

    eps 가 구 하나의 전개 차수를 정한다. 구들이 점으로 닿아 수렴이 느리며, 1e-6 의 흡수는 1e-13 보다 1~2 % 작다.
    """
    from pymstm import MstmBindings
    n = len(points)
    s = MstmBindings()
    s.set_mie_eps(eps)
    s.set_spheres(radii=[x] * n, positions=(points - points.mean(0)) * x, orders=[4] * n,
                  ref_re=[m.real] * n, ref_im=[m.imag] * n)
    s.set_solver_params(eps=1e-7)
    s.set_tmatrix_convergence_eps(1e-6)
    s.prepare()
    with tempfile.TemporaryDirectory(dir="/tmp", prefix="a") as tmp:
        f = os.path.join(tmp, "t")
        t = s.compute_tmatrix(f)
        if t["status"]:
            raise RuntimeError("MSTM 이 수렴하지 않았습니다.")
        r = s.ranorient_smatrix(f)
    mu = np.cos(np.radians(ANGLES))
    z = np.array([s.ranorient_smatrix_at_angle(r["sm_coef"], r["tmatrix_order"], c) for c in mu])
    s.finalize()
    p = z[:, 0]
    norm = ((p[1:] + p[:-1]) / 2 * -np.diff(mu)).sum() / 2
    ext, ab = t["q_ext"].sum(), t["q_abs"].sum()
    return {"ext": ext, "abs": ab, "sca": ext - ab, "p": p / norm, "g": (lambda f: ((f[1:] + f[:-1]) / 2 * -np.diff(mu)).sum() / 2)(p / norm * mu),
            "depol": (z[-1, 0] - z[-1, 5]) / (z[-1, 0] + z[-1, 5]), "raw": z[-1]}


def program(n, dp, wavelength, m, df, kf):
    """같은 조건에서 이 프로그램의 값."""
    from particleoptics.aerosol import Material, Particle, optics, phase
    mat, part = Material("x", m.real, m.imag), Particle("aggregate", primary_d=dp, df=df, kf=kf)
    d = dp * n ** (1 / 3)
    q = optics(np.array([d]), np.array([wavelength]), mat, part)
    p, _ = phase(d, wavelength, mat, ANGLES, part)
    scale = (d / dp) ** 2
    return {"ext": q["qext"][0] * scale, "abs": q["qabs"][0] * scale, "sca": q["qsca"][0] * scale, "g": q["g"][0], "p": p}


CASES = [dict(dp=dp, wl=wl, m=m, df=df, kf=kf) for (dp, wl), m, (df, kf) in (
    *itertools.product(((0.03, 0.355), (0.03, 0.532), (0.03, 0.87), (0.03, 1.064), (0.05, 0.532)), (1.95 + 0.79j,), ((1.78, 1.3),)),
    *itertools.product(((0.03, 0.532),), (1.75 + 0.44j, 1.75 + 0.63j, 1.55 + 0.2j), ((1.78, 1.3),)),
    *itertools.product(((0.03, 0.532),), (1.95 + 0.79j,), ((2.3, 1.3),)))]
NUMBERS = (1, 2, 5, 10, 30, 100, 200)   # 200 은 오래 걸려 대표 물질과 구조에서만 구한다
FIELDS = ["dp_um", "wavelength_um", "n", "k", "Df", "kf", "N", "Nagg"] + [
    f"{q}_{s}" for q in ("abs", "sca", "ext", "ssa", "g", "lidar") for s in ("exact", "rdg")] + ["depol_exact", "abs_sd", "sca_sd"]


def x_of(c):
    return np.pi * c["dp"] / c["wl"]


def run(job):
    c, n, count = job
    x = x_of(c)
    rows = []
    for i in range(1 if n <= 2 else count):
        pts = aggregate(n, c["df"], c["kf"], np.random.default_rng([n, i, int(c["df"] * 100)]))
        rows.append(exact(pts, x, c["m"]))
    mean = {k: np.mean([r[k] for r in rows]) for k in ("ext", "abs", "sca")}
    w = np.array([r["sca"] for r in rows])
    mean["g"] = np.mean([r["g"] * r["sca"] for r in rows]) / w.mean()
    back = np.array([r["p"][-1] * r["sca"] for r in rows])
    p180 = back.mean() / w.mean()
    depol = (back * [r["depol"] for r in rows]).sum() / back.sum()
    e = program(n, c["dp"], c["wl"], c["m"], c["df"], c["kf"])
    out = []
    for a, b in ((mean["abs"], e["abs"]), (mean["sca"], e["sca"]), (mean["ext"], e["ext"]),
                 (mean["sca"] / mean["ext"], e["sca"] / e["ext"]), (mean["g"], e["g"]),
                 (4 * np.pi * mean["ext"] / mean["sca"] / p180, 4 * np.pi * e["ext"] / e["sca"] / e["p"][-1])):
        out += [a, b]
    sd = [np.std([r[k] for r in rows]) / mean[k] for k in ("abs", "sca")]
    return [c["dp"], c["wl"], c["m"].real, c["m"].imag, c["df"], c["kf"], n, len(rows), *out, depol, *sd]


if __name__ == "__main__":
    count = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    jobs = [(c, n, count) for n in NUMBERS for c in CASES
            if n < 200 or (c["m"], c["df"]) == (1.95 + 0.79j, 1.78) and x_of(c) < 0.2]
    rows = []
    with ProcessPoolExecutor() as pool:
        for i, row in enumerate(pool.map(run, jobs), 1):
            rows.append(row)
            print(f"완료 {i}/{len(jobs)}", [f"{v:.4g}" for v in row], file=sys.stderr, flush=True)
    rows.sort(key=lambda r: ([CASES.index(c) for c in CASES if [c["dp"], c["wl"], c["m"].real, c["m"].imag, c["df"]] == r[:5]], r[6]))
    with open(sys.argv[1], "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(FIELDS)
        w.writerows([[f"{v:.6g}" for v in r] for r in rows])
