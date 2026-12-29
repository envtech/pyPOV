# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / particleoptics/__main__.py
# 입력 (Input): 명령행 인자 (python -m pypov --help), 선택: 굴절률 표, 입경분포 표, AERONET 역산 파일
# 출력 (Output): 인자가 없으면 GUI. 있으면 화면에 계산값, 파일로 CSV, 그림(PNG, PDF, SVG), GIF
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""인자 없이 실행하면 GUI, --out 이나 --value 를 주면 명령행으로 계산한다."""
import argparse
import sys
from dataclasses import replace

from . import FULL_NAME, __version__, aeronet
from .aerosol import (MIN_COVERAGE, SHAPES, Material, Particle, Population, bulk, cautions,
                      load_index_table, save_phase, save_spectrum, single, spheroid_lidar)
from .analysis import INPUTS, OUTPUTS, monodisperse, uncertainty
from .i18n import LANGUAGES, load_language, tr, use
from .library import load_user
from .opac import COMPONENTS, MATERIALS, TYPES, aerosol_type
from .plots import MAPS, SWEEPS, VIEWS, Scene, draw, save_gif, wavelengths
from .sizes import KINDS, parse_size_table


def _aeronet(o):
    """AERONET 파일의 모든 역산을 구와 회전타원체로 계산해 저장한다."""
    if not (o.out or "").lower().endswith(".csv"):
        raise ValueError(tr("--aeronet 에는 결과를 쓸 --out 이름.csv 가 필요합니다."))
    records = aeronet.read_files(o.aeronet)
    if not records:
        raise ValueError(tr("입경분포와 굴절률이 모두 있는 역산이 없습니다."))
    part = aeronet.SPHEROID
    if o.shape == "spheroid":
        part = Particle("spheroid", aspect=o.aspect, mirror=o.mirror, sphericity=o.sphericity)

    def progress(i, n):
        if i % 20 == 0 or i == n:
            print(f"\r{i}/{n}", end="" if i < n else "\n", file=sys.stderr, flush=True)
    aeronet.save_results(o.out, records, aeronet.calculate_all(records, part, progress))


def _language(argv) -> str:
    """도움말과 오류도 그 언어로 나오도록 다른 인자보다 먼저 읽는 --lang."""
    p = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    p.add_argument("--lang", choices=LANGUAGES)
    return p.parse_known_args(argv)[0].lang or load_language()


def main(argv=None):
    use(_language(argv))
    try:
        materials = {**load_user(), **MATERIALS}
    except (ValueError, OSError) as e:
        print(tr("주의:"), e, file=sys.stderr)
        materials = MATERIALS
    a = argparse.ArgumentParser(prog="python -m pypov", description=f"pyPOV {__version__} ({FULL_NAME}). "
                                + tr("인자 없이 실행하면 GUI, --out 이나 --value 를 주면 명령행으로 계산한다."))
    a.add_argument("--lang", choices=LANGUAGES, help=tr("화면과 안내문의 언어 (이번 실행에만). 생략하면 화면에서 고른 언어"))
    a.add_argument("--value", action="store_true", help=tr("계산값을 출력"))
    a.add_argument("--out", help=tr("저장 경로: 그림(.png/.pdf/.svg), 스펙트럼(.csv), 애니메이션(.gif)"))
    a.add_argument("--phase-out", metavar="FILE", help=tr("위상함수와 Legendre 계수(복사전달 입력)를 저장할 CSV"))
    a.add_argument("--view", choices=VIEWS, default="size")
    a.add_argument("--quantity", choices=MAPS, default="qext")
    a.add_argument("--sweep", choices=SWEEPS, default="d", help=tr("GIF 에서 훑을 변수"))
    a.add_argument("--material", choices=materials, default="Ammonium sulfate", metavar="NAME",
                   help=tr("물질 이름: ") + ", ".join(materials).replace("%", "%%"))
    a.add_argument("--rh", type=int, default=0, help=tr("상대습도 [%%]: 0, 50, 70, 80, 90, 95, 98, 99 (흡습성 OPAC 성분만)"))
    a.add_argument("--index-table", help=tr("파장[um], n, k 의 CSV"))
    for n in ("n", "k", "density"):
        a.add_argument(f"--{n}", type=float)
    a.add_argument("--d", type=float, default=0.5, help=tr("지름 [um]"))
    a.add_argument("--wavelength", type=float, default=0.55, help=tr("파장 [um]"))
    a.add_argument("--population", action="store_true", help=tr("입경분포로 계산"))
    for n in ("number", "dg", "sigma_g", "d_min", "d_max"):
        a.add_argument("--" + n.replace("_", "-"), type=float,
                       help=tr("생략하면 OPAC 성분의 값 또는 기본값") if n != "number" else tr("수농도 [cm^-3], 기본 1000"))
    q = Particle()
    a.add_argument("--shape", choices=SHAPES, default=q.shape)
    a.add_argument("--coating", choices=materials, default=q.coating.name, metavar="NAME",
                   help=tr("코팅 물질 (--shape coated)"))
    for n in ("coating_fraction", "primary_d", "df", "kf", "aspect"):
        a.add_argument("--" + n.replace("_", "-"), type=float, default=getattr(q, n))
    a.add_argument("--mirror", type=float, default=0.0,
                   help=tr("회전타원체 가운데 종횡비가 1/aspect 인 것의 비율 [%%]"))
    a.add_argument("--sphericity", type=float, default=0.0, help=tr("회전타원체에 섞인 구의 비율 [%%] (AERONET sphericity)"))
    a.add_argument("--opac-type", choices=TYPES, metavar="NAME",
                   help=tr("OPAC 혼합 유형: ") + ", ".join(TYPES) + tr(". 상대습도는 --rh, 광물의 모양은 --shape spheroid 로 준다"))
    a.add_argument("--size-table", metavar="FILE", help=tr("측정한 입경분포: 지름[um]과 값의 두 열"))
    a.add_argument("--size-kind", choices=KINDS, default="dN/dlogD", help=tr("--size-table 의 값의 종류"))
    a.add_argument("--aeronet", nargs="+", metavar="FILE",
                   help=tr("AERONET 역산 파일의 모든 자료를 계산해 --out 의 CSV 로 비교 결과를 저장"))
    a.add_argument("--uncertainty", nargs="+", metavar=tr("이름=값"),
                   help=tr("입력의 표준편차와 결과의 범위. 예: n=0.04 k=30 size=10. ") +
                        ", ".join(f"{k}: {tr(i.label)}" for k, i in INPUTS.items()).replace("%", "%%"))
    o = a.parse_args(argv)
    if o.aeronet:
        try:
            return _aeronet(o)
        except (ValueError, OSError) as e:
            a.error(str(e))
    if not (o.value or o.out or o.phase_out or o.uncertainty):
        from .app import run
        return run()
    try:
        mat, pop = materials[o.material], Population()
        if o.material in COMPONENTS:
            c = COMPONENTS[o.material]
            if o.rh not in c.humidities:
                raise ValueError(tr("{} 의 상대습도는 {} 중 하나입니다.", o.material, ', '.join(map(str, c.humidities))))
            mat, pop = c.materials[o.rh], replace(c.populations[o.rh], number=pop.number)
        elif o.rh and not o.opac_type:
            raise ValueError(tr("--rh 는 OPAC 성분과 혼합 유형에만 쓸 수 있습니다."))
        pop = replace(pop, **{n: getattr(o, n) for n in ("number", "dg", "sigma_g", "d_min", "d_max")
                              if getattr(o, n) is not None})
        given = {n: getattr(o, n) for n in ("n", "k", "density") if getattr(o, n) is not None}
        if given:
            if "n" in given or "k" in given:
                given["table"] = ()  # 직접 준 값이 표보다 우선한다
            mat = replace(mat, name="custom", **given)
        if o.index_table:
            mat = Material("Index table", mat.n, mat.k, mat.density, load_index_table(o.index_table))
        part = Particle(o.shape, materials[o.coating], o.coating_fraction, o.primary_d, o.df, o.kf, o.aspect,
                        o.mirror, o.sphericity)
        if o.size_table:
            with open(o.size_table, encoding="utf-8-sig") as fh:
                pop = parse_size_table(fh, o.size_kind)
        if o.opac_type:
            pop = aerosol_type(o.opac_type, o.rh, part)
        o.population = bool(o.population or o.size_table or o.opac_type)
        s = Scene(o.d, o.wavelength, mat, pop, o.population, part)
        for note in cautions(pop if o.population else o.d, o.wavelength, mat, s.particle):
            print(tr("주의:"), note, file=sys.stderr)
        if o.value:
            r = bulk(s.population, s.wavelength, mat, s.particle) if o.population else single(s.d, s.wavelength, mat, s.particle)
            for k, v in r.items():
                print(f"{k:6s} {float(v):.6g}")
            if o.population and o.shape == "spheroid" and not o.opac_type:
                t = spheroid_lidar(*pop.bins(1920), s.wavelength, complex(mat.index(s.wavelength)), s.particle.aspects)
                for k in ("lidar", "depol", "beta", "ssa", "coverage", "d_limit"):
                    print(f"T-matrix {k:8s} {t[k]:.6g}")
                if t["coverage"] < MIN_COVERAGE:
                    print(tr("주의: 큰 입자가 빠져 T-행렬 라이다 비는 참고만 하십시오."), file=sys.stderr)
        if o.uncertainty:
            sigmas = {k: float(v) for k, v in (t.split("=") for t in o.uncertainty)}
            u = uncertainty(pop if o.population else monodisperse(o.d), o.wavelength, mat, part, sigmas)
            print(f"{'':6s} {'base':>10s} {'median':>10s} {'5%':>10s} {'95%':>10s}   std from each input alone")
            for q in OUTPUTS:
                alone = "  ".join(f"{k} {v:.3g}" for k, v in u.alone[q].items())
                print(f"{q:6s} " + " ".join(f"{v:10.4g}" for v in (u.base[q], *u.interval(q))) + "   " + alone)
        if o.phase_out:
            save_phase(o.phase_out, s.population if o.population else s.d, s.wavelength, mat, s.particle)
        out = (o.out or "").lower()
        if out.endswith(".csv"):
            save_spectrum(o.out, s.d, s.population, mat, wavelengths(s, 91), s.particle)
        elif out.endswith(".gif"):
            save_gif(o.out, o.view, s, o.sweep, quantity=o.quantity)
        elif out:
            from matplotlib.figure import Figure
            fig = Figure(figsize=(7, 6), layout="constrained")
            draw(fig, o.view, s, quantity=o.quantity)
            fig.savefig(o.out, dpi=300)
    except (ValueError, OSError) as e:
        a.error(str(e))


if __name__ == "__main__":
    main()
