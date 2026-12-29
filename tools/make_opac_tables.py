# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / tools/make_opac_tables.py
# 입력 (Input): OPAC 4.0 배포판(opac_40b)을 푼 폴더
# 출력 (Output): particleoptics/data/opac_components.csv, opac_nk.csv
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): 코드는 MIT License (LICENSE).
#     입력과 출력은 OPAC 4.0 자료로 MIT 가 아니며, 비상업적 용도로만 쓸 수 있다 (particleoptics/data/OPAC_NOTICE.txt)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""OPAC 4.0 배포판에서 particleoptics/data/opac_*.csv 를 만든다.

준비:  https://doi.org/10.5281/zenodo.7275005 의 opac_40b.zip 을 풀어 둔다. OPAC 자료는 비상업적 용도로만 쓴다.
실행:  python tools/make_opac_tables.py 풀어_둔_폴더/opac_40b
"""
import re
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "particleoptics" / "data"
# 성분 이름 -> (자료 파일 이름, 표시 이름). 광물의 자료 파일은 회전타원체의 것이지만 굴절률과 입경분포는 3.1 과 같다
NAMES = {"inso": ("inso", "insoluble"), "waso": ("waso", "water-soluble"), "soot": ("soot", "soot"),
         "ssam": ("ssam", "sea salt (acc.)"), "sscm": ("sscm", "sea salt (coarse)"), "minm": ("minn", "mineral (nuclei)"),
         "miam": ("mian", "mineral (acc.)"), "micm": ("micn", "mineral (coarse)"), "suso": ("suso", "sulfate")}
NOTICE = ["# Source: OPAC 4.0, Koepke, P., J. Gasteiger, M. Hess (2015), Atmos. Chem. Phys. 15, 5947-5956; doi:10.5281/zenodo.7275005",
          "# Original OPAC: Hess, M., P. Koepke, I. Schult (1998), Bull. Am. Meteorol. Soc. 79, 831-844. For non-commercial use only."]


def main(folder):
    text = (Path(folder) / "opac40" / "opac_40.cfg").read_text(encoding="latin-1")
    sizes = {}                                     # 자료 파일 이름 -> {습도: [rmin, rmax, rmod, 밀도, sigma]}
    for block in re.split(r"\n(?=\d+ +: )", text):
        head = re.match(r"\d+ +: ([A-Z0-9]{4}) :.*\n.*rel\. hum\.", block)
        if head:
            rows = [line.split() for line in block.splitlines() if re.match(r"\s+\d+\s+[\d.]+\s+[\d.]+\s+[\d.]+", line)]
            sizes[head[1].lower()] = {int(r[0]): [float(v) for v in r[1:6]] for r in rows}
    components = [*NOTICE, "component,name,rh_percent,rmin_um,rmax_um,rmod_um,density_g_cm3,sigma_g"]
    index = ["# Refractive index m = n + ik (OPAC lists -k)", *NOTICE, "component,rh_percent,wavelength_um,n,k"]
    for code, (source, name) in NAMES.items():
        for rh, values in sorted(sizes[source].items()):
            components.append(f"{code},{name},{rh}," + ",".join(f"{v:g}" for v in values))
            lines = (Path(folder) / "optdat" / f"{source}{rh:02d}").read_text(encoding="latin-1").splitlines()
            rows = [[float(v) for v in re.findall(r"-?\d\.\d+E[+-]\d+", line)] for line in lines if re.match(r"#\s+\d\.\d+E", line)]
            rows = [r for r in rows if len(r) == 9]
            assert len(rows) == 61, (source, rh, len(rows))
            index += [f"{code},{rh},{r[0]:g},{r[7]:g},{-r[8] + 0:g}" for r in rows]
    (DATA / "opac_components.csv").write_text("\n".join(components) + "\n", encoding="utf-8")
    (DATA / "opac_nk.csv").write_text("\n".join(index) + "\n", encoding="utf-8")
    print(len(components) - 3, "components x humidities,", len(index) - 4, "refractive indices")


if __name__ == "__main__":
    main(sys.argv[1])
