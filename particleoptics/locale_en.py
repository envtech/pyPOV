# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / particleoptics/locale_en.py
# 입력 (Input): 없음 (번역 표)
# 출력 (Output): ENGLISH: 한글 원문 -> 영문
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""영문 화면의 글. 열쇠는 코드에 쓴 한글 원문이고, {} 의 수와 차례는 원문과 같아야 한다 (tests/test_language.py)."""

ENGLISH = {
    # ---- 주 화면 ----
    "파일": "File",
    "도구": "Tools",
    "옵션": "Options",
    "도움말": "Help",
    "파장별 굴절률 입력...": "Refractive index table...",
    "굴절률 표 불러오기 (CSV)...": "Load refractive index table (CSV)...",
    "코팅 굴절률 표 불러오기 (CSV)...": "Load coating refractive index table (CSV)...",
    "스펙트럼 저장 (CSV)...": "Save spectrum (CSV)...",
    "위상함수와 Legendre 계수 저장 (CSV)...": "Save phase function and Legendre coefficients (CSV)...",
    "그림 저장...": "Save figure...",
    "상태 저장 (JSON)...": "Save settings (JSON)...",
    "상태 복원...": "Load settings...",
    "종료": "Exit",
    "AERONET 자료와 비교...": "Compare with AERONET...",
    "불확실도 계산...": "Uncertainty analysis...",
    "실측 입경분포 입력...": "Measured size distribution...",
    "혼합 편집 (OPAC 혼합 유형)...": "External mixture (OPAC aerosol types)...",
    "내부 혼합 물질 만들기...": "Create internally mixed material...",
    "지도와 곡면의 물리량": "Quantity in map and surface",
    "Q_ext (소산)": "Q_ext (extinction)",
    "Q_sca (산란)": "Q_sca (scattering)",
    "Q_abs (흡수)": "Q_abs (absorption)",
    "라이다 비": "Lidar ratio",
    "색상표": "Color map",
    "초기 설정": "Reset to defaults",
    "프로그램 정보...": "About...",
    "프로그램 정보": "About",
    "pyPOV {}\n{}\n\n대기 입자의 광학특성 계산과 시각화\n\nOPAC 4.0 자료(Koepke et al., 2015; Hess et al., 1998)는 비상업적 용도로만 쓸 수 있습니다.":
        "pyPOV {}\n{}\n\nCalculation and visualization of the optical properties of atmospheric particles\n\n"
        "The OPAC 4.0 data (Koepke et al., 2015; Hess et al., 1998) are for non-commercial use only.",
    "언어를 바꾸려면 열린 창을 먼저 닫으십시오.": "Close the other windows before changing the language.",
    "언어 설정을 저장하지 못했습니다: {}": "The language setting could not be saved: {}",
    "계산 대상": "Target",
    "단일 입자": "Single particle",
    "입경분포 (로그정규)": "Lognormal size dist.",
    "실측 입경분포": "Measured size dist.",
    "혼합 (여러 성분)": "External mixture",
    "편집": "Edit",
    "화면": "View",
    "수치 요약": "Summary",
    "입경별": "By diameter",
    "파장별": "By wavelength",
    "모양별 비교": "Shape comparison",
    "위상함수 (2-D 극좌표)": "Phase function (polar)",
    "위상함수 (3-D)": "Phase function (3-D)",
    "지름-파장 지도 (2-D)": "Diameter-wavelength map",
    "지름-파장 곡면 (3-D)": "Diameter-wavelength surface",
    "현재 값": "Current values",
    "라이다 비 직접 확인": "Direct lidar ratio check",
    "변수 훑기": "Parameter sweep",
    "▶ 재생": "▶ Play",
    "■ 정지": "■ Stop",
    "GIF 저장...": "Save GIF...",
    "입자와 빛": "Particle and light",
    "물질 (코팅된 구는 중심 입자)": "Material (core if coated)",
    "물질": "Material",
    "입자 모양": "Particle shape",
    "상대습도 [%]": "Relative humidity [%]",
    "직접 입력": "User-defined",
    "부피 등가 지름 D [µm]": "Vol.-equiv. diameter D [µm]",
    "파장 λ [µm]": "Wavelength λ [µm]",
    "굴절률 실수부 n": "Refractive index, real part n",
    "굴절률 허수부 k": "Refractive index, imag. part k",
    "밀도 [g cm⁻³]": "Density [g cm⁻³]",
    "수농도 N [cm⁻³]": "Number concentration N [cm⁻³]",
    "중앙 지름 Dg [µm]": "Median diameter Dg [µm]",
    "기하표준편차 σg": "Geometric std. deviation σg",
    "최소 지름 [µm]": "Minimum diameter [µm]",
    "최대 지름 [µm]": "Maximum diameter [µm]",
    "코팅 부피 분율": "Coating volume fraction",
    "코팅 굴절률 n": "Coating refractive index n",
    "코팅 굴절률 k": "Coating refractive index k",
    "코팅 밀도 [g cm⁻³]": "Coating density [g cm⁻³]",
    "1차 입자 지름 [µm]": "Primary particle diameter [µm]",
    "프랙탈 차원 Df": "Fractal dimension Df",
    "프랙탈 전인자 kf": "Fractal prefactor kf",
    "종횡비 (회전축/적도)": "Aspect ratio (axis/equator)",
    "역수 종횡비의 비율 [%]": "Reciprocal aspect ratio share [%]",
    "구형 비율 [%] (sphericity)": "Fraction of spheres [%]",
    "균질 구": "Homogeneous sphere",
    "코팅된 구 (core-shell)": "Coated sphere (core-shell)",
    "검댕 응집체 (RDG-FA)": "Soot aggregate (RDG-FA)",
    "비구형 (회전타원체)": "Spheroid",
    "소산 {}": "Ext. {}",
    "산란 {}": "Sca. {}",
    "흡수 {}": "Abs. {}",
    "Q 소산": "Q ext ",
    "Q 산란": "Q sca ",
    "Q 흡수": "Q abs ",
    "τ: 광학두께": "τ: optical depth",
    "\nS: 라이다 비 [sr]\nδ: 편광소멸도": "\nS: lidar ratio [sr]\nδ: depol. ratio",
    "S: 라이다 비 [sr]\nδ: 편광소멸도\nx = {:.4g}": "S: lidar ratio [sr]\nδ: depol. ratio\nx = {:.4g}",
    "\n직접 S   {:>9.4g}\n직접 δ   {:>9.4g}\n계산에 든 소산 {:.0%}\n(D ≤ {:.3g} µm)":
        "\nDirect S {:>9.4g}\nDirect δ {:>9.4g}\nExt. included {:.0%}\n(D ≤ {:.3g} µm)",
    "계산 중...": "Calculating...",
    "스펙트럼을 계산하는 중...": "Calculating the spectrum...",
    "위상함수를 계산하는 중...": "Calculating the phase function...",
    "저장함": "Saved",
    "저장함: {}": "Saved: {}",
    "복원함": "Loaded",
    "굴절률 표를 읽음": "Refractive index table loaded",
    "오류": "Error",
    "내 물질": "My materials",
    "모든 파일": "All files",
    "표": "Tables",
    "주의: ": "Note: ",
    "입력 오류: {}": "Input error: {}",
    "계산하지 못했습니다: {!r}": "Calculation failed: {!r}",
    "계산하지 못했습니다: {}": "Calculation failed: {}",
    "라이다 비를 구하지 못했습니다: {}": "The lidar ratio could not be calculated: {}",
    "주의: 큰 입자가 빠져 전체 소산의 {:.0%} 만 계산했습니다. 이 라이다 비는 참고만 하십시오.":
        "Note: large particles were left out, so only {:.0%} of the extinction is included. "
        "Use this lidar ratio as a rough guide only.",
    "소산의 {:.0%} 는 T-행렬 표보다 큰 비구형 입자라 라이다 비와 편광소멸도를 외삽했습니다.":
        "{:.0%} of the extinction comes from spheroids larger than the T-matrix table, "
        "so the lidar and depolarization ratios are extrapolated.",
    "T-행렬 표 밖의 비구형 입자라 등가 구로 근사했고 라이다 비가 없습니다 (표의 범위: {}).":
        "These spheroids are outside the T-matrix table. Equivalent spheres are used and no lidar ratio is given "
        "(table range: {}).",
    "지도와 곡면은 단일 입자 기준입니다.": "The map and surface are for single particles.",
    "숫자가 아닌 입력이 있습니다.": "An input is not a number.",
    "유한한 수를 입력하십시오.": "Enter finite numbers.",
    "지름과 파장은 0보다 커야 합니다.": "Diameter and wavelength must be greater than 0.",
    "실측 입경분포를 먼저 입력하십시오 ('편집').": "Enter a measured size distribution first ('Edit').",
    "혼합에서는 파장만 훑을 수 있습니다.": "Only the wavelength can be swept for a mixture.",
    "이 변수는 현재 계산 대상에서 쓰이지 않습니다. 계산 대상을 바꾸십시오.":
        "This parameter is not used for the current target. Choose another target.",
    "이 변수는 현재 입자 모양에서 쓰이지 않습니다.": "This parameter is not used for the current particle shape.",
    "굴절률 표를 쓰는 동안에는 n, k 를 훑을 수 없습니다.": "n and k cannot be swept while a refractive index table is in use.",
    "불확실도는 단일 입자나 한 성분의 입경분포에서만 계산합니다.":
        "Uncertainty is available only for a single particle or a one-component size distribution.",

    # ---- 창에서 함께 쓰는 말 ----
    "이름": "Name",
    "닫기": "Close",
    "삭제": "Delete",
    "바꾸기": "Replace",
    "'{}' 을(를) 새 값으로 바꿀까요?": "Replace '{}' with the new values?",
    "확인 필요: {}": "Check input: {}",
    "{}: 숫자를 입력하십시오.": "{}: enter a number.",
    "주 화면에 쓰기": "Use in main window",
    "파일 열기...": "Open file...",
    "이름 (영문)": "Name",

    # ---- 파장별 굴절률 ----
    "파장별 굴절률 입력": "Refractive index table",
    "파장 단위": "Wavelength unit",
    "한 줄에 파장, n, k 를 쓰십시오 (m = n + ik, k ≥ 0).\n쉼표, 탭, 빈칸으로 나누며 엑셀에서 복사해\n붙여 넣을 수 있습니다.":
        "One row per line: wavelength, n, k\n(m = n + ik, k ≥ 0), separated by commas,\ntabs or spaces. You can paste from Excel.",
    "현재 물질 가져오기": "Get current material",
    "CSV 열기...": "Open CSV...",
    "CSV 저장...": "Save CSV...",
    "내 물질에서 삭제": "Delete from my materials",
    "저장하고 적용": "Save and apply",
    "코팅에": "to coating",
    "주 물질에": "to main material",
    "밀도가 숫자가 아닙니다.": "The density is not a number.",
    "표를 입력하십시오.": "Enter a table.",
    "{}개 파장, {:g}-{:g} µm. 이 범위 밖은 계산하지 않고, 사이는 선형 보간합니다.":
        "{} wavelengths, {:g}-{:g} µm. Linear interpolation within this range; no calculation outside it.",
    "삭제할 물질을 '내 물질' 목록에서 고르십시오.": "Choose the material to delete in the 'My materials' list.",
    "'{}' 을(를) 내 물질에서 삭제할까요?": "Delete '{}' from my materials?",
    "이름이 비었거나 이미 쓰이는 기본 이름입니다. 다른 이름을 쓰십시오.":
        "The name is empty or belongs to a built-in material. Use another name.",
    "내 물질 파일을 읽을 수 없습니다 ({}): {}": "The file of my materials cannot be read ({}): {}",

    # ---- 외부 혼합 ----
    "OPAC 혼합 유형": "OPAC aerosol type",
    "광물 먼지를 비구형으로 (종횡비 2.0, 0.5 = 80:20)": "Mineral dust as spheroids (aspect ratio 2.0, 0.5 = 80:20)",
    "목록에 불러오기": "Load",
    "혼합 이름 (영문)": "Mixture name",
    "성분": "Component",
    "성분 추가": "Add component",
    "고른 성분에 적용": "Apply to selected",
    "고른 성분 삭제": "Delete selected",
    "주 화면의 입자를 추가": "Add particle of main window",
    "모양": "Shape",
    "소산 기여 [%]": "Ext. share [%]",
    "라이다 비 [sr]": "Lidar ratio [sr]",
    "비구형 (AERONET 형)": "Spheroid (AERONET)",
    "주 화면의 모양": "Shape of main window",
    "물질을 고르십시오.": "Choose a material.",
    "고칠 성분을 목록에서 고르십시오.": "Select the component to change in the list.",
    "삭제할 성분을 목록에서 고르십시오.": "Select the component to delete in the list.",
    "주 화면의 계산 대상을 입경분포로 바꾸고 이 창을 다시 여십시오.":
        "Set the target of the main window to a size distribution and open this window again.",
    "성분을 추가하거나 OPAC 혼합 유형을 불러오십시오.": "Add components or load an OPAC aerosol type.",
    "파장 {:.3g} µm: 소산 {:.4g} Mm⁻¹, SSA {:.3f}, g {:.3f}":
        "Wavelength {:.3g} µm: extinction {:.4g} Mm⁻¹, SSA {:.3f}, g {:.3f}",
    ", 라이다 비 {:.3g} sr, 편광소멸도 {:.3f}": ", lidar ratio {:.3g} sr, depolarization ratio {:.3f}",
    ". 라이다 비가 없는 성분이 있습니다 (비구형 표의 범위: {}).":
        ". Some components have no lidar ratio (range of the spheroid table: {}).",

    # ---- 내부 혼합 ----
    "내부 혼합 물질 (유효 굴절률)": "Internally mixed material (effective refractive index)",
    "성분 (첫 줄이 Maxwell-Garnett 의 바탕)": "Component (first row: Maxwell-Garnett host)",
    "부피": "Volume",
    "부피 [%]": "Volume [%]",
    "부피 평균": "Volume average",
    "Maxwell-Garnett (첫 성분이 바탕)": "Maxwell-Garnett (first component is the host)",
    "내 물질로 저장하고 쓰기": "Save to my materials and use",
    "파장 0.55 µm 근처": "Near 0.55 µm",
    "  밀도 {:.3f} g cm⁻³": "  Density {:.3f} g cm⁻³",
    ",  파장 {:g}-{:g} µm": ",  wavelength {:g}-{:g} µm",
    ",  파장에 따라 바뀌지 않음": ",  same at all wavelengths",
    "부피 비율은 합이 100이 아니어도 비율로 맞춥니다. 중심 입자와 코팅층으로 나뉜 입자는 '코팅된 구'를 쓰십시오.":
        "Volume shares are normalized if they do not add up to 100. For a core with a shell, use 'Coated sphere'.",

    # ---- 실측 입경분포 ----
    "실측 입경분포 입력": "Measured size distribution",
    "값": "Values",
    "지름": "Diameter",
    "반지름": "Radius",
    "예시 넣기": "Insert example",
    "한 줄에 지름과 값을 쓰십시오. 엑셀에서 두 열을\n복사해 붙여 넣을 수 있습니다.":
        "One row per line: diameter and value.\nYou can paste two columns from Excel.",
    "# 예시: SMPS/OPC 의 dN/dlogD\n0.02\t2500\n0.05\t6200\n0.1\t7400\n0.2\t3100\n0.5\t240\n1\t12\n2.5\t0.9\n10\t0.01\n":
        "# Example: dN/dlogD from SMPS/OPC\n0.02\t2500\n0.05\t6200\n0.1\t7400\n0.2\t3100\n0.5\t240\n1\t12\n2.5\t0.9\n10\t0.01\n",
    "구간별 개수 dN [cm⁻³]": "Number per bin dN [cm⁻³]",
    "dV/dlnD 또는 dV/dlnr [µm³ cm⁻³]": "dV/dlnD or dV/dlnr [µm³ cm⁻³]",
    "구간별 부피 dV [µm³ cm⁻³]": "Volume per bin dV [µm³ cm⁻³]",
    "입경분포를 입력하십시오.": "Enter a size distribution.",
    "{}개 지름, {:.4g}-{:.4g} µm. 전체 수농도 {:.4g} cm⁻³, 부피 {:.4g} µm³ cm⁻³. 이 범위 밖의 입자는 없다고 봅니다.":
        "{} diameters, {:.4g}-{:.4g} µm. Total number {:.4g} cm⁻³, volume {:.4g} µm³ cm⁻³. "
        "No particles are assumed outside this range.",
    "지름과 값, 두 숫자가 필요합니다.": "Two numbers are needed: diameter and value.",
    "지름은 0보다 크고 값은 0 이상이어야 합니다.": "Diameters must be greater than 0 and values must not be negative.",
    "같은 지름이 두 번 나옵니다.": "The same diameter appears twice.",
    "지름과 값, 두 열이 두 줄 이상 필요합니다.": "At least two rows with two columns, diameter and value, are needed.",
    "값이 모두 0 입니다.": "All values are 0.",

    # ---- AERONET ----
    "AERONET 자료와 비교": "Compare with AERONET",
    "AERONET 역산": "AERONET inversions",
    "AERONET 역산 내려받기에서 받은 파일(ALL)을 여십시오. Level 2.0 에는 구형 비율이 없으므로 같은 기간의 Level 1.5 파일을 함께 고르면 채워집니다.":
        "Open files from the AERONET inversion download (ALL products). Level 2.0 files have no sphericity; "
        "select the Level 1.5 file of the same period as well to fill it in.",
    "파일 열기 (여러 개)...": "Open files...",
    "옹스트롬 지수 ≤": "Ångström exponent ≤",
    "옹스트롬 지수": "Ångström exponent",
    "(비우면 전체)": "(blank: all)",
    "비구형 종횡비": "Aspect ratio",
    "역수 종횡비 [%]": "Reciprocal [%]",
    "종횡비": "Aspect ratio",
    "역수 종횡비의 비율": "Reciprocal aspect ratio share",
    "고른 자료를 주 화면에 넣기": "Send to main window",
    "목록 전체 계산": "Calculate all",
    "계산 멈추기": "Stop",
    "전체 결과의 파장 [nm]": "Wavelength of results [nm]",
    "전체 결과 저장 (CSV)...": "Save results (CSV)...",
    "시각 (UTC)": "Time (UTC)",
    "옹스트롬": "AE",
    "구형 %": "Sph. %",
    "물리량": "Quantity",
    "소산 AOD": "Extinction AOD",
    "비대칭 인자 g": "Asymmetry factor g",
    "편광소멸도": "Depol. ratio",
    "입경분포와 굴절률이 모두 있는 역산이 없습니다.":
        "No inversion has both a size distribution and refractive indices.",
    "파일의 형식을 알 수 없습니다.": "Unknown file format.",
    "{} {}건": "{}: {} records",
    " (구형 비율이 있는 자료 {}건. 없는 자료의 비구형 계산은 구를 섞지 않습니다)":
        " ({} with sphericity; for the others, no spheres are mixed into the spheroid calculation)",
    "조건에 맞는 자료가 없습니다.": "No record meets the condition.",
    "이 굴절률이나 종횡비는 T-행렬 표 밖이라 비구형 라이다 비와 편광소멸도를 구하지 못한 파장이 있습니다. 표의 범위: {}":
        "At some wavelengths the refractive index or aspect ratio is outside the T-matrix table, "
        "so the lidar and depolarization ratios of spheroids are missing. Table range: {}",
    "각 칸은 AERONET / 구 / 비구형+구형 비율 순서입니다. AERONET 과 같은 입력을 쓰므로 독립 검증이 아니라 계산 방법의 비교입니다. "
    "비구형의 직접 계산 비율 {:.0%} 이상.":
        "Each cell: AERONET / spheres / spheroids mixed with spheres by sphericity. The inputs are those of AERONET, so this "
        "compares calculation methods and is not an independent validation. Extinction calculated directly: at least {:.0%}.",
    "계산 중: {}/{}": "Calculating: {}/{}",
    "{}건의 결과. 목록에서 자료를 고르면 자료 하나의 비교로 돌아갑니다.":
        "Results for {} records. Select a record in the list to go back to a single comparison.",
    "AERONET 역산 파일이 아닙니다 ('AERONET_Site' 로 시작하는 줄이 없습니다).":
        "This is not an AERONET inversion file (no line starts with 'AERONET_Site').",
    "입경분포(dV/dlnr)와 굴절률이 함께 든 파일이 필요합니다. AERONET 역산 내려받기에서 전체 산출물(ALL)을 고르십시오.":
        "The file must contain both the size distribution (dV/dlnr) and the refractive indices. "
        "Choose all products (ALL) in the AERONET inversion download.",

    # ---- 불확실도 ----
    "불확실도 계산": "Uncertainty analysis",
    "굴절률 실수부 n (±)": "Refractive index n (±)",
    "굴절률 허수부 k (±%)": "Refractive index k (±%)",
    "입자 크기 (±%)": "Particle size (±%)",
    "기하표준편차 σg (±)": "Geometric std. dev. σg (±)",
    "코팅 부피 분율 (±)": "Coating volume fraction (±)",
    "1차 입자 지름 (±%)": "Primary particle diameter (±%)",
    "프랙탈 차원 (±)": "Fractal dimension (±)",
    "종횡비 (±%)": "Aspect ratio (±%)",
    "역수 종횡비의 비율 (±%p)": "Reciprocal aspect ratio (±%p)",
    "구형 비율 (±%p)": "Fraction of spheres (±%p)",
    "{}\n파장 {:.4g} µm\nm = {:.4g} + {:.4g}i\n{}\n{}": "{}\nWavelength {:.4g} µm\nm = {:.4g} + {:.4g}i\n{}\n{}",
    "표본 수": "Samples",
    "계산": "Calculate",
    "멈추기": "Stop",
    "멈췄습니다.": "Stopped.",
    "표본 저장 (CSV)...": "Save samples (CSV)...",
    "값은 표준편차(1σ)이며 0이면 고정합니다. 입력의 오차는 서로 독립이라고 봅니다.":
        "Values are standard deviations (1σ); 0 keeps an input fixed. Input errors are assumed to be independent.",
    " 지금 k 가 0 이라 k 의 오차(%)는 결과를 바꾸지 않습니다.": " k is 0, so its relative error has no effect.",
    " 이 조건은 T-행렬 표 밖이라 라이다 비와 편광소멸도는 나오지 않습니다 (표의 범위: {}).":
        " This case is outside the T-matrix table, so no lidar or depolarization ratio is given (table range: {}).",
    "위: 90 % 범위. 아래: 그 입력만 흔들었을 때 결과의 표준편차로, 막대가 길수록 영향이 큽니다.":
        "Top: 90 % range. Bottom: standard deviation when only that input varies; a longer bar means a larger effect.",
    " 라이다 비는 표를 벗어난 표본 {}개를 빼고 구했습니다.":
        " The lidar ratio leaves out {} samples outside the table.",
    "불확실도는 한 성분의 입경분포나 단일 입자에서만 계산합니다.":
        "Uncertainty is available only for a one-component size distribution or a single particle.",
    "불확실도는 0 이상이어야 하고, 하나 이상은 0보다 커야 합니다.":
        "Uncertainties must not be negative, and at least one must be greater than 0.",
    "이 조건에서 쓰이지 않는 입력입니다: {}": "Inputs not used in this case: {}",

    # ---- 계산의 안내와 오류 ----
    "n > 0, k >= 0, 밀도 > 0 이어야 합니다.": "n > 0, k >= 0 and density > 0 are required.",
    "굴절률 표의 파장 범위({:g}-{:g} um)를 벗어났습니다.":
        "The wavelength is outside the refractive index table ({:g}-{:g} um).",
    "{}번째 줄: {}": "Line {}: {}",
    "숫자가 아닌 값이 있습니다.": "A value is not a number.",
    "파장, n, k 세 값이 필요합니다.": "Three values are needed: wavelength, n and k.",
    "파장과 n 은 0보다 큰 유한한 수여야 합니다.": "Wavelength and n must be finite and greater than 0.",
    "k 는 0 이상이어야 합니다. n - ik 표기라면 부호를 빼십시오.":
        "k must not be negative. If your data use n - ik, remove the sign.",
    "같은 파장이 두 번 나옵니다.": "The same wavelength appears twice.",
    "파장, n, k 세 열이 두 줄 이상 필요합니다.": "At least two rows with three columns, wavelength, n and k, are needed.",
    "알 수 없는 입자 모양: {}": "Unknown particle shape: {}",
    "코팅 부피 분율은 0과 1 사이여야 합니다.": "The coating volume fraction must be between 0 and 1.",
    "1차 입자 지름 > 0, 1 <= Df <= 3, kf > 0 이어야 합니다.":
        "Primary particle diameter > 0, 1 <= Df <= 3 and kf > 0 are required.",
    "종횡비는 0.2 와 5 사이여야 합니다.": "The aspect ratio must be between 0.2 and 5.",
    "구형 비율과 역수 종횡비의 비율은 0 과 100 % 사이여야 합니다.":
        "The fraction of spheres and the reciprocal aspect ratio share must be between 0 and 100 %.",
    "종횡비의 비율은 0 이상이고 합이 0보다 커야 합니다.":
        "Aspect ratio shares must not be negative and their sum must be greater than 0.",
    "수농도 >= 0, 중앙 지름 > 0, sigma_g >= 1 이어야 합니다.":
        "Number concentration >= 0, median diameter > 0 and sigma_g >= 1 are required.",
    "0 < 최소 지름 < 최대 지름이어야 합니다.": "0 < minimum diameter < maximum diameter is required.",
    "입경분포가 최소-최대 지름 범위 밖에 있습니다.":
        "The size distribution lies outside the minimum-maximum diameter range.",
    "입경분포에는 지름과 값이 두 줄 이상 필요합니다.": "A size distribution needs at least two rows of diameter and value.",
    "지름은 0보다 크고 차례로 커져야 하며, 분포의 값은 0 이상이어야 합니다.":
        "Diameters must be greater than 0 and increasing, and the values must not be negative.",
    "혼합에는 성분이 하나 이상 필요합니다.": "A mixture needs at least one component.",
    "이 굴절률과 종횡비({:.3g})에서는 T-행렬을 구할 수 없습니다.":
        "The T-matrix cannot be calculated for this refractive index and aspect ratio ({:.3g}).",
    "모든 입자가 T-행렬로 구할 수 있는 크기보다 큽니다.": "All particles are too large for the T-matrix calculation.",
    "{}의 굴절률은 파장에 따라 바뀌지 않는 값입니다. 가시광 밖에서는 파장별 표를 쓰십시오.":
        "The refractive index of {} does not change with wavelength. Use a wavelength table outside the visible range.",
    "1차 입자가 파장에 비해 커서 RDG-FA 의 가정이 깨집니다.":
        "The primary particles are too large relative to the wavelength for the RDG-FA assumptions.",
    "RDG-FA 는 1차 입자 사이의 다중 산란을 빼므로 흡수(6~19%)와 산란(5~15%)이 엄밀 계산보다 작습니다.":
        "RDG-FA neglects multiple scattering between primary particles, so absorption (6-19%) and scattering (5-15%) "
        "are lower than in exact calculations.",
    "RDG-FA 를 이 크기의 응집체에 쓰는 것은 외삽입니다.": "Using RDG-FA for aggregates of this size is an extrapolation.",
    "이 크기에서는 T-행렬 대신 등가 구 근사만 쓰며, 라이다 비는 구하지 못합니다.":
        "At this size only the equivalent-sphere approximation is used instead of the T-matrix, and no lidar ratio is given.",
    "구로 계산한 광물 먼지의 라이다 비는 실제 먼지와 크게 다릅니다.":
        "The lidar ratio of mineral dust calculated for spheres differs greatly from that of real dust.",
    "이 프로그램에서 저장한 파일이 아닙니다.": "This file was not saved by this program.",
    "n {:g}-{:g}, k 0-{:g}, 종횡비 {:g}-{:g}": "n {:g}-{:g}, k 0-{:g}, aspect ratio {:g}-{:g}",
    "크기 파라미터는 0 초과 {:g} 이하여야 합니다.": "The size parameter must be greater than 0 and at most {:g}.",
    "굴절률은 n > 0, k >= 0 이어야 합니다.": "The refractive index must have n > 0 and k >= 0.",
    "부피 분율은 0 이상이고 합이 0보다 커야 합니다.":
        "Volume fractions must not be negative and their sum must be greater than 0.",
    "알 수 없는 혼합 규칙: {}": "Unknown mixing rule: {}",
    "성분이 둘 이상 필요합니다.": "At least two components are needed.",
    "성분들의 굴절률 표에 겹치는 파장 범위가 없습니다.":
        "The refractive index tables of the components have no wavelength range in common.",
    "상대습도는 {} 중 하나입니다.": "The relative humidity must be one of {}.",
    "알 수 없는 화면: {}": "Unknown view: {}",
    "굴절률 표의 파장 범위가 겹치지 않습니다.": "The wavelength ranges of the refractive index tables do not overlap.",
    "모든 성분이 단분산이면 입경별 기여도를 그릴 수 없습니다.":
        "Contributions by diameter cannot be drawn when all components are monodisperse.",
    "단분산(σ_g=1)에서는 입경별 기여도를 그릴 수 없습니다.":
        "Contributions by diameter cannot be drawn for a monodisperse population (σ_g=1).",
    "지금 파장이 코팅 물질의 자료 범위({:g}-{:g} µm) 밖입니다.":
        "The current wavelength is outside the data range of the coating material ({:g}-{:g} µm).",
    "회전타원체의 라이다 비는 지도로 그릴 수 없습니다. '입경별' 의 T-행렬 값을 보십시오.":
        "The lidar ratio of spheroids cannot be drawn as a map. See the T-matrix values in 'By diameter'.",

    # ---- 명령행 ----
    "인자 없이 실행하면 GUI, --out 이나 --value 를 주면 명령행으로 계산한다.":
        "Opens the GUI without arguments; calculates on the command line with --out or --value.",
    "화면과 안내문의 언어 (이번 실행에만). 생략하면 화면에서 고른 언어":
        "language of the screen and messages, for this run only; default: the one chosen in the GUI",
    "--aeronet 에는 결과를 쓸 --out 이름.csv 가 필요합니다.": "--aeronet needs --out name.csv for the results.",
    "주의:": "Note:",
    "계산값을 출력": "print the calculated values",
    "저장 경로: 그림(.png/.pdf/.svg), 스펙트럼(.csv), 애니메이션(.gif)":
        "output file: figure (.png/.pdf/.svg), spectrum (.csv) or animation (.gif)",
    "위상함수와 Legendre 계수(복사전달 입력)를 저장할 CSV":
        "CSV file for the phase function and Legendre coefficients (radiative transfer input)",
    "GIF 에서 훑을 변수": "parameter to sweep in the GIF",
    "물질 이름: ": "material name: ",
    "상대습도 [%%]: 0, 50, 70, 80, 90, 95, 98, 99 (흡습성 OPAC 성분만)":
        "relative humidity [%%]: 0, 50, 70, 80, 90, 95, 98, 99 (hygroscopic OPAC components only)",
    "파장[um], n, k 의 CSV": "CSV file with wavelength [um], n, k",
    "지름 [um]": "diameter [um]",
    "파장 [um]": "wavelength [um]",
    "입경분포로 계산": "calculate for a size distribution",
    "생략하면 OPAC 성분의 값 또는 기본값": "default: value of the OPAC component or the built-in default",
    "수농도 [cm^-3], 기본 1000": "number concentration [cm^-3], default 1000",
    "코팅 물질 (--shape coated)": "coating material (--shape coated)",
    "회전타원체 가운데 종횡비가 1/aspect 인 것의 비율 [%%]": "share of the spheroids with aspect ratio 1/aspect [%%]",
    "회전타원체에 섞인 구의 비율 [%%] (AERONET sphericity)":
        "fraction of spheres mixed with the spheroids [%%] (AERONET sphericity)",
    "OPAC 혼합 유형: ": "OPAC aerosol type: ",
    ". 상대습도는 --rh, 광물의 모양은 --shape spheroid 로 준다":
        ". Use --rh for the relative humidity and --shape spheroid for the shape of the minerals",
    "측정한 입경분포: 지름[um]과 값의 두 열": "measured size distribution: two columns, diameter [um] and value",
    "--size-table 의 값의 종류": "kind of values in --size-table",
    "AERONET 역산 파일의 모든 자료를 계산해 --out 의 CSV 로 비교 결과를 저장":
        "calculate all records of AERONET inversion files and save the comparison to the CSV file in --out",
    "이름=값": "NAME=VALUE",
    "입력의 표준편차와 결과의 범위. 예: n=0.04 k=30 size=10. ":
        "standard deviations of the inputs, to get the range of the results. Example: n=0.04 k=30 size=10. ",
    "{} 의 상대습도는 {} 중 하나입니다.": "The relative humidity of {} must be one of {}.",
    "--rh 는 OPAC 성분과 혼합 유형에만 쓸 수 있습니다.": "--rh is only for OPAC components and aerosol types.",
    "주의: 큰 입자가 빠져 T-행렬 라이다 비는 참고만 하십시오.":
        "Note: large particles were left out; use the T-matrix lidar ratio as a rough guide only.",
}
