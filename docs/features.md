# pyPOV 기능 상세 설명

[처음으로](../README.md) | [English](features_en.md)

`도구` 메뉴와 왼쪽 위의 `계산 대상` 에 있습니다.

## AERONET 자료와 비교

1. AERONET 역산 내려받기(Version 3)에서 전체 산출물(ALL)을 받아 `도구 > AERONET 자료와 비교...` 에서 엽니다.
2. **Level 2.0 파일에는 구형 비율이 없습니다(-999).** 같은 기간의 Level 1.5 파일을 함께 고르면 지점과 시각이 같은 자료에서 채웁니다.
   이때 Level 1.5 에만 있는 자료는 쓰지 않습니다.
3. 목록에서 날짜를 고르면 입경분포, 파장별 굴절률, 구형 비율로 소산 AOD, SSA, g, 라이다 비, 편광소멸도를 계산해 AERONET 값과 나란히 보여 줍니다.
4. `고른 자료를 주 화면에 넣기` 는 그 값을 모두 주 화면의 입력으로 옮깁니다.
5. `목록 전체 계산` 은 목록에 보이는 자료를 모두 계산해 산점도와 차이의 중앙값을 그리고 CSV 로 저장합니다. 옹스트롬 지수로 황사만 고를 수 있습니다.

AERONET 과 같은 입력(AERONET 이 구한 굴절률과 입경분포)으로 다시 계산하는 것이므로 **관측에 대한 독립 검증이 아니라 계산 방법의 비교**입니다.

## 복사전달 입력 파일

`파일 > 위상함수와 Legendre 계수 저장 (CSV)...` 또는 `--phase-out`. 산란각별 P 와 Legendre 계수 χ_l (l = 0–256)을 쓰고,
머리말에 소산, 산란, SSA, g 를 적습니다. P = Σ (2l+1) χ_l P_l(cosΘ), χ_0 = 1 입니다. (2l+1)을 곱한 계수를 받는 모델도 있으니 쓰는 모델의 정의를 확인하십시오.
복사전달 모델에 넣어 시험하지는 않았습니다. 조대 입자는 계수가 256 뒤에도 남으므로 앞쪽 봉우리를 잘라 내는 처리(δ-M 등)가 필요합니다.

## 모양별 비교

화면에서 `모양별 비교` 를 고르면 부피가 같은 입자를 구, 코팅된 구, 회전타원체, 응집체로 보고 다섯 물리량의 스펙트럼을 겹쳐 그립니다.
표는 현재 파장에서 구와의 차이입니다. 소산과 라이다 비는 %, 나머지는 값의 차이입니다. 코팅, 종횡비, 응집체의 값은 `입자 모양` 에서 그 모양을 골라 바꿉니다.
응집체는 RDG-FA 라 큰 먼지 입자에는 맞지 않고 편광소멸도가 없습니다.

## 불확실도

굴절률, 크기, 종횡비, 구형 비율 등의 표준편차(1σ)를 주면 표본을 뽑아(라틴 방격) 결과의 90% 범위를 구합니다.
아래 막대는 입력 하나만 흔들었을 때 결과의 표준편차로, 길수록 그 입력이 중요합니다.

- 입력의 오차는 **서로 독립**이고 파장 하나에서만 흔듭니다. AERONET 처럼 굴절률과 입경분포의 오차가 얽힌 자료에서는 범위가 실제와 다를 수 있습니다.
- 처음 채워진 오차는 예시입니다. 자료의 오차로 바꾸십시오. n 의 0.04 와 k 의 30% 는 AERONET 의 굴절률 오차로 흔히 쓰이는 크기입니다(Dubovik et al. 2000).
- %로 주는 오차는 로그정규, 나머지는 정규분포이고 허용 범위에서 자릅니다. k 가 0 이면 k 의 % 오차는 효과가 없습니다.

## 혼합

- **외부 혼합** (`계산 대상 > 혼합`): 물질, 입경분포, 모양이 다른 입자들이 따로 떠 있는 경우입니다. 성분마다 계산해 더하고, 성분별 소산 기여를 보여 줍니다.
- **OPAC 혼합 유형** 10종(대륙, 도시, 사막, 해양, 극지)을 상대습도와 함께 불러올 수 있습니다. 고도 분포는 넣지 않았으므로 지표 부근의 값입니다.
  광물 성분은 구로 불러오며, 비구형으로 바꾸는 선택이 있습니다. OPAC 4.0 은 광물을 길쭉한 회전타원체(종횡비 1.2–3.0 의 분포)로 보므로 그 출력과 똑같지는 않습니다.
  OPAC 4.0 의 크기는 단면적 등가, pyPOV 의 크기는 부피 등가라서 비구형을 고른 사막형의 소산(0.35–4 µm)이 4.0 보다 약 6–8% 큽니다.
  모든 유형의 수농도는 상대습도와 무관하게 같습니다.
- **내부 혼합** (`도구 > 내부 혼합 물질 만들기...`): 여러 물질이 한 입자 안에 섞인 경우입니다. 부피 평균, Maxwell-Garnett, Bruggeman 규칙으로
  유효 굴절률을 구해 내 물질로 저장합니다. Maxwell-Garnett 은 첫 성분을 바탕으로 봅니다. 중심 입자와 코팅층으로 나뉜 입자는 `코팅된 구` 를 쓰십시오.

## 실측 입경분포

SMPS, OPC 등의 자료를 엑셀에서 두 열(지름, 값)로 붙여 넣습니다. dN/dlogD, dN/dlnD, 구간별 개수, dV/dlogD, dV/dlnD, 구간별 부피와 지름·반지름, µm·nm 를 고릅니다.
측정 지름 사이는 수 분포는 로그, 부피 분포는 선형으로 잇고, **측정 범위 밖의 입자는 없다고 봅니다**. 구간별 값은 이웃 지름의 기하 평균을 구간의 경계로 봅니다.
전기 이동도 지름이나 공기역학 지름은 부피 등가 지름과 다르므로 비구형 입자나 밀도가 1 이 아닌 입자는 미리 바꾸어 넣으십시오.

## 편광소멸도

δ = (교차 편광 후방산란) / (평행 편광 후방산란)으로, 선형 편광 라이다의 **입자** 편광소멸도입니다(기체 분자 제외). 구는 0 입니다.
회전타원체는 T-행렬로 구하고 응집체는 구하지 못합니다. 값은 종횡비에 크게 좌우되므로 실제 먼지의 예측값으로 쓰지 마십시오.

## 화면 언어

맨 위 차림표의 `언어/Language` 에서 `English` 를 고르면 화면, 안내문, 오류 글이 모두 영어로 바뀝니다. 입력한 값은 그대로이고, 고른 언어는 다음 실행에도 남습니다
(홈 폴더의 `.particleoptics/settings.json`). 처음에는 한글입니다. 딸린 창이 열려 있으면 먼저 닫으십시오.
이번 실행에만 영어로 하려면 `python -m pypov --lang en`, Spyder 에서는 `run_gui.py` 의 `main([])` 을 `main(["--lang", "en"])` 으로 바꿉니다.
**계산값은 언어와 관계없습니다.** 그림과 CSV 의 글은 언제나 영어입니다.

## 명령행 예

    python -m pypov --value --material "Black carbon" --d 0.2 --wavelength 0.55
    python -m pypov --value --population --dg 0.2 --sigma-g 1.6 --number 1000
    python -m pypov --view map --quantity qabs --material "Black carbon" --out map.png
    python -m pypov --view phase2d --sweep d --out phase.gif
    python -m pypov --out spectrum.csv
    python -m pypov --value --population --material "OPAC WASO water-soluble" --rh 80 --wavelength 0.532
    python -m pypov --view map --quantity lidar --out lidar_map.png
    python -m pypov --value --population --material "OPAC WASO water-soluble" --rh 80 --number 1
    python -m pypov --value --material "Black carbon" --shape coated --coating "Ammonium sulfate" --coating-fraction 0.6
    python -m pypov --value --material "Black carbon" --shape aggregate --primary-d 0.03 --df 1.78 --d 0.2
    python -m pypov --material "Mineral dust" --shape spheroid --aspect 1.7 --view phase2d --d 2 --out dust.png
    python -m pypov --value --population --material "Mineral dust" --shape spheroid --aspect 2 --mirror 20 --sphericity 20 --dg 0.8 --sigma-g 1.8

    python -m pypov --value --opac-type Desert --rh 50 --shape spheroid --aspect 2 --mirror 20
    python -m pypov --value --size-table smps.txt --size-kind dN/dlogD --material "Ammonium sulfate"
    python -m pypov --population --view shapes --material "OPAC MIAM mineral (acc.)" --out shapes.png
    python -m pypov --population --material "Mineral dust" --uncertainty n=0.04 k=30 size=10
    python -m pypov --population --material "Mineral dust" --shape spheroid --aspect 2 --mirror 20 --dg 0.8 --sigma-g 1.8 --phase-out phase.csv
    python -m pypov --aeronet 지점.ALM20 지점.ALM15 --out aeronet.csv
