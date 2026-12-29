# pyPOV

[English](README_en.md)

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25735187-blue)](https://doi.org/10.5281/zenodo.25735187)

**pyPOV (Python Particle Optics and Visualization)** 는 대기 입자(지름 0.1–100 µm, 파장 0.1–20 µm)의 산란, 흡수, 소산 특성을 계산하고, 값을 바꾸는 즉시 그림으로 보여 주는 Python 프로그램입니다.
화면 구성(극좌표 지도, 3-D 곡면, 슬라이더)은 AnisView 의 기능을 참고했으며 그 코드는 쓰지 않았습니다.

![pyPOV 화면](docs/screen_ko.png)

## 실행

Python 3.10 이상이 필요합니다. 이 폴더에서:

    pip install -r requirements.txt
    python -m pypov

Spyder 에서는 `run_gui.py` 를 열어 실행(F5)하면 됩니다. Python 코드에서 불러 쓰는 모듈 이름은 `particleoptics` 입니다.
`pip install .` 로 설치하면 어느 폴더에서나 `pypov` 로 실행됩니다.

Linux 에서는 `python3-tk` 패키지가 따로 필요할 수 있습니다. 영문 화면은 맨 위 차림표의 `언어/Language` 에서 고릅니다.

화면 없이 명령행으로도 계산합니다([더 많은 예](docs/features.md#명령행-예)).

    python -m pypov --value --material "Black carbon" --d 0.2 --wavelength 0.55
    python -m pypov --out spectrum.csv

## 주요 기능

- **입자 모양**: 균질 구, 코팅된 구, 비구형 먼지(회전타원체), 검댕 응집체
- **광학특성**: 산란·흡수·소산, SSA, 비대칭 인자, 위상함수, 라이다 비, 편광소멸도
- **입경분포와 혼합**: 로그정규 분포, 실측 분포(SMPS, OPC 등), 외부·내부 혼합, OPAC 4.0 혼합 유형
- **시각화**: 슬라이더로 바꾸는 즉시 다시 그리는 곡선, 2-D 지도, 3-D 곡면과 GIF 애니메이션
- **비교와 분석**: AERONET 역산 자료와 비교, 모양별 비교, 입력 오차에 따른 불확실도
- **복사전달 입력**: 위상함수와 Legendre 계수를 CSV 로 저장

쓰는 방법과 주의할 점은 [기능 상세 설명](docs/features.md)에 있습니다.

## 계산 방법

| 모양 | 방법 |
|---|---|
| 균질 구, 코팅된 구 | Mie 이론 |
| 비구형 먼지 (회전타원체) | T-행렬. 표보다 큰 입자는 근사 |
| 검댕 응집체 | RDG-FA |

지름은 모든 모양에서 부피 등가 지름이고, 굴절률은 m = n + ik (k ≥ 0) 로 넣습니다.

## 물질

- OPAC 4.0 의 에어로졸 성분 9종 (상대습도 반영)
- 황산암모늄, 블랙카본, 광물 먼지, 해염, 물, 탄소막, 디젤 검댕, NaCl, 일라이트
- 직접 입력한 파장별 굴절률 표

적용 범위, 값의 정의, 자료 출처와 참고 문헌은 [계산 방법, 계산하는 값, 물질](docs/methods.md)에 있습니다.

## 주의할 점

- 황산암모늄, 블랙카본, 광물 먼지, 해염(OPAC 이 아닌 것)은 약 550 nm 의 값 하나뿐이라 가시광 밖에서는 맞지 않습니다.
- 광물 먼지의 라이다 비는 구로 계산한 값을 쓰지 마십시오.
- 회전타원체에서 coverage 안내가 나오면 라이다 비와 뒤쪽 위상함수에 외삽이 섞인 것입니다.
- 검댕 응집체의 흡수와 산란은 엄밀 계산보다 작게 나옵니다.

## 저자, 라이선스, 인용

- 저자: 이권호 (Kwon-Ho Lee), 강원대학교.
- 프로그램은 MIT 라이선스입니다(`LICENSE`).
- **내장된 OPAC 4.0 자료는 MIT 에 들지 않으며 비상업적 용도로만 쓸 수 있습니다**(`THIRD_PARTY_NOTICES.md`, `particleoptics/data/OPAC_NOTICE.txt`).
  OPAC 의 값을 쓴 결과를 발표할 때는 Koepke et al. (2015)와 Hess et al. (1998)를 인용하십시오.
- 연구에 쓰셨으면 다음과 같이 인용해 주십시오. 다른 형식의 인용 정보는 `CITATION.cff` 에 있습니다.

  > Lee, K.-H. (2026). pyPOV: Python Particle Optics and Visualization (Version 1.0) [Software]. Zenodo. https://doi.org/10.5281/zenodo.25735187

  모든 판을 함께 가리키는 DOI 는 [10.5281/zenodo.25735186](https://doi.org/10.5281/zenodo.25735186) 입니다.
- 판마다 바뀐 것은 `CHANGELOG.md` 에 있습니다.
