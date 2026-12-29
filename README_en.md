# pyPOV

**pyPOV (Python Particle Optics and Visualization)** calculates the scattering, absorption and extinction of atmospheric particles
(diameter 0.1–100 µm, wavelength 0.1–20 µm) and redraws the figures as soon as an input changes. It provides basic inputs for the interpretation of
remote sensing data and for radiative transfer calculations. The layout of the views was inspired by AnisView; none of its code is used.

[한국어](README.md)

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25735187-blue)](https://doi.org/10.5281/zenodo.25735187)

![pyPOV](docs/screen_en.png)

## Running

Python 3.10 or later is required. In this folder:

    pip install -r requirements.txt
    python -m pypov

In Spyder, open `run_gui.py` and run it (F5). On Linux, the package `python3-tk` may be needed. The module to import is `particleoptics`.
After `pip install .`, the command `pypov` starts the program from any folder.

The program starts in Korean. Choose **언어/Language > English** in the menu bar.

It also runs without a window ([more examples](docs/features_en.md#command-line-examples)):

    python -m pypov --lang en --value --material "Black carbon" --d 0.2 --wavelength 0.55
    python -m pypov --lang en --out spectrum.csv

## Key features

- **Particle shapes**: homogeneous sphere, coated sphere, nonspherical dust (spheroid), soot aggregate
- **Optical properties**: scattering, absorption and extinction, SSA, asymmetry factor, phase function, lidar ratio, depolarization ratio
- **Size distributions and mixtures**: lognormal, measured (SMPS, OPC and others), external and internal mixtures, OPAC 4.0 aerosol types
- **Visualization**: curves, 2-D maps and 3-D surfaces that follow the sliders, and GIF animations
- **Comparison and analysis**: comparison with AERONET inversions, comparison of shapes, uncertainty from input errors
- **Input for radiative transfer**: phase function and Legendre coefficients as CSV

See the [detailed description](docs/features_en.md) for how to use them and what to watch for.

## Methods

| Shape | Method |
|---|---|
| Homogeneous and coated spheres | Mie theory |
| Nonspherical dust (spheroid) | T-matrix; approximations for particles larger than the table |
| Soot aggregate | RDG-FA |

The diameter is the volume-equivalent diameter for all shapes, and the refractive index is m = n + ik (k ≥ 0).

## Materials

- Nine aerosol components of OPAC 4.0, with relative humidity
- Ammonium sulfate, black carbon, mineral dust, sea salt, water, carbon film, diesel soot, NaCl and illite
- Your own tables of wavelength, n and k

Ranges, definitions and data sources are in [Methods, quantities and materials](docs/methods_en.md).

## Please note

- Ammonium sulfate, black carbon, mineral dust and sea salt (other than OPAC) have one value for about 550 nm and should not be used outside the visible range.
- Do not use lidar ratios calculated with spheres for mineral dust.
- A coverage notice for spheroids means that the lidar ratio and the backward phase function are partly extrapolated.
- Absorption and scattering of soot aggregates are lower than in exact calculations.

## Author, license and citation

- Author: Kwon-Ho Lee, Kangwon National University.
- The program is under the MIT License (`LICENSE`).
- **The built-in OPAC 4.0 data are not covered by it and are for non-commercial use only** (`THIRD_PARTY_NOTICES.md`, `particleoptics/data/OPAC_NOTICE.txt`).
  Please cite Koepke et al. (2015) and Hess et al. (1998) when you publish results based on them.
- If you use pyPOV in your research, please cite it as follows (other formats: `CITATION.cff`).

  > Lee, K.-H. (2026). pyPOV: Python Particle Optics and Visualization (Version 1.0) [Software]. Zenodo. https://doi.org/10.5281/zenodo.25735187

  The DOI for all versions is [10.5281/zenodo.25735186](https://doi.org/10.5281/zenodo.25735186).
- See `CHANGELOG.md` for changes.
