# Third-party data in pyPOV

The MIT License in `LICENSE` covers the program code, the documentation and the T-matrix tables (`particleoptics/data/spheroid_*.npz`), which were
calculated with this program. It does **not** cover the data below.

| Files | Source | Terms |
|---|---|---|
| `particleoptics/data/opac_components.csv`, `opac_nk.csv`; number concentrations of the aerosol types in `particleoptics/opac.py`; OPAC output values used for comparison in `tests/test_optics.py` and `tests/test_extra.py` | OPAC 4.0: Koepke et al. (2015), doi:10.5194/acp-15-5947-2015; Hess et al. (1998); package doi:10.5281/zenodo.7275005 | **Non-commercial use only** (statement in the paper; the Zenodo record says "Other (Public Domain)"). See `particleoptics/data/OPAC_NOTICE.txt` |
| `water.csv` (Segelstein 1981), `carbon.csv` (Hagemann et al. 1975), `diesel_soot.csv`, `nacl.csv`, `illite.csv` (Querry 1987) | refractiveindex.info database (Polyanskiy 2024, doi:10.1038/s41597-023-02898-2) | CC0 1.0 |

For commercial use, delete the two `opac_*.csv` files and the OPAC parts of the program, or ask the authors of OPAC.

No code of other programs is included. miepython, pytmatrix, the T-matrix codes of M. I. Mishchenko, MSTM (through pymstm) and treams were used only to check
the results. AERONET data are not included; follow the AERONET data use policy when you use them. The layout of the views was inspired by AnisView
(European Commission, Joint Research Centre); none of its code is used. pyPOV needs NumPy and Matplotlib, which are installed separately.
