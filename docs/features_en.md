# pyPOV features in detail

[Back](../README_en.md) | [한국어](features.md)

The features are in the **Tools** menu and under **Target** at the upper left.

## Comparison with AERONET

1. Download all products (ALL) of the AERONET Version 3 inversions and open the file with **Tools > Compare with AERONET...**.
2. **Level 2.0 files have no sphericity (-999).** Select the Level 1.5 file of the same period together with it, and the values are filled in from records of the
   same site and time. Records found only in Level 1.5 are not used.
3. Choose a date in the list. The extinction AOD, SSA, g, lidar ratio and depolarization ratio are calculated from the size distribution, the refractive index at
   each wavelength and the sphericity, and shown next to the AERONET values.
4. **Send to main window** copies all these values to the inputs of the main window.
5. **Calculate all** calculates every record in the list, draws scatter plots with the median differences and saves a CSV file. The Ångström exponent can be used to
   select dust cases only.

The inputs are the refractive indices and size distributions retrieved by AERONET, so this **compares calculation methods and is not an independent validation
against observations**.

## Input files for radiative transfer

**File > Save phase function and Legendre coefficients (CSV)...** or `--phase-out`. The file holds P at each scattering angle and the Legendre coefficients χ_l
(l = 0–256), with extinction, scattering, SSA and g in the header. P = Σ (2l+1) χ_l P_l(cos Θ), χ_0 = 1. Some models expect coefficients multiplied by (2l+1), so
check the definition used by your model. The files have not been tested in a radiative transfer model. For coarse particles the coefficients continue beyond 256, so
the forward peak has to be truncated (for example with δ-M).

## Shape comparison

The view **Shape comparison** treats particles of equal volume as spheres, coated spheres, spheroids and aggregates and overlays the spectra of five quantities.
The table gives the difference from spheres at the current wavelength: in % for extinction and lidar ratio, as a plain difference for the others. To change the
coating, aspect ratio or aggregate parameters, choose that shape under **Particle shape**. Aggregates use RDG-FA, which does not suit large dust particles and gives
no depolarization ratio.

## Uncertainty

Give the standard deviation (1σ) of the refractive index, size, aspect ratio, sphericity and so on. The program draws samples (Latin hypercube) and finds the 90 %
range of the results. The bars below show the standard deviation of the result when only one input is varied: the longer the bar, the more that input matters.

- The input errors are **independent of each other** and are varied at one wavelength only. For data such as AERONET, where the errors of the refractive index and the
  size distribution are linked, the real range may differ.
- The errors filled in at the start are examples. Replace them with those of your data. 0.04 for n and 30 % for k are commonly used sizes of the AERONET refractive
  index errors (Dubovik et al. 2000).
- Errors in % are lognormal, the others normal, cut off at the allowed range. If k is 0, an error in % of k has no effect.

## Mixtures

- **External mixture** (**Target > External mixture**): particles of different material, size distribution and shape float separately. Each component is calculated and
  added, and its share of the extinction is shown.
- Ten **OPAC aerosol types** (continental, urban, desert, maritime, polar) can be loaded with the relative humidity. Height profiles are not included, so the values
  are for near the surface. Mineral components are loaded as spheres, with an option for nonspherical particles. OPAC 4.0 treats minerals as prolate spheroids
  (a distribution of aspect ratios from 1.2 to 3.0), so its output is not exactly the same. Sizes are cross-section equivalent in OPAC 4.0 and volume equivalent in
  pyPOV, so the extinction of the desert type with nonspherical minerals (0.35–4 µm) is about 6–8 % larger than in OPAC 4.0. The number concentrations of all types
  are the same at every relative humidity.
- **Internal mixture** (**Tools > Create internally mixed material...**): several materials are mixed within one particle. The effective refractive index follows from the
  volume average, Maxwell-Garnett or Bruggeman rule and is saved as your own material. Maxwell-Garnett takes the first component as the matrix. For particles divided into
  a core and a coating, use **Coated sphere**.

## Measured size distributions

Paste two columns (diameter, value) from a spreadsheet, for example SMPS or OPC data. Choose dN/dlogD, dN/dlnD, number per bin, dV/dlogD, dV/dlnD or volume per bin,
diameter or radius, and µm or nm. Between the measured diameters, number distributions are interpolated logarithmically and volume distributions linearly.
**No particles are assumed outside the measured range.** For values per bin, the geometric mean of neighbouring diameters is taken as the bin edge. Electrical mobility
and aerodynamic diameters differ from the volume-equivalent diameter, so convert them first for nonspherical particles or densities other than 1.

## Depolarization ratio

δ = (cross-polarized backscattering) / (parallel-polarized backscattering), the **particle** depolarization ratio of a linear polarization lidar (without gas molecules).
It is 0 for spheres. Spheroids use the T-matrix; it is not available for aggregates. The value depends strongly on the aspect ratio, so do not use it as a prediction
for real dust.

## Language

The program starts in Korean. Choose **언어/Language > English** in the menu bar. The inputs are kept, and the choice is remembered for the next start.
To set the language for one run only, use `python -m pypov --lang en` (or `--lang ko`); this also works with every command below.
The language changes only the text: the calculated values are the same, and figures and CSV files are always in English.

## Command line examples

    python -m pypov --lang en --help
    python -m pypov --lang en --value --material "Black carbon" --d 0.2 --wavelength 0.55
    python -m pypov --lang en --value --population --material "OPAC WASO water-soluble" --rh 80 --wavelength 0.532
    python -m pypov --lang en --value --opac-type Desert --rh 50 --shape spheroid --aspect 2 --mirror 20
    python -m pypov --lang en --population --material "Mineral dust" --shape spheroid --aspect 2 --mirror 20 --dg 0.8 --sigma-g 1.8 --phase-out phase.csv
    python -m pypov --lang en --aeronet site.ALM20 site.ALM15 --out aeronet.csv
    python -m pypov --lang en --view phase2d --sweep d --out phase.gif
