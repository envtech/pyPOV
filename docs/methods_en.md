# pyPOV methods, quantities and materials

[Back](../README_en.md) | [한국어](methods.md) | [Features in detail](features_en.md)

The [Korean version](methods.md) is more detailed and lists the references.

## Shapes and methods

The diameter D is always the **volume-equivalent diameter**, and efficiencies refer to the cross section of that sphere (πD²/4).

| Shape | Method | Range |
|---|---|---|
| Homogeneous sphere | Mie theory | all sizes |
| Coated sphere | Mie theory for two concentric layers (recurrence of Yang 2003) | all sizes |
| Soot aggregate | RDG-FA; Mie for the primary particles, structure factor of Dobbins & Megaridis (1991) | primary particles much smaller than the wavelength |
| Spheroid | random orientation: (1) T-matrix table, (2) T-matrix calculated directly, (3) spheres of equal volume and surface area | see below |

- Size distributions and mixtures of spheroids use the table (1): aspect ratio 0.4–2.5, n 1.33–1.65, k 0–0.3. For particles larger than the table
  (roughly πD/λ > 30 for aspect ratio 2 and m = 1.53+0.005i), extinction, scattering and g come from (3), and the backscattering and depolarization ratio
  are extrapolated from the end of the table. *Coverage* is the share of the extinction that is not extrapolated. Outside the table all values come from (3)
  and no lidar ratio is given.
- The phase function of size distributions also uses the table. Beyond the table, forward angles (up to about 30°) come from (3) and larger angles from the shape at
  the end of the table. A coverage of at least 90 % is recommended.
- **Fraction of spheres [%]** is the AERONET sphericity (0–100). **Reciprocal aspect ratio share [%]** mixes prolate (2.0) and oblate (0.5) spheroids.
- **Suggested for comparison with AERONET: aspect ratio 2, reciprocal share 20, sphericity from AERONET.** This imitates the shape model of AERONET, tuned to the
  lidar ratios of seven Korean sites. It is not a measurement of real dust shapes.

## Quantities

- m = n + ik (k ≥ 0 absorbs), x = πD/λ, single-scattering albedo SSA = Q_sca/Q_ext, asymmetry factor g = ⟨cos Θ⟩.
- Coefficients b and backscattering coefficient β are in Mm⁻¹ and Mm⁻¹ sr⁻¹ for number concentrations in cm⁻³; mass efficiencies are in m² g⁻¹.
- Lidar ratio S = b_ext/β [sr], with β per unit solid angle at 180°, particles only. δ is the linear depolarization ratio at 180°.
- The phase function averages to 1 over the sphere; 0° is forward. Legendre coefficients follow P = Σ (2l+1) χ_l P_l(cos Θ), χ_0 = 1, χ_1 = g.
  Some radiative transfer models expect the factor (2l+1) to be included. The files have not been tested in a radiative transfer model.
- Use size distributions, not single spheres, for comparison with lidar data, and do not use spheres for mineral dust.

## Materials

- Nine OPAC 4.0 components (0.25–40 µm) with their size distributions; hygroscopic ones for relative humidities of 0–99 %.
- Ammonium sulfate, black carbon, mineral dust and dry sea salt have one value for about 550 nm and **should not be used outside the visible range**.
- Water, carbon film, diesel soot, NaCl and illite dust are tables from the refractiveindex.info database (CC0).
- Your own tables of wavelength, n and k: button **Refractive index table...**. They are kept in `.particleoptics/materials.json` in your home folder.
  Values are interpolated linearly and never extrapolated.
- **The OPAC data are for non-commercial use only** (Koepke et al. 2015: "For non-commercial use OPAC (4.0) is freely available"; the
  [Zenodo record](https://doi.org/10.5281/zenodo.7275005) lists them as "Other (Public Domain)", and this program follows the stricter terms).
  Please cite Koepke et al. (2015) and Hess et al. (1998). See `particleoptics/data/OPAC_NOTICE.txt`.
- OPAC 4.0 treats mineral dust as prolate spheroids and defines size by cross section. pyPOV takes only the refractive indices and size distributions,
  uses them as volume-equivalent sizes, and lets you choose the shape (default: spheres).

## Limitations

- RDG-FA neglects multiple scattering between primary particles. Coated aggregates, off-centre cores and angular dust are not covered.
- The surrounding medium is air (refractive index 1). Hygroscopic growth is available only for the OPAC components.
- The uncertainty analysis, the mixing rules and the measured size distributions were checked only against limiting cases and direct integration.
