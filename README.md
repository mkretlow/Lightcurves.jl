# Lightcurves.jl

Julia package for the photometry and light curves of small Solar System bodies (asteroids, comets, Centaurs,
trans-Neptunian objects), from the raw images to the physical quantities:

- **Rotational light curves (RLC):** period search (GLS, FALC), period fit with errors, Fourier models, split-halves
  test, ALCDEF input/output, Minor Planet Bulletin plots.
- **Phase curves (PC):** reduced magnitudes, phase-curve fits with band offsets, albedo and diameter.
- **Occultation light curves (OLC):** photometry of frame series, SER and ADV videos, drift scans and analogue video timed by a
  video time inserter (VTI OCR with an audited time base, IOTA-VTI and TIM-10 presets, AAV time base), one-pass
  `video_lightcurve`; the event timing and corrections are in Occultations.jl.
- **Common ground:** CCD reduction, aperture and PSF photometry, star catalogues (Gaia DR3/DR4, ATLAS-RefCat2, APASS,
  UCAC4), data access (MPC, JPL Horizons and SBDB, ALCDEF, LCDB).

Part of a Julia toolkit for the study of small bodies (with Occultations.jl, AstroPDM.jl, …).

Version 0.1.0-DEV (rebuilt from scratch in November 2026; first release tag 0.1.0 planned before the light-curve inversion work). Light dependencies only (RecipesBase, JSON,
CodecZlib and standard libraries; FITSIO as optional extension for FITS images, Parquet2 for Gaia DR4 tiles; video
through an external `ffmpeg`); plots through Plots.jl recipes.

## Features

| Task | Functions |
|---|---|
| Period search | `gls` (generalised Lomb–Scargle), `falc` / `falc_fit` (FALC Fourier-series scan with zero points per night/band), `frequency_grid`, `spectral_window`, `permutation_fap` |
| Folded light curves | `fold`, `fourier_fit`, `split_halves` (split-halves plot test) |
| Phase curves | `reduced_magnitude`, `fit_phase_curve` (linear phase curve with band offsets and σ clipping), `ps1_to_V`; opposition surge: `LinearPhase`, `ExpLinearPhase`, `ShevchenkoPhase`, `HGPhase`, `fit_phase_model` (zero point and extra scatter per survey group, χ² profile of the width, BIC, bootstrap), `photometry_groups`, `apparitions`, `rotation_sigma`, `phasemodelplot` |
| Physical quantities | `geometric_albedo`, `diameter`, `ellipsoid_amplitude` |
| Period fit | `fit_period` (period free, error from χ² curvature, one zero point per session) → `PeriodFit`; `lightcurve_fit`, `fourier_order_scan`, `phase_ephemeris`, `residuals` |
| Files | `read_alcdef`, `write_alcdef`, `alcdef_table` (ALCDEF v2.3), `read_cdr` (CdR / CourbRot), `mpc_to_V` (MPC band corrections), `light_time_correct` |
| Data access | `fetch_alcdef_archive` / `read_alcdef_archive` / `alcdef_archive_objects` (local ALCDEF archive), `fetch_lcdb_archive` (local LCDB zip), `fetch_mpc_photometry` (MPC), `observing_geometry` / `fetch_horizons_geometry` (JPL Horizons), `fetch_sbdb` (JPL SBDB), `fetch_alcdef` / `alcdef_sessions` (ALCDEF), `lcdb_entry`, `fetch_lcdb_member`, `read_lcdb_summary` (LCDB) |
| Star catalogues | `fetch_catalog` (Gaia DR3, ATLAS-RefCat2, APASS DR9, UCAC4 via VizieR; Gaia DR4 via TAP or DZA HEALPix tiles with `using Parquet2`; mirror fallback, cached) → `StarCatalog`; `propagate` (proper motions), `standard_magnitude` (Johnson V/R from Gaia or PS1 bands) |
| CCD images | `masterframe`, `calibrate`, `findstars`, `centroid`, `aperture`, `instrumental_magnitude`, `fwhm_estimate`, `match_offset`, `platematch`, `robust_stats`; `readfits` with `using FITSIO` (package extension) |
| PSF photometry | `PSFModel` (Moffat/Gaussian, elliptical, trailed), `fit_psf`, `psf_photometry` (optimal weighting, blended neighbours), `enclosed_fraction`, `curve_of_growth`, `add_psf!`; `sequence_photometry(…; method=:psf)` |
| Occultation light curves | `SERFile`, `read_ser`, `sequence_photometry`, `relative_flux` (frame series, SER); `VideoFile`, `foreach_frame`, `video_fields` (any video via ffmpeg); `VTIFormat`, `vti_format` (`:tim10_720x576`, `:iota_vti_720x576`), `vti_learn`, `vti_read`, `vti_timebase`, `vti_field_of` (VTI OCR and time-base audit); `ADVFile`, `read_adv`, `adv_times` (ADV v2: QuickLZ, LAGARITH16); `aav_timebase` (AAV exports); `video_lightcurve`, `write_video_lightcurve` (one pass); drift scans: `find_trails`, `trail_profile`, `drift_rate`, `driftscan_timing` (Scanalyzer method: trail ends or star bumps, 50 % crossings, distortion correction, simulated-drop errors), `driftscan_lightcurve`, `read_scanalyzer`, `write_scanalyzer` |
| Plots (Plots.jl) | `plot(::PeriodFit)` (Minor Planet Bulletin style, optional residual panel), `plot(::Vector{ALCDEFBlock})`, `periodogramplot`, `phasecurveplot` (bands joint or per band), `splithalvesplot`, `windowplot` |

Phase dispersion minimisation (PDM): see the separate package AstroPDM.jl.

## Usage

```julia
using Pkg; Pkg.develop(path="/path/to/Lightcurves.jl")
using Lightcurves

f = frequency_grid(t; fmin=24 / 100, fmax=24 / 2)            # t in days → periods 2–100 h
p = gls(t, mag, f; σ=err)                                     # GLS power
χ2, χ0 = falc(t, mag, f; σ=err, order=2, groups=night)        # FALC χ² scan
P = 1 / f[argmin(χ2)]
fit = falc_fit(t, mag, 1 / P; σ=err, groups=night)            # amplitude, coefficients, zero points
sh = split_halves(t, mag, P; σ=err)                           # do the two halves differ?

pc = fit_phase_curve(α, reduced_magnitude(m, r, Δ); σ=err, bands=band, ref="r")
p_V, _ = geometric_albedo(pc.H, 506.0)
```

Examples (own environment `examples/Project.toml` with Plots; outputs and figures in `examples/output/<name>/`; every
example in `examples/` is also a page of the manual):
- `examples/1486_marilyn_alcdef.jl`: ALCDEF light curves from alcdef.org, light-time correction from Horizons, FALC,
  `fit_period` (P = 4.5666 ± 0.0001 h vs LCDB 4.566 h), MPB-style plot.
- `examples/136108_haumea_rlc.jl`: four nights of CCD photometry of (136108) Haumea (GR40RC 2026, photometry table in
  `examples/data/`): FALC and GLS, Fourier order, period with error (3.91542 ± 0.00013 h), period versus double
  period (split halves, BIC with scaled errors), MPB-style plot.
- `examples/vti_ocr_tutorial.jl`: synthetic interlaced video with a TIM-10-like overlay (needs ffmpeg): overlay
  setup, glyph learning and OCR, time-base audit (dropped/duplicated frames, lagging digit, dropout), field-resolved
  occultation light curve.
- `examples/driftscan_examples.jl`: drift-scan timing of three of J. Broughton's events (Lutetia 2003, Lydia and
  Bilkis 2005; his Scanalyzer example profiles in `examples/data/driftscan/`) compared with Scanalyzer; the manual
  page also shows the image-to-profile chain on the 28P/Neujmin drift scan of 2022-02-08 (figure only).

## Documentation, tests

The manual is at **<https://mkretlow.github.io/Lightcurves.jl/dev/>** (built by GitHub Actions on every push to
`main`). Build it locally:

```bash
julia --project=. -e 'using Pkg; Pkg.test()'
julia --project=docs -e 'using Pkg; Pkg.instantiate()'; julia --project=docs docs/make.jl   # → docs/build/index.html
```

## Roadmap

Observed light curves
- AoV/ANOVA periodograms; connection to AstroPDM.jl; Jurkevich method.
- Done (0.1.0-DEV): ALCDEF download and output, geometry from JPL Horizons, MPB-style plots, split-halves plots.
- ALCDEF upload helper (metadata from observation logs, cf. the old Python alctools TODO); two-body ephemeris offline.
- References: [Peranso GLS](https://www.cbabelgium.com/peranso/UserGuideHTML/Lomb-ScargleGLS.html),
  [LombScargle.jl](https://juliaastro.github.io/LombScargle.jl/stable/), [Py-PDM](https://github.com/ckm3/Py-PDM),
  [Peranso](https://www.cbabelgium.com/peranso/index.html).

Phase curves
- H–G, H–G₁G₂, H–G₁₂ phase functions and fits (H, slope); opposition effect.
- Minimum solar phase angles of TNOs for opposition-effect campaigns (`min_pha`, prototype in `src/legacy/`).

Synthetic light curves and inversion (after the v0.1.0 release, in the separate package **Russell.jl**; preparation in
work/inversion/PLAN.md, local)
- Synthetic light curves for shape models and 3D meshes; DAMIT formats.
- Light-curve inversion with the Kaasalainen method (convex inversion, native Julia, validated against the DAMIT C code).
- All-data asteroid modelling in the spirit of ADAM (light curves, occultation chords, AO images, radar).
