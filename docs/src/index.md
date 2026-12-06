# Lightcurves.jl

Photometry and light curves of small Solar System bodies: asteroids, comets, Centaurs and trans-Neptunian objects,
from the raw images to the physical quantities. The package covers three kinds of light curves:

- **Rotational light curves (RLC):** brightness over hours to weeks, sparse (survey data, MPC) or dense (one or more
  nights with a telescope): rotation period, amplitude and shape constraints.
- **Phase curves (PC):** reduced magnitude against solar phase angle: absolute magnitude ``H``, phase slope, geometric
  albedo and diameter.
- **Occultation light curves (OLC):** the flux of a star occulted by a body, sampled at 20 ms (video fields) or the
  exposures of a digital camera, and timed by GPS: light curves and time bases for the event timing in
  [Occultations.jl](https://github.com/mkretlow/Occultations.jl).

All three start from the same CCD reduction and aperture or PSF photometry, the same star catalogues and the same data
access. Version 0.1.0-DEV (rebuilt from scratch since November 2026). Light dependencies: the Julia standard library,
RecipesBase, JSON and CodecZlib; FITS images with `using FITSIO` and Gaia DR4 tiles with `using Parquet2` (package
extensions); video through an external `ffmpeg`. Phase dispersion minimisation (PDM) is in the separate package
AstroPDM.jl; light-curve inversion is planned for Russell.jl.

## Rotational light curves

| Step | Functions |
|---|---|
| images → magnitudes | [`masterframe`](@ref), [`calibrate`](@ref), [`findstars`](@ref), [`centroid`](@ref), [`aperture`](@ref), [`instrumental_magnitude`](@ref), [`platematch`](@ref); PSF fits [`fit_psf`](@ref), [`psf_photometry`](@ref) |
| comparison stars | [`fetch_catalog`](@ref) (Gaia DR3/DR4, ATLAS-RefCat2, APASS DR9, UCAC4), [`standard_magnitude`](@ref), [`propagate`](@ref) |
| data from archives | [`fetch_mpc_photometry`](@ref), [`fetch_alcdef`](@ref), [`read_alcdef_archive`](@ref), [`lcdb_entry`](@ref), [`observing_geometry`](@ref) |
| corrections | [`light_time_correct`](@ref), [`mpc_to_V`](@ref), [`reduced_magnitude`](@ref) |
| period search | [`gls`](@ref), [`falc`](@ref), [`frequency_grid`](@ref), [`spectral_window`](@ref), [`permutation_fap`](@ref) |
| period fit and model | [`fit_period`](@ref) → [`PeriodFit`](@ref), [`falc_fit`](@ref), [`lightcurve_fit`](@ref), [`fourier_order_scan`](@ref), [`phase_ephemeris`](@ref) |
| checks | [`fold`](@ref), [`fourier_fit`](@ref), [`split_halves`](@ref), [`residuals`](@ref) |
| publication | `plot(::PeriodFit)` (Minor Planet Bulletin style), [`periodogramplot`](@ref), [`write_alcdef`](@ref) |

```julia
using Lightcurves
f = frequency_grid(t; fmin=24 / 100, fmax=24 / 2)       # t in days → periods 2–100 h
p = gls(t, mag, f; σ=err)
χ2, χ0 = falc(t, mag, f; σ=err, order=2, groups=night)
pf = fit_period(t, mag, 1 / f[argmin(χ2)]; σ=err, groups=night, order=2)   # period free, zero point per night
pf.period, pf.period_err, pf.amplitude
```

## Phase curves and physical quantities

[`fit_phase_curve`](@ref) fits a linear phase curve with offsets between bands and σ clipping
([`phasecurveplot`](@ref)); [`ps1_to_V`](@ref) and [`standard_magnitude`](@ref) bring survey bands to V;
[`geometric_albedo`](@ref), [`diameter`](@ref) and [`ellipsoid_amplitude`](@ref) turn ``H`` and the amplitude into
size, albedo and a minimum axis ratio.

```julia
pc = fit_phase_curve(α, reduced_magnitude(m, r, Δ); σ=err, bands=band, ref="r")
p_V, _ = geometric_albedo(pc.H, 506.0)                   # diameter in km
```

## Occultation light curves

| Recording | Time from | Functions |
|---|---|---|
| FITS series, SER video | header / SER trailer | [`SERFile`](@ref), [`read_ser`](@ref), [`sequence_photometry`](@ref), [`relative_flux`](@ref) |
| analogue video with a time inserter (IOTA-VTI, TIM-10, KIWI-OSD, …) | OCR of the overlay | [`VideoFile`](@ref), [`vti_format`](@ref), [`vti_learn`](@ref), [`vti_read`](@ref), [`vti_timebase`](@ref) |
| ADV (OccuRec, ADVS, SharpCap, DVTI) | GPS time in every frame | [`ADVFile`](@ref), [`read_adv`](@ref), [`adv_times`](@ref) |
| AAV export of integrated analogue video | VTI overlay | [`aav_timebase`](@ref) |

[`video_lightcurve`](@ref) goes from a recording to a light curve in one pass: field splitting (20 ms PAL), OCR and an
audited time base (dropped and duplicated frames, roll-over errors, clock drift), photometry of the star with
references or self-tracking that stays put while the star is occulted, and normalisation.
[`write_video_lightcurve`](@ref) writes it for Occultations.jl, which adds the inserter convention and the camera
delay (`video_time_correction`) and fits the event times.

```julia
v = VideoFile("event.avi")
lc = video_lightcurve(v, vti_format(:iota_vti_720x576); labels=Dict(1 => "19:41:00.609", 20000 => "19:54:20.569"),
                      target=(366.3, 145.2))
write_video_lightcurve("event.csv", lc; date=Date(2022, 11, 4))
```

The pages [Methods](methods.md) (algorithms and validation), [Data access](data.md) and [API](api.md) give the details.
