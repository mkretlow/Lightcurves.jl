# Methods

## Period search

Times are in days (any origin; for real data use light-time corrected times), frequencies in cycles per day.

**Generalised Lomb–Scargle** ([`gls`](@ref)) fits a sinusoid plus a floating mean at each trial frequency, with weights
[ZechmeisterKurster2009](@cite). The power is the relative χ² reduction, between 0 and 1. A double-peaked asteroid
light curve gives its strongest GLS peak at *twice* the rotation frequency.

**FALC** ([`falc`](@ref), [`falc_fit`](@ref)) follows [Harris1989](@citet): at each trial frequency a Fourier series of
order ``n`` is fitted together with one zero point per group (night, station, band, …),

```math
m_i = Z_{g(i)} + \sum_{k=1}^{n} \left[a_k \cos(2\pi k f t_i) + b_k \sin(2\pi k f t_i)\right],
```

and the χ² is recorded. Order 2 or more resolves the two different halves of a double-peaked light curve, so the best
FALC frequency is the rotation frequency. The free zero points absorb calibration offsets between nights and bands.

**Spectral window** ([`spectral_window`](@ref)): ``W(f) = |\sum_i e^{2\pi i f t_i}|^2 / N^2``. Periodogram peaks at
frequencies where the window is large (one cycle per sidereal day, 1.0027 c/d, for ground-based data) are aliases.

**False-alarm probability** ([`permutation_fap`](@ref)): the data are shuffled, within groups if given, and the maximum
of the periodogram is compared with the observed one. Shuffling single points ignores correlated errors, so for sparse
survey photometry with nightly offsets the FAP is too optimistic; shuffle nightly means or pass the nights as groups.

## Folded light curves

[`fold`](@ref) gives the rotational phase, [`fourier_fit`](@ref) a weighted Fourier series in the phase.

**Split-halves test** ([`split_halves`](@ref)): the folded light curve is cut into its first and second half, which are
overlaid and binned [Harris2014](@cite). If the halves agree, the half period describes the data equally well; if they
differ, the full period is needed. A symmetric double-peaked light curve also has similar halves, so the test cannot
always decide between ``P`` and ``2P``.

## Phase curves

[`reduced_magnitude`](@ref): ``m - 5\log_{10}(r\Delta)``. [`fit_phase_curve`](@ref) fits the linear phase curve

```math
m_\mathrm{red} = H + \beta\,\alpha + \Delta_\mathrm{band},
```

with one offset per band relative to a reference band, weighted least squares and iterative σ clipping. This is
appropriate for distant objects observed at small phase angles (α ≲ 2°). [`ps1_to_V`](@ref) converts Pan-STARRS1 r and
g − r to Johnson V [Tonry2012](@cite).

**Opposition surge.** [`fit_phase_model`](@ref) fits non-linear [`PhaseFunction`](@ref)s: the exponential-linear
model ``m = H - a\,e^{-α/d} + βα`` ([`ExpLinearPhase`](@ref), surge amplitude `a`, width `d`) [Belskaya2000](@cite),
Shevchenko's ``m = H - a/(1+α) + bα`` [Shevchenko1996](@cite) and the H, G system [Bowell1989](@cite) besides the linear
one. Sparse survey photometry is combined with one zero point per group (station × reported band, optionally per
apparition; [`photometry_groups`](@ref) rejects groups reported to 0.1 mag) and an extra scatter per group fitted so
that each group's reduced χ² is 1 (unreported errors, rotation, calibration). For a fixed width or G the model is
linear in the other parameters, so the fit is a weighted least-squares solve on a grid of `d` (or G) refined by
golden-section search; the χ² profile shows how well the width is determined. Model comparison on the same points
and errors (`like`) by BIC, and a bootstrap, decide whether a surge is detected: a free surge fit on surge-free data
picks up the noise of the few points at the smallest phase angles.

## Physical quantities

[`geometric_albedo`](@ref) and [`diameter`](@ref) use ``D = 1329\,\mathrm{km}\,p_V^{-1/2}\,10^{-H_V/5}``
[HarrisLagerros2002](@cite). [`ellipsoid_amplitude`](@ref) is the light-curve amplitude of a triaxial ellipsoid at aspect
angle θ (geometric scattering, zero phase angle) [Binzel1989](@cite).

## CCD images, aperture and PSF photometry

Basic routines for reducing one's own frames to light curves; images are matrices `img[x, y]` in FITS axis order with
pixel centres at integer coordinates. [`readfits`](@ref) needs `using FITSIO` (package extension), everything else has
no extra dependency.

- **Reduction:** [`masterframe`](@ref) (pixel-wise median of bias, dark or flat frames), [`calibrate`](@ref)
  (bias, scaled dark, median-normalised flat).
- **Detection and positions:** [`findstars`](@ref) finds local maxima of the 3×3-smoothed image above a robust
  background threshold ([`robust_stats`](@ref): median and 1.4826·MAD with one 3σ clip); [`centroid`](@ref) refines
  them by iterated intensity-weighted centroids after subtracting a local ring median. It reports a status
  (`:ok`, `:edge`, `:noflux`, `:runaway` when the position moves more than `maxshift` from the start, `:maxiter`) and
  returns `NaN` coordinates on failure by default, so that a failed fit (e.g. a faint predicted position drifting onto
  a brighter neighbour) cannot be mistaken for a measurement; [`fwhm_estimate`](@ref) gives
  the median FWHM from second moments.
- **Photometry:** [`aperture`](@ref) sums a circular aperture with fractional edge pixels and subtracts the robust sky
  of an annulus; the error includes source photon noise, sky scatter and the error of the sky level
  [Howell1989](@cite). An aperture of ≈ 0.7–1 FWHM maximises the S/N for faint targets; then measure comparison stars
  with the same aperture so that the aperture correction cancels in differential photometry.
  [`instrumental_magnitude`](@ref) converts flux to magnitude.
- **Registration:** [`match_offset`](@ref) finds the translation between frames by voting on pairwise star
  differences; [`platematch`](@ref) solves an affine plate solution against catalogue tangent-plane coordinates by a
  grid search over rotation and flip at known scale, followed by a least-squares fit.
- **Star catalogues:** [`fetch_catalog`](@ref) returns comparison and reference stars from Gaia DR3
  [GaiaDR3](@cite), Gaia DR4 [GaiaDR4doc](@cite) (TAP services, or HEALPix tiles of the DZA bulk mirror read with
  `using Parquet2`), ATLAS-RefCat2 [Tonry2018](@cite), APASS DR9 [Henden2016](@cite) or UCAC4 [Zacharias2013](@cite)
  as a [`StarCatalog`](@ref) with one set of field names; [`propagate`](@ref) moves the positions to the observation
  epoch. [`standard_magnitude`](@ref) gives Johnson V and R from Gaia G, BP − RP [Riello2021](@cite) and Johnson B, V
  and Cousins R from the Pan-STARRS1 g, r of RefCat2 [Tonry2012](@cite); APASS and UCAC4 provide B and V directly.
  A check on a field at (180°, +10°) (2026-12-02, stars V = 11–15.5) gave median differences from APASS V of
  +0.011 (Gaia), +0.026 (RefCat2) and +0.022 mag (UCAC4), scatter 0.015–0.019 mag; Gaia R − RefCat2 R = −0.003 mag
  (scatter 0.025). RefCat2 is the deepest (to m ≈ 19) and most homogeneous choice for unfiltered or r-band
  photometry; APASS and the APASS columns of UCAC4 stop at V ≈ 17 and saturate brighter than V ≈ 10.
  Gaia DR4 G is fainter than DR3 G by 0.016 mag (G < 15) to 0.025 mag (G 18–19, red stars) (field 45°, −36°,
  958 stars), so DR4 magnitudes use the DR4 relations (V − RP in BP − RP, R − RP in G − RP); with them DR4 V − DR3 V
  = +0.007 mag (scatter 0.005), DR4 V − APASS V = +0.028 (0.024) and DR4 R − RefCat2 R = −0.007 mag (0.023).

- **PSF photometry:** [`PSFModel`](@ref) is an analytic, unit-normalised profile, Moffat [Moffat1969](@cite) or
  Gaussian, elliptical, optionally convolved with a trail ([`trailed`](@ref), for a moving object on sidereally
  tracked frames, or trailed stars), integrated over the pixels by sub-pixel sampling. [`fit_psf`](@ref) fits its
  shape (FWHM, ellipticity and angle, β, optionally the trail) jointly to several isolated, unsaturated stars of the
  frame, with position and flux free per star and the sky from an annulus (weighted Levenberg–Marquardt).
  [`psf_photometry`](@ref) then fits the fixed profile to a target: weights ``1/(σ_\mathrm{sky}^2 + m/g)`` make the
  flux the optimal, PSF-weighted estimate [Stetson1987, Naylor1998](@cite); neighbours within the fitting radius
  are fitted simultaneously (fluxes linear, positions by variable projection), so a blended star no longer dilutes the
  target; with `fit_position = false` the fit is linear and stays well defined when the target vanishes. The flux is
  the total flux (infinite aperture); [`enclosed_fraction`](@ref) and the empirical [`curve_of_growth`](@ref) give
  aperture corrections and show whether the model's wings match the stars. On synthetic frames (elliptical Moffat,
  FWHM 3.2 px, gain 2 e⁻/ADU, a sky-limited star with S/N ≈ 12) the PSF flux scatters ≈ 10 % less than the best
  aperture (r ≈ FWHM) and its σ matches the scatter; the fit recovers FWHM, β, ellipticity and trail to a few per
  cent (tests). On 20 dark-subtracted frames of a 0.41-m RC (390 Alma, 2026-10-12, FWHM 6–15 px from frame to
  frame, PSF refitted per frame on 15 bright stars) the frame-to-frame scatter of 130 field stars relative to that
  ensemble was 0.044 mag with PSF fits against 0.050 (aperture r = FWHM) and 0.060 mag (r = 1.5 FWHM) for stars
  5–7 mag fainter than the ensemble, and equal for brighter ones; the fitted Moffat reproduced the measured curve of
  growth to 0.01. [`sequence_photometry`](@ref) and [`video_lightcurve`](@ref) take `method = :psf` (PSF from the
  reference stars of the first frame, or its FWHM refitted per frame, and blended `neighbours`).
  Use it for faint targets and blends; for bright isolated stars a large aperture is as good and simpler.

Not included: a PSF varying over the field and iterative crowded-field star subtraction (DAOPHOT/ALLSTAR), image
alignment by resampling, cosmic-ray rejection, WCS handling (use the header WCS or [`platematch`](@ref)).

## Occultation light curves

An occultation light curve (OLC) is the flux of one star, sampled as fast as the camera allows (20 ms video fields,
or the exposures of a digital camera) and timed by an independent clock: GPS time written into each frame (SER
trailer, ADV status section) or burned into the video by a time inserter (VTI). Lightcurves.jl produces the light
curve and its time base; the timing of the events (diffraction fits), the inserter and camera corrections and the
geometry are in Occultations.jl.

| Recording | Time from | Functions |
|---|---|---|
| FITS series, SER video | file header / SER trailer (capture PC or GPS camera) | [`read_ser`](@ref), [`ser_seconds`](@ref), [`sequence_photometry`](@ref) |
| analogue video (AVI, …) with VTI | OCR of the overlay, audited time base | [`VideoFile`](@ref), [`vti_learn`](@ref), [`vti_read`](@ref), [`vti_timebase`](@ref), [`video_lightcurve`](@ref) |
| ADV (OccuRec, ADVS, SharpCap, DVTI) | UTC mid-exposure in every frame | [`ADVFile`](@ref), [`read_adv`](@ref), [`adv_times`](@ref), [`video_lightcurve`](@ref) |
| AAV export of integrated analogue video | VTI overlay of the calibration and data frames | [`aav_timebase`](@ref) |
| drift scan (one CCD exposure, drive off or non-sidereal tracking) | shutter open/close or star bumps | [`find_trails`](@ref), [`trail_profile`](@ref), [`drift_rate`](@ref), [`driftscan_timing`](@ref) |

- **Image sequences:** [`SERFile`](@ref) / [`read_ser`](@ref) read SER videos (format v3) with the per-frame UTC
  timestamps of the trailer ([`ser_times`](@ref), [`ser_seconds`](@ref) at 100-ns resolution). [`sequence_photometry`](@ref)
  measures a target and reference stars in every frame with several apertures; the target is placed from the median
  offset of the references, so that it is measured at the right place while it fades (an occultation). Fields that
  jump take approximate shifts from [`match_offset`](@ref). [`relative_flux`](@ref) divides by the reference sum,
  optionally smoothed by a [`running_median`](@ref) (transparency drifts without the references' scintillation noise).
  The result feeds Occultations.jl (`LightCurve`, timing and atmosphere fits).

- **Analogue video with a video time inserter (VTI):** [`VideoFile`](@ref) decodes any recording ffmpeg reads (raw
  AVI, Lagarith, HuffYUV, DV, MKV, …) through an external `ffmpeg` process and delivers 8-bit grey frames
  ([`foreach_frame`](@ref) streams a whole recording in one pass, [`read_frame`](@ref) reads one frame);
  [`video_fields`](@ref) splits interlaced frames into their two fields (20 ms PAL, 16.7 ms NTSC). The inserted times
  are read from the overlay: the digit cells are described once per recording system ([`VTIStamp`](@ref),
  [`VTIFormat`](@ref), [`vti_cells`](@ref)), cut out of every frame ([`vti_extract`](@ref)), and recognised by
  normalised cross-correlation with glyph templates learned from the recording itself ([`vti_learn`](@ref)): the user
  reads two stamps by eye, every other stamp is predicted by interpolation, and the cells whose digit is unambiguous
  despite jitter (in practice the tens of milliseconds and the seconds, which run through all digits) give the
  templates, refined by self-training. No font definition is needed. [`vti_read`](@ref) returns times, digits and a
  quality per stamp. [`vti_timebase`](@ref) audits the stamps and fits the time base: isolated outliers (e.g.
  second-roll-over errors, where the seconds digit lags), dropped and duplicated frames (steps of whole frame periods)
  and a free frame period that absorbs the drift of the camera clock against GPS. [`vti_field_of`](@ref) tells which
  field rows a stamp is drawn into, so the field ↔ stamp assignment is measured rather than assumed. Validated on the
  430P/Scotti recording (TIM-10, 30016 PAL frames): the OCR agrees with an independent dot-matrix OCR on every
  stamp, frame period 40.0014 ms, rms 0.28 ms. The stamps are the *inserted* times: their meaning relative to the
  exposure (inserter convention) and the camera delay are applied with Occultations.jl (`video_time_correction`, from
  the measurements of [Dangl2024](@citet) and the IOTA report form).
  [`video_lightcurve`](@ref) does all of it in one pass over the recording: overlay OCR and time base, field
  splitting, photometry of every field ([`sequence_photometry`](@ref); a single star is tracked by its own centroid,
  which is frozen while the star is too faint to define it, e.g. during an occultation) and normalisation, with a
  per-frame hook for extra diagnostics; [`write_video_lightcurve`](@ref) writes a CSV that Occultations.jl reads.

- **ADV files:** [`ADVFile`](@ref) / [`read_adv`](@ref) read the Astro Digital Video format version 2 (OccuRec,
  ADVS, AAV v2), implemented from the FSTF/ADV 2.1 specification and the reference library ADVCore: the MAIN and
  CALIBRATION streams, all image layouts (8 and 16 bit raw in either byte order, 12-bit packed, 24-bit colour, ROIs),
  QuickLZ (level 1, [`qlz_decompress`](@ref)) and LAGARITH16 ([`lagarith16_decompress`](@ref)) compression, the
  status entries (GPS satellites, almanac and fix status, gain, system time, errors), system and user metadata, and
  an index rebuilt from the frame markers when a recording was interrupted. Every frame carries its UTC
  mid-exposure time (ns since 2010-01-01, [`adv_times`](@ref), [`adv_seconds`](@ref)), so no OCR is needed;
  [`video_lightcurve`](@ref)`(adv; target)` gives the light curve. Validated against files written by ADVCore itself
  (all nine image layouts, both compressions: identical pixels, times and status entries; `test/data/adv/`) and on
  real recordings: SharpCap/QHY174M-GPS and DVTI files (LAGARITH16 and raw; time stamps agree with the burned-in
  start/end times to ≤ 1 ms) and two Tangra AAV exports. Format version 1 is not supported.
- **AAV files and IOTA-VTI:** Tangra's AAV exports of analogue video carry no UTC stamps; their time is in the VTI
  overlay. [`aav_timebase`](@ref) learns the glyphs on the raw calibration frames stored in the file, anchors the time
  base on their stamps, and measures the frame period over the whole recording from the changes of second in the
  integrated data frames, whose hh:mm:ss stay sharp: a change between two blocks is placed between them, a change
  inside a block from the mixing fraction of its blurred digits (how many of its fields still show the old second);
  a weighted least-squares fit of `t = t0 + P·id` follows. The preset `vti_format(:iota_vti_720x576)` describes the
  IOTA-VTI line (each field writes its own stamp, the end of its exposure, alternately into one of two millisecond
  slots; leading zeros are blank, `blank_zeros`). On the 2007 JK43 recording from Sabadell (WAT-910HX ×4, 9375
  blocks, 25 min): P = 39.99999 ± 0.00003 ms from 121 changes of second (rms 5 ms); the times differ from those of
  Tangra (user-entered timestamps, delay correction applied) by a constant −0.100 s on all 9371 frames.


**Drift scans.** With the drive off (or tracking at a non-sidereal rate) every star trails across one CCD exposure,
and the occultation is a gap in the target's trail, timed by the position along the trail [Broughton2014](@cite).
[`find_trails`](@ref) detects the trails (pieces of a trail split by a deep event are merged), [`trail_profile`](@ref)
samples a profile along the fitted trail line with local sky (no image rotation needed), and [`drift_rate`](@ref)
gives the rate from the half-maximum lengths of the complete trails — the trail ends are the star positions at the
start and the end of the exposure — and optionally a distortion map along the drift direction. [`driftscan_timing`](@ref)
follows J. Broughton's Scanalyzer: the profile is smoothed (Gaussian, 0–2 passes), the trail ends or the star bumps
(short tracking periods near both ends, for cameras without an audible shutter) and the disappearance and
reappearance are measured at the 50 % level between local low and high levels by sub-pixel interpolation; times are
proportional along the trail between the two reference features (linear, from the distortion map, or from
astrometric positions along the trail), and the errors come from simulated drops of the measured depth and edge width
in the unocculted part of the trail plus the reference-time accuracy. On synthetic images the measured times scatter
as predicted (0.06 s rms at 8 px/s, PSF σ 1.3 px); on the 2022-02-08 drift scan of 28P/Neujmin by L. Buzzi and
A. Aletti the drift rate (6.379 ± 0.006 px/s, 32 trails) and the times agree with the earlier diffraction fit within
their errors. [`driftscan_lightcurve`](@ref) hands the profile to a diffraction fit (Occultations.jl) with the PSF as an
equivalent box integration. Scanalyzer's CSV/TXT files and its result exports are read and written ([`read_scanalyzer`](@ref),
[`read_scanalyzer_export`](@ref), [`write_scanalyzer`](@ref)); the default filter is Scanalyzer's own (the 5-point
kernel 0.07, 0.24, 0.38, 0.24, 0.07, fitted to its exported profiles). On the five example profiles that come with
Scanalyzer (Lutetia 2003, Tamara, Lydia and Bilkis 2005, Vesta 2006; measured in Scanalyzer 2026-12-06, filter on and
off) the automatic measurement agrees with Scanalyzer's to ≤ 0.11 px for the trail ends, disappearances and
reappearances and to ≤ 0.03 s in time, except the shallow (18 %) Vesta event (0.17–0.27 px, ≤ 0.07 s); the error
estimates agree (0.03–0.07 s) except for Vesta, where the simulated drops give 0.3 s against Scanalyzer's 0.08 s.