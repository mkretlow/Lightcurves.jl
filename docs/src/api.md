# API

```@docs
Lightcurves
```

```@index
```

## Period search

```@docs
frequency_grid
gls
falc
falc_fit
spectral_window
permutation_fap
```

## Folded light curves

```@docs
fold
fourier_fit
split_halves
```

## Phase curves

```@docs
reduced_magnitude
fit_phase_curve
ps1_to_V
```

### Phase functions and the opposition surge

```@docs
PhaseFunction
LinearPhase
ExpLinearPhase
ShevchenkoPhase
HGPhase
phase_function
fit_phase_model
PhaseFit
rotation_sigma
apparitions
photometry_groups
phasemodelplot
```

## Physical quantities

```@docs
geometric_albedo
diameter
ellipsoid_amplitude
```

## Period fit and light-curve model

```@docs
PeriodFit
fit_period
lightcurve_fit
fourier_series
fourier_order_scan
phase_ephemeris
residuals
```

## File formats and corrections

```@docs
ALCDEFBlock
read_alcdef
write_alcdef
alcdef_table
read_cdr
light_time_correct
MPC_BAND_TO_V
mpc_to_V
```

## Data access

```@docs
fetch_mpc_observations
fetch_mpc_photometry
fetch_horizons_geometry
parse_horizons_geometry
observing_geometry
fetch_sbdb
fetch_alcdef
alcdef_sessions
lcdb_entry
fetch_lcdb_member
read_lcdb_summary
lcdb_lookup
cachedir
datadir
fetch_lcdb_archive
fetch_alcdef_archive
alcdef_archive_objects
read_alcdef_archive
```

## CCD images and aperture photometry

```@docs
readfits
robust_stats
masterframe
calibrate
findstars
centroid
aperture
instrumental_magnitude
fwhm_estimate
match_offset
platematch
```

## PSF photometry

```@docs
PSFModel
trailed
fit_psf
psf_photometry
enclosed_fraction
curve_of_growth
add_psf!
```

## Star catalogues

```@docs
StarCatalog
fetch_catalog
propagate
standard_magnitude
VIZIER_MIRRORS
GAIA_TAP_SERVICES
DZA_GAIA_URL
```

## Drift scans (trailed images)

```@docs
find_trails
trail_profile
drift_rate
driftscan_timing
DriftScanTiming
driftscan_lightcurve
read_scanalyzer
read_scanalyzer_export
write_scanalyzer
```

## Image sequences (occultations, SER videos)

```@docs
SERFile
read_ser
ser_times
ser_seconds
sequence_photometry
running_median
relative_flux
```

## Analogue video and video time inserters (VTI)

```@docs
VideoFile
foreach_frame
read_frame
video_fields
VTIStamp
VTIFormat
vti_format
vti_cells
VTIOverlay
vti_extract
vti_extract!
vti_ascii
VTITemplates
vti_learn
vti_read
parse_vti_time
vti_field_of
vti_timebase
vti_field_times
video_lightcurve
write_video_lightcurve
```

## ADV files (Astro Digital Video, OccuRec/ADVS)

```@docs
ADVFile
ADVLayout
read_adv
adv_times
adv_seconds
qlz_decompress
lagarith16_decompress
aav_timebase
```

## Plot recipes (Plots.jl)

`plot(fit::PeriodFit; cycles=1, errorbars=true, residuals=false)` draws the phased light curve in the style of the Minor
Planet Bulletin; `plot(blocks::Vector{ALCDEFBlock}; reltime=true)` the raw ALCDEF sessions.

```@docs
periodogramplot
periodogramplot!
phasecurveplot
phasecurveplot!
phasemodelplot!
splithalvesplot
splithalvesplot!
windowplot
windowplot!
```

## Statistics

```@docs
chi2_cdf
```
