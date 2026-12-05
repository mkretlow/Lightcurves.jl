# Image sequences: SER video files and differential photometry of a frame series (e.g. stellar occultations).
#
# Taken over from the Pluto occultation workspace (Occultations/Workspace/Pluto/Claude/julia/occphot.jl; user, 2026-11-23).

# ---------------------------------------------------------------------------------------------
# SER video files (format v3, https://free-astro.org/index.php/SER)
# ---------------------------------------------------------------------------------------------

const _SER_HEADER = 178
const _SER_EPOCH = DateTime(1, 1, 1)

"""
    SERFile(path) -> SERFile

Header of a SER video file (format v3, as written by SharpCap, FireCapture, …): image size `nx × ny`, `depth` (bits
per pixel), `nframes`, `colour` id (0 = mono, ≥ 100 = RGB/BGR), `observer`, `instrument`, `telescope`, the start date
from the header (`date_utc`, `nothing` if not set) and the per-frame UTC timestamps of the trailer (`ticks`: 100-ns
ticks since 0001-01-01; empty if the file has no trailer). Read frames with [`read_ser`](@ref), times with
[`ser_times`](@ref) / [`ser_seconds`](@ref).

The trailer timestamps are those of the capture software (with GPS cameras such as the QHY174M-GPS, SharpCap writes
the GPS time of the start of the exposure). Files cut out of a longer recording often lack the trailer.
"""
struct SERFile
    path::String
    nx::Int
    ny::Int
    depth::Int
    nframes::Int
    colour::Int
    observer::String
    instrument::String
    telescope::String
    date_utc::Union{Nothing,DateTime}
    ticks::Vector{Int64}
end

_ser_string(b) = strip(String(filter(!iszero, b)))

function SERFile(path::AbstractString)
    open(path) do io
        filesize(path) >= _SER_HEADER || error("$path: too short for a SER file")
        id = String(read(io, 14))
        startswith(id, "LUCAM-RECORDER") || error("$path: not a SER file (file id \"$id\")")
        _luid = read(io, Int32); colour = Int(read(io, Int32)); _le = read(io, Int32)
        nx = Int(read(io, Int32)); ny = Int(read(io, Int32)); depth = Int(read(io, Int32)); nf = Int(read(io, Int32))
        obs = _ser_string(read(io, 40)); ins = _ser_string(read(io, 40)); tel = _ser_string(read(io, 40))
        _date = read(io, Int64); dutc = read(io, Int64)
        date_utc = dutc > 0 ? _SER_EPOCH + Millisecond(dutc ÷ 10_000) : nothing
        trailer = _SER_HEADER + Int64(nf) * _ser_framesize(nx, ny, depth, colour)
        ticks = Int64[]
        if filesize(path) >= trailer + 8nf
            seek(io, trailer)
            ticks = [read(io, Int64) for _ in 1:nf]
        end
        return SERFile(String(path), nx, ny, depth, nf, colour, obs, ins, tel, date_utc, ticks)
    end
end

_ser_framesize(nx, ny, depth, colour) = nx * ny * (depth > 8 ? 2 : 1) * (colour >= 100 ? 3 : 1)

Base.show(io::IO, s::SERFile) =
    print(io, "SERFile(\"", basename(s.path), "\", ", s.nx, "×", s.ny, ", ", s.depth, " bit, ", s.nframes, " frames, ",
          isempty(s.ticks) ? "no timestamps" : "timestamps $(ser_times(s)[1]) … $(ser_times(s)[end])", ")")

"""
    read_ser(ser::SERFile, k; swap=false) -> Matrix{Float64}

Frame `k` (1-based) as `img[x, y]` (`x` along the rows, `y` = row number from the top, as stored). 16-bit data are
read little-endian, which is what the common capture programs write whatever the header's endianness flag says;
`swap=true` swaps the bytes. Colour frames are returned as the sum of the three planes.
"""
function read_ser(s::SERFile, k::Integer; swap::Bool=false)
    1 <= k <= s.nframes || throw(BoundsError(s, k))
    np = s.colour >= 100 ? 3 : 1
    n = s.nx * s.ny * np
    open(s.path) do io
        seek(io, _SER_HEADER + Int64(k - 1) * _ser_framesize(s.nx, s.ny, s.depth, s.colour))
        a = s.depth > 8 ? Vector{UInt16}(undef, n) : Vector{UInt8}(undef, n)
        read!(io, a)
        s.depth > 8 && (swap ? (a .= bswap.(a)) : (a .= ltoh.(a)))
        v = Float64.(a)
        np == 1 && return reshape(v, s.nx, s.ny)
        return dropdims(sum(reshape(v, np, s.nx, s.ny); dims=1); dims=1)
    end
end
read_ser(path::AbstractString, k::Integer; kw...) = read_ser(SERFile(path), k; kw...)

"""
    ser_times(ser) -> Vector{DateTime}

Trailer timestamps (UTC) of the frames, truncated to milliseconds (`DateTime` resolution); empty without a trailer.
Use [`ser_seconds`](@ref) for the full 100-ns resolution.
"""
ser_times(s::SERFile) = [_SER_EPOCH + Millisecond(t ÷ 10_000) for t in s.ticks]

"""
    ser_seconds(ser, t0::DateTime) -> Vector{Float64}

Trailer timestamps in seconds after `t0`, at the full 100-ns resolution of the file.
"""
ser_seconds(s::SERFile, t0::DateTime) = (s.ticks .- Dates.value(t0 - _SER_EPOCH) * 10_000) ./ 1e7

# ---------------------------------------------------------------------------------------------
# Differential photometry of an image sequence
# ---------------------------------------------------------------------------------------------

"""
    sequence_photometry(getframe, n, target, refs; radii=(3, 4, 5, 6), rin=10, rout=16, cr=4, gain=1,
                        track=:refs, frames=1:n, guess=nothing, minflux=0.5, method=:aperture, psf=:first,
                        psfr=nothing, neighbours=(), verbose=false) -> NamedTuple

Aperture photometry of a target and reference stars in a series of frames, e.g. a stellar occultation recorded as
FITS files or as a SER video. `getframe(k)` returns the (calibrated) image `img[x, y]` of frame `k`; `target` and
`refs` are `(x, y)` positions on the first frame of `frames`.

In every frame the reference stars are centroided ([`centroid`](@ref), radius `cr`, from their previous positions) and
the target is placed at its first-frame position plus the median shift of the references (`track = :refs`, the default:
the target may fade or disappear, as in an occultation), or centroided itself (`track = :self`, for a moving object
well separated from other sources; without reference stars the search starts from its last measured position, so a
single star can be followed through a drift and through an occultation). With `track = :self` a new centroid is
accepted only while the target's flux (first radius) is at least `minflux` times the median of its last 25 accepted
fluxes; otherwise (occultation, cloud) the aperture stays at the last good position instead of following the noise. For fields that jump between frames (drives, guiding corrections) pass `guess`,
an `N × 2` matrix of approximate shifts of each frame relative to the first, e.g. from [`match_offset`](@ref); the
reference centroids then start at `refs .+ guess[k, :]`. Aperture photometry ([`aperture`](@ref)) with every radius
in `radii` and the sky annulus `rin … rout`.

With `method = :psf` the fluxes come from PSF fits ([`psf_photometry`](@ref), positions fixed, fitting radius
`psfr`, default `max(3, 2·FWHM)`) instead of apertures: `psf = :first` fits a [`PSFModel`](@ref) to the reference
stars (or to the target if there are none) on the first frame ([`fit_psf`](@ref)); `psf = :frame` refits its FWHM
on every frame (seeing changes); or pass a `PSFModel`. `neighbours` are `(x, y)` first-frame positions of stars
blended with the target; they move with the references and are fitted simultaneously, so their light does not
dilute the target's (e.g. an occultation of a close pair, or an asteroid passing a star). The result then has a
single "radius" column (`radii = [psfr]`) and the field `psf` (the last model used).

Returns `(flux, σflux, rflux, rσ, sky, pos, rpos, radii)`: `flux[k, i]` of the target with radius `radii[i]`,
`rflux[k, i, j]` of reference `j`, the target's sky level, positions `pos[k, :]` and `rpos[k, :, j]`. Combine them
with [`relative_flux`](@ref).
"""
function sequence_photometry(getframe, n::Integer, target, refs; radii=(3.0, 4.0, 5.0, 6.0), rin=10.0, rout=16.0,
                             cr=4, gain=1.0, track::Symbol=:refs, frames=1:n, guess=nothing, minflux=0.5,
                             method::Symbol=:aperture, psf=:first, psfr=nothing, neighbours=(), verbose::Bool=false)
    track in (:refs, :self) || throw(ArgumentError("track must be :refs or :self"))
    method in (:aperture, :psf) || throw(ArgumentError("method must be :aperture or :psf"))
    usepsf = method === :psf
    usepsf && !(psf isa PSFModel || psf in (:first, :frame)) && throw(ArgumentError("psf must be a PSFModel, :first or :frame"))
    nbs = [(Float64(p[1]), Float64(p[2])) for p in neighbours]
    curpsf = psf isa PSFModel ? psf : nothing
    psfradius = NaN
    nr, nref, N = usepsf ? 1 : length(radii), length(refs), length(frames)
    guess === nothing || size(guess, 1) == N || throw(DimensionMismatch("guess must have one row per frame"))
    flux = fill(NaN, N, nr); σf = fill(NaN, N, nr); sky = fill(NaN, N)
    rflux = fill(NaN, N, nr, nref); rσ = fill(NaN, N, nr, nref)
    pos = fill(NaN, N, 2); rpos = fill(NaN, N, 2, nref)
    cur = [Float64[r[1], r[2]] for r in refs]
    ref0 = nothing
    lastpos = nothing
    recent = Float64[]
    for (ii, k) in enumerate(frames)
        img = getframe(k)
        shifts = Tuple{Float64,Float64}[]
        for j in 1:nref
            sx, sy = guess === nothing ? (cur[j][1], cur[j][2]) : (refs[j][1] + guess[ii, 1], refs[j][2] + guess[ii, 2])
            c = centroid(img, sx, sy; r=cr, maxshift=3cr)
            if c.status === :ok
                ref0 === nothing || push!(shifts, (c.x - ref0[j][1], c.y - ref0[j][2]))
                cur[j] = [c.x, c.y]
            elseif guess !== nothing
                cur[j] = [sx, sy]
            end
            rpos[ii, :, j] .= cur[j]
        end
        ref0 === nothing && (ref0 = [copy(c) for c in cur])
        g = guess === nothing ? (0.0, 0.0) : (guess[ii, 1], guess[ii, 2])
        dx = isempty(shifts) ? g[1] : median(first.(shifts))
        dy = isempty(shifts) ? g[2] : median(last.(shifts))
        tx, ty = target[1] + dx, target[2] + dy
        if track === :self
            # without references, start from the target's last measured position (it may drift over a long run)
            nref == 0 && lastpos !== nothing && ((tx, ty) = lastpos)
            c = centroid(img, tx, ty; r=cr, maxshift=cr)
            if c.status === :ok
                # accept the new position only while the target is bright enough to define it: a vanished
                # (occulted) star leaves noise, whose centroid wanders; then the aperture stays where it was
                fc = aperture(img, c.x, c.y; r=radii[1], rin=rin, rout=rout, gain=gain).flux
                if isfinite(fc) && (isempty(recent) || fc >= minflux * median(recent))
                    (tx, ty) = (c.x, c.y); lastpos = (c.x, c.y)
                    push!(recent, fc); length(recent) > 25 && popfirst!(recent)
                end
            end
        end
        pos[ii, :] .= (tx, ty)
        if usepsf
            if curpsf === nothing || psf === :frame
                fstars = nref > 0 ? [(c[1], c[2]) for c in cur] : [(tx, ty)]
                curpsf = if curpsf === nothing
                    fit_psf(img, fstars; gain=gain, isolation=0, rin=rin, rout=rout).psf
                else
                    _refit_fwhm(img, curpsf, fstars; gain=gain, rin=rin, rout=rout)
                end
            end
            R = psfr === nothing ? max(3.0, 2curpsf.fwhm) + curpsf.trail / 2 : Float64(psfr)
            ii == 1 && (psfradius = R)
            a = psf_photometry(img, tx, ty, curpsf; r=R, rin=rin, rout=rout, gain=gain, fit_position=false,
                               neighbours=[(p[1] + dx, p[2] + dy) for p in nbs])
            flux[ii, 1] = a.flux; σf[ii, 1] = a.σflux; sky[ii] = a.sky
            for j in 1:nref
                b = psf_photometry(img, cur[j][1], cur[j][2], curpsf; r=R, rin=rin, rout=rout, gain=gain,
                                   fit_position=false)
                rflux[ii, 1, j] = b.flux; rσ[ii, 1, j] = b.σflux
            end
            verbose && ii % 200 == 0 && @printf("  frame %d/%d  shift (%.1f, %.1f)\n", ii, N, dx, dy)
            continue
        end
        for (ir, r) in enumerate(radii)
            a = aperture(img, tx, ty; r=r, rin=rin, rout=rout, gain=gain)
            flux[ii, ir] = a.flux; σf[ii, ir] = a.σflux
            ir == 1 && (sky[ii] = a.sky)
            for j in 1:nref
                b = aperture(img, cur[j][1], cur[j][2]; r=r, rin=rin, rout=rout, gain=gain)
                rflux[ii, ir, j] = b.flux; rσ[ii, ir, j] = b.σflux
            end
        end
        verbose && ii % 200 == 0 && @printf("  frame %d/%d  shift (%.1f, %.1f)\n", ii, N, dx, dy)
    end
    usepsf && return (flux=flux, σflux=σf, rflux=rflux, rσ=rσ, sky=sky, pos=pos, rpos=rpos, radii=[psfradius],
                      psf=curpsf)
    return (flux=flux, σflux=σf, rflux=rflux, rσ=rσ, sky=sky, pos=pos, rpos=rpos, radii=collect(Float64, radii))
end

"""
    running_median(v, w) -> Vector{Float64}

Running median of `v` over `w` points (centred; shorter windows at the ends), ignoring non-finite values.
"""
function running_median(v::AbstractVector, w::Integer)
    w >= 1 || throw(ArgumentError("window must be ≥ 1"))
    h = w ÷ 2; n = length(v)
    out = Vector{Float64}(undef, n)
    for i in 1:n
        s = filter(isfinite, v[max(1, i - h):min(n, i + h)])
        out[i] = isempty(s) ? NaN : median(s)
    end
    return out
end

"""
    relative_flux(ph, i=1; refs=all, smooth=0, baseline=trues) -> (flux, σ)

Differential light curve from [`sequence_photometry`](@ref): target flux with aperture `radii[i]` divided by the sum
of the reference fluxes `refs`, normalised to a median of 1 on the frames selected by `baseline` (a Bool vector, e.g.
outside an occultation). With `smooth > 0` the reference sum is a [`running_median`](@ref) over `smooth` frames: it
corrects transparency drifts without adding the references' noise (scintillation of faint references). `σ` is the
robust scatter (1.4826·MAD) of the normalised flux on the baseline.
"""
function relative_flux(ph, i::Integer=1; refs=1:size(ph.rflux, 3), smooth::Integer=0, baseline=trues(size(ph.flux, 1)))
    rs = vec(sum(ph.rflux[:, i, refs]; dims=2))
    smooth > 0 && (rs = running_median(rs, smooth))
    rel = ph.flux[:, i] ./ rs
    b = filter(isfinite, rel[baseline])
    isempty(b) && throw(ArgumentError("no finite baseline points"))
    rel ./= median(b)
    b = filter(isfinite, rel[baseline])
    return rel, 1.4826 * median(abs.(b .- median(b)))
end
