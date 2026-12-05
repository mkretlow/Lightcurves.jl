# From a VTI-timed analogue video to a field-resolution light curve in one pass: frames are streamed once, the overlay
# is cut out, the fields are measured (sequence_photometry), and the time base is fitted to the OCR'd stamps.
#
# Taken over from the 430P/Scotti workspace (Occultations/Workspace/430P Scotti/Claude/scripts/01–05; user, 2026-12-05).

"""
    video_lightcurve(video, format; labels=nothing, templates=nothing, target, refs=(), frames=1:video.nframes,
                     first=:top, fields=true, radii=(3, 4, 5, 6), rin=10, rout=16, cr=4, gain=1, track=:auto,
                     aperture=length(radii), window=251, tol=0.004, onframe=nothing, method=:aperture,
                     psf=:first, psfr=nothing, neighbours=(), verbose=false) -> NamedTuple

Light curve of a star in an analogue video timed by a video time inserter, in one pass over the recording
([`foreach_frame`](@ref)):

1. Every frame's overlay cells are cut out ([`vti_extract!`](@ref)); the glyphs are learned from `labels` (two or more
   stamps read by eye, see [`vti_learn`](@ref)) unless `templates` from an earlier run are given; every stamp is read
   ([`vti_read`](@ref)) and the time base fitted to stamp 1 ([`vti_timebase`](@ref)).
2. With `fields = true` each frame is split into its two fields ([`video_fields`](@ref), `first` = the rows exposed
   first) and each field is measured, giving one point per field (20 ms PAL, 16.7 ms NTSC); with `fields = false`
   the whole frame is measured. Photometry: [`sequence_photometry`](@ref) with the target and reference positions
   `target`, `refs` in the coordinates of the measured images (a field has half the rows of a frame). `track = :auto`
   centroids the target itself when there are no references (`:self`), else places it from the references (`:refs`,
   right for an occultation by a faint body). `method = :psf` (with `psf`, `psfr`, `neighbours`) measures by PSF
   fits instead of apertures, see [`sequence_photometry`](@ref); `aperture` is then ignored.
3. The flux of `radii[aperture]` is normalised by the reference stars ([`relative_flux`](@ref), reference sum smoothed
   over `window` points) or, without references, by a running median of the target itself over `window` points
   (e.g. 251 fields = 5 s PAL: removes transparency drifts, keeps events shorter than ~1 s).

`onframe(k, img)` is called for every frame (grey `img[x, y]`, reused buffer) for extra per-frame work in the same
pass, e.g. diagnostics.

Returns `(frame, field, t, flux, σ, raw, sky, x, y, flag, timebase, stamps, templates, overlay, photometry)`, one row
per measured image: `t` [s of day] the *inserted* time of the field (stamp time base; for the second field half a
frame period later), `flux` normalised, `σ` its robust scatter, `raw` the target flux of the chosen aperture, `flag`
the time-base flag of the frame (`:ok`, `:second`, `:dropped`, …). The inserted times still need the inserter
convention and the camera delay (Occultations.jl `video_time_correction`). Write it with
[`write_video_lightcurve`](@ref).
"""
function video_lightcurve(v::VideoFile, fmt::VTIFormat; labels=nothing, templates=nothing, target, refs=(),
                          frames::AbstractUnitRange{<:Integer}=1:v.nframes, first::Symbol=:top, fields::Bool=true,
                          radii=(3.0, 4.0, 5.0, 6.0), rin=10.0, rout=16.0, cr=4, gain=1.0, track::Symbol=:auto,
                          aperture::Integer=length(radii), window::Integer=251, tol::Real=0.004, onframe=nothing,
                          method::Symbol=:aperture, psf=:first, psfr=nothing, neighbours=(), verbose::Bool=false)
    method === :psf && (aperture = 1)
    labels === nothing && templates === nothing && throw(ArgumentError("give `labels` (stamps read by eye) or `templates`"))
    1 <= aperture <= length(radii) || throw(ArgumentError("aperture must index radii"))
    s1 = fmt.stamps[1]
    if fields && s1.rows in (:top, :bottom)
        f1 = s1.field == 1 ? s1.rows : (s1.rows === :top ? :bottom : :top)
        f1 === first || @warn "video_lightcurve: stamp 1 is drawn into the $(s1.rows) rows as field $(s1.field), but first=:$first"
    end
    tr = track === :auto ? (isempty(refs) ? :self : :refs) : track
    N = length(frames); nper = fields ? 2 : 1
    ov = VTIOverlay(fmt, N)
    f0 = Base.first(frames)
    ch = Channel{Matrix{Float64}}(8)
    producer = Threads.@spawn try
        foreach_frame(v; frames=frames) do k, img
            vti_extract!(ov, k - f0 + 1, k, img)
            onframe === nothing || onframe(k, img)
            if fields
                a, b = video_fields(img; first=first)
                put!(ch, Float64.(a)); put!(ch, Float64.(b))
            else
                put!(ch, Float64.(img))
            end
        end
    finally
        close(ch)
    end
    getimg(_) = take!(ch)
    ph = sequence_photometry(getimg, nper * N, target, collect(refs); radii=radii, rin=rin, rout=rout, cr=cr, gain=gain,
                             track=tr, method=method, psf=psf, psfr=psfr, neighbours=neighbours, verbose=verbose)
    wait(producer)
    # time base
    tp = templates === nothing ? vti_learn(ov, labels) : templates
    st = vti_read(ov, tp)
    tb = vti_timebase(st.t[:, 1]; frames=st.frames, tol=tol)
    t1, t2 = vti_field_times(tb; stamp_field=s1.field)
    fr = repeat(collect(frames); inner=nper)
    fld = fields ? repeat([1, 2], N) : ones(Int, N)
    t = fields ? vec(permutedims(hcat(t1, t2))) : copy(t1)
    raw = ph.flux[:, aperture]
    if isempty(refs)
        flux = raw ./ running_median(raw, window)
        b = filter(isfinite, flux)
        σ = 1.4826 * median(abs.(b .- median(b)))
    else
        flux, σ = relative_flux(ph, aperture; smooth=window)
    end
    return (frame=fr, field=fld, t=t, flux=flux, σ=σ, raw=raw, sky=ph.sky, x=ph.pos[:, 1], y=ph.pos[:, 2],
            flag=repeat(tb.flag; inner=nper), timebase=tb, stamps=st, templates=tp, overlay=ov, photometry=ph)
end

"""
    write_video_lightcurve(path, lc; date=nothing)

Write a [`video_lightcurve`](@ref) result as CSV: `frame, field, t_sod, utc, flux, raw, sky, x, y, flag`, with
`utc` the inserted time as ISO 8601 (`date` = the UTC date of the first frame, e.g. `Date(2022, 4, 27)`; times past
midnight roll into the next day; without `date` the column holds `hh:mm:ss.ssss`). Occultations.jl reads it with
`read_lightcurve(path; cols=(4, 5), timescale=:iso, delim=',')`.
"""
function write_video_lightcurve(path::AbstractString, lc; date=nothing)
    open(path, "w") do io
        println(io, "# light curve from Lightcurves.video_lightcurve: inserted (VTI) times, no camera/inserter correction")
        @printf(io, "# normalised-flux scatter %.4f; time base: period %.7f s, rms %.2f ms, %d events\n", lc.σ,
                lc.timebase.period, 1e3 * lc.timebase.rms, length(lc.timebase.events))
        println(io, "frame,field,t_sod,utc,flux,raw,sky,x,y,flag")
        for i in eachindex(lc.t)
            t = lc.t[i]
            utc = if date === nothing
                @sprintf("%02d:%02d:%07.4f", Int(fld(t, 3600)) % 24, Int(fld(t, 60)) % 60, mod(t, 60))
            else
                d = DateTime(date) + Millisecond(round(Int, 1000t))
                Dates.format(d, "yyyy-mm-ddTHH:MM:SS.sss")
            end
            @printf(io, "%d,%d,%.4f,%s,%.5f,%.2f,%.2f,%.3f,%.3f,%s\n", lc.frame[i], lc.field[i], t, utc, lc.flux[i],
                    lc.raw[i], lc.sky[i], lc.x[i], lc.y[i], lc.flag[i])
        end
    end
    return path
end
