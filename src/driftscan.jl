# Drift-scan timing of occultations: a single CCD exposure with the telescope drive off, so that every star leaves a
# trail at the sidereal rate; the occultation is a gap in the target's trail, timed from the trail ends (shutter open /
# close) or from "star bumps" (short tracking periods near both ends). Method and conventions after J. Broughton's
# Scanalyzer (drift-scan timing page, asteroidoccultation.com; user's reference program, 2026-12-06): 50 % crossings
# with sub-pixel interpolation of the (smoothed) profile along the trail, distortion correction by positions along the
# trail, timing errors from simulated drops. Started from the 28P/Neujmin 2022-02-08 analysis (Occultations workspace).

# ---------------------------------------------------------------------------------------------
# Image layer: trails, profiles along a trail, drift rate and distortion
# ---------------------------------------------------------------------------------------------

function _bilinear(img, x, y)
    nx, ny = size(img)
    (1 <= x <= nx && 1 <= y <= ny) || return NaN
    i = min(floor(Int, x), nx - 1); j = min(floor(Int, y), ny - 1)
    fx = x - i; fy = y - j
    return (1 - fx) * (1 - fy) * img[i, j] + fx * (1 - fy) * img[i+1, j] + (1 - fx) * fy * img[i, j+1] + fx * fy * img[i+1, j+1]
end

function _trail_stats(img, bg, xs, ys)
    w = [max(img[x, y] - bg, 0.0) for (x, y) in zip(xs, ys)]
    sw = sum(w); sw > 0 || (w .= 1.0; sw = length(w))
    xc = sum(w .* xs) / sw; yc = sum(w .* ys) / sw
    mxx = sum(w .* (xs .- xc) .^ 2) / sw; myy = sum(w .* (ys .- yc) .^ 2) / sw
    mxy = sum(w .* (xs .- xc) .* (ys .- yc)) / sw
    θ = 0.5atan(2mxy, mxx - myy)
    θ > π / 2 && (θ -= π); θ <= -π / 2 && (θ += π)
    c, s = cos(θ), sin(θ)
    sproj = (xs .- xc) .* c .+ (ys .- yc) .* s
    s1, s2 = extrema(sproj)
    return (x0=xc, y0=yc, angle=rad2deg(θ), s1=s1, s2=s2, length=s2 - s1, flux=sw, npix=length(xs),
            xa=xc + s1 * c, ya=yc + s1 * s, xb=xc + s2 * c, yb=yc + s2 * s)
end

"""
    find_trails(img; nsigma=3.0, minlength=30, maxgap=60, border=3) -> Vector{NamedTuple}

Star trails on a drift-scan image `img[x, y]`: pixels of the 3×3-smoothed image above the robust background
([`robust_stats`](@ref)) by `nsigma` σ of the smoothed image, grouped into 8-connected components; components at least
`minlength` px long are kept. Collinear pieces (same angle within 2°, ≤ 2 px apart across the trail, ≤ `maxgap` px
apart along it) are merged, so that a trail interrupted by a deep occultation stays one trail.

Each trail: `(x0, y0)` intensity-weighted centre, `angle` [deg] of its axis in (−90°, 90°] (second moments), `s1`,
`s2` its extent along the axis relative to the centre, `length`, end points `(xa, ya)` (at `s1`, the left end for a
near-horizontal trail) and `(xb, yb)`, `flux` (sum above background), `npix`, `edge` (touches the image border within
`border` px, i.e. probably incomplete). Sorted by flux, brightest first. Measure the profile with
[`trail_profile`](@ref). Trails are bright on a dark sky: invert a negative image first (`maximum(img) .- img`).
"""
function find_trails(img::AbstractMatrix; nsigma=3.0, minlength=30, maxgap=60, border=3)
    nx, ny = size(img)
    bg, σ = robust_stats(img)
    sm = fill(bg, nx, ny)
    for j in 2:ny-1, i in 2:nx-1
        sm[i, j] = sum(@view img[i-1:i+1, j-1:j+1]) / 9
    end
    thr = bg + nsigma * σ / 3
    lab = zeros(Int32, nx, ny)
    comps = Tuple{Vector{Int},Vector{Int}}[]
    for j in 1:ny, i in 1:nx
        (sm[i, j] > thr && lab[i, j] == 0) || continue
        id = Int32(length(comps) + 1); xs = Int[]; ys = Int[]
        stack = [(i, j)]; lab[i, j] = id
        while !isempty(stack)
            p = pop!(stack); push!(xs, p[1]); push!(ys, p[2])
            for dj in -1:1, di in -1:1
                q = (p[1] + di, p[2] + dj)
                (1 <= q[1] <= nx && 1 <= q[2] <= ny && lab[q...] == 0 && sm[q...] > thr) || continue
                lab[q...] = id; push!(stack, q)
            end
        end
        push!(comps, (xs, ys))
    end
    stats = [_trail_stats(img, bg, c...) for c in comps]
    keep = [st.length >= minlength / 3 for st in stats]          # pieces of interrupted trails are short
    comps = comps[keep]; stats = stats[keep]
    # merge collinear pieces
    merged = true
    while merged
        merged = false
        for a in eachindex(stats), b in a+1:length(stats)
            sa, sb = stats[a], stats[b]
            abs(mod(sa.angle - sb.angle + 90, 180) - 90) < 2 || continue
            c, s = cosd(sa.angle), sind(sa.angle)
            perp = abs(-(sb.x0 - sa.x0) * s + (sb.y0 - sa.y0) * c)
            along = (sb.x0 - sa.x0) * c + (sb.y0 - sa.y0) * s
            gap = abs(along) - (sa.length + sb.length) / 2
            (perp <= 2 && gap <= maxgap) || continue
            comps[a] = (vcat(comps[a][1], comps[b][1]), vcat(comps[a][2], comps[b][2]))
            stats[a] = _trail_stats(img, bg, comps[a]...)
            deleteat!(comps, b); deleteat!(stats, b)
            merged = true
            break
        end
    end
    out = NamedTuple[]
    for (st, (xs, ys)) in zip(stats, comps)
        st.length >= minlength || continue
        edge = minimum(xs) <= border || minimum(ys) <= border || maximum(xs) > nx - border || maximum(ys) > ny - border
        push!(out, merge(st, (edge=edge,)))
    end
    sort!(out; by=t -> -t.flux)
    return out
end

"""
    trail_profile(img, trail; extend=20, kw...) -> NamedTuple
    trail_profile(img, x0, y0, angle, s; halfwidth=4, gap=3, skywidth=6) -> NamedTuple

Profile along a trail: at each position `s` [px] along the line through `(x0, y0)` with direction `angle` [deg]
(a trail from [`find_trails`](@ref): `s` from `s1 - extend` to `s2 + extend` in steps of 1 px), the image is sampled
by bilinear interpolation across the trail at offsets `-halfwidth … halfwidth`, and the local sky is the median of
the samples at `halfwidth + gap … halfwidth + gap + skywidth - 1` on both sides. Sampling along the fitted line
replaces levelling the trail by rotating the image.

Returns `(s, x, y, flux, mean, sky)`: `flux` the sky-subtracted sum across the trail, `mean` the mean of the
`2·halfwidth + 1` samples without sky subtraction (the "horizontal box, mean" profile of MaxIm DL that Scanalyzer
reads, see [`write_scanalyzer`](@ref)), positions `x`, `y` of the samples on the line. Time runs towards
increasing `s` if the stars drift that way (for a near-horizontal trail `s` increases with `x`).
"""
function trail_profile(img::AbstractMatrix, x0, y0, angle, s; halfwidth::Integer=4, gap::Integer=3,
                       skywidth::Integer=6)
    c, sn = cosd(angle), sind(angle)
    n = length(s)
    flux = fill(NaN, n); mn = fill(NaN, n); sky = fill(NaN, n)
    xs = x0 .+ s .* c; ys = y0 .+ s .* sn
    offs_sky = vcat(-(halfwidth+gap+skywidth-1):-(halfwidth+gap), (halfwidth+gap):(halfwidth+gap+skywidth-1))
    for (k, sk) in enumerate(s)
        xc, yc = xs[k], ys[k]
        v = [_bilinear(img, xc - w * sn, yc + w * c) for w in -halfwidth:halfwidth]
        sv = filter(isfinite, [_bilinear(img, xc - w * sn, yc + w * c) for w in offs_sky])
        all(isfinite, v) && !isempty(sv) || continue
        sky[k] = median(sv)
        mn[k] = mean(v)
        flux[k] = sum(v) - length(v) * sky[k]
    end
    return (s=collect(Float64, s), x=xs, y=ys, flux=flux, mean=mn, sky=sky)
end
trail_profile(img::AbstractMatrix, tr::NamedTuple; extend::Real=20, kw...) =
    trail_profile(img, tr.x0, tr.y0, tr.angle, floor(tr.s1 - extend):1.0:ceil(tr.s2 + extend); kw...)

# Scanalyzer's "Gaussian filter": the 5-point kernel fitted to the profiles it exports (raw → filtered; identical for
# three example profiles to the rounding of the exported integers, 2026-12-06): ≈ Gaussian σ 1.06 px cut at ±2 px
const _SCANALYZER_KERNEL = [0.07, 0.24, 0.38, 0.24, 0.07]

_kernel(kernel, sigma) = kernel === :scanalyzer ? _SCANALYZER_KERNEL :
    kernel === :gauss ? (h = ceil(Int, 3sigma); k = [exp(-0.5 * (i / sigma)^2) for i in -h:h]; k ./ sum(k)) :
    (k = collect(Float64, kernel); isodd(length(k)) || throw(ArgumentError("kernel needs an odd length")); k ./ sum(k))
_kernel_var(k) = (h = length(k) ÷ 2; sum(k[i+h+1] * i^2 for i in -h:h))

# smoothing: `passes` convolutions with the kernel (Gaussian of σ = `sigma` px truncated at 3σ by default), edges by
# reflection
_smooth(y::AbstractVector, passes::Integer, sigma::Real) = _smooth(y, passes, _kernel(:gauss, sigma))
function _smooth(y::AbstractVector, passes::Integer, k::AbstractVector)
    passes <= 0 && return collect(Float64, y)
    h = length(k) ÷ 2
    n = length(y); z = collect(Float64, y)
    for _ in 1:passes
        out = similar(z)
        for i in 1:n
            acc = 0.0
            for (j, w) in zip(-h:h, k)
                q = i + j
                q < 1 && (q = 2 - q); q > n && (q = 2n - q)
                acc += w * z[clamp(q, 1, n)]
            end
            out[i] = acc
        end
        z = out
    end
    return z
end

# fill non-finite samples by linear interpolation (ends: nearest finite value)
function _fillnan(y)
    z = collect(Float64, y); ok = findall(isfinite, z)
    isempty(ok) && return z
    for i in eachindex(z)
        isfinite(z[i]) && continue
        a = findlast(<(i), ok); b = findfirst(>(i), ok)
        z[i] = a === nothing ? z[ok[b]] : b === nothing ? z[ok[a]] :
               z[ok[a]] + (z[ok[b]] - z[ok[a]]) * (i - ok[a]) / (ok[b] - ok[a])
    end
    return z
end

# position (fractional index) where y crosses `level` nearest to index i0 within lo:hi; `up` = rising crossing
function _crossing(y, level, i0, lo, hi, up::Bool)
    lo = max(lo, 1); hi = min(hi, length(y))
    best = NaN; bd = Inf
    for i in lo:hi-1
        a, b = y[i] - level, y[i+1] - level
        hit = up ? (a < 0 <= b) : (a >= 0 > b)
        hit || continue
        x = i + a / (a - b)
        d = abs(x - i0)
        d < bd && (bd = d; best = x)
    end
    return best
end

# half-maximum end points of a trail (fractional index), plateau = median of the central part
function _halfmax_ends(p)
    y = _fillnan(p)
    n = length(y)
    lev = median(y[round(Int, 0.3n):round(Int, 0.7n)])
    bgl = median(vcat(y[1:max(3, n ÷ 20)], y[end-max(3, n ÷ 20)+1:end]))
    hm = bgl + (lev - bgl) / 2
    i1 = findfirst(>=(hm), y); i2 = findlast(>=(hm), y)
    (i1 === nothing || i1 == 1 || i2 == n) && return (NaN, NaN, lev - bgl)
    xa = (i1 - 1) + (hm - y[i1-1]) / (y[i1] - y[i1-1])
    xb = i2 + (y[i2] - hm) / (y[i2] - y[i2+1])
    return (xa, xb, lev - bgl)
end

"""
    drift_rate(img, trails, exptime; degree=0, minsnr=5, halfwidth=4, extend=20) -> NamedTuple

Drift rate [px/s] from the complete trails of a drift-scan exposure of known duration `exptime` [s]: each trail not
touching the border ([`find_trails`](@ref)) with a plateau of at least `minsnr` × the noise of a profile sample is measured along its
axis ([`trail_profile`](@ref)); its length between the half-maximum points — the star positions at the start and the
end of the exposure (the trail ends are blurred symmetrically by the PSF) — divided by `exptime` is its mean rate.

With `degree ≥ 1` the optical distortion along the drift direction is mapped as well: the local slowness
``1/v(ξ) = \\sum_k q_k ξ^k`` (ξ the image coordinate along the mean drift direction, scaled to −1 … 1) is fitted by
linear least squares such that ``\\int 1/v\\,dξ`` over every trail equals `exptime`. The map is determined only where
the trails cover different parts of the field (an exposure short compared with the field width, stars entering at
different positions); trails that all span the same range constrain the mean rate but not the distortion. The
result's `warp(x, y)` gives
the drift time [s] from the image centre to the point `(x, y)` (projected on the drift direction); pass
`warp.(prof.x, prof.y)` of a profile to [`driftscan_timing`](@ref).

Returns `(rate, rate_err, lengths, ntrails, angle, slowness, warp)`.
"""
function drift_rate(img::AbstractMatrix, trails, exptime::Real; degree::Integer=0, minsnr::Real=5,
                    halfwidth::Integer=4, extend::Real=20)
    _, σ = robust_stats(img)
    nx, ny = size(img)
    seg = Tuple{Float64,Float64,Float64,Float64}[]      # end points (x, y) of each measured trail
    lens = Float64[]; angs = Float64[]
    for tr in trails
        tr.edge && continue
        p = trail_profile(img, tr; extend=extend, halfwidth=halfwidth)
        xa, xb, lev = _halfmax_ends(p.flux)
        (isfinite(xa) && lev > minsnr * σ * sqrt(2halfwidth + 1)) || continue
        sa = p.s[1] + (xa - 1); sb = p.s[1] + (xb - 1)
        c, sn = cosd(tr.angle), sind(tr.angle)
        push!(seg, (tr.x0 + sa * c, tr.y0 + sa * sn, tr.x0 + sb * c, tr.y0 + sb * sn))
        push!(lens, sb - sa); push!(angs, tr.angle)
    end
    length(lens) >= 3 || error("drift_rate: fewer than 3 complete, well-exposed trails")
    L = median(lens)
    θ = median(angs); c, sn = cosd(θ), sind(θ)
    rate = L / exptime
    rerr = 1.4826 * median(abs.(lens .- L)) / sqrt(length(lens)) / exptime
    # coordinate along the drift direction, centred and scaled
    cx, cy = (nx + 1) / 2, (ny + 1) / 2
    half = (abs(c) * nx + abs(sn) * ny) / 2
    ξ(x, y) = ((x - cx) * c + (y - cy) * sn) / half
    q = [half / rate]                                    # slowness in s per unit ξ (constant)
    if degree >= 1
        A = [(ξ(sg[3], sg[4])^(k + 1) - ξ(sg[1], sg[2])^(k + 1)) / (k + 1) for sg in seg, k in 0:degree]
        q = A \ fill(Float64(exptime), length(seg))
    end
    warp(x, y) = (u = ξ(x, y); sum(q[k+1] * u^(k + 1) / (k + 1) for k in 0:length(q)-1))
    return (rate=rate, rate_err=rerr, lengths=lens, ntrails=length(lens), angle=θ, slowness=q, warp=warp)
end

# ---------------------------------------------------------------------------------------------
# Scanalyzer files
# ---------------------------------------------------------------------------------------------

function _hms(s)
    p = parse.(Float64, split(strip(s), r"[: ]+"))
    return 3600p[1] + 60p[2] + p[3]
end

"""
    read_scanalyzer(csv; txt=<same name>.txt) -> NamedTuple

Read a drift-scan profile in Scanalyzer's format: a CSV file of `pixel, value` lines (e.g. MaxIm DL's horizontal box
line profile, mean) and, if present, the TXT file of the same name: date, the two reference times (shutter open and
close, or the star-bump times) as `"hh:mm:ss.ss"`, their accuracy [s], and optionally astrometric positions in the
MPC 80-column format whose object name is `X<pixel>` (e.g. `X090.54`), measured near the trail start,
disappearance, reappearance and trail end on an image with the same optics.

Returns `(x, value, date, t1, t2, accuracy, astrometry, repaired)` with `t1`, `t2` in seconds of day (`NaN` without
TXT), `astrometry` a vector of `(x, ra, dec)` [deg], and `repaired` the number of damaged pixel labels replaced by the
row order (MaxIm DL profiles are consecutive pixels; Scanalyzer's Lutetia example has "0" for 10 and "00" for 100).
"""
function read_scanalyzer(csv::AbstractString; txt::AbstractString=replace(csv, r"\.[Cc][Ss][Vv]$" => ".txt"))
    x = Float64[]; v = Float64[]
    for l in eachline(csv)
        p = split(strip(l), ',')
        length(p) >= 2 || continue
        a, b = tryparse(Float64, strip(p[1])), tryparse(Float64, strip(p[2]))
        (a === nothing || b === nothing) && continue
        push!(x, a); push!(v, b)
    end
    # pixel labels: MaxIm DL profiles are consecutive pixels; isolated damaged labels (e.g. "0" for 10, "00" for 100 in
    # Scanalyzer's Lutetia example) are replaced by the row order, as Scanalyzer does
    repaired = 0
    if length(x) > 2 && all(isinteger, x)
        seqx = x[1] .+ (0:length(x)-1)
        bad = count(x .!= seqx)
        if 0 < bad <= max(2, length(x) ÷ 100)
            repaired = bad; x = collect(Float64, seqx)
        end
    end
    date = ""; t1 = t2 = NaN; acc = 0.0
    astro = NamedTuple{(:x, :ra, :dec),NTuple{3,Float64}}[]
    if isfile(txt)
        q = [strip(strip(l), '"') for l in eachline(txt) if !isempty(strip(l))]
        hdr = filter(l -> !occursin(r"^X\d", l), q)
        length(hdr) >= 1 && (date = String(hdr[1]))
        length(hdr) >= 3 && (t1 = _hms(hdr[2]); t2 = _hms(hdr[3]))
        length(hdr) >= 4 && (acc = parse(Float64, hdr[4]))
        for l in q
            m = match(r"^X(\d+(?:\.\d+)?)\s+\S*\d{4} \d{2} [\d.]+\s+(\d{2}) (\d{2}) ([\d.]+)\s+([+-]\d{2}) (\d{2}) ([\d.]+)", l)
            m === nothing && continue
            ra = 15 * (parse(Float64, m[2]) + parse(Float64, m[3]) / 60 + parse(Float64, m[4]) / 3600)
            sg = m[5][1] == '-' ? -1 : 1
            dec = sg * (abs(parse(Float64, m[5])) + parse(Float64, m[6]) / 60 + parse(Float64, m[7]) / 3600)
            push!(astro, (x=parse(Float64, m[1]), ra=ra, dec=dec))
        end
    end
    return (x=x, value=v, date=date, t1=t1, t2=t2, accuracy=acc, astrometry=astro, repaired=repaired)
end

"""
    write_scanalyzer(csv, value; x=0:length(value)-1, date="", t1=nothing, t2=nothing, accuracy=0.01)

Write a profile (e.g. `trail_profile(...).mean`) as a Scanalyzer CSV file (`pixel, value`); with `t1`, `t2` (seconds of
day) also the TXT file with the date, the two reference times and their accuracy.
"""
function write_scanalyzer(csv::AbstractString, value; x=0:length(value)-1, date::AbstractString="", t1=nothing,
                          t2=nothing, accuracy::Real=0.01)
    open(csv, "w") do io
        for (a, b) in zip(x, value)
            println(io, a isa Integer ? a : round(a; digits=2), ", ", isfinite(b) ? round(b; digits=2) : 0)
        end
    end
    if t1 !== nothing && t2 !== nothing
        f(t) = @sprintf("%02d:%02d:%05.2f", Int(fld(t, 3600)) % 24, Int(fld(t, 60)) % 60, mod(t, 60))
        open(replace(csv, r"\.[Cc][Ss][Vv]$" => ".txt"), "w") do io
            println(io, "\"", date, "\""); println(io, "\"", f(t1), "\""); println(io, "\"", f(t2), "\"")
            println(io, "\"", accuracy, "\"")
        end
    end
    return csv
end

"""
    read_scanalyzer_export(path) -> NamedTuple

Read the "… Export.csv" file that Scanalyzer writes after a measurement: `date`, `filter` (Gaussian filter on/off),
`t` (times of trail start / star bump, disappearance, reappearance, trail end; s of day), `terr` (their accuracy),
`x` (pixel positions), `rates` (drift rates per segment, px/s), `duration` [s], and the profile with times
(`pixel`, `utc` [s of day], `intensity`). For comparisons with [`driftscan_timing`](@ref).
"""
function read_scanalyzer_export(path::AbstractString)
    txt = String(map(b -> b < 0x80 ? Char(b) : (b == 0xb1 ? '±' : '?'), read(path)))   # Latin-1 "±"
    t = Float64[]; te = Float64[]; xs = Float64[]; rates = Float64[]; date = ""; filt = false; dur = NaN
    px = Float64[]; utc = Float64[]; inten = Float64[]
    for l in split(txt, r"\r?\n")
        if startswith(l, "#Event date UTC,")
            date = strip(l[length("#Event date UTC,")+1:end])
        elseif (m = match(r"^#(?:Camera exposure start|Camera exposure end|Star bump[^,]*|Occultation disappearance|Occultation reappearance),\s*(\d+):(\d+):([\d.]+)±([\d.]+),\s*Pixel\s+([-\d.]+)", l)) !== nothing
            push!(t, 3600parse(Float64, m[1]) + 60parse(Float64, m[2]) + parse(Float64, m[3]))
            push!(te, parse(Float64, m[4])); push!(xs, parse(Float64, m[5]))
        elseif (m = match(r"^#Drift rate per second,\s*([\d.]+)", l)) !== nothing
            push!(rates, parse(Float64, m[1]))
        elseif (m = match(r"^#Occultation duration,\s*([\d.]+)", l)) !== nothing
            dur = parse(Float64, m[1])
        elseif startswith(l, "#Gaussian filter,")
            filt = occursin("On", l)
        elseif (m = match(r"^([-\d.]+),\[(\d+):(\d+):([\d.]+)\],([-\d.]+)", l)) !== nothing
            push!(px, parse(Float64, m[1])); push!(inten, parse(Float64, m[5]))
            push!(utc, 3600parse(Float64, m[2]) + 60parse(Float64, m[3]) + parse(Float64, m[4]))
        end
    end
    return (date=String(date), filter=filt, t=t, terr=te, x=xs, rates=rates, duration=dur, pixel=px, utc=utc,
            intensity=inten)
end

# ---------------------------------------------------------------------------------------------
# Profile layer: timing
# ---------------------------------------------------------------------------------------------

"""
    DriftScanTiming

Result of [`driftscan_timing`](@ref): `mode` (`:ends` or `:bumps`); `x` the profile positions of the four features
(reference 1, disappearance, reappearance, reference 2), `xerr`; `t` their times [s of day] and `terr`;
`duration`, `duration_err`; `levels` the (low, high) levels used at each crossing; `depth` (occulted level as a
fraction of the trail level, 0 = complete); `edge_sigma` [px] of the trail ends (PSF along the trail, unsmoothed);
`rate` [px/s] mean drift rate; `event` (false: no drop found, the observation is negative; `x`, `t` of D and R are
NaN); `flags` (e.g. `:short_event` when the occulted level could not be averaged); `smoothed` profile.
"""
struct DriftScanTiming
    mode::Symbol
    x::Vector{Float64}
    xerr::Vector{Float64}
    t::Vector{Float64}
    terr::Vector{Float64}
    duration::Float64
    duration_err::Float64
    levels::Vector{Tuple{Float64,Float64}}
    depth::Float64
    edge_sigma::Float64
    rate::Float64
    event::Bool
    flags::Vector{Symbol}
    smoothed::Vector{Float64}
end

function Base.show(io::IO, r::DriftScanTiming)
    f(t) = isfinite(t) ? @sprintf("%02d:%02d:%06.3f", Int(fld(t, 3600)) % 24, Int(fld(t, 60)) % 60, mod(t, 60)) : "—"
    print(io, "DriftScanTiming(:", r.mode)
    r.event ? print(io, ", D ", f(r.t[2]), " ± ", @sprintf("%.3f", r.terr[2]), ", R ", f(r.t[3]), " ± ",
                    @sprintf("%.3f", r.terr[3]), ", duration ", @sprintf("%.3f ± %.3f s", r.duration, r.duration_err)) :
              print(io, ", no event")
    @printf(io, ", depth %.2f, %.3f px/s)", r.depth, r.rate)
end

# two-level split (Otsu) of the finite values: (low median, high median, threshold)
function _two_levels(y)
    v = sort(filter(isfinite, y)); n = length(v)
    best = (-Inf, n ÷ 2)
    cs = cumsum(v); tot = cs[end]
    for k in max(2, n ÷ 50):min(n - 2, n - n ÷ 50)
        m0 = cs[k] / k; m1 = (tot - cs[k]) / (n - k)
        b = k * (n - k) * (m0 - m1)^2
        b > best[1] && (best = (b, k))
    end
    k = best[2]
    return median(v[1:k]), median(v[k+1:end]), (v[k] + v[k+1]) / 2
end

# measure one crossing: local levels from windows on both sides (outside ±gap), level fraction `frac` between them
function _measure_crossing(y, i0, up, frac, window, gap; low_override=nothing, low_range=nothing, adaptive=false)
    n = length(y)
    iL = round(Int, i0)
    h = max(window ÷ 2, 2)
    linner = max(1, iL - gap - h):max(1, iL - gap); louter = max(1, iL - gap - window):max(1, iL - gap - h - 1)
    rinner = min(n, iL + gap):min(n, iL + gap + h); router = min(n, iL + gap + h + 1):min(n, iL + gap + window)
    li, ri = median(y[linner]), median(y[rinner])
    step = abs(ri - li)
    # trail ends (`adaptive`): a level window reaching into another structure (e.g. a neighbouring trail) is cut to
    # its inner half
    lv = adaptive && !isempty(louter) && abs(median(y[louter]) - li) > 0.25step ? li : median(y[union(linner, louter)])
    rv = adaptive && !isempty(router) && abs(median(y[router]) - ri) > 0.25step ? ri : median(y[union(rinner, router)])
    up === :auto && (up = rv > lv)                 # e.g. a trail start next to an overlapping brighter trail
    hi, lo = up ? (rv, lv) : (lv, rv)
    low_range !== nothing && (lo = median(y[low_range]))
    low_override !== nothing && (lo = low_override)
    L = lo + frac * (hi - lo)
    x = _crossing(y, L, i0, max(1, iL - gap - window ÷ 2), min(n, iL + gap + window ÷ 2), up)
    return x, (lo, hi)
end

_normcdf(z) = 0.5 * (1 + _erf(z / sqrt(2)))
function _erf(x)                         # Abramowitz & Stegun 7.1.26 (|error| < 1.5e-7)
    t = 1 / (1 + 0.3275911abs(x))
    y = 1 - (((((1.061405429t - 1.453152027)t) + 1.421413741)t - 0.284496736)t + 0.254829592)t * exp(-x^2)
    return x >= 0 ? y : -y
end

"""
    driftscan_timing(x, value; t1, t2, accuracy=0.0, mode=:ends, smooth=1, kernel=:scanalyzer, sigma=1.0, level=0.5,
                     refs=nothing, event=nothing, occulted=nothing, window=8, gap=nothing, warp=nothing,
                     astrometry=nothing, nsim=40, combine=:quadrature, simulate=:event) -> DriftScanTiming

Timing of an occultation on a drift-scan trail profile (`x` positions [px], `value`; e.g. [`trail_profile`](@ref)
or [`read_scanalyzer`](@ref)), following Scanalyzer:

1. The profile is smoothed by `smooth` passes of a filter against scintillation and noise (the PSF already makes
   real steps slower): `kernel = :scanalyzer` — Scanalyzer's "Gaussian filter", the 5-point kernel 0.07, 0.24, 0.38,
   0.24, 0.07 (fitted to its exported profiles; ≈ Gaussian σ 1.06 px), `:gauss` — a Gaussian of `sigma` px, or a
   vector of weights; `smooth = 0` for none.
2. Reference features: `mode = :ends` — the trail start and end, at `t1` (shutter open) and `t2` (shutter close);
   `mode = :bumps` — the centres of the two star bumps left by short tracking periods near both ends, at `t1` (end
   of the first tracking period) and `t2` (start of the second). Found automatically or near `refs = (x1, x2)`.
3. The event: the deepest drop inside the trail (or near `event = (xD, xR)`); none if shallower than 5 × the
   plateau noise (a negative observation).
4. Every step is measured where the smoothed profile crosses the `level` (0.5) point between the local low and high
   levels, averaged over `window` px on both sides outside ±`gap` px (default 2.5 × the edge width + 1), by linear
   interpolation between samples. For an event too short to average its occulted level, the minimum inside it is
   used (flag `:short_event`), or give `occulted` (fraction of the trail level remaining during the occultation,
   e.g. the asteroid's share of the combined light).
5. Times are proportional along the trail between the two references: ``t = t_1 + (t_2 - t_1)(u - u_1)/(u_2 - u_1)``
   with `u = x` by default (linear), `u = warp` (a vector of drift times per sample, e.g. from the distortion map of
   [`drift_rate`](@ref)), or from `astrometry` (`(x, ra, dec)` positions as in Scanalyzer's TXT file: `u` = the
   sky offset projected on the trail direction, interpolated between the positions, which removes the distortion of
   the optics; for a sidereal drift this is Scanalyzer's RA scale, and it also holds for trails at any constant
   rate, e.g. with non-sidereal tracking).
6. Errors (Scanalyzer's method): drops of the measured depth and edge width are simulated at `nsim` consecutive
   positions in the unocculted part of the trail (and trail ends / bumps likewise), measured in the same way; the
   rms of the measured minus true positions is the position error of each feature. Time errors add the
   references' `accuracy` [s] (`combine = :quadrature`, or `:sum` as a plain sum, which is Scanalyzer's wording).
   `simulate = :total` simulates complete drops to the background instead of drops of the measured depth: this
   reproduces Scanalyzer's error estimates (checked on its five example profiles, 2026-12-06) but underestimates the
   error of partial events — for the 18 % Vesta event of 2006-03-29, 0.07 s instead of 0.3 s.

Time runs towards increasing `x`; reverse the profile for the opposite drift direction.
"""
function driftscan_timing(x::AbstractVector, value::AbstractVector; t1::Real, t2::Real, accuracy::Real=0.0,
                          mode::Symbol=:ends, smooth::Integer=1, kernel=:scanalyzer, sigma::Real=1.0, level::Real=0.5,
                          refs=nothing,
                          event=nothing, occulted=nothing, window::Integer=8, gap=nothing, warp=nothing,
                          astrometry=nothing, nsim::Integer=40, combine::Symbol=:quadrature, simulate::Symbol=:event)
    mode in (:ends, :bumps) || throw(ArgumentError("mode must be :ends or :bumps"))
    simulate in (:event, :total) || throw(ArgumentError("simulate must be :event or :total"))
    combine in (:quadrature, :sum) || throw(ArgumentError("combine must be :quadrature or :sum"))
    n = length(value); length(x) == n || throw(DimensionMismatch("x and value differ in length"))
    kw = _kernel(kernel, sigma)
    raw = _fillnan(value)
    # isolated extreme samples (e.g. the 0 / 65535 written by some programs at the profile start) → neighbours
    md = median(raw); sd = 1.4826 * median(abs.(raw .- md))
    for i in 1:n
        if abs(raw[i] - md) > 50sd + abs(md)
            raw[i] = i > 1 ? raw[i-1] : raw[findfirst(j -> abs(raw[j] - md) <= 50sd + abs(md), 1:n)]
        end
    end
    y = _smooth(raw, smooth, kw)
    bg0, pl0, th = _two_levels(y)
    above = findall(>(th), y)
    isempty(above) && error("driftscan_timing: no trail found in the profile")
    flags = Symbol[]
    # trail start/end (always needed: interior, levels, edge width)
    ia = refs !== nothing && mode === :ends ? Float64(_idx(x, refs[1])) : Float64(first(above))
    ib = refs !== nothing && mode === :ends ? Float64(_idx(x, refs[2])) : Float64(last(above))
    xs0 = _crossing(y, (bg0 + pl0) / 2, ia, round(Int, ia) - 2window, round(Int, ia) + 2window, true)
    xe0 = _crossing(y, (bg0 + pl0) / 2, ib, round(Int, ib) - 2window, round(Int, ib) + 2window, false)
    if refs !== nothing && mode === :ends           # approximate positions given: trust them where the global split fails
        isfinite(xs0) || (xs0 = ia); isfinite(xe0) || (xe0 = ib)
    end
    (isfinite(xs0) && isfinite(xe0)) || error("driftscan_timing: trail ends not found")
    # edge width from the 25–75 % points of the trail start (σ of the smoothed edge, then unsmoothed)
    x25 = _crossing(y, bg0 + 0.25(pl0 - bg0), xs0, round(Int, xs0) - 2window, round(Int, xs0) + 2window, true)
    x75 = _crossing(y, bg0 + 0.75(pl0 - bg0), xs0, round(Int, xs0) - 2window, round(Int, xs0) + 2window, true)
    σe_s = isfinite(x25) && isfinite(x75) ? max((x75 - x25) / 1.349, 0.5) : 1.5
    σe = sqrt(max(σe_s^2 - smooth * _kernel_var(kw), 0.25))
    g = gap === nothing ? ceil(Int, 2.5σe_s) + 1 : Int(gap)
    # plateau noise (raw, high-pass: differences of neighbours)
    inner = ceil(Int, xs0) + g + window:floor(Int, xe0) - g - window
    length(inner) > 10 || error("driftscan_timing: trail too short")
    # reference features
    fr = Float64[NaN, NaN]
    if mode === :ends
        fr[1], l1 = _measure_crossing(y, refs === nothing ? xs0 : ia, :auto, level, window, g; adaptive=true)
        fr[2], l2 = _measure_crossing(y, refs === nothing ? xe0 : ib, :auto, level, window, g; adaptive=true)
        refl = [l1, l2]
    else
        fr .= _bumps(y, xs0, xe0, refs === nothing ? nothing : (_idx(x, refs[1]), _idx(x, refs[2])), g, window)
        refl = [(pl0, NaN), (pl0, NaN)]
    end
    any(isnan, fr) && error("driftscan_timing: reference features not found (mode $mode)")
    # event
    lo_i = mode === :ends ? ceil(Int, fr[1]) + g + window : ceil(Int, fr[1]) + g + window
    hi_i = mode === :ends ? floor(Int, fr[2]) - g - window : floor(Int, fr[2]) - g - window
    plv = median(raw[lo_i:hi_i])
    noise = 1.4826 * median(abs.(diff(raw[lo_i:hi_i]))) / sqrt(2)
    # scatter of the smoothed plateau around a running median (slow trends, e.g. from distortion or a sky gradient,
    # do not count as noise)
    yi = y[lo_i:hi_i]
    noise_s = 1.4826 * median(abs.(yi .- running_median(yi, 4(g + window) + 1)))
    xD = xR = NaN; levD = levR = (NaN, NaN); has = false; depth = NaN
    if event !== nothing
        iD0, iR0 = _idx(x, event[1]), _idx(x, event[2])
    else
        seg = y[lo_i:hi_i]; imin = argmin(seg) + lo_i - 1
        thr_e = plv - 0.5(plv - y[imin])
        iD0 = imin; while iD0 > lo_i && y[iD0-1] < thr_e; iD0 -= 1; end
        iR0 = imin; while iR0 < hi_i && y[iR0+1] < thr_e; iR0 += 1; end
        iD0 -= 0.5; iR0 += 0.5
    end
    if event !== nothing || (plv - minimum(y[lo_i:hi_i]) > 5max(noise_s, noise / 2))
        has = true
        coreL = ceil(Int, iD0) + g; coreR = floor(Int, iR0) - g
        low_range = coreR - coreL >= 2 ? (coreL:coreR) : nothing
        low_over = nothing
        if occulted !== nothing
            low_over = bg0 + occulted * (plv - bg0); low_range = nothing
        elseif low_range === nothing
            low_over = minimum(y[max(1, floor(Int, iD0)):min(n, ceil(Int, iR0))]); push!(flags, :short_event)
        end
        xD, levD = _measure_crossing(y, iD0, false, level, window, g; low_override=low_over, low_range=low_range)
        xR, levR = _measure_crossing(y, iR0, true, level, window, g; low_override=low_over, low_range=low_range)
        depth = (levD[1] - bg0) / (plv - bg0)
        (isfinite(xD) && isfinite(xR)) || (push!(flags, :event_unmeasured); has = false)
    else
        push!(flags, :no_event)
    end
    # error simulation: unocculted segments of the trail interior, simulated events of the measured depth and edge
    # width (length capped to fit the segments: only the local windows matter), consecutive positions
    drop = simulate === :total ? (plv - bg0) : has ? (plv - levD[1]) : 0.5(plv - bg0)
    minlen = 2.0(g + window) + 2
    segs = has ? [lo_i:floor(Int, xD) - g - window, ceil(Int, xR) + g + window:hi_i] : [lo_i:hi_i]
    room = maximum(length.(segs))
    evlen = has ? clamp(xR - xD, minlen, max(minlen, room - 2(g + window) - nsim)) : minlen
    sims_occ = Float64[]; sims_ref = Float64[]
    starts = Int[]
    for sg in segs, p in first(sg)+g+window:last(sg)-g-window-ceil(Int, evlen)
        push!(starts, p)
    end
    pos = isempty(starts) ? Int[] : starts[round.(Int, range(1, length(starts); length=min(nsim, length(starts))))]
    xr = collect(1.0:n)
    lowE = mode === :ends ? refl[2][1] : bg0                  # level beyond the trail end
    for p in pos
        fsim = raw .- drop .* (_normcdf.((xr .- p) ./ σe) .- _normcdf.((xr .- p .- evlen) ./ σe))
        ys = _smooth(fsim, smooth, kw)
        cl = round(Int, p) + g; cr = round(Int, p + evlen) - g
        lr = cr - cl >= 2 ? (cl:cr) : nothing
        lo_ = lr === nothing ? (has ? levD[1] : plv - drop) : nothing
        a, _ = _measure_crossing(ys, p, false, level, window, g; low_range=lr, low_override=lo_)
        b, _ = _measure_crossing(ys, p + evlen, true, level, window, g; low_range=lr, low_override=lo_)
        isfinite(a) && push!(sims_occ, a - p)
        isfinite(b) && push!(sims_occ, b - p - evlen)
        if mode === :ends                                            # a simulated trail end inside the plateau
            fe = raw .- (plv - lowE) .* _normcdf.((xr .- p) ./ σe)
            ye = _smooth(fe, smooth, kw)
            c, _ = _measure_crossing(ye, p, false, level, window, g; low_override=lowE)
            isfinite(c) && push!(sims_ref, c - p)
        end
    end
    if mode === :bumps                     # copy the measured bump (excess over the plateau) into the plateau
        bw = 3g + window
        ib = round(Int, fr[1])
        seg = max(1, ib - bw):min(n, ib + bw)
        base = median(vcat(raw[max(1, ib - bw - window):max(1, ib - bw)], raw[min(n, ib + bw):min(n, ib + bw + window)]))
        shape = _smooth(raw[seg], smooth, kw) .- base
        shape .= max.(shape, 0.0)
        for p in pos
            (p - bw >= lo_i - window && p + bw <= hi_i + window) || continue
            fb = copy(raw)
            for (j, q) in enumerate(seg)
                k = p + (q - ib)
                1 <= k <= n && (fb[k] += shape[j])
            end
            yb = _smooth(fb, smooth, kw)
            c = _bumps(yb, xs0, xe0, (Float64(p), Float64(p)), g, window)[1]
            isfinite(c) && push!(sims_ref, c - (p + (fr[1] - ib)))
        end
    end
    σocc = isempty(sims_occ) ? NaN : sqrt(mean(abs2, sims_occ))
    σref = isempty(sims_ref) ? NaN : sqrt(mean(abs2, sims_ref))
    # positions → times
    u = _warpvalues(x, warp, astrometry)
    ux(v) = _interp_u(u, v)
    xf = [fr[1], xD, xR, fr[2]]
    ui = ux.(xf)
    tt = t1 .+ (t2 - t1) .* (ui .- ui[1]) ./ (ui[4] - ui[1])
    dtdi = [(_interp_u(u, xf[k] + 0.01) - _interp_u(u, xf[k] - 0.01)) / 0.02 * (t2 - t1) / (ui[4] - ui[1]) for k in 1:4]
    xe = [σref, σocc, σocc, σref]
    # error of D/R: own position + both reference positions (scaled by the lever) + reference accuracy
    terr = zeros(4)
    for k in 1:4
        f = (ui[k] - ui[1]) / (ui[4] - ui[1])
        pos_e = abs(dtdi[k]) * xe[k]
        ref_e = k in (1, 4) ? 0.0 : hypot((1 - f) * abs(dtdi[1]) * σref, f * abs(dtdi[4]) * σref)
        acc_e = accuracy
        terr[k] = combine === :sum ? pos_e + ref_e + acc_e : sqrt(pos_e^2 + ref_e^2 + acc_e^2)
    end
    dur = tt[3] - tt[2]
    durerr = has ? hypot(abs(dtdi[2]) * σocc, abs(dtdi[3]) * σocc) : NaN
    rate = (xf[4] - xf[1]) / (t2 - t1)
    xpos = [_xat(x, v) for v in xf]
    return DriftScanTiming(mode, xpos, xe .* abs((x[end] - x[1]) / (n - 1)), tt, terr, has ? dur : NaN, durerr,
                           [refl[1], levD, levR, refl[2]], depth, σe, rate * abs((x[end] - x[1]) / (n - 1)), has,
                           flags, y)
end

# index (fractional) of a position given in the profile's x units
_idx(x, v) = (k = searchsortedlast(x, v); k < 1 ? 1.0 : k >= length(x) ? Float64(length(x)) :
              k + (v - x[k]) / (x[k+1] - x[k]))
_xat(x, i) = isfinite(i) ? (k = clamp(floor(Int, i), 1, length(x) - 1); x[k] + (i - k) * (x[k+1] - x[k])) : NaN

function _warpvalues(x, warp, astrometry)
    n = length(x)
    warp !== nothing && astrometry !== nothing && throw(ArgumentError("give warp or astrometry, not both"))
    if warp !== nothing
        w = warp isa AbstractVector ? collect(Float64, warp) : Float64[warp(v) for v in x]
        length(w) == n || throw(DimensionMismatch("warp needs one value per profile sample"))
        return w
    elseif astrometry !== nothing
        length(astrometry) >= 2 || throw(ArgumentError("astrometry needs at least two positions"))
        a = sort(collect(astrometry); by=p -> p.x)
        ax = [p.x for p in a]
        # offsets on the sky (tangent plane at the first position) projected on the trail direction (first → last
        # position): the motion along the trail, without the positions' scatter across it; for a sidereal drift this
        # is the RA difference (Scanalyzer's scale), and it holds for any constant drift (non-sidereal tracking)
        ra0, de0 = a[1].ra, a[1].dec
        tp(q) = (cosd(q.dec) * sind(q.ra - ra0), sind(q.dec) * cosd(de0) - cosd(q.dec) * sind(de0) * cosd(q.ra - ra0))
        off = [tp(q) for q in a]
        dx, dy = off[end]; nd = hypot(dx, dy)
        nd > 0 || throw(ArgumentError("astrometric positions coincide"))
        ad = [(o[1] * dx + o[2] * dy) / nd for o in off]
        return map(x) do v
            k = clamp(searchsortedlast(ax, v), 1, length(ax) - 1)
            ad[k] + (ad[k+1] - ad[k]) * (v - ax[k]) / (ax[k+1] - ax[k])
        end
    end
    return collect(Float64, 1:n)
end
_interp_u(u, i) = isfinite(i) ? (k = clamp(floor(Int, i), 1, length(u) - 1); u[k] + (i - k) * (u[k+1] - u[k])) : NaN

# star bumps: brightest local excess in the first / last 30 % of the trail; centre = centroid of the excess above
# the local plateau within the half-maximum region
function _bumps(y, xs0, xe0, refs, g, window)
    n = length(y); L = xe0 - xs0
    out = Float64[NaN, NaN]
    for (k, (a, b)) in enumerate(((xs0, xs0 + 0.3L), (xe0 - 0.3L, xe0)))
        lo = max(1, ceil(Int, a) + 1); hi = min(n, floor(Int, b) - 1)
        if refs !== nothing
            c = round(Int, refs[k]); lo = max(1, c - g - window); hi = min(n, c + g + window)
        end
        ip = argmax(y[lo:hi]) + lo - 1
        side = vcat(y[max(1, ip - 3g - window):max(1, ip - 3g)], y[min(n, ip + 3g):min(n, ip + 3g + window)])
        base = median(side)
        half = base + (y[ip] - base) / 2
        l = ip; while l > 1 && y[l-1] > half; l -= 1; end
        r = ip; while r < n && y[r+1] > half; r += 1; end
        w = y[l:r] .- base
        out[k] = sum((l:r) .* w) / sum(w)
    end
    return out
end

"""
    driftscan_lightcurve(x, value, timing; smooth=0) -> (t, flux, σ, box)

The drift-scan profile as a light curve for a diffraction / timing fit (e.g. Occultations.jl): times of the samples
from the same proportional scale as [`driftscan_timing`](@ref) (linear between its reference features), flux
normalised to the trail level (background 0, trail 1, from the levels of `timing`), only samples between the
reference features ± 3 edge widths inside the trail; `σ` the robust scatter of the normalised plateau; `box` [s]
the equivalent box width of the PSF smoothing along the trail (√12 × edge σ / rate), to be treated like an
integration time.
"""
function driftscan_lightcurve(x::AbstractVector, value::AbstractVector, r::DriftScanTiming; smooth::Integer=0)
    y = _smooth(_fillnan(value), smooth, 1.0)
    i1 = _idx(x, r.x[1]); i4 = _idx(x, r.x[4])
    t = r.t[1] .+ (r.t[4] - r.t[1]) .* ((1:length(x)) .- i1) ./ (i4 - i1)
    bg = r.mode === :ends ? r.levels[1][1] : minimum(r.smoothed)
    pl = r.mode === :ends ? r.levels[1][2] : r.levels[1][1]
    f = (y .- bg) ./ (pl - bg)
    m = 3r.edge_sigma
    keep = [(i1 + m <= i <= i4 - m) for i in 1:length(x)]
    plateau = keep .& .!(r.event .&& (_idx(x, r.x[2]) - m .<= (1:length(x)) .<= _idx(x, r.x[3]) + m))
    σ = 1.4826 * median(abs.(f[plateau] .- median(f[plateau])))
    return (t=t[keep], flux=f[keep], σ=σ, box=sqrt(12) * r.edge_sigma / r.rate)
end
