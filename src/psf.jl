# PSF photometry: an analytic point-spread function (Moffat or Gaussian, elliptical, optionally trailed) fitted to
# isolated stars, then weighted PSF fits of the target with simultaneous neighbours (Stetson 1987; Naylor 1998).
# Same pixel convention as photometry.jl: img[x, y], pixel centres at integer coordinates.

"""
    PSFModel(; profile=:moffat, fwhm=3.0, ellipticity=0.0, angle=0.0, beta=3.0, trail=0.0, trail_angle=0.0)

Analytic point-spread function, normalised to unit total flux.

- `profile`: `:moffat` ``(1 + q)^{-β}`` [Moffat1969](@cite) or `:gaussian` ``\\exp(-q/2)``, with the elliptical radius
  ``q = u^2/a^2 + v^2/b^2`` along the major (`u`) and minor (`v`) axes.
- `fwhm` [px]: geometric mean of the major- and minor-axis FWHM; `ellipticity` ``e = 1 - b/a``; `angle` [deg] of the
  major axis, from +x towards +y.
- `beta`: Moffat exponent (> 1; ignored for the Gaussian; β → ∞ approaches the Gaussian).
- `trail` [px], `trail_angle` [deg]: a uniform trail of this length (moving object, or stars on frames tracked on a
  fast mover): the profile convolved with a line segment centred on the position.

`psf(dx, dy)` returns the fraction of the flux that falls into the pixel whose centre is `(dx, dy)` from the PSF
centre (pixel-integrated by sub-pixel sampling). See [`fit_psf`](@ref), [`psf_photometry`](@ref),
[`enclosed_fraction`](@ref), [`add_psf!`](@ref).
"""
struct PSFModel
    profile::Symbol
    fwhm::Float64
    ellipticity::Float64
    angle::Float64
    beta::Float64
    trail::Float64
    trail_angle::Float64
    function PSFModel(profile::Symbol, fwhm, ellipticity, angle, beta, trail, trail_angle)
        profile in (:moffat, :gaussian) || throw(ArgumentError("profile must be :moffat or :gaussian, got :$profile"))
        fwhm > 0 || throw(ArgumentError("fwhm must be positive"))
        0 <= ellipticity < 1 || throw(ArgumentError("ellipticity must be in [0, 1)"))
        (profile === :gaussian || beta > 1) || throw(ArgumentError("Moffat beta must be > 1"))
        trail >= 0 || throw(ArgumentError("trail must be ≥ 0"))
        new(profile, fwhm, ellipticity, mod(angle, 180), beta, trail, mod(trail_angle, 180))
    end
end
PSFModel(; profile::Symbol=:moffat, fwhm=3.0, ellipticity=0.0, angle=0.0, beta=3.0, trail=0.0, trail_angle=0.0) =
    PSFModel(profile, fwhm, ellipticity, angle, beta, trail, trail_angle)

function Base.show(io::IO, p::PSFModel)
    print(io, "PSFModel(:", p.profile, ", fwhm=", round(p.fwhm; digits=3))
    p.ellipticity > 0 && print(io, ", e=", round(p.ellipticity; digits=3), ", angle=", round(p.angle; digits=1))
    p.profile === :moffat && print(io, ", β=", round(p.beta; digits=3))
    p.trail > 0 && print(io, ", trail=", round(p.trail; digits=2), "@", round(p.trail_angle; digits=1))
    print(io, ")")
end

"""
    trailed(psf, length, angle) -> PSFModel

The same PSF with a trail of `length` px at `angle` degrees (from +x towards +y), e.g. for an asteroid that moved
during the exposure while the stars, from which `psf` was fitted, are round.
"""
trailed(p::PSFModel, len, ang) = PSFModel(p.profile, p.fwhm, p.ellipticity, p.angle, p.beta, len, ang)

_scale(p::PSFModel) = p.profile === :moffat ? p.fwhm / (2sqrt(2^(1 / p.beta) - 1)) : p.fwhm / (2sqrt(2log(2)))

# precomputed constants: quadratic form q = A dx² + B dx dy + C dy², normalisation, sampling offsets
struct _PSFEval
    gauss::Bool
    A::Float64
    B::Float64
    C::Float64
    beta::Float64
    norm::Float64
    ox::Vector{Float64}
    oy::Vector{Float64}
    w::Float64
end

function _PSFEval(p::PSFModel; sub=nothing)
    s0 = _scale(p)
    k = sqrt(1 - p.ellipticity)
    a, b = s0 / k, s0 * k
    c, s = cosd(p.angle), sind(p.angle)
    A = c^2 / a^2 + s^2 / b^2
    C = s^2 / a^2 + c^2 / b^2
    B = 2s * c * (1 / a^2 - 1 / b^2)
    gauss = p.profile === :gaussian
    norm = gauss ? 1 / (2π * s0^2) : (p.beta - 1) / (π * s0^2)
    ns = sub === nothing ? clamp(ceil(Int, 9 / p.fwhm), 1, 9) : sub     # sub-pixel samples per axis
    nt = p.trail > 0 ? ceil(Int, 3p.trail / p.fwhm) + 1 : 1
    ct, st = cosd(p.trail_angle), sind(p.trail_angle)
    ox = Float64[]; oy = Float64[]
    for it in 1:nt, j in 1:ns, i in 1:ns
        t = nt == 1 ? 0.0 : p.trail * ((it - 0.5) / nt - 0.5)
        push!(ox, (i - 0.5) / ns - 0.5 - t * ct)
        push!(oy, (j - 0.5) / ns - 0.5 - t * st)
    end
    return _PSFEval(gauss, A, B, C, p.beta, norm, ox, oy, 1 / length(ox))
end

@inline function _density(e::_PSFEval, dx, dy)
    q = e.A * dx^2 + e.B * dx * dy + e.C * dy^2
    return e.gauss ? e.norm * exp(-q / 2) : e.norm * (1 + q)^(-e.beta)
end

@inline function _pixel(e::_PSFEval, dx, dy)
    v = 0.0
    @inbounds for k in eachindex(e.ox)
        v += _density(e, dx + e.ox[k], dy + e.oy[k])
    end
    return v * e.w
end

(p::PSFModel)(dx::Real, dy::Real) = _pixel(_PSFEval(p), dx, dy)

"""
    enclosed_fraction(psf, r) -> Float64

Fraction of the PSF's total flux inside a circular aperture of radius `r` [px] centred on it (analytic for a round
untrailed profile, numerical otherwise; pixelisation ignored). `-2.5 log10(enclosed_fraction(psf, r))` is the
aperture correction from radius `r` to the total flux that [`psf_photometry`](@ref) measures.
"""
function enclosed_fraction(p::PSFModel, r::Real)
    r <= 0 && return 0.0
    s0 = _scale(p)
    if p.ellipticity == 0 && p.trail == 0
        return p.profile === :moffat ? 1 - (1 + r^2 / s0^2)^(1 - p.beta) : 1 - exp(-r^2 / (2s0^2))
    end
    e = _PSFEval(p; sub=1)
    nρ, nθ = 400, 180
    tot = 0.0
    for i in 1:nρ, j in 1:nθ
        ρ = r * (i - 0.5) / nρ; θ = 2π * (j - 0.5) / nθ
        tot += _pixel(e, ρ * cos(θ), ρ * sin(θ)) * ρ
    end
    return tot * (r / nρ) * (2π / nθ)
end

"""
    add_psf!(img, psf, x, y, flux; r=8fwhm + trail/2) -> img

Add a star of total `flux` with the profile `psf` centred at `(x, y)` to `img` (pixels within radius `r`). For
synthetic frames and tests.
"""
function add_psf!(img::AbstractMatrix, p::PSFModel, x, y, flux; r=8p.fwhm + p.trail / 2)
    e = _PSFEval(p)
    nx, ny = size(img)
    for j in max(1, floor(Int, y - r)):min(ny, ceil(Int, y + r)), i in max(1, floor(Int, x - r)):min(nx, ceil(Int, x + r))
        hypot(i - x, j - y) <= r && (img[i, j] += flux * _pixel(e, i - x, j - y))
    end
    return img
end

# ---------------------------------------------------------------------------------------------
# Levenberg–Marquardt with a forward-difference Jacobian; f(p) returns the weighted residual vector
# ---------------------------------------------------------------------------------------------

function _jacobian(f, p, r)
    J = Matrix{Float64}(undef, length(r), length(p))
    q = copy(p)
    for k in eachindex(p)
        h = 1e-6 * max(abs(p[k]), 1e-2)
        q[k] = p[k] + h
        J[:, k] .= (f(q) .- r) ./ h
        q[k] = p[k]
    end
    return J
end

function _levmar(f, p0::AbstractVector; maxiter=60, rtol=1e-9, jac=nothing)
    p = Float64.(p0); r = f(p); S = sum(abs2, r)
    isfinite(S) || return (p=p, r=r, S=S, converged=false)
    λ = 1e-3
    for _ in 1:maxiter
        J = jac === nothing ? _jacobian(f, p, r) : jac(p, r)
        H = J' * J; g = J' * r
        d = max.(diag(H), 1e-12 * maximum(diag(H)) + 1e-300)
        accepted = false
        while λ < 1e12
            δ = try
                -((H + λ * Diagonal(d)) \ g)
            catch
                λ *= 10; continue
            end
            pn = p .+ δ; rn = f(pn); Sn = sum(abs2, rn)
            if isfinite(Sn) && Sn <= S
                done = S - Sn <= rtol * max(S, 1e-300)
                p, r, S = pn, rn, Sn; λ = max(λ / 10, 1e-10); accepted = true
                done && return (p=p, r=r, S=S, converged=true)
                break
            end
            λ *= 10
        end
        accepted || return (p=p, r=r, S=S, converged=true)     # no downhill step left: at the minimum
    end
    return (p=p, r=r, S=S, converged=false)
end

# weighted residuals of one star's box (pixels P = [(i, j, data − sky)], variances v)
function _blockres!(out, e::_PSFEval, P::Vector{Tuple{Int,Int,Float64}}, v::Vector{Float64}, F::Float64, x::Float64,
                    y::Float64)
    @inbounds for t in eachindex(P)
        i, j, d = P[t]
        out[t] = (d - F * _pixel(e, i - x, j - y)) / sqrt(v[t])
    end
    return out
end

# ---------------------------------------------------------------------------------------------
# PSF fit to stars
# ---------------------------------------------------------------------------------------------

function _psf_from_params(q, profile, nshape, base::PSFModel)
    fwhm = exp(q[1])
    e = 0.0; ang = base.angle; beta = base.beta; L = base.trail; φ = base.trail_angle
    k = 2
    if nshape.ell
        εn = hypot(q[k], q[k+1]); e = 0.9tanh(εn); ang = εn > 0 ? rad2deg(atan(q[k+1], q[k])) / 2 : 0.0; k += 2
    else
        e = base.ellipticity
    end
    if nshape.beta
        beta = 1 + exp(clamp(q[k], -6.0, 4.0)); k += 1
    end
    if nshape.trail
        L = abs(q[k]); φ = q[k+1]; k += 2
    end
    return PSFModel(profile, fwhm, e, ang, beta, L, φ), k
end

"""
    fit_psf(img, stars; psf0=nothing, profile=:moffat, r=nothing, nmax=15, gain=1.0, saturation=Inf,
            isolation=nothing, fit_beta=true, fit_ellipticity=true, fit_trail=false, rin=nothing, rout=nothing)
        -> (psf, x, y, flux, sky, chi2, used)

Fit one [`PSFModel`](@ref) jointly to several stars: the shape parameters (FWHM, ellipticity and angle, Moffat β, and
with `fit_trail = true` the trail length and angle) are common, position and flux are fitted per star; the sky of
each star is the robust median of an annulus `rin … rout` (defaults `r + 3`, `r + 9`) and kept fixed. Weighted least
squares (Levenberg–Marquardt) over the pixels within `r` (default `max(3, 2·FWHM) + trail/2`) of each star, with the
variance ``σ_\\mathrm{sky}^2 + m/g`` of the model `m` (two passes).

`stars` are `(x, y)` positions (e.g. [`findstars`](@ref) output, brightest first); each is centroided first. Stars are
skipped if the centroid fails, the fitting box leaves the image, a pixel exceeds `saturation` [ADU], or another entry
of `stars` lies within `isolation` px (default `2r`; pass `0` to keep every star); the first `nmax` remaining stars
are used. `psf0` gives the start values (also the trail for `fit_trail = true`); by default the FWHM comes from
[`fwhm_estimate`](@ref), β = 3, round.

Returns the fitted `psf`, the stars' positions `x`, `y`, total fluxes and sky levels, the reduced χ² and the indices
`used` into `stars`. A reduced χ² well above 1 means that the analytic profile misses structure of the real PSF
(e.g. coma, defocus); the relative photometry of target and comparison stars, fitted with the same PSF, is less
affected than the absolute flux.
"""
function fit_psf(img::AbstractMatrix, stars; psf0=nothing, profile::Symbol=:moffat, r=nothing, nmax::Integer=15,
                 gain=1.0, saturation=Inf, isolation=nothing, fit_beta::Bool=true, fit_ellipticity::Bool=true,
                 fit_trail::Bool=false, rin=nothing, rout=nothing)
    isempty(stars) && throw(ArgumentError("no stars"))
    nx, ny = size(img)
    base = psf0 === nothing ? begin
        f0 = fwhm_estimate(img, stars; r=6)
        PSFModel(; profile=profile, fwhm=isfinite(f0) ? f0 : 3.0, beta=3.0)
    end : PSFModel(profile, psf0.fwhm, psf0.ellipticity, psf0.angle, profile === :moffat ? max(psf0.beta, 1.05) : psf0.beta,
                   psf0.trail, psf0.trail_angle)
    fit_trail && base.trail == 0 && throw(ArgumentError("fit_trail needs a start trail in psf0"))
    R = r === nothing ? max(3.0, 2base.fwhm) + base.trail / 2 : Float64(r)
    Rin = rin === nothing ? R + 3 : Float64(rin); Rout = rout === nothing ? R + 9 : Float64(rout)
    iso = isolation === nothing ? 2R : Float64(isolation)
    cr = max(2.0, 1.5base.fwhm + base.trail / 2)
    # star selection
    sel = Int[]; xs = Float64[]; ys = Float64[]; sk = Float64[]; σs = Float64[]; F0 = Float64[]
    # spatial grid of all entries (cell = isolation radius) for the isolation test
    cell = max(iso, 1.0)
    grid = Dict{Tuple{Int,Int},Vector{Int}}()
    for (k, s) in enumerate(stars)
        push!(get!(grid, (floor(Int, s[1] / cell), floor(Int, s[2] / cell)), Int[]), k)
    end
    function crowded(s)
        gx, gy = floor(Int, s[1] / cell), floor(Int, s[2] / cell)
        for a in gx-1:gx+1, b in gy-1:gy+1, k in get(grid, (a, b), Int[])
            o = stars[k]
            0 < hypot(o[1] - s[1], o[2] - s[2]) < iso && return true
        end
        return false
    end
    for (k, s) in enumerate(stars)
        length(sel) >= nmax && break
        iso > 0 && crowded(s) && continue
        c = centroid(img, s[1], s[2]; r=cr, maxshift=max(cr, 3.0))
        c.status === :ok || continue
        (c.x - Rout < 1 || c.y - Rout < 1 || c.x + Rout > nx || c.y + Rout > ny) && continue
        box = [img[i, j] for j in floor(Int, c.y - R):ceil(Int, c.y + R), i in floor(Int, c.x - R):ceil(Int, c.x + R)
               if hypot(i - c.x, j - c.y) <= R]
        maximum(box) >= saturation && continue
        ring = [img[i, j] for j in floor(Int, c.y - Rout):ceil(Int, c.y + Rout), i in floor(Int, c.x - Rout):ceil(Int, c.x + Rout)
                if Rin <= hypot(i - c.x, j - c.y) <= Rout]
        b, σb = robust_stats(ring)
        a = aperture(img, c.x, c.y; r=R, rin=Rin, rout=Rout, gain=gain)
        (isfinite(a.flux) && a.flux > 0) || continue
        push!(sel, k); push!(xs, c.x); push!(ys, c.y); push!(sk, b); push!(σs, σb); push!(F0, a.flux)
    end
    isempty(sel) && error("fit_psf: no usable star (centroid, edge, saturation or isolation)")
    n = length(sel)
    # pixels per star
    pix = [Tuple{Int,Int,Float64}[] for _ in 1:n]
    for s in 1:n, j in floor(Int, ys[s] - R):ceil(Int, ys[s] + R), i in floor(Int, xs[s] - R):ceil(Int, xs[s] + R)
        v = img[i, j]
        (isfinite(v) && hypot(i - xs[s], j - ys[s]) <= R) && push!(pix[s], (i, j, v - sk[s]))
    end
    shape = (ell=fit_ellipticity, beta=fit_beta && profile === :moffat, trail=fit_trail)
    q0 = [log(base.fwhm)]
    if shape.ell
        e0 = max(base.ellipticity, 0.0) / 0.9
        εn = atanh(min(e0, 0.99)); push!(q0, εn * cosd(2base.angle), εn * sind(2base.angle))
    end
    shape.beta && push!(q0, log(base.beta - 1))
    shape.trail && push!(q0, base.trail, base.trail_angle)
    ns = length(q0)
    for s in 1:n
        push!(q0, F0[s], xs[s], ys[s])
    end
    # variances: first from the data, then from the model
    var = [[σs[s]^2 + max(v, 0.0) / gain for (_, _, v) in pix[s]] for s in 1:n]
    offs = cumsum([0; length.(pix)])                    # rows of star s: offs[s]+1:offs[s+1]
    blockres!(out, e, s, F, x, y) = _blockres!(out, e, pix[s], var[s], F, x, y)
    function resid(q)
        pm, _ = _psf_from_params(q, profile, shape, base)
        e = _PSFEval(pm)
        r = Vector{Float64}(undef, offs[end])
        for s in 1:n
            blockres!(view(r, offs[s]+1:offs[s+1]), e, s, q[ns+3s-2], q[ns+3s-1], q[ns+3s])
        end
        return r
    end
    # block-sparse Jacobian: shape columns by finite differences over all pixels, star columns only on their box
    function jac(q, r)
        J = zeros(length(r), length(q))
        qq = copy(q)
        for k in 1:ns
            h = 1e-6 * max(abs(q[k]), 1e-2)
            qq[k] = q[k] + h; J[:, k] .= (resid(qq) .- r) ./ h; qq[k] = q[k]
        end
        pm, _ = _psf_from_params(q, profile, shape, base)
        e = _PSFEval(pm)
        h = 1e-4
        for s in 1:n
            rows = offs[s]+1:offs[s+1]
            F, x, y = q[ns+3s-2], q[ns+3s-1], q[ns+3s]
            for (t, (i, j, _)) in enumerate(pix[s])
                J[rows[t], ns+3s-2] = -_pixel(e, i - x, j - y) / sqrt(var[s][t])
            end
            bx = blockres!(Vector{Float64}(undef, length(rows)), e, s, F, x + h, y)
            by = blockres!(Vector{Float64}(undef, length(rows)), e, s, F, x, y + h)
            J[rows, ns+3s-1] .= (bx .- view(r, rows)) ./ h
            J[rows, ns+3s] .= (by .- view(r, rows)) ./ h
        end
        return J
    end
    fit = _levmar(resid, q0; jac=jac)
    # second pass with the variance of the model
    let pm = first(_psf_from_params(fit.p, profile, shape, base)), e = _PSFEval(pm), q = fit.p
        for s in 1:n
            F, x, y = q[ns+3s-2], q[ns+3s-1], q[ns+3s]
            var[s] .= [σs[s]^2 + max(F * _pixel(e, i - x, j - y), 0.0) / gain for (i, j, _) in pix[s]]
        end
    end
    fit = _levmar(resid, fit.p; jac=jac)
    psf, _ = _psf_from_params(fit.p, profile, shape, base)
    npx = sum(length, pix)
    dof = max(npx - length(fit.p), 1)
    P = fit.p
    return (psf=psf, x=[P[ns+3s-1] for s in 1:n], y=[P[ns+3s] for s in 1:n], flux=[P[ns+3s-2] for s in 1:n], sky=sk,
            chi2=fit.S / dof, used=sel)
end

# ---------------------------------------------------------------------------------------------
# PSF photometry of one target (with neighbours)
# ---------------------------------------------------------------------------------------------

"""
    psf_photometry(img, x, y, psf; r=nothing, rin=nothing, rout=nothing, gain=1.0, fit_position=true,
                   maxshift=nothing, neighbours=(), sky=nothing)
        -> (flux, σflux, x, y, sky, σsky, chi2, npix, status, nflux, nσflux, nx, ny)

PSF-fitting photometry of a source at `(x, y)` with a fixed profile `psf` ([`PSFModel`](@ref), e.g. from
[`fit_psf`](@ref) on the comparison stars of the same frame).

The model ``\\mathrm{sky} + \\sum_k F_k\\,P(x - x_k, y - y_k)`` is fitted by weighted least squares to the pixels within
`r` (default `max(3, 2·FWHM) + trail/2`) of the target and of each `neighbours` position (a list of `(x, y)`), so
stars blended with the target are fitted simultaneously instead of being added to its flux. The weights
``1/(σ_\\mathrm{sky}^2 + m/g)`` (model `m`, `gain` g in e⁻/ADU) make this the optimal, PSF-weighted extraction
[Stetson1987, Naylor1998](@cite): faint, sky-limited sources gain S/N compared with a plain aperture
([`aperture`](@ref)). The sky is the robust median of the annulus `rin … rout` around the target (defaults
`r + 3`, `r + 9`), or given as `sky = (level, σ)`; non-finite pixels (masks) are skipped, and the fit also works
when part of the box falls off the image.

With `fit_position = true` all positions are fitted (fluxes solved linearly at each step: variable projection); if a
source moves more than `maxshift` (default the FWHM) the fit is repeated with the positions fixed and `status` is
`:fixed`. Use `fit_position = false` for a target that may fade to nothing (occultations): then only the fluxes are
fitted, a linear problem with a unique solution.

`flux` is the total flux of the PSF (an infinite aperture, see [`enclosed_fraction`](@ref)); `σflux` from the
covariance of the fit plus the error of the sky level. `chi2` is the reduced χ², `status` `:ok`, `:fixed` or
`:edge` (no usable pixels; NaN results). `nflux`, `nσflux`, `nx`, `ny` hold the neighbours' results.
"""
function psf_photometry(img::AbstractMatrix, x, y, psf::PSFModel; r=nothing, rin=nothing, rout=nothing, gain=1.0,
                        fit_position::Bool=true, maxshift=nothing, neighbours=(), sky=nothing)
    nb = collect(neighbours)
    m = 1 + length(nb)
    nan = (flux=NaN, σflux=NaN, x=Float64(x), y=Float64(y), sky=NaN, σsky=NaN, chi2=NaN, npix=0, status=:edge,
           nflux=fill(NaN, m - 1), nσflux=fill(NaN, m - 1), nx=Float64[p[1] for p in nb], ny=Float64[p[2] for p in nb])
    nxi, nyi = size(img)
    (isfinite(x) && isfinite(y) && 0.5 <= x <= nxi + 0.5 && 0.5 <= y <= nyi + 0.5) || return nan
    R = r === nothing ? max(3.0, 2psf.fwhm) + psf.trail / 2 : Float64(r)
    Rin = rin === nothing ? R + 3 : Float64(rin); Rout = rout === nothing ? R + 9 : Float64(rout)
    ms = maxshift === nothing ? psf.fwhm : Float64(maxshift)
    # sky
    if sky === nothing
        ring = Float64[]
        for j in max(1, floor(Int, y - Rout)):min(nyi, ceil(Int, y + Rout)),
            i in max(1, floor(Int, x - Rout)):min(nxi, ceil(Int, x + Rout))
            v = img[i, j]
            (isfinite(v) && Rin <= hypot(i - x, j - y) <= Rout) && push!(ring, v)
        end
        length(ring) < 10 && return nan
        s, σs = robust_stats(ring); nsky = length(ring)
    else
        s, σs = Float64(sky[1]), Float64(sky[2]); nsky = typemax(Int)
    end
    px0 = vcat(Float64(x), Float64[p[1] for p in nb]); py0 = vcat(Float64(y), Float64[p[2] for p in nb])
    # pixels within R of any source
    I = Int[]; J = Int[]; d = Float64[]
    lo_i = max(1, floor(Int, minimum(px0) - R)); hi_i = min(nxi, ceil(Int, maximum(px0) + R))
    lo_j = max(1, floor(Int, minimum(py0) - R)); hi_j = min(nyi, ceil(Int, maximum(py0) + R))
    for j in lo_j:hi_j, i in lo_i:hi_i
        v = img[i, j]
        isfinite(v) || continue
        any(k -> hypot(i - px0[k], j - py0[k]) <= R, 1:m) || continue
        push!(I, i); push!(J, j); push!(d, v - s)
    end
    npix = length(d)
    npix > m + 2 || return nan
    e = _PSFEval(psf)
    design(px, py) = [_pixel(e, I[q] - px[k], J[q] - py[k]) for q in 1:npix, k in 1:m]
    function solve(A, w)
        AW = A .* w
        H = A' * AW
        F = try
            H \ (AW' * d)
        catch
            fill(NaN, m)
        end
        return F, H
    end
    w = 1 ./ (σs^2 .+ max.(d, 0.0) ./ gain)
    px, py = copy(px0), copy(py0)
    status = :ok
    A = design(px, py)
    F, H = solve(A, w)
    for _ in 1:2
        w .= 1 ./ (σs^2 .+ max.(A * F, 0.0) ./ gain)
        F, H = solve(A, w)
    end
    if fit_position
        vp = p -> begin
            Ap = design(p[1:m], p[m+1:end])
            Fp, _ = solve(Ap, w)
            sqrt.(w) .* (d .- Ap * Fp)
        end
        ok = true
        for _ in 1:2
            fit = _levmar(vp, vcat(px, py); maxiter=30)
            pn, qn = fit.p[1:m], fit.p[m+1:end]
            if any(k -> hypot(pn[k] - px0[k], qn[k] - py0[k]) > ms, 1:m) || any(!isfinite, fit.p)
                ok = false; break
            end
            px, py = pn, qn
            A = design(px, py); F, H = solve(A, w)
            w .= 1 ./ (σs^2 .+ max.(A * F, 0.0) ./ gain)
            F, H = solve(A, w)
        end
        if !ok
            status = :fixed
            px, py = copy(px0), copy(py0)
            A = design(px, py); F, H = solve(A, w)
            for _ in 1:2
                w .= 1 ./ (σs^2 .+ max.(A * F, 0.0) ./ gain)
                F, H = solve(A, w)
            end
        end
    end
    all(isfinite, F) || return nan
    res = d .- A * F
    # covariance: fluxes (and positions if they were fitted)
    C = if fit_position && status === :ok
        f = p -> sqrt.(w) .* (d .- design(p[m+1:2m], p[2m+1:end]) * p[1:m])
        p = vcat(F, px, py)
        Jm = _jacobian(f, p, f(p))
        try inv(Jm' * Jm) catch; fill(NaN, 3m, 3m) end
    else
        try inv(H) catch; fill(NaN, m, m) end
    end
    # sky-level error: dF/ds = -H⁻¹ Aᵀ W 1
    dFds = -(try H \ (A' * w) catch; fill(NaN, m) end)
    σmean2 = nsky == typemax(Int) ? 0.0 : σs^2 / nsky
    σF = [sqrt(max(C[k, k], 0.0) + dFds[k]^2 * σmean2) for k in 1:m]
    npar = m * (fit_position && status === :ok ? 3 : 1)
    chi2 = sum(w .* res .^ 2) / max(npix - npar, 1)
    return (flux=F[1], σflux=σF[1], x=px[1], y=py[1], sky=s, σsky=σs, chi2=chi2, npix=npix, status=status,
            nflux=F[2:end], nσflux=σF[2:end], nx=px[2:end], ny=py[2:end])
end

# FWHM-only refit of a PSF on given star positions (golden-section search on the summed χ² of fixed-position fits)
function _refit_fwhm(img, p::PSFModel, stars; gain=1.0, rin=nothing, rout=nothing, span=1.6, iters=14)
    R = max(3.0, 2p.fwhm) + p.trail / 2
    χ(f) = begin
        q = PSFModel(p.profile, f, p.ellipticity, p.angle, p.beta, p.trail, p.trail_angle)
        tot = 0.0; n = 0
        for s in stars
            ph = psf_photometry(img, s[1], s[2], q; r=R, rin=rin, rout=rout, gain=gain, fit_position=false)
            isfinite(ph.chi2) && (tot += ph.chi2 * (ph.npix - 1); n += 1)
        end
        n == 0 ? Inf : tot
    end
    a, b = p.fwhm / span, p.fwhm * span
    g = (sqrt(5) - 1) / 2
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = χ(c), χ(d)
    isfinite(fc) || return p
    for _ in 1:iters
        if fc < fd
            b, d, fd = d, c, fc; c = b - g * (b - a); fc = χ(c)
        else
            a, c, fc = c, d, fd; d = a + g * (b - a); fd = χ(d)
        end
    end
    return PSFModel(p.profile, (a + b) / 2, p.ellipticity, p.angle, p.beta, p.trail, p.trail_angle)
end

"""
    curve_of_growth(img, stars; radii=1:0.5:15, rin=nothing, rout=nothing, gain=1.0)
        -> (radii, fraction, σ)

Empirical curve of growth: aperture flux ([`aperture`](@ref)) of each star in `stars` (positions, centroided first)
as a function of the radius, normalised to the flux in the largest radius, median over the stars, with the robust
scatter `σ`. The sky annulus is fixed for all radii (defaults `rmax + 3 … rmax + 9`). `-2.5 log10(fraction[i])` is
the aperture correction from `radii[i]` to `maximum(radii)`; compare with [`enclosed_fraction`](@ref) of a fitted
PSF to check its wings [Howell1989](@cite).
"""
function curve_of_growth(img::AbstractMatrix, stars; radii=1:0.5:15, rin=nothing, rout=nothing, gain=1.0)
    rr = collect(Float64, radii)
    rmax = maximum(rr)
    Rin = rin === nothing ? rmax + 3 : Float64(rin); Rout = rout === nothing ? rmax + 9 : Float64(rout)
    rows = Vector{Vector{Float64}}()
    for s in stars
        c = centroid(img, s[1], s[2]; r=4)
        c.status === :ok || continue
        f = [aperture(img, c.x, c.y; r=ri, rin=Rin, rout=Rout, gain=gain).flux for ri in rr]
        (all(isfinite, f) && f[end] > 0) || continue
        push!(rows, f ./ f[end])
    end
    isempty(rows) && return (radii=rr, fraction=fill(NaN, length(rr)), σ=fill(NaN, length(rr)))
    M = reduce(hcat, rows)
    frac = [median(M[i, :]) for i in eachindex(rr)]
    σ = [1.4826 * median(abs.(M[i, :] .- frac[i])) for i in eachindex(rr)]
    return (radii=rr, fraction=frac, σ=σ)
end
