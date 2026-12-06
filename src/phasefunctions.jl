# Phase functions with an opposition surge, and their fit to sparse photometry from several surveys: one zero point
# per group (station × band), extra scatter per group, model comparison, χ² profile of the surge width.
#
# Started 2026-12-06 for the opposition-surge study of Centaurs and TNOs (work/opposition/PLAN.md, M1/M2).

"""
    PhaseFunction

Reduced magnitude as a function of the solar phase angle α [deg]: [`LinearPhase`](@ref),
[`ExpLinearPhase`](@ref), [`ShevchenkoPhase`](@ref), [`HGPhase`](@ref). Evaluate with
[`phase_function`](@ref), fit with [`fit_phase_model`](@ref).
"""
abstract type PhaseFunction end

"""
    LinearPhase()

``m(α) = H + β α``: the linear phase curve of distant objects at small phase angles (β in mag/deg).
"""
struct LinearPhase <: PhaseFunction end

"""
    ExpLinearPhase()

``m(α) = H - a\\,e^{-α/d} + β α``: a linear phase curve with an exponential opposition surge of amplitude `a` [mag]
(brightening at α = 0 above the linear extrapolation) and half-width scale `d` [deg]; widely used for the opposition
effect of asteroids and satellites (e.g. [Belskaya2000](@cite)). The magnitude at α = 0 is ``H - a``.
"""
struct ExpLinearPhase <: PhaseFunction end

"""
    ShevchenkoPhase()

``m(α) = H - a/(1 + α) + b α`` with α in degrees [Shevchenko1996](@cite): a non-linear opposition term with a fixed
shape; the magnitude at α = 0 is ``H - a``.
"""
struct ShevchenkoPhase <: PhaseFunction end

"""
    HGPhase()

The IAU H, G system [Bowell1989](@cite): ``m(α) = H - 2.5 \\log_{10}[(1 - G)Φ_1(α) + G Φ_2(α)]`` with
``Φ_1 = \\exp(-3.33 \\tan^{0.63}(α/2))``, ``Φ_2 = \\exp(-1.87 \\tan^{1.22}(α/2))``. Meant for asteroids at phase angles
of several degrees; not a model of the narrow surges of distant objects.
"""
struct HGPhase <: PhaseFunction end

_pnames(::LinearPhase) = (:H, :beta)
_pnames(::ExpLinearPhase) = (:H, :a, :beta, :d)
_pnames(::ShevchenkoPhase) = (:H, :a, :b)
_pnames(::HGPhase) = (:H, :G)
_nonlinear(::PhaseFunction) = nothing
_nonlinear(::ExpLinearPhase) = :d
_nonlinear(::HGPhase) = :G

_hg_phi(α) = (t = tand(α / 2); (exp(-3.33 * t^0.63), exp(-1.87 * t^1.22)))

"""
    phase_function(model, α, params) -> magnitudes

Evaluate a [`PhaseFunction`](@ref) at the phase angles `α` [deg] with `params` a NamedTuple or Dict with the
model's parameters (`(H=…, beta=…)`, `(H=…, a=…, d=…, beta=…)`, `(H=…, a=…, b=…)`, `(H=…, G=…)`), e.g. the
`params` of a [`fit_phase_model`](@ref) result.
"""
phase_function(::LinearPhase, α, p) = p[:H] .+ p[:beta] .* α
phase_function(::ExpLinearPhase, α, p) = p[:H] .- p[:a] .* exp.(-α ./ p[:d]) .+ p[:beta] .* α
phase_function(::ShevchenkoPhase, α, p) = p[:H] .- p[:a] ./ (1 .+ α) .+ p[:b] .* α
phase_function(::HGPhase, α, p) = map(x -> (f = _hg_phi(x); p[:H] - 2.5log10((1 - p[:G]) * f[1] + p[:G] * f[2])), α)

# design for fixed nonlinear parameter θ: columns of the linear parameters (named) and a fixed term
function _phase_design(::LinearPhase, α, θ)
    return hcat(ones(length(α)), α), (:H, :beta), zeros(length(α))
end
function _phase_design(::ExpLinearPhase, α, d)
    return hcat(ones(length(α)), -exp.(-α ./ d), α), (:H, :a, :beta), zeros(length(α))
end
function _phase_design(::ShevchenkoPhase, α, θ)
    return hcat(ones(length(α)), -1 ./ (1 .+ α), α), (:H, :a, :b), zeros(length(α))
end
function _phase_design(::HGPhase, α, G)
    c = [(f = _hg_phi(x); -2.5log10((1 - G) * f[1] + G * f[2])) for x in α]
    return reshape(ones(length(α)), :, 1), (:H,), c
end

"""
    rotation_sigma(amplitude) -> σ

Root-mean-square magnitude variation of a sinusoidal light curve of peak-to-peak `amplitude`: ``A / (2\\sqrt 2)``. Add
it in quadrature to the photometric errors when the rotation is not modelled: `σ = hypot.(err, rotation_sigma(A))`.
"""
rotation_sigma(A::Real) = A / (2sqrt(2))

"""
    PhaseFit

Result of [`fit_phase_model`](@ref): `model`; `params` and `errors` (Dicts by parameter name, plus `:H0` = the
model's magnitude at α = 0); `offsets` and `offset_errs` per group relative to the reference group `ref`; `extra`
(per group: the extra scatter [mag] added in quadrature, or with `scale = true` the error scale factor); `keep` (points used after clipping), `σeff` (errors used),
`residuals`, `chi2` and `chi2_red`, `n` points, `k` parameters, `bic` = χ² + k ln n; for models with a non-linear
parameter its χ² `profile` = (grid, χ²) and `interval` (Δχ² ≤ 1); `boot` (bootstrap parameter samples, rows) if
requested.
"""
struct PhaseFit
    model::PhaseFunction
    params::Dict{Symbol,Float64}
    errors::Dict{Symbol,Float64}
    offsets::Dict{String,Float64}
    offset_errs::Dict{String,Float64}
    extra::Dict{String,Float64}
    ref::String
    keep::BitVector
    σeff::Vector{Float64}
    residuals::Vector{Float64}
    chi2::Float64
    chi2_red::Float64
    n::Int
    k::Int
    bic::Float64
    profile::Union{Nothing,NamedTuple}
    interval::Union{Nothing,Tuple{Float64,Float64}}
    boot::Union{Nothing,Matrix{Float64}}
    boot_names::Vector{Symbol}
end

function Base.show(io::IO, f::PhaseFit)
    print(io, "PhaseFit(", nameof(typeof(f.model)), ": ")
    print(io, join([@sprintf("%s = %.4f ± %.4f", k, f.params[k], get(f.errors, k, NaN))
                    for k in (_pnames(f.model)..., :H0)], ", "))
    @printf(io, "; %d points, χ²_red %.2f, BIC %.1f)", f.n, f.chi2_red, f.bic)
end

# one weighted least-squares solve at fixed θ: model columns + group offsets (+ forced a = 0 for the surge models)
function _phase_solve(model, α, m, w, labels, others, θ; positive=true)
    X, names, c = _phase_design(model, α, θ)
    G = isempty(others) ? zeros(length(α), 0) : reduce(hcat, [Float64.(labels .== g) for g in others])
    A = hcat(X, G)
    coef, C, χ2 = _wls(A, m .- c, w)
    ia = findfirst(==(:a), names)
    if positive && ia !== nothing && coef[ia] < 0
        keepcols = setdiff(1:size(A, 2), ia)
        cr, Cr, χ2 = _wls(A[:, keepcols], m .- c, w)
        coef = zeros(size(A, 2)); coef[keepcols] = cr
        C = zeros(size(A, 2), size(A, 2)); C[keepcols, keepcols] = Cr
    end
    return coef, C, χ2, names, A * coef .+ c
end

function _phase_grid(model::ExpLinearPhase, α, grid)
    grid !== nothing && return collect(Float64, grid)
    amax = maximum(α); lo = max(0.005, minimum(α) / 2)          # narrower surges are unconstrained by the data
    return exp.(range(log(lo), log(max(2amax, 4lo)); length=60))
end
_phase_grid(::HGPhase, α, grid) = grid === nothing ? collect(range(-0.25, 1.0; length=51)) : collect(Float64, grid)

# minimise χ² over the non-linear parameter: grid, then golden-section refinement around the best grid point
function _phase_minimise(model, α, m, w, labels, others, grid, positive)
    nl = _nonlinear(model)
    nl === nothing && return (θ=nothing, profile=nothing)
    g = _phase_grid(model, α, grid)
    χ = [_phase_solve(model, α, m, w, labels, others, θ; positive=positive)[3] for θ in g]
    i = argmin(χ)
    lo, hi = g[max(1, i - 1)], g[min(length(g), i + 1)]
    f(θ) = _phase_solve(model, α, m, w, labels, others, θ; positive=positive)[3]
    φ = (sqrt(5) - 1) / 2
    a, b = lo, hi
    x1, x2 = b - φ * (b - a), a + φ * (b - a); f1, f2 = f(x1), f(x2)
    for _ in 1:40
        f1 < f2 ? (b = x2; x2 = x1; f2 = f1; x1 = b - φ * (b - a); f1 = f(x1)) :
                  (a = x1; x1 = x2; f1 = f2; x2 = a + φ * (b - a); f2 = f(x2))
    end
    θ = f1 < f2 ? x1 : x2
    χ[i] < f(θ) && (θ = g[i])
    return (θ=θ, profile=(grid=g, chi2=χ))
end

# extra scatter s per group such that Σ r²/(σ² + s²) = n_g − p_g (s = 0 if the group is already consistent)
function _extra_scatter(r, σ, dof)
    f(s) = sum(r .^ 2 ./ (σ .^ 2 .+ s^2)) - dof
    f(0.0) <= 0 && return 0.0
    lo, hi = 0.0, max(3std(r), 1e-3)
    while f(hi) > 0; hi *= 2; end
    for _ in 1:60
        mid = (lo + hi) / 2
        f(mid) > 0 ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2
end

"""
    fit_phase_model(model, α, mred; σ=nothing, groups=nothing, ref=nothing, extra=false, scale=false, clip=3.0, maxiter=10,
                    positive=true, fixed=nothing, grid=nothing, like=nothing, nboot=0, rng=Random.default_rng())
        -> PhaseFit

Fit a [`PhaseFunction`](@ref) to reduced magnitudes `mred` ([`reduced_magnitude`](@ref)) at phase angles `α` [deg].

- `groups`: one label per point (e.g. `"F52/Pw"`, station/band, possibly × apparition, see
  [`photometry_groups`](@ref)); each group except `ref` (default: the most numerous) gets a free zero point, so
  surveys with different bands and calibrations are combined without colour transformations. `H` refers to `ref`.
- `σ`: errors per point (default 1); `extra = true` adds a scatter per group in quadrature, estimated such that the
  group's reduced χ² is 1 (unreported errors, rotation, calibration noise); `scale = true` instead multiplies each
  group's errors by the factor that makes its reduced χ² 1 (also for overestimated errors); iterated with the
  clipping.
- `clip`: points beyond `clip`·σ (σ scaled by √max(χ²_red, 1)) are dropped, iteratively.
- Models with a non-linear parameter (`d` of [`ExpLinearPhase`](@ref), `G` of [`HGPhase`](@ref)) are solved by
  weighted least squares on a grid of that parameter (`grid`; default 0.005° … 2 α_max for `d`) refined by
  golden-section search; the χ² `profile` and the Δχ² ≤ 1 `interval` describe how well it is determined (the surge
  width of distant objects often is not). The default `d` grid starts at half the smallest observed phase angle. `fixed = (d = 0.1,)` fixes it instead.
- `positive = true` keeps the surge amplitude `a ≥ 0` (else the fit falls back to `a = 0`); `positive = false`
  gives the unconstrained `a ± σ_a`, e.g. for an upper limit at a fixed width.
- `like`: another `PhaseFit` whose points (`keep`) and errors (`σeff`) are reused without new clipping or extra
  scatter, so that χ² and BIC of two models are comparable (`fit2.bic − fit1.bic`).
- `nboot`: bootstrap resamples (points drawn with replacement, same settings, no re-clipping) → `boot`, e.g.
  for the distribution of `a` and `d`.

Errors of the linear parameters come from the covariance scaled by √max(χ²_red, 1), at the best non-linear
parameter (conditional errors; use the bootstrap or the profile for marginal ones).

A free surge fit always finds *some* brightening: with `d` free it can fit the noise of the few points at the
smallest phase angles (a narrow spurious surge). Judge a detection by the model comparison
(`fit_phase_model(LinearPhase(), α, mred; like=surge_fit).bic − surge_fit.bic`, ≳ 6–10 for a clear preference)
and the bootstrap, not by `a/σ_a` alone.
"""
function fit_phase_model(model::PhaseFunction, α::AbstractVector{<:Real}, mred::AbstractVector{<:Real}; σ=nothing,
                         groups=nothing, ref=nothing, extra::Bool=false, scale::Bool=false, clip::Real=3.0,
                         maxiter::Integer=10,
                         positive::Bool=true, fixed=nothing, grid=nothing, like=nothing, nboot::Integer=0,
                         rng=Random.default_rng())
    n = length(α); length(mred) == n || throw(DimensionMismatch("α and mred differ in length"))
    α = Float64.(α); m = Float64.(mred)
    σ0 = σ === nothing ? ones(n) : Float64.(collect(σ))
    length(σ0) == n || throw(DimensionMismatch("σ has the wrong length"))
    all(>(0), σ0) || throw(ArgumentError("σ must be positive"))
    labels = groups === nothing ? fill("all", n) : string.(collect(groups))
    ug = unique(labels)
    ref = ref === nothing ? ug[argmax([count(==(g), labels) for g in ug])] : string(ref)
    ref in ug || throw(ArgumentError("reference group $ref not present"))
    others = filter(!=(ref), ug)
    nl = _nonlinear(model)
    θfix = fixed === nothing ? nothing : Float64(fixed[nl])
    np = length(_pnames(model)) - (θfix === nothing ? 0 : (nl === nothing ? 0 : 1))
    # points and errors
    keep = like === nothing ? trues(n) : copy(like.keep)
    σe = like === nothing ? copy(σ0) : copy(like.σeff)
    ex = Dict(g => 0.0 for g in ug)
    extra && scale && throw(ArgumentError("use either extra or scale"))
    solve(k, θ) = _phase_solve(model, α[k], m[k], 1 ./ σe[k] .^ 2, labels[k], others, θ; positive=positive)
    best(k) = θfix !== nothing || nl === nothing ? (θ=θfix, profile=nothing) :
              _phase_minimise(model, α[k], m[k], 1 ./ σe[k] .^ 2, labels[k], others, grid, positive)
    local opt, coef, C, χ2, names
    for it in 1:(like === nothing ? maxiter : 1)
        # every group needs points
        all(g -> any(keep .& (labels .== g)), ug) || throw(ArgumentError("a group has no points left"))
        opt = best(keep)
        coef, C, χ2, names, _ = solve(keep, opt.θ)
        like === nothing || break
        # full model for all points
        X, _, c = _phase_design(model, α, opt.θ)
        G = isempty(others) ? zeros(n, 0) : reduce(hcat, [Float64.(labels .== g) for g in others])
        r = m .- (hcat(X, G) * coef .+ c)
        if extra || scale
            for g in ug
                kg = keep .& (labels .== g)
                ng = count(kg)
                dofg = max(ng * (1 - (np + length(others)) / count(keep)), 1.0)
                ex[g] = ng <= 2 ? (scale ? 1.0 : 0.0) :
                        scale ? sqrt(sum(abs2, r[kg] ./ σ0[kg]) / dofg) : _extra_scatter(r[kg], σ0[kg], dofg)
            end
            σe = scale ? [σ0[i] * ex[labels[i]] for i in 1:n] : [hypot(σ0[i], ex[labels[i]]) for i in 1:n]
            opt = best(keep); coef, C, χ2, names, _ = solve(keep, opt.θ)
            X, _, c = _phase_design(model, α, opt.θ)
            r = m .- (hcat(X, G) * coef .+ c)
        end
        dof = count(keep) - length(coef) - (nl !== nothing && θfix === nothing ? 1 : 0)
        dof > 0 || throw(ArgumentError("too few points"))
        s = sqrt(max(χ2 / dof, 1.0))
        knew = abs.(r ./ σe) .< clip * s
        for g in ug                                   # never empty a group by clipping
            any(knew .& (labels .== g)) || (knew[labels .== g] .= keep[labels .== g])
        end
        knew == keep && break
        keep = knew
    end
    X, _, c = _phase_design(model, α, opt.θ)
    G = isempty(others) ? zeros(n, 0) : reduce(hcat, [Float64.(labels .== g) for g in others])
    res = m .- (hcat(X, G) * coef .+ c)
    nfree = length(coef) - (positive && :a in names && coef[findfirst(==(:a), names)] == 0 ? 1 : 0) +
            (nl !== nothing && θfix === nothing ? 1 : 0)
    nk = count(keep)
    dof = max(nk - nfree, 1)
    χ2r = χ2 / dof
    e = sqrt.(max.(diag(C), 0.0) .* max(χ2r, 1.0))
    params = Dict{Symbol,Float64}(); errs = Dict{Symbol,Float64}()
    for (i, p) in enumerate(names)
        params[p] = coef[i]; errs[p] = e[i]
    end
    :a in _pnames(model) && !haskey(params, :a) && (params[:a] = 0.0; errs[:a] = 0.0)
    prof = nothing; intv = nothing
    if nl !== nothing
        params[nl] = opt.θ
        if opt.profile !== nothing
            prof = opt.profile
            ok = prof.chi2 .<= minimum(prof.chi2) + max(χ2r, 1.0)
            intv = (minimum(prof.grid[ok]), maximum(prof.grid[ok]))
            errs[nl] = NaN
        else
            errs[nl] = 0.0
        end
    end
    params[:H0] = phase_function(model, 0.0, params)
    errs[:H0] = haskey(params, :a) ? sqrt(max(errs[:H]^2 + errs[:a]^2 - 2C[1, 2] * max(χ2r, 1.0) *
                                          (names[2] == :a ? 1 : 0), 0.0)) : errs[:H]
    offs = Dict{String,Float64}(ref => 0.0); offe = Dict{String,Float64}(ref => 0.0)
    for (j, g) in enumerate(others)
        offs[g] = coef[length(names)+j]; offe[g] = e[length(names)+j]
    end
    boot = nothing; bnames = Symbol[]
    if nboot > 0
        bnames = collect(_pnames(model))
        idx = findall(keep)
        boot = fill(NaN, nboot, length(bnames))
        for b in 1:nboot
            sel = idx[rand(rng, 1:length(idx), length(idx))]
            all(g -> any(labels[sel] .== g), ug) || continue
            kb = falses(n); w = zeros(n)
            for i in sel; kb[i] = true; w[i] += 1; end
            ob = θfix !== nothing || nl === nothing ? (θ=θfix,) :
                 _phase_minimise(model, α[kb], m[kb], w[kb] ./ σe[kb] .^ 2, labels[kb], others, grid, positive)
            cb, _, _, nb, _ = _phase_solve(model, α[kb], m[kb], w[kb] ./ σe[kb] .^ 2, labels[kb], others, ob.θ;
                                           positive=positive)
            pb = Dict(p => cb[i] for (i, p) in enumerate(nb))
            nl !== nothing && (pb[nl] = ob.θ)
            boot[b, :] = [get(pb, p, 0.0) for p in bnames]
        end
    end
    return PhaseFit(model, params, errs, offs, offe, ex, ref, keep, σe, res, χ2, χ2r, nk, nfree,
                    χ2 + nfree * log(nk), prof, intv, boot, bnames)
end

"""
    apparitions(jd; gap=120) -> Vector{Int}

Apparition number (1, 2, …) of every observation: a new apparition starts after a gap of more than `gap` days
between consecutive observations (in time order; `jd` need not be sorted).
"""
function apparitions(jd::AbstractVector{<:Real}; gap::Real=120)
    o = sortperm(jd); id = zeros(Int, length(jd)); a = 1
    for (q, i) in enumerate(o)
        q > 1 && jd[i] - jd[o[q-1]] > gap && (a += 1)
        id[i] = a
    end
    return id
end

"""
    photometry_groups(ph; minn=15, maxround=0.3, require_err=false, stations=nothing, by_apparition=false)
        -> (use, label, table)

Select homogeneous subsets of MPC photometry (`ph` from [`fetch_mpc_photometry`](@ref) or any NamedTuple with `jd`,
`mag`, `band`, `rmsmag`, `stn`) for [`fit_phase_model`](@ref): groups are station × reported band (the raw MPC
band code, which also tells the report format: e.g. Pan-STARRS "Pw" with two decimals and errors vs the legacy
"w"/"G" rounded to 0.1 mag). A group is used if it has at least `minn` points, at most a fraction `maxround` of its
magnitudes are multiples of 0.1 mag (≈ 0.1 expected for two-decimal photometry), optionally all points have a
reported error (`require_err`) and its station is in `stations`. `by_apparition = true` splits the groups by
[`apparitions`](@ref) (a zero point per survey and apparition).

Returns `use` (Bool per observation), `label` ("stn/band" or "stn/band#app") and `table`, one NamedTuple per
group: `(label, n, frac_round, frac_err, used)`.
"""
function photometry_groups(ph; minn::Integer=15, maxround::Real=0.3, require_err::Bool=false, stations=nothing,
                           by_apparition::Bool=false)
    n = length(ph.jd)
    app = by_apparition ? apparitions(ph.jd) : ones(Int, n)
    label = [by_apparition ? "$(ph.stn[i])/$(ph.band[i])#$(app[i])" : "$(ph.stn[i])/$(ph.band[i])" for i in 1:n]
    use = falses(n)
    table = NamedTuple{(:label, :n, :frac_round, :frac_err, :used),Tuple{String,Int,Float64,Float64,Bool}}[]
    for g in unique(label)
        k = label .== g
        ng = count(k)
        fr = count(i -> abs(10ph.mag[i] - round(10ph.mag[i])) < 1e-6, findall(k)) / ng
        fe = count(i -> isfinite(ph.rmsmag[i]), findall(k)) / ng
        st = ph.stn[findfirst(k)]
        ok = ng >= minn && fr <= maxround && (!require_err || fe == 1) && (stations === nothing || st in stations)
        ok && (use[k] .= true)
        push!(table, (label=g, n=ng, frac_round=fr, frac_err=fe, used=ok))
    end
    sort!(table; by=t -> -t.n)
    return (use=use, label=label, table=table)
end
