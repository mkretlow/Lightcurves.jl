# (136108) Haumea: rotation period from four nights of CCD photometry (GR40RC, 2026), the period / double-period question
# and a Minor Planet Bulletin style light curve.
#
#   julia --project=examples examples/136108_haumea_rlc.jl > examples/output/136108_haumea_rlc/output.txt
#
# Data: examples/data/136108_haumea_gr40rc.csv — one row per 360-s frame: UT and light-time corrected JD, clear-filter
# magnitude on the Gaia G scale (ensemble of Gaia DR3 comparison stars), error, reduced magnitude, geometry, quality
# flag (reduced with Lightcurves.jl from the FITS frames; RC 16" f/8 + QHY600M, observer M. Kretlow).
# Figures in examples/output/136108_haumea_rlc/.

using Lightcurves, Printf, Statistics, Plots
ENV["GKSwstype"] = "100"
default(fontfamily="sans-serif", dpi=150, grid=true, gridalpha=0.15)
const OUT = mkpath(joinpath(@__DIR__, "output", "136108_haumea_rlc"))
const DATA = joinpath(@__DIR__, "data", "136108_haumea_gr40rc.csv")
section(s) = println("\n", "="^78, "\n", s, "\n", "="^78)
const OBJ = "(136108) Haumea"

section("1. Photometry: four nights, reduced magnitudes")
L = filter(l -> !startswith(l, '#'), readlines(DATA)); h = split(L[1], ','); R = [split(l, ',') for l in L[2:end]]
col(n) = [r[findfirst(==(n), h)] for r in R]
night = String.(col("night")); jd = parse.(Float64, col("jd_utc")); t = parse.(Float64, col("jd_lt"))
err = parse.(Float64, col("err")); mred = parse.(Float64, col("mag_reduced")); α = parse.(Float64, col("alpha_deg"))
flag = parse.(Int, col("flag"))
good = (flag .== 0) .& (err .< 0.1)
t, y, g, jdu, αg = t[good], mred[good], night[good], jd[good], α[good]
σ = hypot.(err[good], 0.004)                         # 4 mmag floor for the comparison-star ensemble
nights = sort(unique(g))
println("night        N  span [h]  median σ [mag]  α [°]")
for n in nights
    k = g .== n
    @printf("%s  %3d   %5.2f      %.4f      %.2f\n", n, count(k), 24 * (maximum(jdu[k]) - minimum(jdu[k])), median(σ[k]),
            median(αg[k]))
end
@printf("%d frames, time span %.1f d; reduced magnitudes m − 5 log10(rΔ), one zero point per night below\n", length(t),
        maximum(t) - minimum(t))
pn = plot(; layout=(length(nights), 1), size=(900, 210length(nights)), left_margin=8Plots.mm, legend=false)
for (k, n) in enumerate(nights)
    m = g .== n
    ut = 24 .* (jdu[m] .- floor(minimum(jdu[m]) - 0.5) .- 0.5)
    scatter!(pn, ut, y[m]; yerror=σ[m], subplot=k, ms=2.5, msw=0.3, yflip=true, ylabel="m − 5 log(rΔ)",
             title="$OBJ  $n", titlefontsize=9, xlabel=k == length(nights) ? "UT [h]" : "")
end
savefig(pn, joinpath(OUT, "nightly_lightcurves.png"))

section("2. Period search: FALC with one zero point per night, and GLS")
f = frequency_grid(t; fmin=24 / 12, fmax=24 / 2, oversample=20)
χ2, χ0 = falc(t, y, f; σ=σ, order=2, groups=g)
fg = frequency_grid(t; fmin=24 / 12, fmax=24 / 1.5, oversample=20)   # GLS down to 1.5 h, to include P/2
gl = gls(t, y .- [mean(y[g .== n]) for n in g], fg; σ=σ)
mins = sort([i for i in 2:length(f)-1 if χ2[i] < χ2[i-1] && χ2[i] <= χ2[i+1]]; by=i -> χ2[i])
dof = length(t) - (length(nights) + 4)
println("FALC (order 2), periods 2–12 h, $(length(f)) frequencies; deepest minima:")
for i in mins[1:6]
    @printf("   P = %8.5f h   χ²_red = %.2f\n", 24 / f[i], χ2[i] / dof)
end
P0 = 24 / f[mins[1]]
ihalf = argmin(abs.(fg .- 2 / (P0 / 24)))
@printf("GLS (periods 1.5–12 h): maximum at %.4f h (power %.3f); at P/2 = %.4f h the power is %.3f — a single sinusoid\n",
        24 / fg[argmax(gl)], maximum(gl), P0 / 2, gl[ihalf])
println("fits half the period of a double-peaked light curve")
savefig(plot(periodogramplot(f, χ0 .- χ2; kind=:falc, periods=[P0, P0 / 2, 2P0], title="$OBJ: FALC, order 2"),
             periodogramplot(fg, gl; kind=:gls, periods=[P0 / 2], title="GLS (single sinusoid)");
             layout=(2, 1), size=(1000, 650), left_margin=6Plots.mm), joinpath(OUT, "periodograms.png"))

section("3. Fourier order and the period with its error")
for r in fourier_order_scan(t, y, P0 / 24; σ=σ, groups=g, orders=1:5)
    @printf("order %d: χ²_red %.2f, amplitude %.3f, BIC %.1f\n", r.order, r.chi2_red, r.amplitude, r.bic)
end
pf = fit_period(t, y, P0 / 24; σ=σ, order=2, groups=g, labels=nights, object=OBJ)
println(pf)
@printf("P = %.5f ± %.5f h, amplitude %.2f mag; %.0f rotations covered\n", 24pf.period, 24pf.period_err, pf.amplitude,
        (maximum(t) - minimum(t)) / pf.period)
@printf("literature: 3.915341 ± 0.000005 h (Lellouch et al. 2010), 3.91531 ± 0.00005 h (Lockwood et al. 2014) → differences %.1fσ, %.1fσ\n",
        abs(24pf.period - 3.915341) / hypot(24pf.period_err, 0.000005), abs(24pf.period - 3.91531) / hypot(24pf.period_err, 0.00005))
savefig(plot(pf; residuals=true, left_margin=5Plots.mm), joinpath(OUT, "phased_lightcurve_mpb.png"))

section("4. Period or double period?")
yz = y .- pf.zero_points[pf.g]                      # nightly zero points removed
ph = fold(t, pf.period)
cover = sort(ph); gapmax = maximum(vcat(diff(cover), 1 - cover[end] + cover[1]))
@printf("phase coverage at P: largest gap %.3f of a rotation\n", gapmax)
f2 = lightcurve_fit(t, y, 2pf.period; σ=σ, order=4, groups=g, object=OBJ)
b1 = only(fourier_order_scan(t, y, pf.period; σ=σ, groups=g, orders=2:2)).bic
b2 = only(fourier_order_scan(t, y, 2pf.period; σ=σ, groups=g, orders=4:4)).bic
@printf("2P = %.4f h with order 4: χ²_red %.2f vs %.2f at P (order 2); BIC %.1f vs %.1f (ΔBIC = %+.1f, > 0 favours 2P)\n",
        48pf.period, f2.chi2_red, pf.chi2_red, b2, b1, b1 - b2)
# the same comparison with the errors scaled so that the fit at P has χ²_red = 1 (the reported errors are too small)
nn = length(t); dk = 2 * (4 - 2)                     # 2P with order 4 has four more Fourier coefficients
dχ = (b1 - b2) + dk * log(nn)
dbic_s = dχ / pf.chi2_red - dk * log(nn)
@printf("with the errors scaled by √χ²_red(P) = %.2f: ΔBIC = %+.1f\n", sqrt(pf.chi2_red), dbic_s)
psh = Dict()
for (P, lab) in ((pf.period, "P"), (2pf.period, "2P"))
    sh = split_halves(t, yz, P; σ=σ)
    ps = 1 - chi2_cdf(sh.chi2 / pf.chi2_red, sh.dof)       # errors scaled by the χ²_red of the fit at P
    psh[lab] = (sh.p, ps)
    @printf("split halves at %-2s: χ² = %6.1f for %2d bins, p = %.2g; with the errors scaled by √χ²_red(P): p = %.2g\n",
            lab, sh.chi2, sh.dof, sh.p, ps)
end
@printf("""
At P the two halves of the rotation differ strongly (p = %.1g): the light curve is double-peaked and P is the full
rotation, not a half. For the double period the evidence is weak: with the reported errors BIC favours 2P by %.1f,
but these errors are too small (χ²_red = %.2f at P); scaled to χ²_red = 1 the preference turns to %+.1f, and the two
halves of a 2P cycle differ only marginally (p = %.2g, %.2g with the scaled errors). P is adopted — an elongated,
fast-rotating body gives two maxima and two minima per rotation — in agreement with the literature.
""", psh["P"][1], b1 - b2, pf.chi2_red, dbic_s, psh["2P"][1], psh["2P"][2])
savefig(plot(splithalvesplot(t, yz, pf.period; σ=σ, title="split halves at P"),
             splithalvesplot(t, yz, 2pf.period; σ=σ, title="split halves at 2P"); layout=(2, 1), size=(900, 800),
             left_margin=5Plots.mm), joinpath(OUT, "split_halves.png"))
println("\nfigures: ", join(sort(filter(f -> endswith(f, ".png"), readdir(OUT))), ", "))
