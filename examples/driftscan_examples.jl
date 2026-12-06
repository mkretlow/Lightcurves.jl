# Drift-scan timing of asteroid occultations: three of J. Broughton's drift scans (Lutetia 2003, Lydia and Bilkis 2005;
# the example profiles distributed with his program Scanalyzer), measured automatically with driftscan_timing and
# compared with Scanalyzer's own measurements.
#
#   julia --project=examples examples/driftscan_examples.jl > examples/output/driftscan_examples/output.txt
#
# Data: examples/data/driftscan/<date name>.csv (profile along the trail: pixel, mean of a horizontal box, MaxIm DL)
# and .txt (date, shutter open and close times from an audio recording with a time signal, their accuracy, four
# astrometric positions along the trail measured with Astrometrica on an image with the same optics), by John
# Broughton, Reedy Creek, Australia (Scanalyzer example files, asteroidoccultation.com).
# Reference: Scanalyzer's measurements of the same profiles with its Gaussian filter on (made 2026-12-06).
# Figures in examples/output/driftscan_examples/ (the 28P/Neujmin figure there is made from unpublished data by a
# separate script that is not part of the repository).

using Lightcurves, Printf, Statistics, Plots
ENV["GKSwstype"] = "100"
default(fontfamily="sans-serif", dpi=150, grid=true, gridalpha=0.15)
const DATA = joinpath(@__DIR__, "data", "driftscan")
const OUT = mkpath(joinpath(@__DIR__, "output", "driftscan_examples"))
section(s) = println("\n", "="^78, "\n", s, "\n", "="^78)
hms(t) = isfinite(t) ? @sprintf("%02d:%02d:%06.3f", Int(fld(t, 3600)) % 24, Int(fld(t, 60)) % 60, mod(t, 60)) : "—"

# Scanalyzer (Gaussian filter on): pixel positions and times of trail start, disappearance, reappearance, trail end
scanalyzer = Dict(
    "030824 Lutetia" => (x=[74.56, 468.56, 489.53, 935.79], tD="09:03:49.31", tR="09:03:53.23", err=0.05),
    "050403 Lydia" => (x=[90.80, 436.56, 532.25, 921.91], tD="09:17:48.57", tR="09:18:13.02", err=0.05),
    "050521 Bilkis" => (x=[35.15, 92.47, 115.92, 203.12], tD="13:01:33.31", tR="13:01:37.53", err=0.02))
labels = Dict("030824 Lutetia" => "(21) Lutetia, 2003-08-24", "050403 Lydia" => "(110) Lydia, 2005-04-03",
              "050521 Bilkis" => "(585) Bilkis, 2005-05-21")

section("1. Profiles and timing data")
files = ["030824 Lutetia", "050403 Lydia", "050521 Bilkis"]
prof = Dict(name => read_scanalyzer(joinpath(DATA, name * ".csv")) for name in files)
for name in files
    s = prof[name]
    @printf("%-26s %4d px; shutter open %s, close %s (± %.2f s); %d astrometric positions at x = %s\n", labels[name],
            length(s.x), hms(s.t1), hms(s.t2), s.accuracy, length(s.astrometry), join([p.x for p in s.astrometry], ", "))
    s.repaired > 0 && println("   ", s.repaired, " damaged pixel labels replaced by the row order")
end

section("2. Automatic measurement (Scanalyzer's filter, 50 % level, astrometric time scale)")
results = Dict()
for name in files
    s = prof[name]
    r = driftscan_timing(s.x, s.value; t1=s.t1, t2=s.t2, accuracy=s.accuracy, smooth=1, astrometry=s.astrometry)
    rl = driftscan_timing(s.x, s.value; t1=s.t1, t2=s.t2, accuracy=s.accuracy, smooth=1)
    results[name] = r
    println(labels[name])
    @printf("   trail start x = %7.2f   disappearance x = %7.2f   reappearance x = %7.2f   trail end x = %7.2f\n", r.x...)
    @printf("   D = %s ± %.3f s   R = %s ± %.3f s   duration %.3f ± %.3f s   (linear time scale: D %s, R %s)\n",
            hms(r.t[2]), r.terr[2], hms(r.t[3]), r.terr[3], r.duration, r.duration_err, hms(rl.t[2]), hms(rl.t[3]))
    @printf("   drift %.3f px/s, edge σ %.2f px, occulted level %.2f of the trail\n", r.rate, r.edge_sigma, r.depth)
end

section("3. Comparison with Scanalyzer (Lightcurves − Scanalyzer)")
println("event                       Δx start   Δx D   Δx R  Δx end     ΔD [s]   ΔR [s]   error ours / Scanalyzer [s]")
for name in files
    r = results[name]; sc = scanalyzer[name]
    tD, tR = 3600parse(Int, sc.tD[1:2]) + 60parse(Int, sc.tD[4:5]) + parse(Float64, sc.tD[7:end]),
             3600parse(Int, sc.tR[1:2]) + 60parse(Int, sc.tR[4:5]) + parse(Float64, sc.tR[7:end])
    @printf("%-26s %+8.2f %+6.2f %+6.2f %+7.2f   %+7.3f  %+7.3f   %.3f / %.2f\n", labels[name], (r.x .- sc.x)...,
            r.t[2] - tD, r.t[3] - tR, r.terr[2], sc.err)
end

section("4. Light curves for a diffraction fit (driftscan_lightcurve)")
for name in files
    s = prof[name]; r = results[name]
    lc = driftscan_lightcurve(s.x, s.value, r)
    @printf("%-26s %4d samples of %.3f s, plateau scatter %.3f, PSF equivalent box %.3f s\n", labels[name], length(lc.t),
            1 / r.rate, lc.σ, lc.box)
end

# figures: full profiles with the measured positions, and zooms on the events
plots_full = []; plots_zoom = []
for name in files
    s = prof[name]; r = results[name]; sc = scanalyzer[name]
    p = plot(s.x, s.value; color=:gray60, lw=0.8, label="profile", xlabel="pixel along the trail", ylabel="mean ADU",
             title=labels[name], legend=name == files[1] ? :right : false, titlefontsize=10)
    plot!(p, s.x, r.smoothed; color=:black, lw=1.2, label="filtered")
    vline!(p, r.x; color=:crimson, ls=:dash, label="Lightcurves (50 %)")
    scatter!(p, [a.x for a in s.astrometry], fill(minimum(r.smoothed), length(s.astrometry)); marker=:utriangle,
             color=:seagreen, ms=5, label="astrometric positions")
    push!(plots_full, p)
    w = max(12, (r.x[3] - r.x[2]) / 2 + 10)
    k = (s.x .>= r.x[2] - w) .& (s.x .<= r.x[3] + w)
    q = plot(s.x[k], s.value[k]; color=:gray60, marker=:circle, ms=2, msw=0, lw=0.6, label="", xlabel="pixel",
             ylabel="mean ADU", title="disappearance and reappearance", titlefontsize=10)
    plot!(q, s.x[k], r.smoothed[k]; color=:black, lw=1.2, label="")
    vline!(q, r.x[2:3]; color=:crimson, ls=:dash, label="Lightcurves")
    vline!(q, sc.x[2:3]; color=:dodgerblue, ls=:dot, lw=2, label="Scanalyzer")
    for j in (2, 3)
        lo, hi = r.levels[j]
        hline!(q, [lo + 0.5(hi - lo)]; color=:orange, ls=:dot, label=j == 2 ? "50 % level" : "")
    end
    push!(plots_zoom, q)
end
savefig(plot(vcat(permutedims(hcat(plots_full, plots_zoom)))...; layout=(3, 2), size=(1200, 1050),
             left_margin=6Plots.mm, bottom_margin=4Plots.mm), joinpath(OUT, "broughton_profiles.png"))
println("\nfigures: ", join(sort(filter(f -> endswith(f, ".png"), readdir(OUT))), ", "))
