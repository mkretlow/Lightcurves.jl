using Lightcurves
using Test, Random, Statistics, Dates
using RecipesBase
using FITSIO                                           # loads the extension LightcurvesFITSIOExt
using Parquet2                                         # loads the extension LightcurvesParquet2Ext
RecipesBase.is_key_supported(::Symbol) = true          # normally provided by Plots.jl

@testset "Lightcurves" begin

@testset "chi2_cdf" begin
    # reference values (scipy.stats.chi2.cdf)
    @test chi2_cdf(1.0, 1) ≈ 0.6826894921370859 atol = 1e-12
    @test chi2_cdf(3.84145882069412, 1) ≈ 0.95 atol = 1e-10
    for x in (0.3, 2.0, 7.5, 40.0)                       # closed forms for even k
        @test chi2_cdf(x, 2) ≈ 1 - exp(-x / 2) atol = 1e-13
        @test chi2_cdf(x, 4) ≈ 1 - exp(-x / 2) * (1 + x / 2) atol = 1e-13
    end
    @test chi2_cdf(30.0, 7) ≈ 0.99990504 atol = 2e-8         # odd-k closed form, checked by hand
    @test chi2_cdf(0.0, 3) == 0.0
    @test_throws ArgumentError chi2_cdf(1.0, 0)
end

# synthetic sparse light curve: double-peaked, P = 9.0 h, 0.2 mag, 3 points per night on 60 nights over 2 yr
rng = MersenneTwister(1)
P = 9.0 / 24
nights = sort(rand(rng, 0:730, 60))
t = sort(vcat([n .+ 0.1 .+ 0.02 .* (0:2) .+ 0.3rand(rng) for n in nights]...))
σ = fill(0.03, length(t))
lc(tt) = 0.1cos(4π * tt / P) + 0.03sin(2π * tt / P)
AMP = (m = lc.(range(0, P; length=10001)); maximum(m) - minimum(m))       # true peak-to-peak (≈ 0.235)
y = lc.(t) .+ 0.03 .* randn(rng, length(t))

@testset "frequency_grid" begin
    f = frequency_grid(t; fmin=0.5, fmax=10.0, oversample=10)
    @test f[1] == 0.5 && f[end] <= 10.0
    @test f[2] - f[1] ≈ 1 / (10 * (maximum(t) - minimum(t)))
    @test_throws ArgumentError frequency_grid([1.0, 1.0]; fmin=0.1, fmax=1.0)
end

@testset "gls" begin
    tt = collect(0:0.013:30.0); yy = sin.(2π .* tt ./ 1.7)
    f = frequency_grid(tt; fmin=0.1, fmax=2.0)
    p = gls(tt, yy, f)
    @test abs(f[argmax(p)] - 1 / 1.7) < 2e-3
    @test maximum(p) > 0.99                                   # noise-free sine (grid step limits the peak)
    @test all(0 .<= p .<= 1 + 1e-12)
    # double-peaked synthetic curve: GLS finds half the period
    f2 = frequency_grid(t; fmin=1.0, fmax=12.0, oversample=5)
    p2 = gls(t, y, f2; σ=σ)
    @test abs(f2[argmax(p2)] - 2 / P) < 0.01
end

@testset "falc" begin
    f = frequency_grid(t; fmin=1.0, fmax=12.0, oversample=5)
    χ2, χ0 = falc(t, y, f; σ=σ, order=2)
    @test χ0 > minimum(χ2)
    fb = f[argmin(χ2)]
    @test abs(fb - 1 / P) < 0.01 || abs(fb - 2 / P) < 0.01          # order 2 resolves the full period
    fit = falc_fit(t, y, 1 / P; σ=σ, order=2)
    @test fit.amplitude ≈ AMP atol = 0.02
    @test fit.chi2 / (length(t) - 5) < 2
    # zero points per group are absorbed
    g = [isodd(round(Int, ti)) ? "A" : "B" for ti in t]
    y2 = y .+ [gi == "A" ? 0.5 : -0.3 for gi in g]
    fit2 = falc_fit(t, y2, 1 / P; σ=σ, groups=g)
    @test fit2.amplitude ≈ fit.amplitude atol = 0.02
    @test sort(fit2.zero_points) ≈ sort([0.5, -0.3]) atol = 0.03
end

@testset "spectral_window and permutation_fap" begin
    w = spectral_window(t, [0.0, 1.0027, 0.37])
    @test w[1] ≈ 1.0
    @test w[2] > w[3]                                  # daily alias of nightly sampling
    f = frequency_grid(t; fmin=1.0, fmax=12.0, oversample=2)
    @test permutation_fap(gls, t, y, f; nperm=20, σ=σ, rng=MersenneTwister(2)) == 0.0
    noise = 0.03 .* randn(MersenneTwister(3), length(t))
    @test permutation_fap(gls, t, noise, f; nperm=20, rng=MersenneTwister(4)) > 0.0
end

@testset "fold, fourier_fit, split_halves" begin
    ph = fold(t, P)
    @test all(0 .<= ph .< 1)
    @test fold([0.0, 0.5, 1.0, 1.5], 1.0) == [0.0, 0.5, 0.0, 0.5]
    ff = fourier_fit(fold(t, P; t0=0.0), y; σ=σ, order=2)
    @test ff.amplitude ≈ AMP atol = 0.02
    @test ff.dchi2 > 0
    @test ff.model(0.0) ≈ ff.c0 + sum(ff.a)
    # double-peaked curve with unequal maxima: halves differ at P (small p); halves agree at 2P for a sinusoid at P
    s = split_halves(t, y, P; σ=σ, t0=0.0)
    @test s.dof > 5
    @test s.p < 0.01
    tt = collect(0:0.011:40.0); yy = 0.1sin.(2π .* tt ./ 1.3) .+ 0.01 .* randn(MersenneTwister(5), length(tt))
    s2 = split_halves(tt, yy, 2 * 1.3; σ=fill(0.01, length(tt)), t0=0.0)
    @test s2.p > 0.01
end

@testset "phase curve" begin
    @test reduced_magnitude(20.0, 10.0, 10.0) ≈ 10.0
    rng2 = MersenneTwister(6)
    α = 1.5 .* rand(rng2, 200)
    bands = rand(rng2, ["r", "g", "w"], 200)
    off = Dict("r" => 0.0, "g" => 0.55, "w" => 0.04)
    m = 4.5 .+ 0.15 .* α .+ [off[b] for b in bands] .+ 0.03 .* randn(rng2, 200)
    m[1] += 2.0                                         # an outlier
    pc = fit_phase_curve(α, m; σ=fill(0.03, 200), bands=bands, ref="r")
    @test pc.H ≈ 4.5 atol = 0.02
    @test pc.beta ≈ 0.15 atol = 0.03
    @test pc.offsets["g"] ≈ 0.55 atol = 0.02
    @test pc.offsets["r"] == 0.0
    @test !pc.keep[1] && count(pc.keep) >= 195
    pcf = fit_phase_curve(α, m; σ=fill(0.03, 200), bands=bands, ref="r", beta=0.15)
    @test pcf.beta == 0.15
    @test pcf.H ≈ 4.5 atol = 0.02
    V, eV = ps1_to_V(20.0, 0.5; g_r_err=0.05)
    @test V ≈ 20.243
    @test eV ≈ sqrt(0.0237^2 + 0.012^2)
end

@testset "phase functions and opposition surge" begin
    local α, σ, σt, m, n, grp, zp, truth, rng, m0, fe, fl, fs, fc, flin, fz, fzp, flz, fsc, αa, ma, fh, jd, ph, pg, t5, Φ1, Φ2
    # model values
    @test phase_function(LinearPhase(), [0.0, 1.0], (H=5.0, beta=0.1)) ≈ [5.0, 5.1]
    @test phase_function(ExpLinearPhase(), 0.0, (H=5.0, a=0.2, d=0.1, beta=0.1)) ≈ 4.8
    @test phase_function(ShevchenkoPhase(), 1.0, (H=5.0, a=0.2, b=0.1)) ≈ 5.0 - 0.1 + 0.1
    @test phase_function(HGPhase(), [0.0], (H=7.0, G=0.15))[1] ≈ 7.0
    # H, G at α = 10°: Φ1 = exp(−3.33 tan(5°)^0.63), Φ2 = exp(−1.87 tan(5°)^1.22), computed by hand
    t5 = tand(5.0); Φ1, Φ2 = exp(-3.33 * t5^0.63), exp(-1.87 * t5^1.22)
    @test phase_function(HGPhase(), [10.0], (H=7.0, G=0.25))[1] ≈ 7.0 - 2.5log10(0.75Φ1 + 0.25Φ2)
    @test rotation_sigma(0.2) ≈ 0.2 / (2sqrt(2))
    # synthetic TNO: exp-linear surge a = 0.15 mag, d = 0.05°, β = 0.12 mag/deg; three surveys with zero points,
    # one with unreported errors and extra scatter 0.05 mag
    rng = MersenneTwister(42)
    n = 600
    α = vcat(0.01 .+ 1.2 .* rand(rng, n))
    grp = rand(rng, ["A", "B", "C"], n)
    zp = Dict("A" => 0.0, "B" => 0.35, "C" => -0.2)
    σt = [g == "C" ? 0.08 : 0.05 for g in grp]
    truth = (H=4.0, a=0.15, d=0.05, beta=0.12)
    m = phase_function(ExpLinearPhase(), α, truth) .+ [zp[g] for g in grp] .+ σt .* randn(rng, n)
    m[[7, 99]] .+= 1.5                                                     # two outliers
    σ = [g == "C" ? 0.03 : 0.05 for g in grp]                             # C's errors underestimated
    fe = fit_phase_model(ExpLinearPhase(), α, m; σ=σ, groups=grp, ref="A", extra=true, nboot=50,
                         rng=MersenneTwister(1))
    @test !fe.keep[7] && !fe.keep[99] && count(fe.keep) >= n - 6
    @test isapprox(fe.params[:a], 0.15; atol=3fe.errors[:a] + 0.02) && isapprox(fe.params[:beta], 0.12; atol=0.02)
    @test isapprox(fe.params[:H0], 3.85; atol=0.03) && fe.interval[1] < 0.05 < fe.interval[2]
    @test isapprox(fe.offsets["B"], 0.35; atol=0.01) && isapprox(fe.offsets["C"], -0.2; atol=0.015)
    @test isapprox(fe.extra["C"], sqrt(0.08^2 - 0.03^2); atol=0.015) && fe.extra["A"] < 0.03
    @test 0.8 < fe.chi2_red < 1.2 && size(fe.boot) == (50, 4) && fe.boot_names == [:H, :a, :beta, :d]
    # overestimated errors (×2 for A and B): scale = true finds the factors
    fsc = fit_phase_model(ExpLinearPhase(), α, m; σ=σ .* [g == "C" ? 1.0 : 2.0 for g in grp], groups=grp, ref="A",
                          scale=true)
    @test isapprox(fsc.extra["A"], 0.5; atol=0.06) && isapprox(fsc.extra["C"], 0.08 / 0.03; rtol=0.15)
    @test isapprox(fsc.params[:a], fe.params[:a]; atol=0.03)
    @test_throws ArgumentError fit_phase_model(LinearPhase(), α, m; extra=true, scale=true)
    @test isapprox(std(filter(isfinite, fe.boot[:, 2])), fe.errors[:a]; rtol=0.6)
    fl = fit_phase_model(LinearPhase(), α, m; groups=grp, ref="A", like=fe)
    @test fl.keep == fe.keep && fl.σeff == fe.σeff && fl.bic - fe.bic > 10       # the surge is significant
    fs = fit_phase_model(ShevchenkoPhase(), α, m; groups=grp, ref="A", like=fe)
    @test fs.params[:a] > 0 && fs.chi2 < fl.chi2
    # the linear model on the same data agrees with fit_phase_curve
    fc = fit_phase_curve(α, m; σ=σ, bands=grp, ref="A", clip=1e9)
    flin = fit_phase_model(LinearPhase(), α, m; σ=σ, groups=grp, ref="A", clip=1e9)
    @test flin.params[:H] ≈ fc.H && flin.params[:beta] ≈ fc.beta && flin.offsets["B"] ≈ fc.offsets["B"]
    # no surge: a pinned at 0 (positive), unconstrained a consistent with 0 at fixed d; profile flat
    m0 = phase_function(LinearPhase(), α, (H=4.0, beta=0.12)) .+ 0.05 .* randn(rng, n)
    fz = fit_phase_model(ExpLinearPhase(), α, m0; σ=fill(0.05, n), fixed=(d=0.05,), positive=false)
    @test abs(fz.params[:a]) < 3fz.errors[:a] && fz.params[:d] == 0.05 && fz.profile === nothing
    fzp = fit_phase_model(ExpLinearPhase(), α, m0; σ=fill(0.05, n))
    # a free surge fit on surge-free data picks up noise at the smallest α; BIC prefers the linear model
    flz = fit_phase_model(LinearPhase(), α, m0; like=fzp)
    @test fzp.params[:a] >= 0 && fzp.bic > flz.bic
    @test occursin("ExpLinearPhase", sprint(show, fzp))
    # H, G recovery at asteroid phase angles
    αa = range(1, 25; length=40)
    ma = phase_function(HGPhase(), αa, (H=10.0, G=0.3)) .+ 0.01 .* randn(rng, 40)
    fh = fit_phase_model(HGPhase(), αa, ma; σ=fill(0.01, 40))
    @test isapprox(fh.params[:G], 0.3; atol=0.05) && isapprox(fh.params[:H], 10.0; atol=0.02)
    @test_throws ArgumentError fit_phase_model(LinearPhase(), α, m; groups=grp, ref="Z")
    @test_throws DimensionMismatch fit_phase_model(LinearPhase(), α, m[1:10])
    # apparitions and MPC group selection
    jd = [1.0, 2.0, 400.0, 3.0, 401.0, 900.0]
    @test apparitions(jd) == [1, 1, 2, 1, 2, 3]
    ph = (jd=collect(1.0:40.0), mag=vcat(round.(20 .+ 0.1 .* (1:20); digits=1), 20 .+ 0.0137 .* (1:20)),
          band=vcat(fill("G", 20), fill("Pw", 20)), rmsmag=vcat(fill(NaN, 20), fill(0.1, 20)), stn=fill("F51", 40))
    pg = photometry_groups(ph)
    @test pg.use == vcat(falses(20), trues(20)) && pg.label[25] == "F51/Pw"
    @test pg.table[findfirst(t -> t.label == "F51/G", pg.table)].frac_round == 1.0
    @test !any(photometry_groups(ph; stations=["T08"]).use)
end

@testset "physical" begin
    p, ep = geometric_albedo(4.77, 506.0; H_err=0.06, D_err=10.0)
    @test p ≈ (1329 / 506)^2 * 10^(-0.4 * 4.77)
    @test 0.08 < p < 0.09 && ep > 0
    D, _ = diameter(4.77, p)
    @test D ≈ 506.0
    @test ellipsoid_amplitude(2.0, 1.0, 1.0, π / 2) ≈ 2.5log10(2.0)
    @test ellipsoid_amplitude(2.0, 1.0, 0.8, 0.0) ≈ 0.0 atol = 1e-12
    @test 0 < ellipsoid_amplitude(2.0, 1.0, 0.8, π / 4) < 2.5log10(2.0)
    @test_throws ArgumentError ellipsoid_amplitude(1.0, 2.0, 0.5, 1.0)
end

@testset "period fit" begin
    pf = fit_period(t, y, P * 1.001; σ=σ, order=4, search=0.01)
    @test abs(pf.period - P) < 3 * pf.period_err + 1e-6
    @test pf.period_err > 0 && pf.period_err < 1e-4
    @test pf.amplitude ≈ AMP atol = 0.03
    @test 0.5 < pf.chi2_red < 2
    ph, m = phase_ephemeris(pf, [pf.tmin, pf.tmax])
    @test m[1] < m[2]                                          # minimum magnitude (brightest) before maximum
    @test std(residuals(pf)) < 0.05
    lf = lightcurve_fit(t, y, P; σ=σ, order=2)
    @test isnan(lf.period_err) && lf.period == P
    sc = fourier_order_scan(t, y, P; σ=σ, orders=1:5)
    @test argmin([s.bic for s in sc]) == 2                       # the synthetic curve has harmonics 1 and 2
    @test occursin("PeriodFit", sprint(show, pf))
end

@testset "io" begin
    @test light_time_correct(2.46e6, 1.0) ≈ 2.46e6 - 499.004783836 / 86400
    @test mpc_to_V(20.0, "R") ≈ 20.4
    @test mpc_to_V(20.0, "Pw") ≈ 19.87
    @test mpc_to_V(20.0, "Ao") ≈ 20.33 && mpc_to_V(20.0, "Ac") ≈ 19.95 && mpc_to_V(20.0, "Lg") ≈ 19.65
    @test_throws ArgumentError mpc_to_V(20.0, "Q")
    txt = """
    STARTMETADATA
    OBJECTNUMBER=1486
    OBJECTNAME=Marilyn
    SESSIONDATE=2013-08-09
    SESSIONTIME=00:10:00
    CONTACTNAME=A. Observer
    FILTER=C
    MAGBAND=R
    EQUINOX=J2000.0
    EQUINOX=J2000.0
    DELIMITER=PIPE
    ENDMETADATA
    DATA=2456513.428390| +1.352|0.006
    DATA=2456513.429520| +1.347|
    DATA=2456513.430310| +1.367|0.006
    ENDDATA

    STARTMETADATA
    OBJECTNUMBER=1486
    SESSIONDATE=2013-08-12
    DELIMITER=SEMIC
    ENDMETADATA
    DATA=2456516.5;1.20;0.01
    DATA=2456516.6;1.25;0.01
    ENDDATA
    """
    bl = read_alcdef(IOBuffer(txt))
    @test length(bl) == 2
    @test bl[1]["OBJECTNAME"] == "Marilyn" && bl[1]["NOPE"] === nothing && bl[1]["NOPE", "x"] == "x"
    @test count(p -> p.first == "EQUINOX", bl[1].meta) == 2
    @test bl[1].jd[1] ≈ 2456513.42839 && isnan(bl[1].err[2]) && bl[2].mag[2] == 1.25
    io = IOBuffer(); write_alcdef(io, bl)
    bl2 = read_alcdef(IOBuffer(String(take!(io))))
    @test length(bl2) == 2 && bl2[2].mag ≈ bl[2].mag && bl2[2]["DELIMITER"] == "PIPE"
    noend = read_alcdef(IOBuffer("STARTMETADATA\r\nOBJECTNUMBER=1\r\nENDMETADATA\r\nDATA=1.0|2.0|0.1\r\nDATA=1.1|2.1|0.1\r\nSTARTMETADATA\r\nOBJECTNUMBER=1\r\nENDMETADATA\r\nDATA=2.0|3.0\r\n"))
    @test length(noend) == 2 && length(noend[1]) == 2 && length(noend[2]) == 1      # archive files have no ENDDATA
    tab = alcdef_table(bl)
    @test length(tab.jd) == 5 && tab.session == [1, 1, 1, 2, 2] && tab.labels[1] == "2013-08-09 A. Observer"
    f = tempname()
    write(f, "FMT DV\nNOM (1486) Marilyn\nMES A. Observer\nPOS -1 60\nTEL ROTAT\n2456520.44534   14.137 R   29.36\n2456520.44904   14.162 R   27.76\n")
    c = read_cdr(f)
    @test c.object == "(1486) Marilyn" && c.mag == [14.137, 14.162]
    @test c.jd[1] ≈ 2456520.44534 + 30 / 86400                   # start of exposure → mid-exposure
    @test c.dmag == c.mag && size(c.comps, 2) == 0
    f2 = tempname()
    write(f2, "FMT DVRR\nNOM (1069) Planckia\nPOS 0 0\n2455684.35423  -9.29  -11.548  -9.195\n#2455684.36   -9.0  -11.0  -9.0\n2455684.36000  -9.30  -11.500  -9.200\n")
    c2 = read_cdr(f2)
    @test length(c2.jd) == 2 && size(c2.comps) == (2, 2)                  # the commented line is skipped
    @test c2.dmag[1] ≈ -9.29 - (-11.548 - 9.195) / 2
end

@testset "parsers of fetched data (offline)" begin
    htxt = "header\n\$\$SOE\n 2026-Nov-01 00:00, , ,  20.565,   n.a.,   37.64549, -0.5,  36.85460, -20.1,    1.4253,\n 2026-Nov-02 00:00, , ,  20.563,   n.a.,   37.64540, -0.5,  36.84300, -20.0,    1.4160,\n\$\$EOE\nfooter"
    g = parse_horizons_geometry(htxt)
    @test length(g.jd) == 2 && g.jd[1] ≈ 2461345.5 && g.r[1] ≈ 37.64549 && g.alpha[2] ≈ 1.416 && g.vmag[1] ≈ 20.565
    @test Lightcurves._iso_to_jd("2026-11-11T05:55:00.000Z") ≈ 2461355.5 + (5 + 55 / 60) / 24
    f = tempname()
    write(f, """
    ASTEROID LIGHTCURVE DATABASE (LCDB) SUMMARY (Complete)

    NUMBER    NAME                           DESIG                FAM      S CLASS      S F DIA.     S H      B  S G      G1     G2     S F ALBEDO F PERIOD        P DESC          F AMIN AMAX U  NOTES BIN SAM SurvA NEX PRI
    -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
     136108   Haumea                         2003 EL61            9301     A C*         L   1237.24  L  0.425    A  0.12                L   0.78        3.9154                       0.05 0.32 3         B
       1486   Marilyn                        1938 QA              9104     A S*         C      7.96  M 12.86     A  0.24                A   0.20        4.566                        0.42 0.48 3
    """)
    tab = read_lcdb_summary(f)
    @test tab.number == [136108, 1486] && tab.name == ["Haumea", "Marilyn"]
    @test tab.period ≈ [3.9154, 4.566] && tab.albedo ≈ [0.78, 0.20] && tab.U == ["3", "3"] && tab.amax ≈ [0.32, 0.48]
    @test lcdb_lookup(tab, 1486) == 2 && lcdb_lookup(tab, "2003 EL61") == 1 && lcdb_lookup(tab, "nope") === nothing
    @test Lightcurves._urlencode("a b;'é") == "a+b%3B%27%C3%A9"
end

@testset "photometry (images)" begin
    # synthetic frame: Gaussian stars on a flat background with Gaussian noise
    g(x, y, x0, y0, F, σ) = F / (2π * σ^2) * exp(-((x - x0)^2 + (y - y0)^2) / (2σ^2))
    rng = MersenneTwister(7)
    σpsf = 1.5; fw = 2.3548 * σpsf
    stars = [(40.3, 50.7, 2e5), (120.6, 80.2, 1e5), (70.1, 140.9, 5e4), (150.4, 150.5, 3e4), (30.8, 160.2, 2e4)]
    model(dx=0.0, dy=0.0) = [100.0 + sum(g(i, j, x + dx, y + dy, F, σpsf) for (x, y, F) in stars) for i in 1:200, j in 1:200]
    noise = 5.0
    img = model() .+ noise .* randn(rng, 200, 200)

    lv, σbg = robust_stats(img)
    @test isapprox(lv, 100; atol=0.3) && isapprox(σbg, noise; rtol=0.05)
    @test robust_stats(fill(3.0, 10)) == (3.0, 0.0)

    st = findstars(img; nsigma=5, fwhm=3)
    @test length(st) == length(stars)
    @test all(s -> any(p -> hypot(s.x - p[1], s.y - p[2]) <= 1, stars), st)
    @test issorted([s.peak for s in st]; rev=true)
    c = centroid(img, 40, 51)
    @test hypot(c.x - 40.3, c.y - 50.7) < 0.02 && c.status === :ok
    xc, yc = centroid(img, 40, 51); @test (xc, yc) == (c.x, c.y)   # destructuring ignores the status
    # failures: NaN position by default, start or last iterate on request, status always reported
    e = centroid(img, 2, 2)                                        # box outside the image
    @test e.status === :edge && isnan(e.x) && isnan(e.y)
    @test centroid(img, 2, 2; onfail=:start) == (x=2.0, y=2.0, status=:edge)
    @test centroid(img, NaN, 50).status === :edge
    @test centroid(fill(100.0, 50, 50), 25, 25).status === :noflux # blank, noiseless sky
    w = centroid(img, 45.5, 50.7)                                  # 5.2 px from a bright star: drifts onto it
    @test w.status === :runaway && isnan(w.x)
    wl = centroid(img, 45.5, 50.7; onfail=:last)
    @test wl.status === :runaway && hypot(wl.x - 45.5, wl.y - 50.7) > 4
    wm = centroid(img, 45.5, 50.7; maxshift=7)                     # allowed to move that far: finds the star
    @test wm.status === :ok && hypot(wm.x - 40.3, wm.y - 50.7) < 0.05
    @test centroid(img, 40, 51; iter=1).status === :maxiter        # one step from 0.7 px away does not converge
    @test_throws ArgumentError centroid(img, 40, 51; onfail=:zero)
    sat = min.(img, 100.0 + 0.3 * maximum(img .- 100.0))           # flat-topped (saturated) star
    cs = centroid(sat, 40, 51)
    @test cs.status === :ok && hypot(cs.x - 40.3, cs.y - 50.7) < 0.1

    a = aperture(img, c.x, c.y; r=4fw, rin=5fw, rout=7fw)
    @test isapprox(a.flux, 2e5; rtol=0.01)
    @test abs(a.flux - 2e5) < 3a.σflux
    @test isapprox(a.npix, π * (4fw)^2; rtol=0.01)
    @test isapprox(a.sky, 100; atol=0.5)
    @test isnan(aperture(img, 3, 100; r=4).flux)                  # aperture leaves the image
    @test isnan(aperture(img, NaN, NaN; r=4).flux)                # failed centroid passed on
    m = instrumental_magnitude(a.flux, a.σflux; zp=25)
    @test m.mag ≈ 25 - 2.5log10(a.flux)
    @test isapprox(m.σmag, 1.0857362 * a.σflux / a.flux; rtol=1e-6)
    @test isnan(instrumental_magnitude(-1.0).mag)

    @test isapprox(fwhm_estimate(img, st; r=6), fw; rtol=0.1)

    img2 = model(7.4, -3.2) .+ noise .* randn(rng, 200, 200)
    p1 = [centroid(img, s.x, s.y) for s in st]
    p2 = [centroid(img2, s.x, s.y) for s in findstars(img2)]
    o = match_offset(p1, p2; tol=1.0)
    @test o.nmatch == length(stars) && isapprox(o.dx, 7.4; atol=0.1) && isapprox(o.dy, -3.2; atol=0.1)

    # plate match: sky = A·pix + t with scale 0.5"/px, rotation 30°, flipped; extra catalogue stars
    A = 0.5 .* [cosd(30) -sind(30); sind(30) cosd(30)] * [-1 0; 0 1]; t0 = [12.0, -40.0]
    pix = [(p.x, p.y) for p in p1]
    sky = [Tuple(A * [p[1], p[2]] .+ t0) for p in pix]
    sky = vcat(sky[1:2], [(500.0, 500.0), (-300.0, 20.0)], sky[3:end])
    pm = platematch(pix, sky; scale=0.5, tol=0.5)
    @test pm.nmatch == length(pix) && isapprox(pm.A, A; atol=1e-3) && isapprox(pm.t, t0; atol=0.1)

    # reduction
    bias = fill(300.0, 20, 20); flat = 2000 .* (1 .+ 0.1 .* (1:20) ./ 20) .* ones(20)'
    raw = bias .+ 50 .* flat ./ median(vec(flat))
    @test calibrate(raw; bias=bias, flat=flat) ≈ fill(50.0, 20, 20)
    @test masterframe([fill(1.0, 3, 3), fill(5.0, 3, 3), fill(2.0, 3, 3)]) == fill(2.0, 3, 3)
    @test_throws DimensionMismatch masterframe([ones(2, 2), ones(3, 3)])

    # FITS through the FITSIO extension
    f = joinpath(mktempdir(), "t.fits")
    let
        FITS(f, "w") do io
            write(io, Float32.(img[1:50, 1:60]); header=FITSHeader(["DATE-OBS"], ["2025-09-23T01:02:03"], [""]))
        end
        im, h = readfits(f)
        @test size(im) == (50, 60) && isapprox(im, img[1:50, 1:60]; rtol=1e-6) && h["DATE-OBS"] == "2025-09-23T01:02:03"
        @test masterframe([f, f]) ≈ im
    end
end

@testset "image sequences (SER, occultation photometry)" begin
    # synthetic SER file: 16-bit mono 30×20, 4 frames, UTC trailer
    nx, ny, nf = 30, 20, 4
    frames = [UInt16.(reshape((1:nx*ny) .+ 1000k, nx, ny)) for k in 1:nf]
    t0 = Dates.DateTime(2024, 8, 4, 18, 35, 18)
    tick0 = Dates.value(t0 - Dates.DateTime(1, 1, 1)) * 10_000
    ticks = [tick0 + Int64(k - 1) * 3_000_123 for k in 1:nf]          # 0.3000123 s cycle (100-ns resolution)
    f = joinpath(mktempdir(), "test.ser")
    open(f, "w") do io
        write(io, codeunits("LUCAM-RECORDER")); write(io, Int32(0), Int32(0), Int32(0), Int32(nx), Int32(ny), Int32(16), Int32(nf))
        for txt in ("Observer", "QHY174M", "Scope"); write(io, codeunits(txt), zeros(UInt8, 40 - ncodeunits(txt))); end
        write(io, Int64(ticks[1]), Int64(ticks[1]))
        for fr in frames; write(io, htol.(vec(fr))); end
        write(io, ticks)
    end
    s = SERFile(f)
    @test (s.nx, s.ny, s.depth, s.nframes) == (nx, ny, 16, nf) && s.instrument == "QHY174M" && s.date_utc == t0
    @test read_ser(s, 3) == Float64.(frames[3]) && read_ser(f, 1)[2, 1] == 1002
    @test ser_times(s)[1] == t0 && ser_times(s)[2] == t0 + Dates.Millisecond(300)
    @test ser_seconds(s, t0) ≈ [0.0, 0.3000123, 0.6000246, 0.9000369] atol = 1e-9
    @test_throws BoundsError read_ser(s, 5)
    @test occursin("4 frames", sprint(show, s))
    g = joinpath(dirname(f), "cut.ser"); write(g, read(f)[1:end-8nf])  # cut-out without trailer
    @test isempty(SERFile(g).ticks) && isempty(ser_times(SERFile(g)))
    bad = joinpath(dirname(f), "bad.ser"); write(bad, zeros(UInt8, 200))
    @test_throws ErrorException SERFile(bad)

    @test running_median([1.0, 9.0, 2.0, NaN, 3.0], 3) == [5.0, 2.0, 5.5, 2.5, 3.0]
    @test_throws ArgumentError running_median([1.0], 0)

    # synthetic occultation: a target dims to 30 % in frames 8–12, three references; the field drifts by 0.3 px per
    # frame and jumps by (12, −7) px at frame 10
    gs(x, y, x0, y0, F, σ) = F / (2π * σ^2) * exp(-((x - x0)^2 + (y - y0)^2) / (2σ^2))
    rng = MersenneTwister(11)
    N = 20
    shift(k) = (0.3k + (k >= 10 ? 12.0 : 0.0), 0.2k - (k >= 10 ? 7.0 : 0.0))
    target0 = (60.0, 60.0); refs0 = [(30.0, 30.0), (100.0, 40.0), (40.0, 100.0)]
    depth(k) = 8 <= k <= 12 ? 0.3 : 1.0
    function frame(k)
        dx, dy = shift(k)
        [100.0 + gs(i, j, target0[1] + dx, target0[2] + dy, 2e4 * depth(k), 1.5) +
         sum(gs(i, j, x + dx, y + dy, 5e4, 1.5) for (x, y) in refs0) + 2randn(rng) for i in 1:160, j in 1:160]
    end
    imgs = [frame(k) for k in 0:N-1]
    ph = sequence_photometry(k -> imgs[k], N, target0, refs0; radii=(4.0, 6.0), rin=9.0, rout=14.0, cr=4)
    @test size(ph.flux) == (N, 2) && size(ph.rflux) == (N, 2, 3)
    # without shift guesses the reference centroids cannot follow the 14-px jump
    @test any(isnan, ph.flux[11:end, 1]) || maximum(abs.(ph.pos[11, :] .- (target0 .+ shift(10)))) > 2
    # guesses from match_offset of detected stars
    det(img) = [(s.x, s.y) for s in findstars(img; nsigma=10, fwhm=3)]
    ref = det(imgs[1])
    guess = reduce(vcat, [(o = match_offset(ref, det(imgs[k]); tol=2.0); [o.dx o.dy]) for k in 1:N])
    ph = sequence_photometry(k -> imgs[k], N, target0, refs0; radii=(4.0, 6.0), rin=9.0, rout=14.0, cr=4, guess=guess)
    @test all(k -> maximum(abs.(ph.pos[k, :] .- (target0 .+ shift(k - 1)))) < 0.1, 1:N)
    base = [!(8 <= k - 1 <= 12) for k in 1:N]
    rel, σrel = relative_flux(ph, 2; baseline=base)
    @test isapprox(median(rel[.!base]), 0.3; atol=0.02) && σrel < 0.02
    rel3, _ = relative_flux(ph, 2; baseline=base, smooth=5, refs=1:2)
    @test median(rel3[.!base]) ≈ 0.3 atol = 0.03
    @test_throws ArgumentError sequence_photometry(k -> imgs[k], N, target0, refs0; track=:none)
end

@testset "PSF photometry" begin
    @test_throws ArgumentError PSFModel(; profile=:airy)
    @test_throws ArgumentError PSFModel(; beta=1.0)
    @test_throws ArgumentError PSFModel(; ellipticity=1.0)
    m = PSFModel(; fwhm=3.0, beta=2.5)
    @test sum(m(i, j) for i in -40:40, j in -40:40) ≈ 1 atol = 2e-3
    @test PSFModel(; fwhm=3.0, angle=200).angle == 20
    # half-maximum radius: Moffat 1 − 2^((1−β)/β), Gaussian 1/2; numerical path (tiny ellipticity) agrees
    @test enclosed_fraction(m, 1.5) ≈ 1 - 2^((1 - 2.5) / 2.5)
    @test enclosed_fraction(PSFModel(; profile=:gaussian, fwhm=4.0), 2.0) ≈ 0.5
    @test enclosed_fraction(PSFModel(; fwhm=3.0, beta=2.5, ellipticity=1e-9), 4.0) ≈ enclosed_fraction(m, 4.0) atol = 1e-4
    @test enclosed_fraction(trailed(m, 6.0, 30.0), 60.0) ≈ 1 atol = 2e-3
    @test occursin("trail=6.0", sprint(show, trailed(m, 6.0, 30.0)))
    # synthetic field: elliptical Moffat, 16 stars over 3 decades of flux, gain 2 e⁻/ADU, read noise 5 ADU
    rng = MersenneTwister(5)
    truth = PSFModel(; fwhm=3.2, ellipticity=0.15, angle=30, beta=2.8)
    gain = 2.0
    noise!(img) = (img .+= randn(rng, size(img)) .* sqrt.(max.(img, 0) ./ gain .+ 25); img)
    stars = vec([(25.3 + 40i + 3rand(rng), 25.7 + 40j + 3rand(rng)) for i in 0:3, j in 0:3])
    fl = 10 .^ range(5, 3.5; length=length(stars))
    clean = fill(100.0, 170, 170)
    for (s, f) in zip(stars, fl); add_psf!(clean, truth, s..., f); end
    img = noise!(copy(clean))
    fp = fit_psf(img, stars; gain=gain, nmax=10)
    @test length(fp.used) == 10 && fp.used == 1:10
    @test isapprox(fp.psf.fwhm, 3.2; rtol=0.02) && isapprox(fp.psf.beta, 2.8; rtol=0.05)
    @test isapprox(fp.psf.ellipticity, 0.15; atol=0.02) && isapprox(fp.psf.angle, 30; atol=3)
    @test 0.8 < fp.chi2 < 1.3 && all(abs.(fp.flux ./ fl[1:10] .- 1) .< 0.02)
    @test all(hypot.(fp.x .- first.(stars[1:10]), fp.y .- last.(stars[1:10])) .< 0.05)
    g = fit_psf(img, stars; profile=:gaussian, fit_beta=false, fit_ellipticity=false, nmax=5, gain=gain)
    @test g.psf.profile === :gaussian && g.psf.ellipticity == 0 && g.chi2 > fp.chi2
    @test fit_psf(img, stars; saturation=2000.0, gain=gain).used[1] > 1          # brightest stars exceed 2000 ADU
    @test_throws ErrorException fit_psf(img, [(2.0, 2.0)])
    # faint star: unbiased, σ as predicted, smaller scatter than the best aperture (r ≈ FWHM)
    x0, y0, F = 85.4, 85.6, 800.0
    base = fill(100.0, 170, 170); add_psf!(base, truth, x0, y0, F)
    pf = Float64[]; ps = Float64[]; af = Float64[]
    for _ in 1:200
        im = noise!(copy(base))
        p = psf_photometry(im, x0, y0, fp.psf; gain=gain, fit_position=false)
        push!(pf, p.flux); push!(ps, p.σflux)
        push!(af, aperture(im, x0, y0; r=3.2, rin=10, rout=16, gain=gain).flux / enclosed_fraction(truth, 3.2))
    end
    @test mean(pf) ≈ F atol = 3std(pf) / sqrt(200) + 0.01F
    @test mean(ps) ≈ std(pf) rtol = 0.15
    @test std(pf) < 0.95std(af)
    # free position
    im = noise!(copy(base) .+ 0); add_psf!(im, truth, 40.2, 130.7, 2e4)
    p = psf_photometry(im, 40.8, 130.1, fp.psf; gain=gain)
    @test p.status === :ok && hypot(p.x - 40.2, p.y - 130.7) < 0.05 && isapprox(p.flux, 2e4; rtol=0.02) && 0.7 < p.chi2 < 1.4
    @test psf_photometry(im, 42.7, 130.7, fp.psf; gain=gain, maxshift=1.0).status === :fixed
    @test psf_photometry(im, -5.0, 10.0, fp.psf).status === :edge && isnan(psf_photometry(im, NaN, 1.0, fp.psf).flux)
    # sky given, masked pixels
    im[40, 131] = NaN
    q = psf_photometry(im, 40.2, 130.7, fp.psf; gain=gain, fit_position=false, sky=(100.0, 5.0))
    @test isapprox(q.flux, 2e4; rtol=0.02) && q.npix == p.npix - 1
    # blended pair 3.6 px apart: the neighbour's light is not added to the target
    bl = fill(100.0, 120, 120); add_psf!(bl, truth, 60, 60, 5000); add_psf!(bl, truth, 63.5, 61, 3000); noise!(bl)
    b = psf_photometry(bl, 60.3, 59.8, fp.psf; gain=gain, neighbours=[(63.2, 61.3)])
    @test isapprox(b.flux, 5000; atol=3b.σflux) && isapprox(b.nflux[1], 3000; atol=3b.nσflux[1])
    @test hypot(b.nx[1] - 63.5, b.ny[1] - 61) < 0.2
    @test psf_photometry(bl, 60.0, 60.0, fp.psf; gain=gain, fit_position=false).flux > 5600   # without: contaminated
    # trailed source and trailed stars
    tr = trailed(truth, 12.0, 20.0)
    ti = fill(100.0, 120, 120); add_psf!(ti, tr, 60, 60, 2e4); noise!(ti)
    t1 = psf_photometry(ti, 60.5, 60.2, tr; gain=gain)
    t2 = psf_photometry(ti, 60.0, 60.0, truth; gain=gain, fit_position=false)
    @test isapprox(t1.flux, 2e4; atol=3t1.σflux) && t1.chi2 < 1.4 && t2.chi2 > 10
    ts = fill(100.0, 170, 170); for (s, f) in zip(stars, fl); add_psf!(ts, tr, s..., f); end; noise!(ts)
    ft = fit_psf(ts, stars; gain=gain, nmax=6, psf0=trailed(PSFModel(; fwhm=3.0), 9.0, 30.0), fit_trail=true)
    @test isapprox(ft.psf.trail, 12; rtol=0.03) && isapprox(ft.psf.trail_angle, 20; atol=1)
    @test_throws ArgumentError fit_psf(ts, stars; fit_trail=true)
    # curve of growth ↔ fitted PSF
    cg = curve_of_growth(img, stars[1:8]; radii=1:1:12)
    efr = [enclosed_fraction(fp.psf, r) / enclosed_fraction(fp.psf, 12) for r in 1:12]
    @test cg.fraction[end] == 1 && maximum(abs.(cg.fraction[3:end] .- efr[3:end])) < 0.02
    @test all(isnan, curve_of_growth(img, [(1.0, 1.0)]).fraction)

    # occultation of a star with a blended neighbour (4 px): aperture photometry dilutes the drop, a PSF fit with the
    # neighbour recovers it
    N = 16
    depth(k) = 6 <= k <= 9 ? 0.0 : 1.0
    tgt = (50.0, 50.0); nbr = (54.0, 51.0); rfs = [(20.0, 25.0), (85.0, 30.0), (30.0, 85.0)]
    seq = map(1:N) do k
        dx, dy = 0.2k, -0.1k
        im = fill(80.0, 110, 110)
        add_psf!(im, truth, tgt[1] + dx, tgt[2] + dy, 6000depth(k)); add_psf!(im, truth, nbr[1] + dx, nbr[2] + dy, 4000)
        for r in rfs; add_psf!(im, truth, r[1] + dx, r[2] + dy, 3e4); end
        noise!(im)
    end
    occ = [6 <= k <= 9 for k in 1:N]
    pa = sequence_photometry(k -> seq[k], N, tgt, rfs; radii=(5.0,), rin=10.0, rout=16.0, gain=gain)
    pp = sequence_photometry(k -> seq[k], N, tgt, rfs; method=:psf, neighbours=[nbr], rin=10.0, rout=16.0, gain=gain)
    pfr = sequence_photometry(k -> seq[k], N, tgt, rfs; method=:psf, psf=:frame, neighbours=[nbr], rin=10.0,
                              rout=16.0, gain=gain)
    ra, _ = relative_flux(pa; baseline=.!occ); rp, σp = relative_flux(pp; baseline=.!occ)
    @test median(ra[occ]) > 0.2
    @test abs(median(rp[occ])) < 0.05 && σp < 0.05
    @test size(pp.flux) == (N, 1) && pp.psf isa PSFModel && isapprox(pp.psf.fwhm, 3.2; rtol=0.05) && pp.radii[1] ≈ 2pp.psf.fwhm
    @test abs(median(relative_flux(pfr; baseline=.!occ)[1][occ])) < 0.05
    pfix = sequence_photometry(k -> seq[k], N, tgt, rfs; method=:psf, psf=truth, neighbours=[nbr], gain=gain)
    @test pfix.psf === truth
    @test_throws ArgumentError sequence_photometry(k -> seq[k], N, tgt, rfs; method=:psf, psf=:each)
    @test_throws ArgumentError sequence_photometry(k -> seq[k], N, tgt, rfs; method=:optimal)
end

@testset "drift scans" begin
    local rng, render, stars, img, tr, p, pn, r, rb, dr, dr2, rw, ra, s, csv, rd, lc, it, rn, astro, xof, pp, ig, rp1, rp2
    # synthetic drive-off exposure: stars drift along +x at v px/s for T s (Gaussian PSF, 3 % scintillation, Poisson
    # noise), optional distortion x = ξ + k (ξ − cx)², star bumps (tracking pauses of 1.5 s at t = 4 and T − 5.5), and
    # an occultation of star 1 (5 % residual light) over [tD, tR]
    function render(rng; nx=420, ny=120, T=40.0, v=8.0, σ=1.3, stars, k=0.0, occ=(15.0, 17.5), bumps=false, sky=200.0)
        img = fill(sky, nx, ny); cx = nx / 2; dt = 0.02
        for (si, (x0, y0, F)) in enumerate(stars), t in 0:dt:T-dt
            tt = t + dt / 2
            τ = bumps ? (tt < 4 ? tt : tt < 5.5 ? 4.0 : tt < T - 5.5 ? tt - 1.5 : tt < T - 4 ? T - 7.0 : tt - 3.0) : tt
            ξ = x0 + v * τ; x = ξ + k * (ξ - cx)^2
            fl = F * dt * (1 + 0.03randn(rng))
            si == 1 && occ !== nothing && occ[1] <= tt < occ[2] && (fl *= 0.05)
            for j in max(1, floor(Int, y0 - 4σ)):min(ny, ceil(Int, y0 + 4σ)), i in max(1, floor(Int, x - 4σ)):min(nx, ceil(Int, x + 4σ))
                img[i, j] += fl / (2π * σ^2) * exp(-((i - x)^2 + (j - y0)^2) / (2σ^2))
            end
        end
        return img .+ sqrt.(img) .* randn(rng, nx, ny)
    end
    stars = [(40.0, 60.3, 3000.0), (20.0, 20.6, 6000.0), (60.0, 100.2, 4500.0), (70.0, 40.4, 4000.0)]
    img = render(MersenneTwister(3); stars=stars)
    tr = find_trails(img; minlength=100)
    @test length(tr) == 4 && all(t -> !t.edge, tr) && all(t -> abs(t.angle) < 0.5, tr)
    it = argmin([abs(t.y0 - 60.3) for t in tr])
    @test isapprox(tr[it].length, 320; atol=15)                  # the occulted trail is one trail (pieces merged)
    dr = drift_rate(img, tr, 40.0)
    @test isapprox(dr.rate, 8.0; atol=4dr.rate_err + 0.02) && dr.ntrails == 4
    p = trail_profile(img, tr[it]; extend=25)
    @test length(p.s) == length(p.flux) == length(p.x) && maximum(abs.(p.y .- 60.3)) < 0.5
    r = driftscan_timing(p.s, p.flux; t1=0.0, t2=40.0, accuracy=0.01)
    @test r.event && r.mode === :ends && isapprox(r.depth, 0.05; atol=0.08)
    @test abs(r.t[2] - 15.0) < 4r.terr[2] && abs(r.t[3] - 17.5) < 4r.terr[3] && 0.01 < r.terr[2] < 0.2
    @test isapprox(r.duration, 2.5; atol=4r.duration_err) && isapprox(r.rate, 8.0; rtol=0.01)
    @test r.t[1] == 0.0 && r.t[4] == 40.0 && occursin("DriftScanTiming", sprint(show, r))
    @test driftscan_timing(p.s, p.flux; t1=0.0, t2=40.0, combine=:sum, accuracy=0.01).terr[2] > r.terr[2]
    # a partial event (40 % drop): a simulated total drop (Scanalyzer's recipe) underestimates the error
    pp = p.flux .- 0.0                                       # copy, then partial depth: refill 35 % of the gap
    ig = findall(i -> r.x[2] + 2 < p.s[i] < r.x[3] - 2, eachindex(p.s))
    pp[ig] .= p.flux[ig] .+ 0.6 * median(p.flux[findall(i -> r.x[1] + 20 < p.s[i] < r.x[2] - 20, eachindex(p.s))])
    rp1 = driftscan_timing(p.s, pp; t1=0.0, t2=40.0); rp2 = driftscan_timing(p.s, pp; t1=0.0, t2=40.0, simulate=:total)
    @test rp1.t[2] == rp2.t[2] && rp2.terr[2] < rp1.terr[2]
    @test_throws ArgumentError driftscan_timing(p.s, p.flux; t1=0.0, t2=40.0, simulate=:half)
    lc = driftscan_lightcurve(p.s, p.flux, r)
    @test issorted(lc.t) && minimum(lc.t) > 0 && maximum(lc.t) < 40 && isapprox(median(lc.flux), 1; atol=0.05)
    @test minimum(lc.flux) < 0.2 && 0 < lc.σ < 0.2 && isapprox(lc.box, sqrt(12) * r.edge_sigma / r.rate)
    # given event and reference positions give the same result
    rb = driftscan_timing(p.s, p.flux; t1=0.0, t2=40.0, event=(r.x[2], r.x[3]), refs=(r.x[1], r.x[4]))
    @test isapprox(rb.t[2], r.t[2]; atol=0.02) && isapprox(rb.t[3], r.t[3]; atol=0.02)
    # negative observation (no occultation)
    pn = trail_profile(img, tr[argmin([abs(t.y0 - 20.6) for t in tr])]; extend=25)
    rn = driftscan_timing(pn.s, pn.flux; t1=0.0, t2=40.0)
    @test !rn.event && :no_event in rn.flags && isnan(rn.t[2]) && isnan(rn.duration)
    # star bumps: the references are the bump centres (end of the first, start of the second tracking period)
    img = render(MersenneTwister(5); stars=stars, bumps=true)
    tr = find_trails(img; minlength=100); it = argmin([abs(t.y0 - 60.3) for t in tr])
    p = trail_profile(img, tr[it]; extend=25)
    rb = driftscan_timing(p.s, p.flux; t1=5.5, t2=40.0 - 5.5, mode=:bumps)
    @test rb.mode === :bumps && abs(rb.t[2] - 15.0) < 4rb.terr[2] && abs(rb.t[3] - 17.5) < 4rb.terr[3]
    # distortion: linear scale biased; the map from the trail lengths (trails covering different parts of the field:
    # 25-s exposure, stars entering at different x) and astrometric positions remove most of it
    stars = [(100.0, 100.3, 3000.0), (10.0, 20.6, 6000.0), (60.0, 180.2, 4500.0), (150.0, 40.4, 4000.0),
             (190.0, 140.5, 5000.0), (30.0, 160.3, 4800.0), (130.0, 60.4, 5200.0), (210.0, 120.6, 4600.0), (80.0, 80.2, 5000.0)]
    img = render(MersenneTwister(7); stars=stars, k=2e-4, T=25.0, occ=(10.0, 12.5), ny=200)
    tr = find_trails(img; minlength=100); it = argmin([abs(t.y0 - 100.3) for t in tr])
    p = trail_profile(img, tr[it]; extend=25)
    r = driftscan_timing(p.s, p.flux; t1=0.0, t2=25.0)
    dr2 = drift_rate(img, tr, 25.0; degree=2)
    rw = driftscan_timing(p.s, p.flux; t1=0.0, t2=25.0, warp=dr2.warp.(p.x, p.y))
    @test abs(r.t[2] - 10.0) > 0.2 && abs(rw.t[2] - 10.0) < abs(r.t[2] - 10.0) / 3 && length(dr2.slowness) == 3
    # astrometric positions at the four features: "RA" ∝ ξ (sky coordinate along the drift), x from the distortion
    xof(ξ) = ξ + 2e-4 * (ξ - 210)^2
    astro = [(x=xof(ξ) - p.x[1] + p.s[1], ra=150 - ξ * 1e-3, dec=10.0) for ξ in (100.0, 100 + 8 * 10, 100 + 8 * 12.5, 300.0)]
    ra = driftscan_timing(p.s, p.flux; t1=0.0, t2=25.0, astrometry=astro)
    @test abs(ra.t[2] - 10.0) < max(4ra.terr[2], 0.1) && abs(ra.t[3] - 12.5) < max(4ra.terr[3], 0.1)
    @test_throws ArgumentError driftscan_timing(p.s, p.flux; t1=0.0, t2=25.0, warp=p.s, astrometry=astro)
    @test_throws ArgumentError driftscan_timing(p.s, p.flux; t1=0.0, t2=40.0, mode=:tdi)
    # Scanalyzer files: write and read back, with astrometric lines
    mktempdir() do dir
        csv = joinpath(dir, "test.csv")
        write_scanalyzer(csv, p.flux; date="2026-12-06", t1=3600.25, t2=3640.5)
        open(replace(csv, ".csv" => ".txt"), "a") do io
            println(io, "     X090.54  C2005 05 21.54708 16 08 45.83 -09 24 24.7          17.8 V      428")
        end
        rd = read_scanalyzer(csv)
        @test rd.x == 0:length(p.flux)-1 && isapprox(rd.value, round.(p.flux; digits=2); atol=0.006)
        @test rd.date == "2026-12-06" && rd.t1 ≈ 3600.25 && rd.t2 ≈ 3640.5 && rd.accuracy == 0.01
        @test length(rd.astrometry) == 1 && rd.astrometry[1].x ≈ 90.54
        @test isapprox(rd.astrometry[1].ra, 15 * (16 + 8 / 60 + 45.83 / 3600)) && isapprox(rd.astrometry[1].dec, -(9 + 24 / 60 + 24.7 / 3600))
        # Scanalyzer's export file (Latin-1 "±")
        ex = joinpath(dir, "test Export.csv")
        open(ex, "w") do io
            for l in ["#Scanalyzer drift-scan data", "#Event date UTC,2005-05-21",
                      "#Camera exposure start,13:01:22.98\xb10.01,Pixel 35.15", "#Drift rate per second,5.547 pixels",
                      "#Occultation disappearance,13:01:33.31\xb10.02,Pixel 92.47", "#Drift rate per second,5.566 pixels",
                      "#Occultation reappearance,13:01:37.53\xb10.02,Pixel 115.92", "#Drift rate per second,5.550 pixels",
                      "#Camera exposure end,13:01:53.24\xb10.01,Pixel 203.12", "#Occultation duration,4.21s",
                      "#Gaussian filter,On", "#", "#Pixel,UTC,Intensity", "25,[13:01:21.151],2768", "26,[13:01:21.331],2771"]
                write(io, codeunits(l)); write(io, "\r\n")
            end
        end
        bad = joinpath(dir, "bad.csv")                     # damaged pixel labels ("0" for 10, "00" for 100)
        open(bad, "w") do io
            for i in 0:150; println(io, i == 10 ? "0" : i == 100 ? "00" : string(i), ", ", 100 + i); end
        end
        rb2 = read_scanalyzer(bad)
        @test rb2.repaired == 2 && rb2.x == 0:150 && rb2.value[11] == 110
        re = read_scanalyzer_export(ex)
        @test re.date == "2005-05-21" && re.filter && re.x == [35.15, 92.47, 115.92, 203.12] && re.terr == [0.01, 0.02, 0.02, 0.01]
        @test re.t[2] ≈ 13 * 3600 + 60 + 33.31 && re.rates == [5.547, 5.566, 5.550] && re.duration == 4.21
        @test re.pixel == [25.0, 26.0] && re.utc[1] ≈ 13 * 3600 + 60 + 21.151 && re.intensity == [2768.0, 2771.0]
    end
end

@testset "video and VTI time stamps" begin
    # 5×7 dot-matrix font, drawn 4 px per dot horizontally and 2 rows per dot vertically (as in a PAL frame)
    font = Dict('0' => (".###.", "#...#", "#..##", "#.#.#", "##..#", "#...#", ".###."),
                '1' => ("..#..", ".##..", "..#..", "..#..", "..#..", "..#..", ".###."),
                '2' => (".###.", "#...#", "....#", "...#.", "..#..", ".#...", "#####"),
                '3' => ("#####", "...#.", "..#..", "...#.", "....#", "#...#", ".###."),
                '4' => ("...#.", "..##.", ".#.#.", "#..#.", "#####", "...#.", "...#."),
                '5' => ("#####", "#....", "####.", "....#", "....#", "#...#", ".###."),
                '6' => ("..##.", ".#...", "#....", "####.", "#...#", "#...#", ".###."),
                '7' => ("#####", "#...#", "....#", "...#.", "..#..", "..#..", "..#.."),
                '8' => (".###.", "#...#", "#...#", ".###.", "#...#", "#...#", ".###."),
                '9' => (".###.", "#...#", "#...#", ".####", "....#", "...#.", ".##.."))
    rng = MersenneTwister(7)
    nx, ny = 200, 140
    hmsx = (5, 27, 49, 71, 93, 115); fx = (5, 27, 49)
    # draw digit d into rows of parity `par` (0: rows 1, 3, …; 1: rows 2, 4, …) of the 28-row cell at (x0, y0)
    function draw!(img, d, x0, y0, par)
        for (j, row) in enumerate(font[d]), (i, c) in enumerate(row)
            c == '#' || continue
            for y in (y0 + 4(j - 1) + par):2:(y0 + 4j - 1), x in (x0 + 4(i - 1)):(x0 + 4i - 2)
                img[x, y] = 220
            end
        end
    end
    txt(t) = (s = floor(Int, t); ms = floor(Int, round((t - s) * 1000; digits=6));
              (lpad(s ÷ 3600, 2, '0') * lpad(s ÷ 60 % 60, 2, '0') * lpad(s % 60, 2, '0'), lpad(ms, 3, '0')))
    N = 400; P = 0.04001; t0 = 3600 * 22 + 60 * 13 + 14.429   # clock 2.5e-4 fast: the drift shows in 1 ms stamps
    tf = [t0 + P * (k - 1) for k in 1:N]
    tf[251:end] .+= P                       # one frame dropped before frame 251
    tf = vcat(tf[1:300], tf[300], tf[301:end-1])   # frame 301 duplicates frame 300
    shown = copy(tf)
    lag = findfirst(k -> floor(tf[k]) > floor(tf[k-1]), 150:N) + 149
    frames = Matrix{UInt8}[]
    for k in 1:N
        img = rand(rng, UInt8(10):UInt8(30), nx, ny)
        h, msE = txt(shown[k]); _, msO = txt(shown[k] + 0.020)
        k == lag && (h = txt(shown[k] - 1)[1])          # seconds digit lags at the change of second
        for (c, x) in zip(h, hmsx); draw!(img, c, x, 41, 0); end
        for (c, x) in zip(msE, fx); draw!(img, c, x + 130, 41, 0); end     # E stamp, top rows
        for (c, x) in zip(msO, fx); draw!(img, c, x + 130, 5, 1); end      # O stamp, bottom rows
        amp = 30 <= k <= 32 ? 0.0 : 150.0                                  # star, occulted in frames 30–32
        for y in 90:110, x in 90:110
            img[x, y] = UInt8(min(255, img[x, y] + round(Int, amp * exp(-((x - 100.3)^2 + (y - 100.6)^2) / (2 * 2.0^2)))))
        end
        push!(frames, img)
    end
    fmt = VTIFormat([VTIStamp(vcat([(x, 41, 20, 28) for x in hmsx], [(x + 130, 41, 20, 28) for x in fx]), "hhmmssfff";
                              rows=:top, field=1, name="E"),
                     VTIStamp([(x + 130, 5, 20, 28) for x in fx], "fff"; rows=:bottom, field=2, offset=0.020, name="O")])
    @test vti_cells(5, 41, 20, 28, 3; pitch=22) == [(5, 41, 20, 28), (27, 41, 20, 28), (49, 41, 20, 28)]
    @test vti_cells(1, 1, 2, 2, 3; gaps=Dict(3 => 5))[3] == (10, 1, 2, 2)
    @test_throws DimensionMismatch VTIStamp([(1, 1, 2, 2)], "hf")
    @test_throws ArgumentError VTIStamp([(1, 1, 2, 2), (3, 1, 2, 2)], "hf")
    @test_throws ArgumentError VTIFormat([VTIStamp([(1, 1, 2, 2)], "f")])
    @test parse_vti_time("22:13:14.429") ≈ 22 * 3600 + 13 * 60 + 14.429
    @test parse_vti_time("221314.5") ≈ 22 * 3600 + 13 * 60 + 14.5
    @test vti_field_of(frames[1], (135, 41, 64, 28)).field === :top
    @test vti_field_of(frames[1], (135, 5, 64, 28)).field === :bottom
    @test count(==('#'), vti_ascii(frames[1], (5, 41, 20, 28); rows=:top)) > 20
    ov = VTIOverlay(fmt, N)
    for k in 1:N; vti_extract!(ov, k, k, frames[k]); end
    l1 = txt(tf[1]); l2 = txt(tf[N])
    tp = vti_learn(ov, Dict(1 => "$(l1[1]).$(l1[2])", N => "$(l2[1]).$(l2[2])"))
    @test all(g -> issubset('0':'9', keys(g)), tp.glyphs)
    st = vti_read(ov, tp)
    @test minimum(st.score) > 0.95
    ok = [k != lag for k in 1:N]
    @test all(abs.(st.t[ok, 1] .- [parse_vti_time(join(txt(t), '.')) for t in tf[ok]]) .< 1e-6)
    @test all(abs.(st.t[ok, 2] .- [parse_vti_time(join(txt(t + 0.020), '.')) for t in tf[ok]]) .< 1e-6)   # O borrows hh:mm:ss from E
    @test st.t[lag, 1] ≈ parse_vti_time(join(txt(tf[lag]), '.')) - 1
    tb = vti_timebase(st.t[:, 1])
    @test tb.flag[lag] === :second
    @test tb.flag[251] === :dropped && tb.flag[301] === :duplicate
    @test (251, :dropped, 1) in tb.events && (301, :duplicate, -1) in tb.events
    @test tb.period ≈ P atol = 2e-6
    @test tb.n[251] == 251 && tb.n[302] == 301
    @test maximum(abs.(tb.t .- tf)) < 0.0015
    f1, f2 = vti_field_times(tb)
    @test all(f2 .- f1 .≈ tb.period / 2)
    tg = [100.0 + 0.04k for k in 0:99]; tg[40] += 1.0; tg[60] += 483.01; tg[70] -= 60.0
    tbg = vti_timebase(tg)
    @test tbg.flag[40] === :second && tbg.flag[60] === :outlier && tbg.flag[70] === :minute
    tb2 = vti_timebase(st.t[:, 2])
    @test tb2.t0 - tb.t0 ≈ 0.020 atol = 0.001
    @test video_fields(frames[1])[1] == frames[1][:, 1:2:end]
    @test video_fields(frames[1]; first=:bottom)[1] == frames[1][:, 2:2:end]
    @test_throws ArgumentError vti_format(:nonexistent)
    @test length(vti_format(:iota_vti_720x576).stamps) == 2 && vti_format(:iota_vti_720x576).stamps[1].blank_zeros
    @test VTIStamp([(1, 1, 2, 2) for _ in 1:6], "hhmmss").pattern == "hhmmss"
    @test Lightcurves._leading_zero_cells(VTIStamp([(1, 1, 2, 2) for _ in 1:3], "fff"; blank_zeros=true), ['0', '0', '9']) == [true, true, false]
    @test Lightcurves._leading_zero_cells(VTIStamp([(1, 1, 2, 2) for _ in 1:3], "fff"; blank_zeros=true), ['0', '0', '0']) == [true, true, false]
    @test Lightcurves._leading_zero_cells(VTIStamp([(1, 1, 2, 2) for _ in 1:3], "fff"), ['0', '0', '9']) == [false, false, false]
    @test length(vti_format(:tim10_720x576).stamps) == 2
    # ffmpeg round trip (only where ffmpeg is installed): raw grey frames → AVI → VideoFile
    if Sys.which("ffmpeg") !== nothing && Sys.which("ffprobe") !== nothing
        mktempdir() do dir
            raw = joinpath(dir, "f.gray"); avi = joinpath(dir, "f.avi")
            open(raw, "w") do io; for k in 1:20; write(io, frames[k]); end; end
            run(`ffmpeg -v error -y -f rawvideo -pix_fmt gray -s $(nx)x$(ny) -r 25 -i $raw -c:v rawvideo -pix_fmt gray $avi`)
            v = VideoFile(avi)
            @test (v.nx, v.ny, v.nframes) == (nx, ny, 20) && v.fps ≈ 25
            @test read_frame(v, 1) == frames[1] && read_frame(v, 13) == frames[13]
            seen = Int[]
            foreach_frame((k, img) -> (push!(seen, k); @test img == frames[k]), v; frames=5:9)
            @test seen == 5:9
            ov2 = vti_extract(v, fmt; frames=1:20)
            @test vti_read(ov2, tp).t[:, 1] ≈ st.t[1:20, 1]
            # one-pass light curve: fields, OCR, time base, photometry (star at field position (100.3, 50.3))
            open(raw, "w") do io; for k in 1:60; write(io, frames[k]); end; end
            run(`ffmpeg -v error -y -f rawvideo -pix_fmt gray -s $(nx)x$(ny) -r 25 -i $raw -c:v rawvideo -pix_fmt gray $avi`)
            v = VideoFile(avi)
            seenk = Int[]
            lcv = video_lightcurve(v, fmt; labels=Dict(1 => join(txt(tf[1]), '.'), 60 => join(txt(tf[60]), '.')),
                                   target=(100.0, 50.0), radii=(4.0,), rin=7.0, rout=10.0, window=21,
                                   onframe=(k, img) -> push!(seenk, k))
            @test seenk == 1:60 && length(lcv.t) == 120 && lcv.field[1:4] == [1, 2, 1, 2]
            @test lcv.t[1:2:end] ≈ lcv.timebase.t && lcv.t[2:2:end] ≈ lcv.timebase.t .+ lcv.timebase.period / 2
            @test all(abs.(lcv.t[1:2:end] .- tf[1:60]) .< 0.0015)
            occ = 30 .<= lcv.frame .<= 32
            @test maximum(lcv.flux[occ]) < 0.1 && minimum(lcv.flux[.!occ]) > 0.8
            @test all(abs.(lcv.x[.!occ] .- 100.3) .< 0.3)
            csv = joinpath(dir, "lc.csv")
            write_video_lightcurve(csv, lcv; date=Date(2022, 4, 27))
            ls = readlines(csv)
            @test length(ls) == 123 && startswith(ls[4], "1,1,") && occursin("2022-04-27T22:13:14.4", ls[4])
            lcv2 = video_lightcurve(v, fmt; templates=lcv.templates, target=(100.0, 50.0), radii=(4.0,), rin=7.0,
                                    rout=10.0, fields=false, frames=11:20)
            @test length(lcv2.t) == 10 && lcv2.frame == 11:20 && lcv2.t ≈ lcv.timebase.t[11:20]
            @test_throws ArgumentError video_lightcurve(v, fmt; target=(1.0, 1.0))
        end
    end
end

# --- ADV test helpers: ports of the reference encoders (ADVCore quicklz.c level 1, Compressor.cpp/RangeCoder.cpp) and
#     a minimal ADV v2 writer following the FSTF/ADV 2.1 specification
function qlz_compress_test(src0::Vector{UInt8})
    sz = length(src0); src = vcat(src0, zeros(UInt8, 16)); base = sz < 216 ? 3 : 9
    dst = zeros(UInt8, sz + 400 + base)
    rd3(i) = UInt32(src[i]) | UInt32(src[i+1]) << 8 | UInt32(src[i+2]) << 16
    w!(v, at, n) = for j in 0:n-1; dst[base+at+j] = UInt8((v >> (8j)) & 0xff); end
    hf(i) = ((i >> 12) ⊻ i) & 0x00000fff
    off = zeros(Int, 4096); cache = zeros(UInt32, 4096)
    same(p, n) = (while n > 0 && src[p+n] == src[p]; n -= 1; end; n == 0)
    lastbyte = sz; lastms = sz - 10
    s = 1; cp = 1; d = 5; cw = UInt32(1) << 31; fetch = UInt32(0); lits = 0; fail = false
    s <= lastms && (fetch = rd3(s))
    while s <= lastms
        if cw & 1 == 1
            if s > 1 + (sz >> 1) && (d - 1) > (s - 1) - ((s - 1) >> 5)
                fail = true; break
            end
            w!((cw >> 1) | UInt32(1) << 31, cp, 4); cp = d; d += 4; cw = UInt32(1) << 31; fetch = rd3(s)
        end
        h = hf(fetch); cached = fetch ⊻ cache[h+1]; cache[h+1] = fetch
        ooff = off[h+1]; off[h+1] = s - 1
        if cached == 0 && ooff != 0 && ((s - 1) - ooff > 2 || (s - 1 == ooff + 1 && lits >= 3 && s > 4 && same(s - 3, 6)))
            o = ooff + 1; hh = h << 4
            if src[o+3] != src[s+3]
                cw = (cw >> 1) | UInt32(1) << 31; w!(UInt32(1) | hh, d, 2); s += 3; d += 2
            else
                old = s; cw = (cw >> 1) | UInt32(1) << 31; s += 4
                if src[o+(s-old)] == src[s]
                    s += 1
                    if src[o+(s-old)] == src[s]
                        rem = min(sz - s + 2, 255); s += 1
                        while src[o+(s-old)] == src[s] && s - old < rem; s += 1; end
                    end
                end
                ml = s - old
                ml < 18 ? (w!(UInt32(ml - 2) | hh, d, 2); d += 2) : (w!(UInt32(ml) << 16 | hh, d, 3); d += 3)
            end
            fetch = rd3(s); lits = 0
        else
            lits += 1; dst[base+d] = src[s]; s += 1; d += 1; cw >>= 1
            fetch = (fetch >> 8 & 0xffff) | UInt32(src[s+2]) << 16
        end
    end
    if !fail
        while s <= lastbyte
            if cw & 1 == 1
                w!((cw >> 1) | UInt32(1) << 31, cp, 4); cp = d; d += 4; cw = UInt32(1) << 31
            end
            if s <= lastbyte - 3
                f = rd3(s); h = hf(f); off[h+1] = s - 1; cache[h+1] = f
            end
            dst[base+d] = src[s]; s += 1; d += 1; cw >>= 1
        end
        while cw & 1 != 1; cw >>= 1; end
        w!((cw >> 1) | UInt32(1) << 31, cp, 4)
    end
    comp = !fail
    r = comp ? base + max(d - 1, 9) : base + sz
    comp || (dst[base+1:base+sz] .= src0)
    out = dst[1:r]
    if base == 3
        out[1] = UInt8(comp); out[2] = UInt8(r & 0xff); out[3] = UInt8(sz & 0xff)
    else
        out[1] = 0x02 | UInt8(comp)
        for j in 0:3; out[2+j] = UInt8((r >> 8j) & 0xff); out[6+j] = UInt8((sz >> 8j) & 0xff); end
    end
    out[1] |= 0x04 | 0x40
    return out
end

function lagarith16_compress_test(sym::Vector{UInt16})
    n = length(sym); FB = 20; tot = 1 << FB
    fr = zeros(Int, 65536); for v in sym; fr[Int(v)+1] += 1; end
    ent = [(max(1, floor(Int, fr[a] * tot / n + 0.5)), a - 1) for a in 1:65536 if fr[a] > 0]
    sort!(ent; by=e -> -e[1])
    pr = [e[1] for e in ent]; vals = [e[2] for e in ent]; ne = length(ent); nt = sum(pr)
    if nt > tot
        pos = ne
        while nt > tot
            while pr[pos] == 1; pos -= 1; end
            a = pos
            while nt > tot && a >= 1; pr[a] -= 1; nt -= 1; a -= 1; end
        end
    else
        while nt < tot
            for a in 1:ne; nt == tot && break; pr[a] += 1; nt += 1; end
        end
    end
    cum = zeros(Int, 65536); prob = zeros(Int, 65536); low = 0
    for a in 1:ne; cum[vals[a]+1] = low; prob[vals[a]+1] = pr[a]; low += pr[a]; end
    out = UInt8[]
    ws(v) = (push!(out, UInt8(v & 0xff)); push!(out, UInt8((v >> 8) & 0xff)))
    ws(ne - 1); for v in vals; ws(v); end
    if ne > 1
        bits = Bool[]; maxv = 1 << (FB - 1)
        for p in pr
            maxv <= 1 && continue
            nm = 0; a = 1
            while a <= maxv; push!(bits, (p & a) != 0); (p & a) != 0 && (nm = a); a <<= 1; end
            maxv = nm
        end
        for i in 1:8:length(bits)
            push!(out, UInt8(sum((bits[j] ? 1 : 0) << (j - i) for j in i:min(i + 7, length(bits)))))
        end
        rc = UInt8[]
        lw = UInt32(0); rg = UInt32(0x80000000)
        carry!() = (p = length(rc); while rc[p] == 0xff; rc[p] = 0x00; p -= 1; end; rc[p] += 0x01)
        for v in sym
            rg >>= FB; lw += rg * UInt32(cum[Int(v)+1]); rg *= UInt32(prob[Int(v)+1])
            if rg <= 0x00800000
                (lw & 0x80000000) != 0 && carry!()
                while true
                    rg <<= 8; push!(rc, UInt8((lw >> 23) & 0xff)); lw <<= 8; lw &= 0x7fffffff
                    rg > 0x00800000 && break
                end
            end
        end
        (lw & 0x80000000) != 0 && carry!()
        append!(rc, UInt8.([(lw >> 23) & 0xff, (lw >> 15) & 0xff, (lw >> 7) & 0xff, (lw << 1) & 0xff]))
        prev = UInt32(0)
        for i in eachindex(rc)
            tv = UInt32(rc[i]); bit = tv & 1; tv = (tv + prev) >> 1; rc[i] = UInt8(tv & 0xff); prev = bit << 8
        end
        append!(out, rc)
    end
    length(out) >= 2n && return vcat(zeros(UInt8, 8), reinterpret(UInt8, htol.(sym)))
    return out
end

# ADV v2 file: layouts = [(id, layout, compression, bpp)], frames = [(image::Matrix{UInt16}, layoutid, utc_ns, expo_ns,
# tags::Vector{Pair{Int,Any}})], status = [(name, type)]
function write_adv_test(path, W, H, bpp, layouts, frames, status; byteorder="LITTLE-ENDIAN", rois=Dict{Int,Any}(), index=true,
                        calframes=[])
    io = IOBuffer()
    wstr(s) = (write(io, UInt16(sizeof(s))); write(io, s))
    write(io, UInt32(0x46545346), UInt8(2), UInt32(0), Int64(0), Int64(0), Int64(0), UInt8(2))
    smeta_pos = Int[]
    for (nm, n) in (("MAIN", length(frames)), ("CALIBRATION", length(calframes)))
        wstr(nm); write(io, UInt32(n), Int64(10_000_000), UInt32(1)); push!(smeta_pos, position(io)); write(io, Int64(0))
    end
    write(io, UInt8(2)); wstr("IMAGE"); ipos = position(io); write(io, Int64(0)); wstr("STATUS"); spos = position(io); write(io, Int64(0))
    m1 = position(io); write(io, UInt8(1)); wstr("Name1"); wstr("Христо")
    m2 = position(io); write(io, UInt8(0))
    ih = position(io)
    write(io, UInt8(2), UInt32(W), UInt32(H), UInt8(bpp), UInt8(length(layouts)))
    for (id, lt, cp, lb) in layouts
        tags = ["DATA-LAYOUT" => lt, "SECTION-DATA-COMPRESSION" => cp]
        if haskey(rois, id)
            push!(tags, "ROI-COUNT" => string(length(rois[id])))
            for (i, (l, tp, w, h)) in enumerate(rois[id])
                append!(tags, ["ROI-LEFT-$(i-1)" => string(l), "ROI-TOP-$(i-1)" => string(tp), "ROI-WIDTH-$(i-1)" => string(w), "ROI-HEIGHT-$(i-1)" => string(h)])
            end
        end
        write(io, Int8(id), UInt8(2), UInt8(lb), UInt8(length(tags))); for (k, v) in tags; wstr(k); wstr(v); end
    end
    itags = ["IMAGE-BYTE-ORDER" => byteorder, "IMAGE-BITPIX" => string(bpp)]
    write(io, UInt8(length(itags))); for (k, v) in itags; wstr(k); wstr(v); end
    sh = position(io)
    write(io, UInt8(2), Int64(1_000_000), UInt8(length(status))); for (nm, ty) in status; wstr(nm); write(io, UInt8(ty)); end
    sysm = position(io); write(io, UInt32(2)); wstr("RECORDER-SOFTWARE"); wstr("Lightcurves.jl test"); wstr("OBSERVER"); wstr("Test")
    idx = Tuple{Int64,Int64,UInt32}[]; cidx = Tuple{Int64,Int64,UInt32}[]
    for (fi, (img, lid, utc, expo, tags, sid)) in enumerate(vcat([(f..., 0) for f in frames], [(f..., 1) for f in calframes]))
        lay = only(l for l in layouts if l[1] == lid)
        px = haskey(rois, lid) ? reduce(vcat, [vec(img[l+1:l+w, tp+1:tp+h]) for (l, tp, w, h) in rois[lid]]) : vec(img)
        raw = if lay[4] == 16
            bo = byteorder == "BIG-ENDIAN" ? hton : htol
            Vector{UInt8}(reinterpret(UInt8, bo.(px)))
        elseif lay[4] == 12
            b = UInt8[]
            for i in 1:2:length(px)
                p1, p2 = px[i], px[i+1]
                push!(b, UInt8((p1 >> 4) & 0xff), UInt8(((p1 << 4) & 0xf0) + ((p2 >> 8) & 0x0f)), UInt8(p2 & 0xff))
            end
            b
        else
            UInt8.(px)
        end
        data = lay[3] == "QUICKLZ" ? qlz_compress_test(raw) :
               lay[3] == "LAGARITH16" ? lagarith16_compress_test(Vector{UInt16}(reinterpret(UInt16, raw)) .|> ltoh) : raw
        st = IOBuffer(); write(st, Int64(utc), UInt32(expo), UInt8(length(tags)))
        for (tid, v) in tags
            write(st, UInt8(tid - 1)); v isa AbstractString ? (write(st, UInt16(sizeof(v))); write(st, v)) : write(st, v)
        end
        sb = take!(st)
        off = position(io)
        t0 = 1_000_000 + 400_000 * (fi - 1)
        write(io, UInt32(0xEE0122FF), UInt8(sid), Int64(t0), Int64(t0 + 400_000), UInt32(length(data) + 2), Int8(lid), UInt8(0))
        write(io, data); write(io, UInt32(length(sb))); write(io, sb)
        push!(sid == 0 ? idx : cidx, (Int64(t0 - 1_000_000), Int64(off), UInt32(position(io) - off - 4)))
    end
    ixp = position(io)
    write(io, UInt8(2), UInt32(9), UInt32(13 + 20length(idx)), UInt32(length(idx)))
    for (e, o, n) in idx; write(io, e, o, n); end
    write(io, UInt32(length(cidx)))
    for (e, o, n) in cidx; write(io, e, o, n); end
    um = position(io); write(io, UInt32(1)); wstr("NOTE"); wstr("user tag")
    buf = take!(io)
    put64!(at, v) = (buf[at+1:at+8] .= reinterpret(UInt8, [htol(Int64(v))]))
    put64!(9, index ? ixp : 0); put64!(0x11, sysm); put64!(0x19, um)
    put64!(smeta_pos[1], m1); put64!(smeta_pos[2], 0); put64!(ipos, ih); put64!(spos, sh)
    write(path, buf)
    return path
end

@testset "vti_learn with 0.1-ms fractions (IOTA-VTI ffff)" begin
    # regression (28P/Neujmin 2022-02-08, Sposetti's video): with ±4 ms the 0.1-ms digit returns to the same value, so
    # the old digit-only test accepted it; when the two hand-read labels lie 0.25 ms off the clock line, every predicted
    # 0.1-ms digit is off by 2–3 and the fraction-only second stamp learned wrong glyphs (here 395 of 400 misread)
    local font, draw4!, rng, N, P, t0, cells, cells2, truth, truth2, txt4, lab, fmt, ov, tp, st, s4
    font = Dict('0' => (".###.", "#...#", "#..##", "#.#.#", "##..#", "#...#", ".###."),
                '1' => ("..#..", ".##..", "..#..", "..#..", "..#..", "..#..", ".###."),
                '2' => (".###.", "#...#", "....#", "...#.", "..#..", ".#...", "#####"),
                '3' => ("#####", "...#.", "..#..", "...#.", "....#", "#...#", ".###."),
                '4' => ("...#.", "..##.", ".#.#.", "#..#.", "#####", "...#.", "...#."),
                '5' => ("#####", "#....", "####.", "....#", "....#", "#...#", ".###."),
                '6' => ("..##.", ".#...", "#....", "####.", "#...#", "#...#", ".###."),
                '7' => ("#####", "#...#", "....#", "...#.", "..#..", "..#..", "..#.."),
                '8' => (".###.", "#...#", "#...#", ".###.", "#...#", "#...#", ".###."),
                '9' => (".###.", "#...#", "#...#", ".####", "....#", "...#.", ".##.."))
    function draw4!(img, d, x0, y0)
        for (j, row) in enumerate(font[d]), (i, c) in enumerate(row)
            c == '#' || continue
            for y in (y0 + 4(j - 1)):(y0 + 4j - 1), x in (x0 + 4(i - 1)):(x0 + 4i - 2); img[x, y] = 220; end
        end
    end
    rng = MersenneTwister(28); N = 300; P = 0.04; t0 = 3600 + 46 * 60 + 58.3497
    cells = [(5 + 22(k - 1) + 8 * ((k > 2) + (k > 4) + (k > 6)), 5, 20, 28) for k in 1:10]
    cells2 = [(5 + 22(k - 1), 45, 20, 28) for k in 1:4]
    truth = [t0 + P * (k - 1) + 0.00002randn(rng) for k in 1:N]
    truth2 = [t + 0.02 + 0.00002randn(rng) for t in truth]
    truth[1] += 0.00025; truth[N] += 0.00025                     # the labelled stamps lie off the clock line
    txt4(t) = (s = floor(Int, t); f = floor(Int, (t - s) * 10000 + 1e-6);
               lpad(s ÷ 3600, 2, '0') * lpad(s ÷ 60 % 60, 2, '0') * lpad(s % 60, 2, '0') * lpad(f, 4, '0'))
    lab(t) = (s = txt4(t); "$(s[1:2]):$(s[3:4]):$(s[5:6]).$(s[7:10])")
    fmt = VTIFormat([VTIStamp(cells, "hhmmssffff"; rows=:all), VTIStamp(cells2, "ffff"; rows=:all, field=2, offset=0.020)])
    ov = VTIOverlay(fmt, N)
    for k in 1:N
        img = zeros(270, 80)
        for (c, cell) in zip(txt4(truth[k]), cells); draw4!(img, c, cell[1], cell[2]); end
        for (c, cell) in zip(txt4(truth2[k])[7:10], cells2); draw4!(img, c, cell[1], cell[2]); end
        bl = copy(img)                                           # analogue blur and noise
        for y in 3:78, x in 3:268; bl[x, y] = sum(@view img[x-2:x+2, y-2:y+2]) / 25; end
        vti_extract!(ov, k, k, UInt8.(clamp.(round.(20 .+ bl .+ 25 .* randn(rng, 270, 80)), 0, 255)))
    end
    tp = vti_learn(ov, Dict(1 => lab(truth[1]), N => lab(truth[N])))          # default margin 4 ms
    st = vti_read(ov, tp)
    @test all(abs.(st.t[:, 1] .- [parse_vti_time(lab(t)) for t in truth]) .< 1e-6)
    @test all(abs.(st.t[:, 2] .- [parse_vti_time(lab(t)) for t in truth2]) .< 1e-6)
    # the stability test itself: over ±4 ms the 1-ms and 0.1-ms places are never stable, the 10-ms place sometimes
    s4 = VTIStamp(cells, "hhmmssffff")
    stab = [Lightcurves._stable_cells(s4, Lightcurves._stamp_digits(t, s4.pattern), Lightcurves._stamp_digits(t - 0.004, s4.pattern),
                                      Lightcurves._stamp_digits(t + 0.004, s4.pattern)) for t in t0 .+ (0:0.0137:2)]
    @test !any(s -> s[9] || s[10], stab) && any(s -> s[8], stab) && all(s -> s[1], stab)
end

@testset "ADV files (format 2): container, layouts, QuickLZ, LAGARITH16" begin
    W, H, N = 64, 48, 5
    pix(x, y, k, mx) = UInt16((x * 37 + y * 101 + k * 977 + (x * y) % 13 + ((x ÷ 8 + y ÷ 8) % 2) * 300) % (mx + 1))
    imgs(mx) = [[pix(x - 1, y - 1, k - 1, mx) for x in 1:W, y in 1:H] for k in 1:N]
    status = [("SystemTime", 3), ("Gain", 4), ("TrackedSatellites", 0), ("Error", 5)]
    utc0 = 388_281_600 * 1_000_000_000 + 123_456_789          # 2022-04-22T00:00:00.123456789 (ns since 2010)
    # LAGARITH16 and QuickLZ on their own: random-ish and constant data, short and long blocks
    rng = MersenneTwister(3)
    for data in (rand(rng, UInt16(0):UInt16(40), 3000), fill(UInt16(77), 500), UInt16.(1:2000) .% UInt16(7))
        @test lagarith16_decompress(lagarith16_compress_test(data), length(data)) == data
    end
    @test lagarith16_decompress(vcat(zeros(UInt8, 8), reinterpret(UInt8, UInt16[1, 2, 3])), 3) == UInt16[1, 2, 3]
    for data in (UInt8.(rand(rng, 0:3, 5000)), rand(rng, UInt8, 300), UInt8.(collect(1:100)), repeat(UInt8[1, 2, 3, 4, 5], 400),
                 UInt8[7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7])
        @test qlz_decompress(qlz_compress_test(data)) == data
    end
    mktempdir() do dir
        cases = [(16, (1, "FULL-IMAGE-RAW", "UNCOMPRESSED", 16)), (16, (2, "FULL-IMAGE-RAW", "LAGARITH16", 16)),
                 (16, (3, "FULL-IMAGE-RAW", "QUICKLZ", 16)), (8, (5, "FULL-IMAGE-RAW", "UNCOMPRESSED", 8)),
                 (8, (6, "FULL-IMAGE-RAW", "QUICKLZ", 8)), (8, (7, "FULL-IMAGE-RAW", "LAGARITH16", 8)),
                 (12, (8, "12BIT-IMAGE-PACKED", "UNCOMPRESSED", 12)), (12, (9, "12BIT-IMAGE-PACKED", "LAGARITH16", 12)),
                 (12, (10, "12BIT-IMAGE-PACKED", "QUICKLZ", 12))]
        for (bpp, lay) in cases
            ims = imgs((1 << bpp) - 1)
            frames = [(ims[k], lay[1], utc0 + 40_000_000 * (k - 1), 40_000_000,
                       Any[1 => Int64(utc0 + 5_000_000), 2 => Float32(2.5 + k), 3 => Int8(6 + k)]) for k in 1:N]
            push!(frames[3][5], 4 => "test error")
            f = write_adv_test(joinpath(dir, "l$(lay[1]).adv"), W, H, bpp, [lay], frames, status)
            a = ADVFile(f)
            @test (a.nx, a.ny, a.bpp, a.nframes, a.ncalibration, a.version) == (W, H, bpp, N, 0, 2)
            @test a.layouts[lay[1]].compression == lay[3] && a.clock == 1e7 && a.utc_accuracy ≈ 1e-3
            @test a.metadata["RECORDER-SOFTWARE"] == "Lightcurves.jl test" && a.user_metadata["NOTE"] == "user tag"
            @test a.stream_metadata[1]["Name1"] == "Христо"
            ok = true
            for k in 1:N
                r = read_adv(a, k)
                ok &= r.image == ims[k] && r.utc == utc0 + 40_000_000 * (k - 1) && r.exposure ≈ 0.04
                ok &= r.status["Gain"] == Float32(2.5 + k) && r.status["TrackedSatellites"] == 6 + k
            end
            @test ok
            @test read_adv(a, 3).status["Error"] == "test error" && !haskey(read_adv(a, 2).status, "Error")
            @test read_adv(a, 1).mid == DateTime(2022, 4, 22, 0, 0, 0, 123)
        end
        # big-endian 16 bit, ROIs, rebuilt index, times, light curve of a star
        ims = imgs(65535)
        star(k) = [UInt16(round(min(65535, 1000 + (k == 4 ? 0 : 20000) * exp(-((x - 30.2)^2 + (y - 20.7)^2) / 4.5)))) for x in 1:W, y in 1:H]
        frames = [(star(k), 1, utc0 + 40_000_000 * (k - 1), 40_000_000, Any[]) for k in 1:8]
        f = write_adv_test(joinpath(dir, "be.adv"), W, H, 16, [(1, "FULL-IMAGE-RAW", "UNCOMPRESSED", 16)], frames, status;
                           byteorder="BIG-ENDIAN")
        a = ADVFile(f)
        @test read_adv(a, 2).image == star(2)
        utc, ex = adv_times(a)
        @test utc == [utc0 + 40_000_000 * (k - 1) for k in 1:8] && all(ex .≈ 0.04)
        @test adv_seconds(a, DateTime(2022, 4, 22))[2] ≈ 0.163456789 atol = 1e-9
        seen = Int[]; foreach_frame((k, img) -> push!(seen, k), a; frames=2:4); @test seen == 2:4
        lca = video_lightcurve(a; target=(30.0, 21.0), radii=(4.0,), rin=7.0, rout=11.0, window=5)
        @test lca.t[1] ≈ 0.123456789 && lca.flux[4] < 0.05 && all(lca.flux[[1, 2, 3, 5, 6, 7, 8]] .> 0.9)
        @test all(abs.(lca.x[[1, 2, 3, 5]] .- 30.2) .< 0.1)
        froi = write_adv_test(joinpath(dir, "roi.adv"), W, H, 16, [(1, "FULL-IMAGE-RAW", "QUICKLZ", 16)],
                              [(ims[1], 1, utc0, 40_000_000, Any[])], status; rois=Dict(1 => [(2, 3, 10, 6), (40, 30, 8, 8)]))
        r = read_adv(ADVFile(froi), 1).image
        @test r[3:12, 4:9] == ims[1][3:12, 4:9] && r[41:48, 31:38] == ims[1][41:48, 31:38] && r[1, 1] == 0 && sum(r .> 0) <= 10 * 6 + 64
        fni = write_adv_test(joinpath(dir, "noidx.adv"), W, H, 16, [(1, "FULL-IMAGE-RAW", "UNCOMPRESSED", 16)], frames[1:3],
                             status; index=false)
        an = @test_logs (:warn,) match_mode = :any ADVFile(fni)
        @test an.nframes == 3 && read_adv(an, 3).image == star(3)
        # reference files written by ADVCore itself (test/data/adv/README.md): every layout, QuickLZ and LAGARITH16
        ref(x, y, k, mx) = UInt16((100 + ((x ÷ 8 + y ÷ 8) % 2) * 50 + (x == y ? 120 : 0) + (x % 5 == 0 ? 3 : 0) + 7k +
                                   (x > 50 && y > 30 ? (3x + y) % 40 : 0)) % (mx + 1))
        for (id, bpp) in ((1, 16), (2, 16), (3, 16), (5, 8), (6, 8), (7, 8), (8, 12), (9, 12), (10, 12))
            ar = ADVFile(joinpath(pkgdir(Lightcurves), "test", "data", "adv", "layout$id.adv"))
            okr = ar.nframes == 5 && ar.metadata["RECORDER-SOFTWARE"] == "mkadv test"
            for k in 1:5
                r = read_adv(ar, k)
                st0 = 388_281_600 * 1_000_000_000 + 123_456_789 + 40_000_000 * (k - 1)
                okr &= r.image == [ref(x - 1, y - 1, k - 1, (1 << bpp) - 1) for x in 1:64, y in 1:48]
                okr &= r.utc == st0 + 20_000_000 && r.exposure ≈ 0.04 && r.status["SystemTime"] == st0 + 5_000_000
                okr &= r.status["Gain"] == Float32(1.5 + k) && r.status["TrackedSatellites"] == 6 + k
                okr &= (k == 3) == haskey(r.status, "Error")
            end
            @test okr
        end
        # AAV-like file: raw frames timed by a VTI overlay (no UTC), 25 calibration frames, data frames integrating
        # 4 raw frames (blurred milliseconds), clock 1e-3 slow: aav_timebase recovers the anchor and the period
        font = Dict('0' => (".###.", "#...#", "#..##", "#.#.#", "##..#", "#...#", ".###."), '1' => ("..#..", ".##..", "..#..", "..#..", "..#..", "..#..", ".###."),
                    '2' => (".###.", "#...#", "....#", "...#.", "..#..", ".#...", "#####"), '3' => ("#####", "...#.", "..#..", "...#.", "....#", "#...#", ".###."),
                    '4' => ("...#.", "..##.", ".#.#.", "#..#.", "#####", "...#.", "...#."), '5' => ("#####", "#....", "####.", "....#", "....#", "#...#", ".###."),
                    '6' => ("..##.", ".#...", "#....", "####.", "#...#", "#...#", ".###."), '7' => ("#####", "#...#", "....#", "...#.", "..#..", "..#..", "..#.."),
                    '8' => (".###.", "#...#", "#...#", ".###.", "#...#", "#...#", ".###."), '9' => (".###.", "#...#", "#...#", ".####", "....#", "...#.", ".##.."),
                    ' ' => (".....", ".....", ".....", ".....", ".....", ".....", "....."))
        cxa = [(4 + 20i, 4, 18, 28) for i in 0:8]
        function vtiframe(t)
            img = fill(300.0, 190, 40)
            sd = floor(Int, t); ms = floor(Int, round((t - sd) * 1000; digits=6))
            txt = lpad(sd ÷ 3600, 2, '0') * lpad(sd ÷ 60 % 60, 2, '0') * lpad(sd % 60, 2, '0') * lpad(ms, 3, ' ')   # blank leading zeros
            for (c, (x0, y0, _, _)) in zip(txt, cxa), (j, row) in enumerate(font[c]), (i, ch) in enumerate(row)
                ch == '#' && (img[x0+3(i-1):x0+3i-2, y0+4(j-1):y0+4j-2] .= 900.0)
            end
            return img
        end
        Pt = 0.04004; T0 = 3600 * 19 + 41 * 60 + 0.613
        traw(id) = T0 + Pt * id
        function fieldframe(id)                      # interlaced: top rows field 1 (stamp t), bottom rows field 2 (t + P/2)
            a1, a2 = vtiframe(traw(id)), vtiframe(traw(id) + Pt / 2)
            a1[:, 2:2:end] .= a2[:, 2:2:end]
            return a1
        end
        rng2 = MersenneTwister(5)
        noisy(img) = UInt16.(round.(clamp.(img .+ 20 .* randn(rng2, size(img)), 0, 1023)))
        calf = [(noisy(fieldframe(id)), 1, 0, 0, Any[1 => Int32(id)]) for id in 0:24]
        datf = [(noisy(sum(fieldframe(id) for id in 4b:4b+3) ./ 4), 1, 0, 0, Any[2 => Int32(4b), 3 => Int32(4b + 3)]) for b in 0:299]
        fa = write_adv_test(joinpath(dir, "sim.aav"), 190, 40, 16, [(1, "FULL-IMAGE-RAW", "QUICKLZ", 16)], datf,
                            [("ORIGINAL-FRAME-ID", 2), ("FIRST-INTERVAL-FRAME", 2), ("LAST-INTERVAL-FRAME", 2)]; calframes=calf)
        aa = ADVFile(fa)
        @test (aa.nframes, aa.ncalibration) == (300, 25)
        @test read_adv(aa, 3; stream=:calibration).status["ORIGINAL-FRAME-ID"] == 2
        fmta = VTIFormat([VTIStamp(cxa, "hhmmssfff"; rows=:top, blank_zeros=true)]; device="test")
        lab(t) = (sd = floor(Int, t); ms = floor(Int, round((t - sd) * 1000; digits=6)); "$(sd ÷ 3600):$(lpad(sd ÷ 60 % 60, 2, '0')):$(lpad(sd % 60, 2, '0')).$(lpad(ms, 3, '0'))")
        @test_logs (:warn,) match_mode = :any adv_times(aa)
        tba = aav_timebase(aa, fmta; labels=Dict(1 => lab(traw(0)), 25 => lab(traw(24))))
        @test all(abs.(tba.calibration.stamps.t[:, 1] .- floor.(traw.(0:24) .* 1000) ./ 1000) .< 1e-6)   # incl. blank zeros
        # 48 s of simulated recording: the period from 48 second changes (the calibration frames alone give 40.000 ms)
        @test abs(tba.period - Pt) < 3tba.period_err && tba.period_err < 5e-6 && tba.nchanges >= 45 && tba.rms < 0.015
        @test abs(tba.calibration.period - 0.04) < 1e-5 && all(tba.changes.used)
        @test tba.first_id[[1, 300]] == [0, 1196] && tba.last_id[300] == 1199
        @test maximum(abs.(tba.t .- traw.(tba.first_id))) < 0.008 && tba.t_last[1] ≈ tba.t[1] + 3.5tba.period
        lcs = video_lightcurve(aa; target=(100.0, 20.0), radii=(3.0,), rin=5.0, rout=8.0, times=tba.t, window=5)
        @test lcs.t == tba.t
        write(joinpath(dir, "v1.adv"), vcat(reinterpret(UInt8, [htol(UInt32(0x46545346))]), UInt8[1], zeros(UInt8, 40)))
        @test_throws ArgumentError ADVFile(joinpath(dir, "v1.adv"))
        @test_throws ArgumentError ADVFile(joinpath(dir, "l1.adv")[1:end-4] * ".none")
    end
end

@testset "recipes" begin
    pf = lightcurve_fit(t, y, P; σ=σ, order=2, groups=[ti < 365 ? "Y1" : "Y2" for ti in t], labels=["2024", "2025"])
    series = RecipesBase.apply_recipe(Dict{Symbol,Any}(), pf)
    @test length(series) >= 3                                    # two groups + Fourier curve
    @test any(s -> get(s.plotattributes, :label, "") == "Fourier order 2", series)
    bl = read_alcdef(IOBuffer("STARTMETADATA\nSESSIONDATE=2020-01-01\nENDMETADATA\nDATA=2458850.5|1.0|0.01\nDATA=2458850.6|1.1|0.01\nENDDATA\n"))
    @test length(RecipesBase.apply_recipe(Dict{Symbol,Any}(), bl)) == 1
end

@testset "star catalogues (offline)" begin
    hdr = "#\n#Table\tI_322A_out:\n#Column\tRAJ2000\n"
    ucac = hdr * "\nRAJ2000\tDEJ2000\tpmRA\tpmDE\tf.mag\ta.mag\te_a.mag\tBmag\te_Bmag\tVmag\te_Vmag\n" *
           "deg\tdeg\tmas/yr\tmas/yr\tmag\tmag\tmag\tmag\tcmag\tmag\tcmag\n-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\n" *
           "180.0289883\t+10.0155809\t -6.1\t -15.3\t13.523\t13.4\t 0.14\t16.990\t 9\t16.430\t 1\n" *
           "180.0464953\t+10.0673773\t\t\t14.873\t\t\t      \t  \t16.777\t12\n"
    c = Lightcurves._parse_catalog(:ucac4, ucac)
    @test c isa StarCatalog && length(c) == 2 && c.epoch == 2000.0
    @test c.mag["V"] ≈ [16.430, 16.777] && c.err["V"] ≈ [0.01, 0.12]          # UCAC4 errors in centimag
    @test isnan(c.mag["B"][2]) && all(isnan, c.mag["g"])                     # blank / column not requested
    @test c.pmra == [-6.1, 0.0] && c.pmdec == [-15.3, 0.0]
    @test standard_magnitude(c, "V")[1] ≈ c.mag["V"]
    @test_throws ArgumentError standard_magnitude(c, "R")
    @test length(c[[2]]) == 1 && c[c.mag["V"] .> 16.5].ra == [180.0464953]
    # empty result: VizieR sends no header line
    @test length(Lightcurves._parse_catalog(:apass, hdr)) == 0
    @test_throws ArgumentError Lightcurves._parse_catalog(:apass, "#no table")
    # proper motion: 10 yr of 100 mas/yr in Dec and 100 mas/yr (μα cos δ) in RA at δ = 60°
    g = StarCatalog(:gaia, 2016.0, [10.0], [60.0], [100.0], [100.0],
                    Dict("G" => [12.0], "BP" => [12.5], "RP" => [11.5]), Dict("G" => [0.001], "BP" => [0.01], "RP" => [0.01]))
    gp = propagate(g, 2451545.0 + 26 * 365.25)                               # J2026.0
    @test gp.epoch ≈ 2026.0 && gp.dec[1] ≈ 60.0 + 1 / 3600 && gp.ra[1] ≈ 10.0 + 2 / 3600
    # Gaia → Johnson (Riello et al. 2021): BP−RP = 1 → G − V = −0.02704 + 0.01424 − 0.2156 + 0.01426
    V, eV = standard_magnitude(g, "V")
    @test V[1] ≈ 12.0 + 0.02704 - 0.01424 + 0.2156 - 0.01426 && 0.030 < eV[1] < 0.04
    R, _ = standard_magnitude(g, "R"); @test R[1] ≈ 12.0 - (-0.02275 + 0.3961 - 0.1243 - 0.01396 + 0.003775)
    g.mag["BP"][1] = 18.0; @test isnan(standard_magnitude(g, "V")[1][1])     # BP−RP outside the valid range
    # ATLAS (PS1) → V agrees with ps1_to_V
    a = StarCatalog(:atlas, 2015.5, [0.0], [0.0], [0.0], [0.0], Dict("g" => [15.6], "r" => [15.0], "G" => [15.1]),
                    Dict("g" => [0.01], "r" => [0.01], "G" => [0.001]))
    @test standard_magnitude(a, "V")[1][1] ≈ ps1_to_V(15.0, 0.6)[1]
    @test standard_magnitude(a, "G")[1] == [15.1]
    @test_throws ArgumentError fetch_catalog(:nosuch, 0.0, 0.0, 0.1)
    @test_throws ArgumentError fetch_catalog(:apass, 0.0, 0.0, 0.1; band="z")
end

@testset "Gaia DR4 (offline: TAP CSV, HEALPix, DZA tiles)" begin
    L = Lightcurves
    csv = "ra,dec,pmra,pmdec,phot_g_mean_mag,phot_g_mean_flux_over_error,phot_bp_mean_mag,phot_bp_mean_flux_over_error," *
          "phot_rp_mean_mag,phot_rp_mean_flux_over_error,ref_epoch\n" *
          "45.0,-36.0,10.0,-5.0,12.0,1085.7,12.5,500,11.5,400,2017.5\n45.1,-36.1,,,18.0,10.857,,,,,2017.5\n"
    c = L._parse_catalog(:gaiadr4, csv)
    @test length(c) == 2 && c.epoch == 2017.5 && c.pmra == [10.0, 0.0]
    @test c.err["G"] ≈ [0.001, 0.1] && isnan(c.mag["BP"][2])
    # DR4 relations (Gaia DR4 documentation Table 5.3)
    V, eV = standard_magnitude(c, "V")
    @test V[1] ≈ 11.5 - 0.00035 + 0.72659 + 0.06687 && isnan(V[2]) && 0.03 <= eV[1] < 0.031
    R, _ = standard_magnitude(c, "R"); y = 0.5
    @test R[1] ≈ 11.5 + evalpoly(y, (-0.00026, 0.53442, 0.02300, -0.16829, 0.38022))
    q = L._adql(L._CATALOGS[:gaiadr4], 45.0, -36.0, 0.2, "phot_g_mean_mag", 17, 100)
    @test startswith(q, "SELECT TOP 100 ra, dec, pmra") && occursin("FROM gaiadr4.gaia_source", q) &&
          occursin("phot_g_mean_mag < 17.000", q) && endswith(q, "ORDER BY phot_g_mean_mag")
    # HEALPix level 12 = source_id >> 35 (stars of DZA tile 8300)
    for (ra, dec, sid) in ((45.00232346957906, -41.78901169007269, 5044031582655077376),
                           (45.430264921466545, -40.14030456757702, 5044269803017541888),
                           (42.10467130554008, -36.50592832121141, 5049038762904238592))
        @test L._healpix_nest(12, ra, dec) == sid >> 35
    end
    @test L._healpix_nest(0, 0.0, 0.0) == 4 && L._healpix_nest(0, 45.0, 60.0) == 0 && L._healpix_nest(0, 45.0, -60.0) == 8
    @test startswith(L._healpix_digits(45.0, -36.0), "8300")
    @test L._dza_tiles(45.0, -36.0, 0.2, ["000", "8300", "8301", "831"]) == ["8300"]
    # DZA cone search with Parquet files written by Parquet2 (extension), no network
    mktempdir() do dir
        withenv("LIGHTCURVES_DATA" => joinpath(dir, "data"), "LIGHTCURVES_CACHE" => joinpath(dir, "cache")) do
            mkpath(joinpath(dir, "cache", "catalogs"))
            write(joinpath(dir, "cache", "catalogs", "dza-healpix-tiles.csv"),
                  "region,min_source_id,max_source_id\nregion=8300,1,2\nregion=8301,3,4\n")
            tiledir = mkpath(joinpath(dir, "data", "gaiadr4", "8300"))
            n = 50
            tab = (ra = 45.0 .+ range(-0.3, 0.3; length=n), dec = fill(-36.0, n), pmra = zeros(n), pmdec = zeros(n),
                   phot_g_mean_mag = collect(range(18.0, 10.0; length=n)), phot_g_mean_flux_over_error = fill(1000.0, n),
                   phot_bp_mean_mag = collect(range(18.4, 10.4; length=n)), phot_bp_mean_flux_over_error = fill(500.0, n),
                   phot_rp_mean_mag = collect(range(17.5, 9.5; length=n)), phot_rp_mean_flux_over_error = fill(500.0, n),
                   ref_epoch = fill(2017.5, n), source_id = collect(1:n))
            Parquet2.writefile(joinpath(tiledir, "t.parquet"), tab)
            cz = fetch_catalog(:gaiadr4, 45.0, -36.0, 0.1; magmax=15, service=:dza)
            inside = abs.(tab.ra .- 45.0) .* cosd(36.0) .<= 0.1
            @test length(cz) == count(inside .& (tab.phot_g_mean_mag .< 15))
            @test issorted(cz.mag["G"]) && all(<(15), cz.mag["G"]) && cz.epoch == 2017.5
            @test count(startswith("gaiadr4_"), readdir(joinpath(dir, "cache", "catalogs"))) == 1
        end
    end
end

if get(ENV, "LIGHTCURVES_NETWORK_TESTS", "false") == "true"
    @testset "network (opt-in)" begin
        ph = fetch_mpc_photometry("612533"); @test length(ph.jd) > 100
        @test fetch_sbdb("612533")["phys"]["H"].value !== nothing
        @test length(alcdef_sessions("1486")) >= 5
        @test get(lcdb_entry("1486"), "Period", "") == "4.566"
        for n in (:gaia, :atlas, :apass, :ucac4)   # (:gaiadr4: ESA TAP overloaded at the DR4 release, not tested here)
            c = fetch_catalog(n, 180.0, 10.0, 0.1; magmax=16, cache=false)
            @test 5 < length(c) < 500 && all(isfinite, standard_magnitude(c, "V")[1][1:3])
        end
    end
end

end
