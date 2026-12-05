# Video time inserter (VTI) tutorial: OCR of the time stamps, time-base audit and a field-resolved occultation light
# curve, on a synthetic interlaced video whose truth is known.
#
#   julia --project=examples examples/vti_ocr_tutorial.jl > examples/output/vti_ocr_tutorial/output.txt
#
# Needs ffmpeg/ffprobe on the PATH. No input data: the video (PAL-like, 25 frames/s, two fields per frame) is generated
# in a temporary directory: a TIM-10-like overlay (5×7 dot-matrix digits, the first field's stamp "E hh:mm:ss.mmm" in
# the top-field rows, the second field's milliseconds "O mmm" in the bottom-field rows), a camera clock running
# 1e-4 fast, one dropped and one duplicated frame, a seconds digit lagging at a change of second, a stamp destroyed
# by a dropout, and a star occulted for 0.137 s. Figures in examples/output/vti_ocr_tutorial/.

using Lightcurves, Printf, Statistics, Random, Plots
ENV["GKSwstype"] = "100"
default(fontfamily="sans-serif", dpi=150, grid=true, gridalpha=0.15)
const OUT = mkpath(joinpath(@__DIR__, "output", "vti_ocr_tutorial"))
section(s) = println("\n", "="^78, "\n", s, "\n", "="^78)
Sys.which("ffmpeg") === nothing && error("this example needs ffmpeg and ffprobe")

section("1. A synthetic recording (the truth)")
const FONT = Dict('0' => (".###.", "#...#", "#..##", "#.#.#", "##..#", "#...#", ".###."),
                  '1' => ("..#..", ".##..", "..#..", "..#..", "..#..", "..#..", ".###."),
                  '2' => (".###.", "#...#", "....#", "...#.", "..#..", ".#...", "#####"),
                  '3' => ("#####", "...#.", "..#..", "...#.", "....#", "#...#", ".###."),
                  '4' => ("...#.", "..##.", ".#.#.", "#..#.", "#####", "...#.", "...#."),
                  '5' => ("#####", "#....", "####.", "....#", "....#", "#...#", ".###."),
                  '6' => ("..##.", ".#...", "#....", "####.", "#...#", "#...#", ".###."),
                  '7' => ("#####", "#...#", "....#", "...#.", "..#..", "..#..", "..#.."),
                  '8' => (".###.", "#...#", "#...#", ".###.", "#...#", "#...#", ".###."),
                  '9' => (".###.", "#...#", "#...#", ".####", "....#", "...#.", ".##.."))
const NX, NY = 320, 240
# digit cells (x, y, w, h): 5×7 dots of 4 × 4 px (each dot row covers 2 rows of each field)
const HMS = vti_cells(20, 201, 20, 28, 6; pitch=22, gaps=Dict(3 => 10, 5 => 10))
const MSE = vti_cells(196, 201, 20, 28, 3; pitch=22)
const MSO = vti_cells(196, 165, 20, 28, 3; pitch=22)
# draw digit d into the rows of one field (par 0: rows 1, 3, …; 1: rows 2, 4, …) of a 28-row cell, blurred sideways
function draw!(img, d, cell, par)
    x0, y0 = cell
    for (j, row) in enumerate(FONT[d]), (i, c) in enumerate(row)
        c == '#' || continue
        for y in (y0 + 4(j - 1) + par):2:(y0 + 4j - 1), x in (x0 + 4(i - 1) - 1):(x0 + 4i - 1)
            img[x, y] += x in (x0 + 4(i - 1) - 1, x0 + 4i - 1) ? 90 : 180
        end
    end
end
stamp(t) = (s = floor(Int, t + 1e-9); ms = floor(Int, (t - s) * 1000 + 1e-6);
            (lpad(s ÷ 3600, 2, '0') * lpad(s ÷ 60 % 60, 2, '0') * lpad(s % 60, 2, '0'), lpad(ms, 3, '0')))
fmtstamp(t) = (h, f) = stamp(t) |> x -> "$(x[1][1:2]):$(x[1][3:4]):$(x[1][5:6]).$(x[2])"

rng = MersenneTwister(2026)
N = 750                                            # 30 s
P = 0.040004                                       # camera frame period: clock 1e-4 fast against the GPS inserter
t0 = 3600 * 21 + 60 * 47 + 58.763                  # exposure start of field 1 of the first frame [s of day]
cam = [t0 + P * (k - 1) for k in 1:N + 1]
tf = vcat(cam[1:399], cam[401:N+1])                # frame 400 of the camera never reaches the recorder (dropped)
tf = vcat(tf[1:519], tf[519], tf[520:N-1])         # frame 520 repeats frame 519 (duplicated by the grabber)
dup = 520
lagk = findfirst(k -> floor(tf[k]) > floor(tf[k-1]), 600:N) + 599   # seconds digit lags at this change of second
badk = 655                                         # dropout destroys the stamps of this frame
ting, tdur = t0 + 12.3456, 0.137                   # occultation of the target star: start and duration
# fraction of a field exposure [ts, ts + 20 ms] during which the star is visible
visible(ts) = 1 - max(0.0, min(ts + 0.020, ting + tdur) - max(ts, ting)) / 0.020
function star!(img, x0, y0, amp, par)                 # a star in the rows of one field (par 0: odd rows)
    xc, yc = round(Int, x0), round(Int, y0)
    for y in yc-8:yc+8, x in xc-8:xc+8
        isodd(y) == (par == 0) && (img[x, y] += amp * exp(-((x - x0)^2 + (y - y0)^2) / (2 * 1.6^2)))
    end
end
frames = Matrix{UInt8}[]
for k in 1:N
    img = 20 .+ 6 .* randn(rng, NX, NY)
    for (par, ts) in ((0, tf[k]), (1, tf[k] + P / 2))                # field 1 (top rows), field 2 (bottom rows)
        scint = 1 + 0.03randn(rng)
        star!(img, 160.3, 150.6, 140 * scint * visible(ts), par)       # target
        star!(img, 240.6, 60.2, 160 * scint, par)                      # comparison star
    end
    h, msE = stamp(tf[k]); _, msO = stamp(tf[k] + P / 2)
    k == lagk && (h = stamp(tf[k] - 1)[1])
    for (c, cell) in zip(h, HMS); draw!(img, c, cell, 0); end
    for (c, cell) in zip(msE, MSE); draw!(img, c, cell, 0); end
    for (c, cell) in zip(msO, MSO); draw!(img, c, cell, 1); end
    if k == badk                                                       # horizontal dropout band over the overlay
        img[:, 196:226] .= 20 .+ 120 .* rand(rng, NX, 31)
    end
    k == dup && (img = Float64.(frames[end]))
    push!(frames, UInt8.(clamp.(round.(img), 0, 255)))
end
dir = mktempdir()
raw = joinpath(dir, "frames.gray"); avi = joinpath(dir, "synthetic.avi")
open(raw, "w") do io; foreach(f -> write(io, f), frames); end
run(`ffmpeg -v error -y -f rawvideo -pix_fmt gray -s $(NX)x$(NY) -r 25 -i $raw -c:v ffv1 $avi`)
rm(raw)
v = VideoFile(avi)
println(v)
@printf("truth: first stamp %s, camera period %.6f s, frame 400 dropped, frame %d duplicated,\n", fmtstamp(tf[1]), P, dup)
@printf("       seconds digit lags in frame %d, stamps destroyed in frame %d,\n", lagk, badk)
@printf("       occultation %s + %.3f s\n", fmtstamp(ting), tdur)

section("2. Describe the overlay: digit cells, sampled rows, field check")
img = read_frame(v, 1)
println("seconds units digit of stamp E (cell $(HMS[6])), top-field rows only:")
println(vti_ascii(img, HMS[6]; rows=:top))
println("the same cell, all rows (the O stamp's field is blank here, so every second row is dark):")
println(vti_ascii(img, HMS[6]; rows=:all))
fe = vti_field_of(img, (MSE[1][1], MSE[1][2], 64, 28)); fo = vti_field_of(img, (MSO[1][1], MSO[1][2], 64, 28))
@printf("vti_field_of: E milliseconds in the %s rows (contrast %.0f vs %.0f), O in the %s rows (%.0f vs %.0f)\n",
        fe.field, fe.top, fe.bottom, fo.field, fo.top, fo.bottom)
fmt = VTIFormat([VTIStamp(vcat(HMS, MSE), "hhmmssfff"; rows=:top, field=1, offset=0.0, name="E"),
                 VTIStamp(MSO, "fff"; rows=:bottom, field=2, offset=0.020, name="O")]; device="synthetic TIM-10-like")
println("format: ", join(["$(s.name) $(s.pattern) ($(s.rows) rows, field $(s.field))" for s in fmt.stamps], "; "))
let p = heatmap(1:NX, 150:NY, permutedims(Float64.(img[:, 150:NY])); yflip=true, c=:grays, colorbar=false,
                aspect_ratio=1, size=(900, 330), title="overlay of frame 1 with the digit cells (E red, O blue)",
                xlims=(1, NX), ylims=(150, NY))
    for (cells, col) in ((vcat(HMS, MSE), :red), (MSO, :dodgerblue)), (x, y, w, h) in cells
        plot!(p, [x, x + w, x + w, x, x] .- 0.5, [y, y, y + h, y + h, y] .- 0.5; color=col, lw=1.2, label="")
    end
    savefig(p, joinpath(OUT, "overlay.png"))
end
println("preset layouts for real inserters: ", join(["$n ($(vti_format(n).device))" for n in (:tim10_720x576, :iota_vti_720x576)], ", "))

section("3. Learn the glyphs from two stamps read by eye, read every frame")
ov = vti_extract(v, fmt)
labels = Dict(1 => fmtstamp(tf[1]), N => fmtstamp(tf[N]))
println("labels (read by eye on the first and last frame): ", labels)
tp = vti_learn(ov, labels)
println("glyphs learned per stamp: ", [join(sort(collect(keys(g)))) for g in tp.glyphs])
st = vti_read(ov, tp)
@printf("frames read: %d; lowest cell correlation per frame: median %.3f, 1st percentile %.3f\n", N,
        median(st.score[:, 1]), quantile(st.score[:, 1], 0.01))
truthE = [parse_vti_time(fmtstamp(t)) for t in tf]
okread = abs.(st.t[:, 1] .- truthE) .< 1e-6
@printf("stamp E identical to the drawn stamp in %d of %d frames; differing: %s\n", count(okread), N,
        join(findall(.!okread), ", "))
for k in sort(unique([findall(.!okread); badk]))
    @printf("  frame %3d: read %-11s score %.2f margin %.2f (drawn %s)\n", k, st.text[k, 1], st.score[k, 1],
            st.margin[k, 1], k == lagk ? "with lagging seconds" : k == badk ? "destroyed by the dropout" : "")
end

section("4. Audit the time base (stamp E)")
tb = vti_timebase(st.t[:, 1])
println("events (frame, flag, steps): ", tb.events)
println("flags: ", join(["$f $(count(==(f), tb.flag))" for f in unique(tb.flag)], ", "))
@printf("period %.7f s (truth %.7f), t0 %s, rms %.3f ms over %d good stamps\n", tb.period, P,
        fmtstamp(tb.t0), 1e3 * tb.rms, tb.ngood)
@printf("fitted time − true field-1 start: mean %.3f ms, max |Δ| %.3f ms (the stamps truncate to whole ms)\n",
        1e3 * mean(tb.t .- tf), 1e3 * maximum(abs.(tb.t .- tf)))
tbo = vti_timebase(st.t[:, 2])
@printf("stamp O: t0 − t0(E) = %.3f ms (half a frame period: %.3f ms)\n", 1e3 * (tbo.t0 - tb.t0), 1e3 * P / 2)
let ok = tb.flag .== :ok
    p1 = scatter(findall(ok), 1e3 .* tb.residual[ok]; ms=2, msw=0, label="stamp − fit", ylabel="residual [ms]",
                 ylims=(-2, 2), title="time-base audit of stamp E")
    for (k, f, _) in tb.events
        vline!(p1, [k]; ls=:dash, label="$f ($k)")
    end
    stp = diff(st.t[:, 1]) ./ P
    p2 = scatter(2:N, stp; ms=2, msw=0, label="", ylabel="step [frame periods]", xlabel="frame",
                 ylims=(-1.5, 3.5), yticks=-1:3)
    savefig(plot(p1, p2; layout=(2, 1), size=(1000, 600), left_margin=5Plots.mm, legend=:bottomleft),
            joinpath(OUT, "timebase.png"))
end

section("5. One pass: field-resolved light curve with the audited times")
lc = video_lightcurve(v, fmt; templates=tp, target=(160.3, 75.8), refs=[(240.6, 30.6)], radii=(3.0,), rin=6.0,
                      rout=10.0, window=101)
@printf("%d fields; normalised flux scatter %.3f\n", length(lc.t), lc.σ)
low = findall(lc.flux .< 0.5)
println("fields with flux < 0.5: ", length(low))
println("\nframe field  time (start of field)  flux   true visible fraction")
for i in max(1, first(low) - 3):min(length(lc.t), last(low) + 3)
    k = lc.frame[i]
    ts = lc.field[i] == 1 ? tf[k] : tf[k] + P / 2
    @printf("%5d %3d   %s   %6.3f   %.3f%s\n", k, lc.field[i], fmtstamp(lc.t[i]), lc.flux[i], round(visible(ts); digits=3) + 0.0,
            0 < visible(ts) < 1 ? "  (partial field)" : "")
end
# the partial fields: with a sharp event and a 20 ms field exposure, the visible fraction places the event in the field
core = findall(<(0.15), lc.flux)                       # fully occulted fields (contiguous here)
i1 = first(core) - 1; i2 = last(core) + 1               # the fields that contain the disappearance / reappearance
td = lc.t[i1] + 0.020 * clamp(lc.flux[i1], 0, 1)
tr = lc.t[i2] + 0.020 * (1 - clamp(lc.flux[i2], 0, 1))
@printf("\ndisappearance in field %d/%d: %s + 20 ms × flux %.3f = %s (true %s, Δ = %+.1f ms)\n", lc.frame[i1],
        lc.field[i1], fmtstamp(lc.t[i1]), lc.flux[i1], fmtstamp(td), fmtstamp(ting), 1e3 * (td - ting))
@printf("reappearance  in field %d/%d: %s + 20 ms × (1 − %.3f) = %s (true %s, Δ = %+.1f ms)\n", lc.frame[i2],
        lc.field[i2], fmtstamp(lc.t[i2]), lc.flux[i2], fmtstamp(tr), fmtstamp(ting + tdur), 1e3 * (tr - ting - tdur))
println("These are inserted (VTI) times: the inserter convention, the camera delay and a proper event fit with",
        "\nerrors are the job of Occultations.jl (video_time_correction).")
csv = write_video_lightcurve(joinpath(dir, "lightcurve.csv"), lc)
println("\nfirst lines of the CSV (write_video_lightcurve):"); foreach(println, readlines(csv)[1:5])
let w = max(1, first(low) - 25):min(length(lc.t), last(low) + 25)
    ts = lc.t[w] .- ting
    p = plot(ts, lc.flux[w]; seriestype=:steppost, color=:gray, label="", xlabel="time − true disappearance [s]",
             ylabel="normalised flux", title="field-resolved light curve (20 ms per point)", size=(950, 420),
             left_margin=5Plots.mm, bottom_margin=5Plots.mm)
    for f in (1, 2)
        kf = lc.field[w] .== f
        scatter!(p, ts[kf], lc.flux[w][kf]; ms=3.5, msw=0, label="field $f")
    end
    vspan!(p, [0, tdur]; color=:orange, alpha=0.15, label="true occultation")
    savefig(p, joinpath(OUT, "lightcurve.png"))
end
println("\nfigures: ", join(sort(filter(f -> endswith(f, ".png"), readdir(OUT))), ", "))
