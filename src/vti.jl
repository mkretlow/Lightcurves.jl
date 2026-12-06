# Video time inserter (VTI) overlays: OCR of the inserted time stamps with templates learned from the recording
# itself, and an audit of the time base (dropped / duplicated frames, roll-over errors, clock rate).
#
# Taken over from the 430P/Scotti workspace (Occultations/Workspace/430P Scotti/Claude/scripts/ocr_common.jl,
# 03_ocr_times.jl, 05_lightcurve.jl; user, 2026-12-05). Device conventions (what a stamp means) and camera delays are
# in Occultations.jl (`vti_convention`, `camera_correction`, `video_time_correction`).

# ---------------------------------------------------------------------------------------------
# Overlay layout
# ---------------------------------------------------------------------------------------------

"""
    VTIStamp(cells, pattern; rows=:all, field=1, offset=0.0, name="", blank_zeros=false)

One time stamp drawn by a video time inserter: the digit `cells` (each `(x, y, w, h)`: top-left pixel, 1-based, and
size in frame pixels), and `pattern`, one character per cell: `h`, `m`, `s` for the two digits each of hours, minutes
and seconds, `f` for the fraction digits (milliseconds: `fff`, 0.1 ms: `ffff`; none for a stamp of whole seconds)
and `x` for a digit to ignore (e.g. a field counter). A stamp without hours, minutes and seconds (only `f`) takes them from the first stamp of the
[`VTIFormat`](@ref), with a roll-over to the next second when its fraction is smaller.

`rows` selects the frame rows sampled in each cell: `:top` (rows 1, 3, 5, … from the top), `:bottom` (rows 2, 4, …)
or `:all`. Inserters that time-stamp every field draw each field's stamp into that field's rows only; sample those
rows. `field` is the field (1 = first exposed, 2 = second) the stamp belongs to, and `offset` [s] its nominal time
relative to the first stamp of the format (e.g. `+0.020` for the second field of PAL). `offset` is used only to learn
the glyphs ([`vti_learn`](@ref)). `blank_zeros = true` for inserters that suppress leading zeros of the fraction
(IOTA-VTI shows 9 ms as `  9`): a leading fraction cell that matches no glyph (correlation < 0.45) is read as 0.
"""
struct VTIStamp
    name::String
    cells::Vector{NTuple{4,Int}}
    pattern::String
    rows::Symbol
    field::Int
    offset::Float64
    blank_zeros::Bool
end

function VTIStamp(cells, pattern::AbstractString; rows::Symbol=:all, field::Integer=1, offset::Real=0.0,
                  name::AbstractString="", blank_zeros::Bool=false)
    rows in (:top, :bottom, :all) || throw(ArgumentError("rows must be :top, :bottom or :all"))
    length(cells) == length(pattern) || throw(DimensionMismatch("one pattern character per cell"))
    all(c -> c in "hmsfx", pattern) || throw(ArgumentError("pattern characters: h, m, s, f, x"))
    for c in "hms"
        count(==(c), pattern) in (0, 2) || throw(ArgumentError("pattern needs two or no '$c' digits"))
    end
    count(in("hms"), pattern) in (0, 6) || throw(ArgumentError("pattern needs all of hh, mm, ss or none"))
    count(in("hmsf"), pattern) >= 1 || throw(ArgumentError("pattern needs hh mm ss or fraction digits 'f'"))
    cs = [NTuple{4,Int}(Int.(Tuple(c))) for c in cells]
    all(c -> c[3] > 0 && c[4] > 0, cs) || throw(ArgumentError("cell sizes must be positive"))
    return VTIStamp(String(name), cs, String(pattern), rows, Int(field), Float64(offset), blank_zeros)
end

"""
    VTIFormat(stamps; device="") -> VTIFormat
    vti_format(:tim10_720x576) -> VTIFormat

The time stamps an inserter draws into each frame ([`VTIStamp`](@ref)); the first stamp must carry hours, minutes and
seconds. Overlay positions depend on the inserter, its settings and the digitiser, so describe them per recording
system: measure the cells on one frame (e.g. with [`vti_ascii`](@ref)) and use [`vti_cells`](@ref) for a row of
equally spaced digits. Presets ([`vti_format`](@ref)) exist only for layouts validated on real recordings.
"""
struct VTIFormat
    stamps::Vector{VTIStamp}
    device::String
    function VTIFormat(stamps::AbstractVector{VTIStamp}; device::AbstractString="")
        isempty(stamps) && throw(ArgumentError("no stamps"))
        'h' in stamps[1].pattern || throw(ArgumentError("the first stamp must contain hh, mm and ss"))
        return new(collect(stamps), String(device))
    end
end

"""
    vti_cells(x0, y0, w, h, n; pitch=w, gaps=Dict()) -> Vector{NTuple{4,Int}}

`n` digit cells of size `w × h` starting at the top-left pixel `(x0, y0)`, spaced by `pitch` pixels. `gaps` adds extra
space before given cells, e.g. `Dict(3 => 11, 5 => 11)` for "hh mm ss" with separators after the 2nd and 4th digit.
"""
function vti_cells(x0::Integer, y0::Integer, w::Integer, h::Integer, n::Integer; pitch::Integer=w, gaps=Dict{Int,Int}())
    out = NTuple{4,Int}[]; x = x0
    for i in 1:n
        x += get(gaps, i, 0)
        push!(out, (x, y0, w, h)); x += pitch
    end
    return out
end

"""
    vti_format(name::Symbol) -> VTIFormat

Validated overlay layouts:

- `:tim10_720x576`: GPS inserter of the TIM-10 type (5×7 dot-matrix font) digitised at 720 × 576 (PAL), as in
  J. M. Winkel's recording of 430P/Scotti, 2022-04-27 (SharpCap, raw AVI). Bottom line `YYMMDD:HHMMSS G E mmm`
  drawn into the top-field rows: stamp `E` (field 1); middle line `O mmm` in the bottom-field rows: stamp `O` (field 2,
  +20 ms). Per G. Dangl (2024) the E/O stamps of the TIM-10 give the exposure start of the field they are drawn in.
  The stamp of the other field stays visible in each field (20 ms older), so check the field assignment on the
  marker letters: `vti_field_of(img, (496, 513, 24, 28))` (E) is `:top` and `(497, 473, 24, 28)` (O) `:bottom`.
- `:iota_vti_720x576`: IOTA-VTI digitised at 720 × 576 (PAL), one line `hh:mm:ss  mmm mmm  ffff` in rows 507–536 on a
  23.57 px character grid from x = 62 (validated on the Tangra AAV of 2007 JK43, 2022-11-04, Sabadell; OSD lines
  506–535 per the file). Every field shows the whole line; each field writes its own stamp (the end of its exposure,
  Dangl 2012) into one of the two millisecond slots and leaves the other field's stamp in the other: the odd-counter
  field (here the top rows, exposed first) into the right slot, the even-counter field (bottom rows, 20 ms later)
  into the left slot, so the right slot is the same in both fields of a frame. Stamp 1 = hh:mm:ss + right slot (all
  rows); stamp 2 = left slot (bottom rows). Leading zeros of the milliseconds are blank (`blank_zeros`). With the
  opposite field order (bottom field first) the slots swap roles; check with the field counter.
"""
function vti_format(name::Symbol)
    if name === :tim10_720x576
        hms = [(x, 513, 20, 28) for x in (281, 312, 343, 374, 406, 437)]
        ms_e = [(x, 513, 20, 28) for x in (531, 562, 593)]
        ms_o = [(x, 473, 20, 28) for x in (531, 562, 593)]
        return VTIFormat([VTIStamp(vcat(hms, ms_e), "hhmmssfff"; rows=:top, field=1, offset=0.0, name="E"),
                          VTIStamp(ms_o, "fff"; rows=:bottom, field=2, offset=0.020, name="O")]; device="TIM-10")
    end
    if name === :iota_vti_720x576
        cx(k) = (62 + round(Int, 23.57k), 507, 18, 30)
        hms = [cx(k) for k in (0, 1, 3, 4, 6, 7)]
        return VTIFormat([VTIStamp(vcat(hms, [cx(k) for k in 15:17]), "hhmmssfff"; rows=:all, field=1, offset=0.0, name="odd",
                                   blank_zeros=true),
                          VTIStamp([cx(k) for k in 10:12], "fff"; rows=:bottom, field=2, offset=0.020, name="even",
                                   blank_zeros=true)];
                         device="IOTA-VTI")
    end
    throw(ArgumentError("unknown VTI format $name (available: :tim10_720x576, :iota_vti_720x576)"))
end

_rowsel(y0, h, rows) = rows === :all ? (y0:y0+h-1) : rows === :top ? (y0 + iseven(y0):2:y0+h-1) : (y0 + isodd(y0):2:y0+h-1)

# ---------------------------------------------------------------------------------------------
# Overlay cut-outs of many frames
# ---------------------------------------------------------------------------------------------

"""
    VTIOverlay(format, nframes) -> VTIOverlay

Cut-outs of the digit cells of `nframes` frames (16-bit, sampled rows only; ≈ 6 kB per frame for 10 cells), the input
of [`vti_learn`](@ref) and [`vti_read`](@ref). `vti_extract` streams the video once; inside your own pass over the
frames (e.g. together with the photometry) call `vti_extract!(overlay, i, k, img)` to store frame number `k` in slot
`i`.
"""
struct VTIOverlay
    format::VTIFormat
    frames::Vector{Int}
    data::Vector{Vector{Matrix{UInt16}}}     # data[stamp][cell][:, i]
end

function VTIOverlay(fmt::VTIFormat, n::Integer)
    data = [[zeros(UInt16, c[3] * length(_rowsel(c[2], c[4], s.rows)), n) for c in s.cells] for s in fmt.stamps]
    return VTIOverlay(fmt, zeros(Int, n), data)
end

"""
    vti_extract!(overlay, i, k, img) -> overlay

Store the digit cells of frame number `k` (image `img[x, y]`) in slot `i` of a [`VTIOverlay`](@ref): use it inside
your own pass over the frames, e.g. together with the photometry in [`foreach_frame`](@ref).
"""
function vti_extract!(ov::VTIOverlay, i::Integer, k::Integer, img::AbstractMatrix)
    ov.frames[i] = k
    for (j, s) in enumerate(ov.format.stamps), (c, cell) in enumerate(s.cells)
        x0, y0, w, h = cell
        (x0 + w - 1 <= size(img, 1) && y0 + h - 1 <= size(img, 2)) ||
            throw(ArgumentError("VTI cell $cell outside the $(size(img)) frame"))
        col = view(ov.data[j][c], :, i); p = 1
        for y in _rowsel(y0, h, s.rows), x in x0:x0+w-1
            col[p] = img[x, y]; p += 1
        end
    end
    return ov
end

"""
    vti_extract(video::VideoFile, format; frames=1:video.nframes) -> VTIOverlay

Stream `frames` of the video once ([`foreach_frame`](@ref)) and cut out the digit cells of `format` from each, for
[`vti_learn`](@ref) and [`vti_read`](@ref).
"""
function vti_extract(v::VideoFile, fmt::VTIFormat; frames::AbstractUnitRange{<:Integer}=1:v.nframes)
    ov = VTIOverlay(fmt, length(frames)); f0 = first(frames)
    foreach_frame((k, img) -> vti_extract!(ov, k - f0 + 1, k, img), v; frames=frames)
    return ov
end

function _cellvec(col::AbstractVector{<:Integer})
    v = Float64.(col); v .-= mean(v)
    n = norm(v)
    return n > 1e-9 ? v ./ n : v
end

"""
    vti_ascii(img, cell; rows=:all, threshold=nothing) -> String

Text picture of a region `cell = (x, y, w, h)` of a frame (`#` above `threshold`, default halfway between the darkest
and brightest pixel): to locate and check digit cells when setting up a [`VTIFormat`](@ref).
"""
function vti_ascii(img::AbstractMatrix, cell; rows::Symbol=:all, threshold=nothing)
    x0, y0, w, h = cell
    ys = _rowsel(y0, h, rows)
    reg = Float64.(img[x0:x0+w-1, ys])
    th = threshold === nothing ? (minimum(reg) + maximum(reg)) / 2 : threshold
    return join((join(reg[i, j] > th ? '#' : '.' for i in axes(reg, 1)) for j in axes(reg, 2)), "\n")
end

# ---------------------------------------------------------------------------------------------
# Glyph templates
# ---------------------------------------------------------------------------------------------

"""
    VTITemplates

Glyph templates learned by [`vti_learn`](@ref): for every stamp of the format a dictionary digit => normalised mean
cut-out (zero mean, unit norm). Digits never seen in a stamp are borrowed from another stamp with cells of the same
size.
"""
struct VTITemplates
    format::VTIFormat
    glyphs::Vector{Dict{Char,Vector{Float64}}}
end

_seconds_text(t, nf) = begin
    t = mod(t, 86400.0)
    s = floor(Int, t); f = floor(Int, (t - s) * 10^nf + 1e-6)
    f >= 10^nf && (s += 1; f -= 10^nf)
    (s ÷ 3600 % 24, s ÷ 60 % 60, s % 60, f)
end

# digits a stamp with `pattern` shows at time t (seconds of day)
function _stamp_digits(t::Real, pattern::AbstractString)
    nf = count(==('f'), pattern)
    h, m, s, f = _seconds_text(t, nf)
    hs, ms, ss, fs = lpad(h, 2, '0'), lpad(m, 2, '0'), lpad(s, 2, '0'), nf == 0 ? "" : lpad(f, nf, '0')
    out = Char[]; ih = im = is = jf = 0
    for c in pattern
        c == 'h' ? push!(out, hs[ih += 1]) : c == 'm' ? push!(out, ms[im += 1]) :
        c == 's' ? push!(out, ss[is += 1]) : c == 'f' ? push!(out, fs[jf += 1]) : push!(out, '?')
    end
    return out
end

"""
    parse_vti_time(s) -> Float64

Seconds of day from a stamp written as `"hh:mm:ss.fff"` (also `"hh mm ss.fff"` or `"hhmmss.fff"`).
"""
function parse_vti_time(s::AbstractString)
    d = filter(c -> isdigit(c) || c == '.', s)
    p = split(d, '.')
    length(p) <= 2 && length(p[1]) == 6 || throw(ArgumentError("cannot read time stamp \"$s\" (use hh:mm:ss.fff)"))
    h, m, sec = parse(Int, p[1][1:2]), parse(Int, p[1][3:4]), parse(Int, p[1][5:6])
    fr = length(p) == 2 && !isempty(p[2]) ? parse(Int, p[2]) / 10^length(p[2]) : 0.0
    return 3600h + 60m + sec + fr
end

function _predict_times(frames::AbstractVector{<:Integer}, labels::AbstractDict)
    ks = sort!(collect(keys(labels))); ts = [parse_vti_time(labels[k]) for k in ks]
    for i in 2:length(ts)
        ts[i] < ts[i-1] - 43200 && (ts[i:end] .+= 86400)       # midnight
    end
    out = similar(frames, Float64)
    for (i, k) in enumerate(frames)
        j = clamp(searchsortedlast(ks, k), 1, length(ks) - 1)
        out[i] = ts[j] + (ts[j+1] - ts[j]) * (k - ks[j]) / (ks[j+1] - ks[j])
    end
    return out
end

const _BLANK_MAXSCORE = 0.45

# cells of the fraction that show suppressed leading zeros (blank) for a stamp with blank_zeros
# cells whose digit is certainly the same over [t − margin, t + margin]: the stamp up to and including the cell must be
# the same at both ends. Comparing the digit alone is not enough — a digit can run through all values and return within
# the interval (the 0.1-ms digit over ±4 ms = ±40 units), which made vti_learn train wrong templates when the predicted
# times were off by a few 0.1 ms (28P/Neujmin, Sposetti's IOTA-VTI video, 2026-12-06: 416 of 1214 stamps misread).
function _stable_cells(s::VTIStamp, d0, d1, d2)
    out = falses(length(s.cells)); same = true
    for c in eachindex(s.cells)
        s.pattern[c] == 'x' && continue
        same &= d1[c] == d0[c] && d2[c] == d0[c]
        out[c] = same
    end
    return out
end

function _leading_zero_cells(s::VTIStamp, digits)
    lead = falses(length(s.cells))
    s.blank_zeros || return lead
    fidx = findall(==('f'), s.pattern)
    for (n, c) in enumerate(fidx)
        n == length(fidx) && break                         # the last digit is always shown
        digits[c] == '0' || break
        lead[c] = true
    end
    return lead
end

function _mean_templates(acc, cnt)
    return Dict(c => (v = acc[c] ./ cnt[c]; v .-= mean(v); n = norm(v); n > 0 ? v ./ n : v) for c in keys(acc) if cnt[c] > 0)
end

function _classify(v::AbstractVector{Float64}, g::Dict{Char,Vector{Float64}})
    best, second, bc = -Inf, -Inf, '?'
    for (c, tpl) in g
        length(tpl) == length(v) || continue
        r = dot(v, tpl)
        if r > best
            second = best; best = r; bc = c
        elseif r > second
            second = r
        end
    end
    return bc, best, isfinite(second) ? best - second : best
end

"""
    vti_learn(overlay, labels; margin=0.004, minscore=0.8, minmargin=0.1, rounds=0) -> VTITemplates

Learn the digit glyphs of an inserter from the recording itself. `labels` maps frame numbers to the time shown by the
first stamp, read by eye, e.g. `Dict(1 => "22:13:14.429", 30016 => "22:33:15.093")`: at least two frames, best near
the start and the end of the overlay cut-outs. The stamps of all other frames are predicted by linear interpolation
(plus each stamp's `offset`), and every cell whose digit cannot change within `± margin` around the prediction
(the stamp up to and including that cell is the same at both ends, i.e. unambiguous despite drift and jitter)
contributes to the mean template of that digit; places finer than the margin (the 1-ms and 0.1-ms digits for 4 ms)
are never used. The tens of milliseconds
and the seconds run through all digits within seconds, so every digit is learned even where a place (e.g. the
millisecond units at a 40 ms frame step) hardly changes: a stamp's glyphs serve all its cells. Optionally, `rounds`
self-training passes re-learn the templates from all cells classified with correlation ≥ `minscore` and a lead ≥
`minmargin` over the next-best digit; off by default, because on short or noisy samples (e.g. the 25 calibration
frames of an AAV file) they can lock in a confusion such as 8 → 6.

Template matching (normalised cross-correlation of the cut-outs) needs no font definition and works for any
inserter font, blurred or not, provided the overlay sits at a fixed position.
"""
function vti_learn(ov::VTIOverlay, labels::AbstractDict; margin::Real=0.004, minscore::Real=0.8, minmargin::Real=0.1,
                   rounds::Integer=0)
    length(labels) >= 2 || throw(ArgumentError("give the stamp of at least two frames"))
    fmt = ov.format
    tpred = _predict_times(ov.frames, labels)
    glyphs = Dict{Char,Vector{Float64}}[]
    for (j, s) in enumerate(fmt.stamps)
        acc = Dict{Char,Vector{Float64}}(); cnt = Dict{Char,Int}()
        for i in eachindex(tpred)
            t = tpred[i] + s.offset
            d0, d1, d2 = _stamp_digits(t, s.pattern), _stamp_digits(t - margin, s.pattern), _stamp_digits(t + margin, s.pattern)
            lead = _leading_zero_cells(s, d0)
            stable = _stable_cells(s, d0, d1, d2)
            for c in eachindex(s.cells)
                (!stable[c] || lead[c]) && continue
                v = _cellvec(view(ov.data[j][c], :, i))
                ch = d0[c]
                haskey(acc, ch) ? (acc[ch] .+= v; cnt[ch] += 1) : (acc[ch] = copy(v); cnt[ch] = 1)
            end
        end
        push!(glyphs, _mean_templates(acc, cnt))
    end
    _borrow_glyphs!(glyphs)
    for _ in 1:rounds
        new = Dict{Char,Vector{Float64}}[]
        for (j, s) in enumerate(fmt.stamps)
            acc = Dict{Char,Vector{Float64}}(); cnt = Dict{Char,Int}()
            for c in eachindex(s.cells), i in eachindex(ov.frames)
                s.pattern[c] == 'x' && continue
                v = _cellvec(view(ov.data[j][c], :, i))
                ch, r, dm = _classify(v, glyphs[j])
                s.blank_zeros && s.pattern[c] == 'f' && r < _BLANK_MAXSCORE && continue
                (r >= minscore && dm >= minmargin) || continue
                haskey(acc, ch) ? (acc[ch] .+= v; cnt[ch] += 1) : (acc[ch] = copy(v); cnt[ch] = 1)
            end
            g = _mean_templates(acc, cnt)
            for (ch, v) in glyphs[j]                     # keep digits not confirmed in this round
                haskey(g, ch) || (g[ch] = v)
            end
            push!(new, g)
        end
        glyphs = new
        _borrow_glyphs!(glyphs)
    end
    missing_digits = [setdiff(collect('0':'9'), keys(g)) for g in glyphs]
    any(!isempty, missing_digits) && @warn "vti_learn: digits not learned per stamp: $missing_digits"
    return VTITemplates(fmt, glyphs)
end

function _borrow_glyphs!(glyphs)
    for g in glyphs, h in glyphs
        g === h && continue
        L = isempty(g) ? -1 : length(first(values(g)))
        for (c, v) in h
            !haskey(g, c) && length(v) == L && (g[c] = v)
        end
    end
    return glyphs
end

# ---------------------------------------------------------------------------------------------
# Reading the stamps
# ---------------------------------------------------------------------------------------------

"""
    vti_read(overlay, templates) -> NamedTuple

OCR of every stamp of every frame of `overlay`. Returns `(frames, t, text, score, margin)`: `t[i, j]` the time of
stamp `j` in frame `frames[i]` in seconds of day (UTC as inserted; `NaN` if unreadable, e.g. hours > 23), `text[i, j]`
the digits read (`hhmmss.fff` or `.fff`), `score[i, j]` the lowest correlation of its cells with the chosen glyphs
(1 = perfect) and `margin[i, j]` the smallest lead of the chosen over the next-best glyph. Stamps without hours,
minutes and seconds take them from stamp 1 of the same frame, rolling over to the next second (or minute, …) when
their fraction is smaller than that of stamp 1.

Low `score` or `margin` flags damaged stamps (dropouts, a second-change caught mid-field); [`vti_timebase`](@ref)
then finds them as outliers of the linear time base.
"""
function vti_read(ov::VTIOverlay, tp::VTITemplates)
    fmt = ov.format; N = length(ov.frames); S = length(fmt.stamps)
    t = fill(NaN, N, S); text = fill("", N, S); score = zeros(N, S); marg = zeros(N, S)
    for i in 1:N
        base = NaN
        for (j, s) in enumerate(fmt.stamps)
            chars = Char[]; smin = Inf; mmin = Inf
            leading = true; nf = count(==('f'), s.pattern); kf = 0
            for c in eachindex(s.cells)
                if s.pattern[c] == 'x'
                    push!(chars, 'x'); continue
                end
                ch, r, dm = _classify(_cellvec(view(ov.data[j][c], :, i)), tp.glyphs[j])
                if s.pattern[c] == 'f'
                    kf += 1
                    if s.blank_zeros && leading && kf < nf && r < _BLANK_MAXSCORE
                        push!(chars, '0'); continue                  # suppressed leading zero
                    end
                    leading = false
                end
                push!(chars, ch); smin = min(smin, r); mmin = min(mmin, dm)
            end
            isfinite(smin) || (smin = 1.0; mmin = 1.0)
            score[i, j] = smin; marg[i, j] = mmin
            dig(c) = String([chars[k] for k in eachindex(chars) if s.pattern[k] == c])
            hs, ms, ss, fs = dig('h'), dig('m'), dig('s'), dig('f')
            text[i, j] = (isempty(hs) ? "" : hs * ms * ss) * "." * fs
            all(isdigit, fs) || continue
            frac = isempty(fs) ? 0.0 : parse(Int, fs) / 10^length(fs)
            if !isempty(hs)
                all(isdigit, hs * ms * ss) || continue
                h, m, sec = parse(Int, hs), parse(Int, ms), parse(Int, ss)
                (h <= 23 && m <= 59 && sec <= 60) || continue
                t[i, j] = 3600h + 60m + sec + frac
                j == 1 && (base = 3600h + 60m + sec)
            elseif isfinite(base)
                tt = base + frac
                tt < t[i, 1] - 0.5 && (tt += 1)
                t[i, j] = tt
            end
        end
    end
    return (frames=copy(ov.frames), t=t, text=text, score=score, margin=marg)
end

"""
    vti_field_of(img, cell) -> (field, top, bottom)

Which field rows a part of the overlay (e.g. the `E`/`O` marker or the millisecond digits of a stamp) is drawn into:
`:top` (rows 1, 3, …), `:bottom` (rows 2, 4, …) or `:both`, from the contrast (pixel scatter) of the two row sets
within `cell = (x, y, w, h)`. Field-wise inserters draw each field's stamp only into that field: this tells which
field carries which stamp, the step where a 20 ms (PAL) or 16.7 ms (NTSC) error is easily made (see the 430P/Scotti
analysis). Check it on a few frames, best one where the digits differ between the fields.
"""
function vti_field_of(img::AbstractMatrix, cell)
    x0, y0, w, h = cell
    ct(rows) = (v = Float64.(vec(img[x0:x0+w-1, _rowsel(y0, h, rows)])); std(v))
    top, bot = ct(:top), ct(:bottom)
    f = top > 2bot ? :top : bot > 2top ? :bottom : :both
    return (field=f, top=top, bottom=bot)
end

# ---------------------------------------------------------------------------------------------
# Time base
# ---------------------------------------------------------------------------------------------

"""
    vti_timebase(t; period=nothing, tol=0.004, frames=1:length(t)) -> NamedTuple

Audit of a series of inserted time stamps `t` [s], one per frame (e.g. column 1 of [`vti_read`](@ref)`.t`, or the
stamps of one field), and a linear time base fitted to it.

1. Unreadable stamps (`NaN`) are skipped. The nominal frame period is `period` or the median step between consecutive
   readable frames.
2. Isolated stamps that disagree with both neighbours, which agree with each other, are *outliers* (flag
   `:second`, `:minute`, `:hour` for an error of one roll-over unit, as when an inserter's seconds digit lags at the
   change of second, otherwise `:outlier`).
3. Steps of whole periods between consecutive good stamps are *dropped frames* (`+j` periods, flag `:dropped` on the
   first frame after the gap) or *duplicated frames* (`-j`, flag `:duplicate`); other steps beyond `tol` are flagged
   `:jump`.
4. Each frame gets its period count `n` (frame index corrected for dropped and duplicated frames) and the line
   `t = t0 + P·n` is fitted to the good stamps by least squares, with residuals beyond `max(tol, 4·rms)` removed once.
   A free `P` absorbs the drift of the camera's video clock against the GPS-disciplined inserter (≈ 1e-5 relative is
   common for PAL cameras).

Returns `(t, n, residual, flag, t0, period, rms, ngood, events)`: `t` the fitted time of every frame (also of
unreadable and outlier frames), `residual` the stamp minus the fit, `flag` per frame (`:ok`, `:unread`, `:outlier`,
`:second`, …, `:dropped`, `:duplicate`, `:jump`), and `events` a list of `(frame, flag, steps)` with `frame` from
`frames`. Field times: [`vti_field_times`](@ref).
"""
function vti_timebase(t::AbstractVector{<:Real}; period=nothing, tol::Real=0.004, frames=1:length(t))
    N = length(t); length(frames) == N || throw(DimensionMismatch("frames and t lengths differ"))
    t = Float64.(t)
    good = isfinite.(t)
    count(good) >= 3 || throw(ArgumentError("fewer than 3 readable stamps"))
    gi = findall(good)
    P = period === nothing ? median([(t[gi[i+1]] - t[gi[i]]) for i in 1:length(gi)-1 if gi[i+1] == gi[i] + 1]) : Float64(period)
    P > 0 || throw(ArgumentError("non-positive frame period"))
    flag = fill(:ok, N); flag[.!good] .= :unread
    events = Tuple{Int,Symbol,Int}[]
    # 2. isolated outliers (two passes, so that pairs of neighbouring outliers are found too)
    for _ in 1:2
        gi = findall(i -> flag[i] in (:ok,), 1:N)
        for q in 2:length(gi)-1
            p, k, r = gi[q-1], gi[q], gi[q+1]
            e1 = t[k] - t[p] - P * (k - p); e2 = t[r] - t[k] - P * (r - k)
            if abs(e1) > tol && abs(e2) > tol && abs(e1 + e2) < tol
                flag[k] = :outlier
            end
        end
        length(gi) >= 2 && (k = gi[1]; e = t[gi[2]] - t[k] - P * (gi[2] - k); abs(e) > tol && abs(e - round(e / P) * P) > tol &&
                            (flag[k] = :outlier))
        length(gi) >= 2 && (k = gi[end]; e = t[k] - t[gi[end-1]] - P * (k - gi[end-1]); abs(e) > tol &&
                            abs(e - round(e / P) * P) > tol && (flag[k] = :outlier))
    end
    # 3. steps between consecutive good stamps
    q = zeros(Int, N); acc = 0; prev = 0
    for k in 1:N
        if flag[k] === :ok
            if prev > 0
                e = t[k] - t[prev] - P * (k - prev)
                j = round(Int, e / P)
                if j != 0
                    acc += j
                    fl = abs(e - j * P) <= tol ? (j > 0 ? :dropped : :duplicate) : :jump
                    flag[k] = fl; push!(events, (frames[k], fl, j))
                elseif abs(e) > tol
                    flag[k] = :jump; push!(events, (frames[k], :jump, 0))
                end
            end
            prev = k
        end
        q[k] = acc
    end
    n = collect(0:N-1) .+ q
    # 4. linear fit on the good stamps
    use = [flag[k] in (:ok, :dropped, :duplicate) for k in 1:N]
    a, b = _linfit(n[use], t[use])
    res = t .- (a .+ b .* n)
    rms = sqrt(mean(abs2, res[use]))
    clip = use .& (abs.(res) .> max(tol, 4rms))
    if any(clip)
        use .&= .!clip
        a, b = _linfit(n[use], t[use])
        res = t .- (a .+ b .* n)
        rms = sqrt(mean(abs2, res[use]))
        for k in findall(clip)
            flag[k] = :outlier
        end
    end
    for k in 1:N
        if flag[k] === :outlier
            r = res[k]
            for (u, fl) in ((1.0, :second), (60.0, :minute), (3600.0, :hour), (86400.0, :day))
                m = round(r / u)
                if abs(m) == 1 && abs(r - m * u) <= tol + 2P      # a roll-over lag is one unit; more is garbage
                    flag[k] = fl; break
                end
            end
            push!(events, (frames[k], flag[k], 0))
        end
    end
    sort!(events; by=first)
    return (t=a .+ b .* n, n=n, residual=res, flag=flag, t0=a, period=b, rms=rms, ngood=count(use), events=events)
end

function _linfit(x::AbstractVector, y::AbstractVector)
    xm, ym = mean(x), mean(y)
    b = sum((x .- xm) .* (y .- ym)) / sum(abs2, x .- xm)
    return ym - b * xm, b
end

"""
    vti_field_times(tb; stamp_field=1) -> (field1, field2)

Times of the two fields of every frame from a [`vti_timebase`](@ref) result `tb` fitted to stamps of field
`stamp_field`: the other field is half a frame period later (`stamp_field = 1`) or earlier (`stamp_field = 2`).
These are the *inserted* times; the meaning of a stamp relative to the exposure (start, end, previous field) depends
on the inserter and the camera delay on the camera: correct them with Occultations.jl (`video_time_correction`).
"""
function vti_field_times(tb; stamp_field::Integer=1)
    stamp_field in (1, 2) || throw(ArgumentError("stamp_field must be 1 or 2"))
    h = tb.period / 2
    return stamp_field == 1 ? (tb.t, tb.t .+ h) : (tb.t .- h, tb.t)
end
