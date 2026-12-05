# ADV (Astro Digital Video) files, format version 2: OccuRec, ADVS, the AAV v2 recordings of analogue cameras and
# other recorders write them, with a UTC (GPS) mid-exposure time stamp for every frame.
#
# Implemented from "FSTS and ADV File Formats, Version 2.1 Specification" (ADV Standard Working Group, 2020-02-09)
# and the reference reader ADVCore (https://github.com/AstroDigitalVideo/ADVCore, MPL-2.0: adv2_file.cpp,
# adv2_image_layout.cpp, adv2_status_section.cpp; QuickLZ 1.5 level 1 and the Lagarith16 range coder ported from
# quicklz.c, Compressor.cpp, RangeCoder.cpp, ProbabilityCoder.cpp). User request 2026-12-05.

const _ADV_MAGIC = 0x46545346                 # "FSTF"
const _ADV_FRAME_MAGIC = 0xEE0122FF
const _ADV_EPOCH = DateTime(2010, 1, 1)       # zero of the UTC time stamps (ns), JD 2455197.5

"""
    ADVLayout

An image layout of an ADV file: `id`, `bpp` (bits per stored pixel: 8, 12 or 16), `layout` (`"FULL-IMAGE-RAW"`,
`"12BIT-IMAGE-PACKED"`, `"8BIT-COLOR-IMAGE"`), `compression` (`"UNCOMPRESSED"`, `"QUICKLZ"`, `"LAGARITH16"`),
`rois` (`(left, top, width, height)`, 0-based, empty = full image) and all its `tags`.
"""
struct ADVLayout
    id::Int
    bpp::Int
    layout::String
    compression::String
    rois::Vector{NTuple{4,Int}}
    tags::Dict{String,String}
end

"""
    ADVFile(path) -> ADVFile

Header, index and metadata of an ADV file (format version 2, "FSTF" container). Fields: `path`, `version`, `nx`,
`ny`, `bpp` (camera bit depth), `nframes` (MAIN stream), `ncalibration`, `clock` (MAIN stream tick frequency [Hz]),
`layouts` (id => [`ADVLayout`](@ref)), `image_tags`, `status_tags` (name and type of each status entry),
`utc_accuracy` [s], `metadata` (system metadata: recorder, camera, observer, …), `user_metadata`, and the frame
index of both streams.

Files converted by Tangra from analogue video (AAV) can carry no UTC stamps (all zero): their time is in the VTI
overlay of the images, to be read with [`vti_extract`](@ref)-style OCR. Read frames with [`read_adv`](@ref), times with [`adv_times`](@ref) / [`adv_seconds`](@ref), stream all frames with
[`foreach_frame`](@ref), or get a light curve directly with [`video_lightcurve`](@ref). Format version 1 files
(early ADVS/OccuRec) are not supported.
"""
struct ADVFile
    path::String
    version::Int
    nx::Int
    ny::Int
    bpp::Int
    nframes::Int
    ncalibration::Int
    clock::Float64
    clock_calibration::Float64
    layouts::Dict{Int,ADVLayout}
    image_tags::Dict{String,String}
    status_tags::Vector{Tuple{String,Int}}
    utc_accuracy::Float64
    metadata::Dict{String,String}
    user_metadata::Dict{String,String}
    stream_metadata::Vector{Dict{String,String}}
    index::Vector{Vector{Tuple{Int64,Int64,UInt32}}}      # per stream: (elapsed ticks, file offset, bytes)
end

_advstr(io) = (n = read(io, UInt16); String(read(io, n)))
_advtags8(io) = Dict(_advstr(io) => _advstr(io) for _ in 1:read(io, UInt8))
function _advtags32(io)
    n = read(io, UInt32)
    d = Dict{String,String}()
    for _ in 1:n
        k = _advstr(io); d[k] = _advstr(io)
    end
    return d
end

function ADVFile(path::AbstractString)
    isfile(path) || throw(ArgumentError("no such file: $path"))
    open(path, "r") do io
        ltoh(read(io, UInt32)) == _ADV_MAGIC || throw(ArgumentError("$path is not an ADV/FSTF file"))
        ver = Int(read(io, UInt8))
        ver == 2 || throw(ArgumentError("ADV format version $ver is not supported (only version 2)"))
        read(io, UInt32)
        idxoff, sysoff, useroff = read(io, Int64), read(io, Int64), read(io, Int64)
        ns = Int(read(io, UInt8))
        streams = [(name=_advstr(io), n=Int(read(io, UInt32)), clock=Float64(read(io, Int64)), acc=read(io, UInt32),
                    metaoff=read(io, Int64)) for _ in 1:ns]
        nsec = Int(read(io, UInt8))
        secs = Dict(_advstr(io) => read(io, Int64) for _ in 1:nsec)
        haskey(secs, "IMAGE") && haskey(secs, "STATUS") || throw(ArgumentError("ADV file without IMAGE/STATUS sections"))
        smeta = Dict{String,String}[]
        for s in streams
            if s.metaoff > 0
                seek(io, s.metaoff); push!(smeta, _advtags8(io))
            else
                push!(smeta, Dict{String,String}())
            end
        end
        # IMAGE section
        seek(io, secs["IMAGE"])
        read(io, UInt8)
        nx, ny, bpp = Int(read(io, UInt32)), Int(read(io, UInt32)), Int(read(io, UInt8))
        lays = Dict{Int,ADVLayout}()
        for _ in 1:read(io, UInt8)
            id = Int(read(io, Int8)); read(io, UInt8)
            lbpp = Int(read(io, UInt8))
            tags = _advtags8(io)
            nroi = parse(Int, get(tags, "ROI-COUNT", "0"))
            rois = [(parse(Int, tags["ROI-LEFT-$i"]), parse(Int, tags["ROI-TOP-$i"]), parse(Int, tags["ROI-WIDTH-$i"]),
                     parse(Int, tags["ROI-HEIGHT-$i"])) for i in 0:nroi-1]
            lays[id] = ADVLayout(id, lbpp, get(tags, "DATA-LAYOUT", "FULL-IMAGE-RAW"),
                                 get(tags, "SECTION-DATA-COMPRESSION", "UNCOMPRESSED"), rois, tags)
        end
        itags = _advtags8(io)
        # STATUS section
        seek(io, secs["STATUS"])
        read(io, UInt8)
        acc = read(io, Int64) * 1e-9
        stags = [(_advstr(io), Int(read(io, UInt8))) for _ in 1:read(io, UInt8)]
        meta = (sysoff > 0 && sysoff < filesize(path)) ? (seek(io, sysoff); _advtags32(io)) : Dict{String,String}()
        umeta = (useroff > 0 && useroff < filesize(path)) ? (seek(io, useroff); _advtags32(io)) : Dict{String,String}()
        # index
        index = [Tuple{Int64,Int64,UInt32}[] for _ in 1:ns]
        if idxoff > 0 && idxoff < filesize(path)
            seek(io, idxoff)
            nis = Int(read(io, UInt8))
            offs = [read(io, UInt32) for _ in 1:nis]
            # the index blocks follow each other; read them in sequence from the first one (some older writers,
            # e.g. Tangra's AAV export of 2015, store the offset of the second block 3 bytes short)
            seek(io, idxoff + offs[1])
            for j in 1:min(nis, ns)
                index[j] = [(read(io, Int64), read(io, Int64), read(io, UInt32)) for _ in 1:read(io, UInt32)]
            end
        else
            index = _adv_rebuild_index(io, ns)
            @warn "ADVFile: no index table in $path (interrupted recording?); rebuilt from the frame magic numbers"
        end
        return ADVFile(String(path), ver, nx, ny, bpp, length(index[1]), ns > 1 ? length(index[2]) : 0,
                       streams[1].clock, ns > 1 ? streams[2].clock : NaN, lays, itags, stags, acc, meta, umeta, smeta,
                       index)
    end
end

# rebuild the index of an interrupted recording by scanning for the frame magic (spec, "Reconstruction")
function _adv_rebuild_index(io, ns)
    seekstart(io); data = read(io)
    index = [Tuple{Int64,Int64,UInt32}[] for _ in 1:ns]
    m = reinterpret(UInt8, [htol(_ADV_FRAME_MAGIC)])
    i = 35
    while i <= length(data) - 25
        if data[i] == m[1] && data[i+1] == m[2] && data[i+2] == m[3] && data[i+3] == m[4]
            sid = Int(data[i+4]) + 1
            L = ltoh(reinterpret(UInt32, data[i+21:i+24])[1])
            j = i + 25 + L
            j + 3 <= length(data) || break
            S = ltoh(reinterpret(UInt32, data[j:j+3])[1])
            n = 21 + L + 4 + S
            sid <= ns && push!(index[sid], (0, i - 1, UInt32(n)))
            i += 4 + n
        else
            i += 1
        end
    end
    return index
end

Base.show(io::IO, a::ADVFile) = print(io, "ADVFile(\"", basename(a.path), "\", v", a.version, ", ", a.nx, "×", a.ny, ", ",
                                      a.bpp, " bit, ", a.nframes, " frames + ", a.ncalibration, " calibration)")

# --- decompression ------------------------------------------------------------------------------

_qlz_rd(b, i, n) = n == 4 ? UInt32(b[i]) | UInt32(b[i+1]) << 8 | UInt32(b[i+2]) << 16 | UInt32(b[i+3]) << 24 :
                   n == 3 ? UInt32(b[i]) | UInt32(b[i+1]) << 8 | UInt32(b[i+2]) << 16 : UInt32(b[i])
_qlz_hash(i::UInt32) = ((i >> 12) ⊻ i) & 0x00000fff

"""
    qlz_decompress(src::AbstractVector{UInt8}) -> Vector{UInt8}

Decompress one QuickLZ 1.5 block (compression level 1, no streaming buffer, as used by ADV files).
"""
function qlz_decompress(src::AbstractVector{UInt8})
    s = Vector{UInt8}(src); append!(s, zeros(UInt8, 8))
    flags = s[1]
    n = (flags & 0x02) == 0x02 ? 4 : 1
    hdr = 2n + 1
    size = Int(_qlz_rd(s, 2 + n, n) & (0xffffffff >> ((4 - n) * 8)))
    if (flags & 0x01) == 0
        return s[hdr+1:hdr+size]
    end
    (flags >> 2) & 0x03 == 1 || throw(ArgumentError("QuickLZ level $((flags >> 2) & 0x03) not supported (only level 1)"))
    dst = zeros(UInt8, size + 8)
    htab = zeros(Int, 4096)
    bitlut = (4, 0, 1, 0, 2, 0, 1, 0, 3, 0, 1, 0, 2, 0, 1, 0)
    si = hdr + 1; di = 1
    lastdst = size; lastmatch = size - 10
    lasthashed = 0
    cword = UInt32(1)
    updhash(upto) = while lasthashed < upto
        lasthashed += 1
        htab[_qlz_hash(_qlz_rd(dst, lasthashed, 3))+1] = lasthashed
    end
    while true
        if cword == 1
            cword = _qlz_rd(s, si, 4); si += 4
        end
        fetch = _qlz_rd(s, si, 4)
        if (cword & 1) == 1
            cword >>= 1
            h = Int((fetch >> 4) & 0xfff)
            o = htab[h+1]
            if (fetch & 0xf) != 0
                ml = Int(fetch & 0xf) + 2; si += 2
            else
                ml = Int(s[si+2]); si += 3
            end
            (o >= 1 && di + ml - 1 <= length(dst)) || throw(ArgumentError("corrupt QuickLZ data"))
            for j in 0:ml-1
                dst[di+j] = dst[o+j]
            end
            di += ml
            updhash(di - ml)
            lasthashed = di - 1
        elseif di < lastmatch
            nlit = bitlut[(cword & 0xf)+1]
            for j in 0:3
                dst[di+j] = s[si+j]
            end
            cword >>= nlit; di += nlit; si += nlit
            updhash(di - 3)
        else
            while di <= lastdst
                if cword == 1
                    si += 4; cword = UInt32(1) << 31
                end
                dst[di] = s[si]; di += 1; si += 1
                cword >>= 1
            end
            return dst[1:size]
        end
    end
end

"""
    lagarith16_decompress(src::AbstractVector{UInt8}, nsymbols) -> Vector{UInt16}

Decompress a LAGARITH16 block of an ADV file: `nsymbols` 16-bit values (a static probability table followed by a
range-coded stream; an all-zero 8-byte header marks raw data).
"""
function lagarith16_decompress(src::AbstractVector{UInt8}, nsym::Integer)
    b = Vector{UInt8}(src); append!(b, zeros(UInt8, 8))
    if all(iszero, @view b[1:8])
        return Vector{UInt16}(reinterpret(UInt16, b[9:8+2nsym])) .|> ltoh
    end
    rs(i) = UInt16(b[2i+1]) | UInt16(b[2i+2]) << 8          # i-th little-endian UInt16 (0-based)
    nt = Int(rs(0)) + 1
    vals = [rs(a) for a in 1:nt]
    nt == 1 && return fill(vals[1], nsym)
    FB = 20
    # ProbabilityCoder: descending probabilities, LSB-first bits, bit width shrinking to the last value's top bit
    pos0 = 2 * (nt + 1); bitpos = 0; maxv = UInt32(1) << (FB - 1)
    cprob = zeros(Int, nt + 1); cp = 0
    for a in 1:nt
        cprob[a] = cp
        if maxv <= 1
            v = 1
        else
            v = 0; newmax = UInt32(0); bit = UInt32(1)
            while bit <= maxv
                if (b[pos0+(bitpos>>3)+1] >> (bitpos & 7)) & 0x01 == 0x01
                    newmax = bit; v += Int(bit)
                end
                bitpos += 1; bit <<= 1
            end
            maxv = newmax
        end
        v == 0 && throw(ArgumentError("corrupt LAGARITH16 probability table"))
        cp += v
    end
    cp == 1 << FB || throw(ArgumentError("corrupt LAGARITH16 probability table"))
    cprob[nt+1] = 1 << FB
    p = pos0 + (bitpos >> 3) + ((bitpos & 7) > 0) + 1          # 1-based start of the range-coded stream
    # range decoder (RangeCoder.cpp)
    lookup = zeros(Int, 4096); h = 2
    for a in 0:4095
        while h <= nt && cprob[h] <= (a << (FB - 12))
            h += 1
        end
        lookup[a+1] = h - 1
    end
    out = Vector{UInt16}(undef, nsym)
    range = UInt32(0x80000000)
    low = UInt32(b[p]) << 24 | UInt32(b[p+1]) << 16 | UInt32(b[p+2]) << 8 | UInt32(b[p+3]); p += 4
    for k in 1:nsym
        while range <= 0x00800000
            range <<= 8; low = (low << 8) + UInt32(b[min(p, length(b))]); p += 1
        end
        help = range >> FB
        x = lookup[Int((low ÷ help) >> (FB - 12))+1]
        while x < nt && UInt32(cprob[x+1]) * help <= low
            x += 1
        end
        low -= UInt32(cprob[x]) * help
        out[k] = vals[x]
        range = UInt32(cprob[x+1] - cprob[x]) * help
    end
    return out
end

# --- frames ----------------------------------------------------------------------------------------

function _adv_entry(a::ADVFile, k::Integer, stream::Symbol)
    j = stream === :main ? 1 : stream === :calibration ? 2 : throw(ArgumentError("stream must be :main or :calibration"))
    1 <= k <= length(a.index[j]) || throw(BoundsError(a.index[j], k))
    return a.index[j][k]
end

function _adv_status(a::ADVFile, st::AbstractVector{UInt8})
    io = IOBuffer(st)
    utc = read(io, Int64); expo = read(io, UInt32)
    tags = Dict{String,Any}()
    eof(io) && return utc, expo, tags
    for _ in 1:read(io, UInt8)
        id = Int(read(io, UInt8)) + 1
        name, typ = a.status_tags[id]
        tags[name] = typ == 0 ? read(io, Int8) : typ == 1 ? read(io, Int16) : typ == 2 ? read(io, Int32) :
                     typ == 3 ? read(io, Int64) : typ == 4 ? read(io, Float32) : typ == 5 ? _advstr(io) :
                     throw(ArgumentError("unknown ADV status tag type $typ"))
    end
    return utc, expo, tags
end

function _adv_pixels(a::ADVFile, lay::ADVLayout, data::AbstractVector{UInt8})
    npx = isempty(lay.rois) ? a.nx * a.ny : sum(r[3] * r[4] for r in lay.rois)
    raw = if lay.compression == "UNCOMPRESSED"
        data
    elseif lay.compression == "QUICKLZ"
        qlz_decompress(data)
    elseif lay.compression == "LAGARITH16"
        nb = lay.layout == "8BIT-COLOR-IMAGE" ? 3npx : lay.bpp == 16 ? 2npx : lay.bpp == 12 ? 3npx ÷ 2 : npx
        Vector{UInt8}(reinterpret(UInt8, htol.(lagarith16_decompress(data, cld(nb, 2)))))
    else
        throw(ArgumentError("unknown ADV compression $(lay.compression)"))
    end
    px = Vector{UInt16}(undef, npx)
    if lay.layout == "8BIT-COLOR-IMAGE"
        for i in 1:npx
            px[i] = UInt16(round(Int, (Int(raw[3i-2]) + Int(raw[3i-1]) + Int(raw[3i])) / 3))
        end
    elseif lay.bpp == 16
        be = uppercase(get(a.image_tags, "IMAGE-BYTE-ORDER", get(lay.tags, "IMAGE-BYTE-ORDER", "LITTLE-ENDIAN"))) == "BIG-ENDIAN"
        for i in 1:npx
            lo, hi = raw[2i-1], raw[2i]
            px[i] = be ? UInt16(lo) << 8 | hi : UInt16(hi) << 8 | lo
        end
    elseif lay.bpp == 12
        for i in 1:2:npx
            j = 3 * (i ÷ 2) + 1
            b1, b2, b3 = UInt16(raw[j]), UInt16(raw[j+1]), UInt16(raw[j+2])
            px[i] = (b1 << 4) + ((b2 >> 4) & 0x0f)
            i < npx && (px[i+1] = ((b2 & 0x0f) << 8) + b3)
        end
    elseif lay.bpp == 8
        px .= @view raw[1:npx]
    else
        throw(ArgumentError("ADV layout with $(lay.bpp) bits per pixel not supported"))
    end
    isempty(lay.rois) && return reshape(px, a.nx, a.ny)
    img = zeros(UInt16, a.nx, a.ny); p = 1
    for (l, t, w, h) in lay.rois
        img[l+1:l+w, t+1:t+h] .= reshape(px[p:p+w*h-1], w, h); p += w * h
    end
    return img
end

"""
    read_adv(adv::ADVFile, k; stream=:main) -> NamedTuple

Frame `k` (1-based) of the MAIN (or `:calibration`) stream: `(image, utc, mid, exposure, status, start_ticks,
end_ticks, layout)`. `image[x, y]` is a `Matrix{UInt16}` (pixel values as recorded: 8, 12 or 16 bit; colour layouts
averaged to grey; ROI layouts placed into a full-size zero image). `utc` is the UTC time of the *middle* of the
exposure in nanoseconds since 2010-01-01 00:00 UTC, `mid` the same as `DateTime` (millisecond resolution), `exposure`
in seconds, and `status` the frame's status entries (e.g. `"SystemTime"`, `"TrackedSatellites"`, `"Gain"`,
`"Error"`). `start_ticks` / `end_ticks` are the recorder's clock ticks (frequency `adv.clock`), not UTC.
"""
function read_adv(a::ADVFile, k::Integer; stream::Symbol=:main)
    _, off, nb = _adv_entry(a, k, stream)
    buf = open(a.path, "r") do io
        seek(io, off); read(io, 4 + nb)
    end
    ltoh(reinterpret(UInt32, buf[1:4])[1]) == _ADV_FRAME_MAGIC || throw(ArgumentError("no ADV frame at offset $off"))
    t1 = ltoh(reinterpret(Int64, buf[6:13])[1]); t2 = ltoh(reinterpret(Int64, buf[14:21])[1])
    L = Int(ltoh(reinterpret(UInt32, buf[22:25])[1]))
    lid = Int(reinterpret(Int8, buf[26:26])[1])
    lay = a.layouts[lid]
    img = _adv_pixels(a, lay, @view buf[28:25+L])
    S = Int(ltoh(reinterpret(UInt32, buf[26+L:29+L])[1]))
    utc, expo, tags = _adv_status(a, @view buf[30+L:29+L+S])
    return (image=img, utc=utc, mid=_ADV_EPOCH + Millisecond(utc ÷ 1_000_000), exposure=expo * 1e-9, status=tags,
            start_ticks=t1, end_ticks=t2, layout=lid)
end
read_adv(path::AbstractString, k::Integer; kw...) = read_adv(ADVFile(path), k; kw...)

"""
    adv_times(adv; stream=:main) -> (utc, exposure)

UTC mid-exposure time stamps of all frames (nanoseconds since 2010-01-01 00:00 UTC, `Vector{Int64}`) and their
exposures [s], read from the frames' status sections without decoding the images.
"""
function adv_times(a::ADVFile; stream::Symbol=:main)
    j = stream === :main ? 1 : 2
    utc = Int64[]; ex = Float64[]
    open(a.path, "r") do io
        for (_, off, _) in a.index[j]
            seek(io, off + 21)
            L = Int(read(io, UInt32))
            skip(io, L + 4)
            push!(utc, read(io, Int64)); push!(ex, read(io, UInt32) * 1e-9)
        end
    end
    !isempty(utc) && all(iszero, utc) && @warn "ADV file $(basename(a.path)) has no UTC time stamps (e.g. an AAV file " *
        "converted by Tangra: the times are in the VTI overlay of the images; read them with the vti_* OCR functions)"
    return utc, ex
end

"""
    adv_seconds(adv, t0::DateTime; stream=:main) -> Vector{Float64}

Mid-exposure UTC times of all frames in seconds after `t0` (nanosecond resolution kept), e.g. `t0 = DateTime(date)`
for seconds of day.
"""
adv_seconds(a::ADVFile, t0::DateTime; stream::Symbol=:main) =
    (adv_times(a; stream=stream)[1] .- Dates.value(t0 - _ADV_EPOCH) * 1_000_000) ./ 1e9

"""
    foreach_frame(f, adv::ADVFile; frames=1:adv.nframes)

Call `f(k, img)` for the frames `frames` of an ADV file (`img::Matrix{UInt16}`, `img[x, y]`).
"""
function foreach_frame(f, a::ADVFile; frames::AbstractUnitRange{<:Integer}=1:a.nframes)
    for k in frames
        f(k, read_adv(a, k).image)
    end
    return nothing
end

"""
    video_lightcurve(adv::ADVFile; target, refs=(), frames=1:adv.nframes, radii=(3, 4, 5, 6), rin=10, rout=16, cr=4,
                     gain=1, track=:auto, aperture=length(radii), window=251, minflux=0.5, times=nothing,
                     method=:aperture, psf=:first, psfr=nothing, neighbours=()) -> NamedTuple

Light curve from an ADV recording: the frames' own UTC time stamps (mid-exposure, GPS) instead of an OCR'd overlay,
and the same photometry and normalisation as for VTI videos ([`video_lightcurve`](@ref)). Returns `(frame, t, utc,
exposure, flux, σ, raw, sky, x, y, status, photometry)` with `t` in seconds of day of the first frame's UTC date.
ADV time stamps are mid-exposure already: only the camera's own delay, if any, remains to be applied. For AAV files
without UTC stamps pass `times` (seconds of day per frame), e.g. `aav_timebase(adv; labels).t`. `method = :psf`
(with `psf`, `psfr`, `neighbours`) uses PSF photometry, see [`sequence_photometry`](@ref).
"""
function video_lightcurve(a::ADVFile; target, refs=(), frames::AbstractUnitRange{<:Integer}=1:a.nframes,
                          radii=(3.0, 4.0, 5.0, 6.0), rin=10.0, rout=16.0, cr=4, gain=1.0, track::Symbol=:auto,
                          aperture::Integer=length(radii), window::Integer=251, minflux=0.5, times=nothing,
                          method::Symbol=:aperture, psf=:first, psfr=nothing, neighbours=())
    method === :psf && (aperture = 1)
    tr = track === :auto ? (isempty(refs) ? :self : :refs) : track
    times === nothing || length(times) == length(frames) || throw(DimensionMismatch("one time per frame"))
    status = Vector{Dict{String,Any}}(undef, length(frames)); utc = zeros(Int64, length(frames)); ex = zeros(length(frames))
    f0 = first(frames)
    function getimg(i)
        r = read_adv(a, f0 + i - 1)
        status[i] = r.status; utc[i] = r.utc; ex[i] = r.exposure
        return Float64.(r.image)
    end
    ph = sequence_photometry(getimg, length(frames), target, collect(refs); radii=radii, rin=rin, rout=rout, cr=cr,
                             gain=gain, track=tr, minflux=minflux, method=method, psf=psf, psfr=psfr,
                             neighbours=neighbours)
    if times !== nothing
        t = Float64.(times)
    else
        all(iszero, utc) && @warn "video_lightcurve: $(basename(a.path)) has no UTC time stamps (AAV export?); pass " *
            "`times` from aav_timebase"
        day0 = DateTime(Dates.Date(_ADV_EPOCH + Millisecond(utc[1] ÷ 1_000_000)))
        t = (utc .- Dates.value(day0 - _ADV_EPOCH) * 1_000_000) ./ 1e9
    end
    raw = ph.flux[:, aperture]
    if isempty(refs)
        flux = raw ./ running_median(raw, window)
        bb = filter(isfinite, flux); σ = 1.4826 * median(abs.(bb .- median(bb)))
    else
        flux, σ = relative_flux(ph, aperture; smooth=window)
    end
    return (frame=collect(frames), t=t, utc=utc, exposure=ex, flux=flux, σ=σ, raw=raw, sky=ph.sky, x=ph.pos[:, 1],
            y=ph.pos[:, 2], status=status, photometry=ph)
end

"""
    vti_extract(adv::ADVFile, format; frames=all, stream=:main) -> VTIOverlay

Cut out the VTI overlay cells of ADV/AAV frames (e.g. the IOTA-VTI line of a Tangra AAV export, or its raw
`:calibration` frames) for [`vti_learn`](@ref) / [`vti_read`](@ref). See also [`aav_timebase`](@ref).
"""
function vti_extract(a::ADVFile, fmt::VTIFormat; stream::Symbol=:main,
                     frames::AbstractUnitRange{<:Integer}=1:(stream === :main ? a.nframes : a.ncalibration))
    ov = VTIOverlay(fmt, length(frames)); f0 = first(frames)
    for k in frames
        vti_extract!(ov, k - f0 + 1, k, read_adv(a, k; stream=stream).image)
    end
    return ov
end

"""
    aav_timebase(aav::ADVFile, format=vti_format(:iota_vti_720x576); labels=nothing, templates=nothing,
                 frames=1:aav.nframes, minscore=0.75, minmargin=0.08, clip=4) -> NamedTuple

Time base of an AAV file whose frames carry no UTC stamps (Tangra's AAV export of analogue video integrated by the
camera): the time is read from the VTI overlay.

1. The raw `:calibration` frames (single video frames stored for OCR training, with their `ORIGINAL-FRAME-ID`) are
   OCR'd with `format`; the glyphs are learned from `labels` (stamp 1 of two or more calibration frames read by eye,
   keys = calibration frame numbers) unless `templates` are given. Their stamps give the anchor of the time base.
2. The integrated data frames show hh:mm:ss sharply (milliseconds are blurred over the 2n fields of the block). Each
   change of second is located: between two blocks when one block reads S and the next S + 1 cleanly (correlation
   ≥ `minscore`, lead ≥ `minmargin`), or inside a block from the mixing fraction of its blurred digits between the
   mean images of S and S + 1 (taken from the clean blocks), which tells after how many of its fields the second
   changed.
3. `t(id) = t0 + P·id` (`id` = original video frame number) is fitted by weighted least squares to the calibration
   stamps (weight from their scatter) and the second changes (σ of a uniform position within one sampled field),
   with changes deviating by more than `clip` σ removed. The period is thus measured over the whole recording, not extrapolated from the
   calibration frames.

Returns `(frame, first_id, last_id, t, t_last, t0, period, period_err, nchanges, rms, changes, calibration,
templates)` (`changes`: frame position `x`, new `second`, `used`, and `kind` — `:adjacent` clean blocks or a `:blend`
block between them):
`t` [s of day] is the inserted time (stamp 1) of the first field of each block's first video frame, `t_last` that of
the block's last field, `rms` the scatter of the second changes about the fit. For an IOTA-VTI (stamp = end of the
field's exposure) the event time of a block is `t + video_time_correction(vti="IOTA-VTI", camera=…, mode="x4",
evaluation=:frame).total` (Occultations.jl, after G. Dangl's tables: the correction refers to the mid-time of the first
frame of the integration block, which an IOTA-VTI stamps at the end of its first field).
"""
function aav_timebase(a::ADVFile, fmt::VTIFormat=vti_format(:iota_vti_720x576); labels=nothing, templates=nothing,
                      frames::AbstractUnitRange{<:Integer}=1:a.nframes, minscore::Real=0.75, minmargin::Real=0.08,
                      clip::Real=4, tol::Real=0.004)
    labels === nothing && templates === nothing && throw(ArgumentError("give `labels` (calibration stamps read by eye) or `templates`"))
    a.ncalibration > 0 || throw(ArgumentError("$(basename(a.path)) has no calibration frames"))
    # 1. calibration frames (first occurrence of each original frame id)
    cids = [Int(get(read_adv(a, k; stream=:calibration).status, "ORIGINAL-FRAME-ID", k)) for k in 1:a.ncalibration]
    keep = [k for k in 1:a.ncalibration if findfirst(==(cids[k]), cids) == k]
    ov = VTIOverlay(fmt, length(keep))
    for (i, k) in enumerate(keep)
        vti_extract!(ov, i, k, read_adv(a, k; stream=:calibration).image)
    end
    tp = templates === nothing ? vti_learn(ov, labels) : templates
    st = vti_read(ov, tp)
    ids = cids[keep]
    lo, hi = extrema(ids)
    tv = fill(NaN, hi - lo + 1)
    for (i, id) in enumerate(ids)
        tv[id-lo+1] = st.t[i, 1]
    end
    tbc = vti_timebase(tv; frames=lo:hi, tol=tol)
    cgood = [f in (:ok, :dropped, :duplicate) for f in tbc.flag]
    cx = Float64.(collect(lo:hi)[cgood]); cy = tv[cgood]
    σc = max(tbc.rms, 2e-4)
    # 2. hh:mm:ss of the data frames
    s1 = fmt.stamps[1]
    hmsidx = findall(in("hms"), s1.pattern)
    fh = VTIFormat([VTIStamp(s1.cells[hmsidx], s1.pattern[hmsidx]; rows=s1.rows, name="hms")]; device=fmt.device)
    th = VTITemplates(fh, [tp.glyphs[1]])
    N = length(frames)
    fid = zeros(Int, N); lid = zeros(Int, N)
    ovh = VTIOverlay(fh, N)
    for (i, k) in enumerate(frames)
        r = read_adv(a, k)
        fid[i] = Int(get(r.status, "FIRST-INTERVAL-FRAME", get(r.status, "ORIGINAL-FRAME-ID", 0)))
        lid[i] = Int(get(r.status, "LAST-INTERVAL-FRAME", fid[i]))
        vti_extract!(ovh, i, k, r.image)
    end
    sh = vti_read(ovh, th)
    clean = [isfinite(sh.t[i, 1]) && sh.score[i, 1] >= minscore && sh.margin[i, 1] >= minmargin for i in 1:N]
    sec = sh.t[:, 1]
    # mean raw images of each digit per cell, from the clean blocks
    raw(i) = reduce(vcat, [Float64.(view(ovh.data[1][c], :, i)) for c in eachindex(hmsidx)])
    digs(S) = _stamp_digits(S, fh.stamps[1].pattern)
    G = [Dict{Char,Vector{Float64}}() for _ in hmsidx]; Gn = [Dict{Char,Int}() for _ in hmsidx]
    for i in 1:N
        clean[i] || continue
        d = digs(sec[i])
        for c in eachindex(hmsidx)
            v = Float64.(view(ovh.data[1][c], :, i))
            haskey(G[c], d[c]) ? (G[c][d[c]] .+= v; Gn[c][d[c]] += 1) : (G[c][d[c]] = copy(v); Gn[c][d[c]] = 1)
        end
    end
    for c in eachindex(hmsidx), k in keys(G[c])
        G[c][k] ./= Gn[c][k]
    end
    # fields sampled per video frame: both with rows = :all (field stamps at id, id + ½), else one (:top at id,
    # :bottom at id + ½)
    nf = s1.rows === :all ? 2 : 1
    xoff = s1.rows === :bottom ? 0.5 : 0.0
    # 3. second changes: x = id position of the change (in frames), y = S + 1
    bx = Float64[]; by = Float64[]; bk = Symbol[]
    function wfrac(i, S)                                          # fraction of block i's fields showing S (vs S + 1)
        dS, dT = digs(S), digs(S + 1)
        all(c -> haskey(G[c], dS[c]) && haskey(G[c], dT[c]), eachindex(hmsidx)) || return NaN
        gS = reduce(vcat, [G[c][dS[c]] for c in eachindex(hmsidx)]); gT = reduce(vcat, [G[c][dT[c]] for c in eachindex(hmsidx)])
        dv = gS .- gT; den = dot(dv, dv)
        return den > 0 ? clamp(dot(raw(i) .- gT, dv) / den, 0, 1) : NaN
    end
    for i in 1:N-1
        clean[i] || continue
        S = sec[i]
        j = findfirst(k -> clean[k], i+1:min(i + 2, N))
        j === nothing && continue
        j = i + j
        (sec[j] == S + 1 && all(k -> fid[k] == lid[k-1] + 1, i+1:j)) || continue
        # fields still showing S over the blocks i … j (a majority-S block can read "clean" although it already
        # contains the change, so every block of the window is weighed)
        ntot = 0.0; ok = true
        for k in i:j
            w = wfrac(k, S); isnan(w) && (ok = false; break)
            ntot += w * nf * (lid[k] - fid[k] + 1)
        end
        ok || continue
        push!(bx, fid[i] + xoff + (ntot - 0.5) / nf); push!(by, S + 1); push!(bk, j == i + 1 ? :adjacent : :blend)
    end
    # weighted least squares t = t0 + P·x with clipping of the second changes
    Pc = tbc.period
    σb = Pc / (2nf * sqrt(3))                                     # uniform within one sampled field
    use = trues(length(bx))
    t0 = P = NaN; cov = zeros(2, 2); rms = NaN
    for _ in 1:3
        X = vcat(hcat(ones(length(cx)), cx) ./ σc, hcat(ones(count(use)), bx[use]) ./ σb)
        y = vcat(cy ./ σc, by[use] ./ σb)
        β = X \ y; t0, P = β
        cov = inv(X' * X)
        res = by .- (t0 .+ P .* bx)
        rms = count(use) > 0 ? sqrt(mean(abs2, res[use])) : NaN
        newuse = abs.(res) .<= clip * σb
        newuse == use && break
        use = newuse
    end
    tf = t0 .+ P .* fid
    tl = t0 .+ P .* lid .+ P / 2
    return (frame=collect(frames), first_id=fid, last_id=lid, t=tf, t_last=tl, t0=t0, period=P,
            period_err=sqrt(cov[2, 2]), nchanges=count(use), rms=rms, changes=(x=bx, second=by, used=use, kind=bk),
            calibration=(ids=ids, stamps=st, timebase=tbc, period=Pc), templates=tp)
end
