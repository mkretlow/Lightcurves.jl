# Analogue video recordings (AVI, MKV, MP4, … decoded by an external ffmpeg): frame access, streaming, interlaced
# fields. Used for stellar occultations recorded with video time inserters (VTI), see vti.jl.
#
# Taken over from the 430P/Scotti workspace (Occultations/Workspace/430P Scotti/Claude/scripts/01_reduce_video.jl;
# user, 2026-12-05). No Julia dependency: ffmpeg/ffprobe are called as external programs.

"""
    VideoFile(path; ffmpeg="ffmpeg", ffprobe="ffprobe") -> VideoFile

A video file read through the external programs `ffmpeg` and `ffprobe` (any container and codec they decode: raw AVI
from VirtualDub/SharpCap/OccuRec, Lagarith, HuffYUV, DV, MKV, MP4, …). Frames are delivered as 8-bit grey images
`img[x, y]` (`x` = column, `y` = row from the top), the orientation used by [`centroid`](@ref) and [`aperture`](@ref).

Fields: `path`, `nx`, `ny`, `nframes` (from the container; `0` if unknown), `fps` (container frame rate), `codec`,
`pix_fmt`, `field_order` (`"tt"`, `"bb"`, `"progressive"`, … or `""`).

The container frame rate is only used for seeking. It is often wrong for captured analogue video (e.g. PAL recorded
as "30 fps"), so time a recording by its inserted time stamps ([`vti_read`](@ref), [`vti_timebase`](@ref)) and never
by `fps`. Read frames with [`read_frame`](@ref) or stream them with [`foreach_frame`](@ref); split interlaced frames
with [`video_fields`](@ref).
"""
struct VideoFile
    path::String
    nx::Int
    ny::Int
    nframes::Int
    fps::Float64
    codec::String
    pix_fmt::String
    field_order::String
    ffmpeg::String
end

function _rational(s)
    s isa AbstractString || return NaN
    p = split(s, '/')
    length(p) == 2 || return something(tryparse(Float64, s), NaN)
    a, b = tryparse(Float64, p[1]), tryparse(Float64, p[2])
    return a === nothing || b === nothing || b == 0 ? NaN : a / b
end

function VideoFile(path::AbstractString; ffmpeg::AbstractString="ffmpeg", ffprobe::AbstractString="ffprobe")
    isfile(path) || throw(ArgumentError("no such file: $path"))
    Sys.which(ffprobe) === nothing && !isfile(ffprobe) && throw(ArgumentError("ffprobe not found ($ffprobe)"))
    js = read(`$ffprobe -v error -select_streams v:0 -show_entries
              stream=width,height,pix_fmt,codec_name,r_frame_rate,avg_frame_rate,nb_frames,field_order -of json $path`, String)
    st = JSON.parse(js)["streams"]
    isempty(st) && throw(ArgumentError("no video stream in $path"))
    s = st[1]
    nf = something(tryparse(Int, string(get(s, "nb_frames", "0"))), 0)
    fps = _rational(get(s, "avg_frame_rate", ""))
    (isnan(fps) || fps <= 0) && (fps = _rational(get(s, "r_frame_rate", "")))
    return VideoFile(String(path), Int(s["width"]), Int(s["height"]), nf, fps, string(get(s, "codec_name", "")),
                     string(get(s, "pix_fmt", "")), string(get(s, "field_order", "")), String(ffmpeg))
end

Base.show(io::IO, v::VideoFile) = print(io, "VideoFile(\"", basename(v.path), "\", ", v.nx, "×", v.ny, ", ", v.nframes,
                                        " frames, ", v.codec, ", container ", round(v.fps; digits=3), " fps)")

_ffmpeg_cmd(v::VideoFile, first::Integer, count::Integer) =
    first == 1 ? `$(v.ffmpeg) -v error -nostdin -i $(v.path) -frames:v $count -f rawvideo -pix_fmt gray -` :
                 `$(v.ffmpeg) -v error -nostdin -ss $(@sprintf("%.6f", (first - 1) / v.fps)) -i $(v.path) -frames:v $count -f rawvideo -pix_fmt gray -`

"""
    foreach_frame(f, video::VideoFile; frames=1:video.nframes)

Stream the frames `frames` (a unit range, 1-based) through one ffmpeg process and call `f(k, img)` for each, with `k`
the frame number and `img::Matrix{UInt8}` the grey image `img[x, y]`. The buffer `img` is reused between calls: copy
it if it must be kept. One pass over a 37 GB raw AVI (30 000 PAL frames) takes a few minutes.

Seeking to `first(frames) > 1` uses the container frame rate (exact for intra-frame codecs such as raw video,
Lagarith or HuffYUV, which ffmpeg seeks frame-accurately).
"""
function foreach_frame(f, v::VideoFile; frames::AbstractUnitRange{<:Integer}=1:v.nframes)
    isempty(frames) && return nothing
    first(frames) >= 1 || throw(ArgumentError("frames are numbered from 1"))
    n = v.nx * v.ny
    buf = Vector{UInt8}(undef, n)
    img = reshape(buf, v.nx, v.ny)
    k = first(frames)
    open(_ffmpeg_cmd(v, first(frames), length(frames))) do io
        while k <= last(frames) && !eof(io)
            readbytes!(io, buf, n) == n || break
            f(k, img)
            k += 1
        end
    end
    k <= last(frames) && v.nframes > 0 && last(frames) <= v.nframes &&
        @warn "foreach_frame: ffmpeg delivered frames up to $(k - 1) of $(last(frames))"
    return nothing
end

"""
    read_frame(video::VideoFile, k) -> Matrix{UInt8}

Frame `k` (1-based) as a grey image `img[x, y]`. Each call starts ffmpeg; use [`foreach_frame`](@ref) for many frames.
"""
function read_frame(v::VideoFile, k::Integer)
    out = Matrix{UInt8}(undef, 0, 0)
    foreach_frame((_, img) -> (out = copy(img)), v; frames=k:k)
    isempty(out) && throw(ArgumentError("frame $k could not be read from $(v.path)"))
    return out
end

"""
    video_fields(img; first=:top) -> (field1, field2)

Split an interlaced frame `img[x, y]` into its two fields, each of half height: the rows `1, 3, 5, …` from the top
(`:top`, "odd" field in G. Dangl's terms, row parity 0 in 0-based counting) and the rows `2, 4, 6, …` (`:bottom`).
`first` selects which of them was exposed first (top field first for most PAL/CCIR digitisers, bottom field first for
DV and many NTSC systems); `field1` is the earlier field. Returns views.

Check the order once per recording system: with an integrating camera the image content must change only between
fields of different frames, or use the stamps of the time inserter, which are drawn into one field each
([`vti_field_of`](@ref)). The pairing problem is described by Dangl (2024) (frame sequence "A" vs "B").
"""
function video_fields(img::AbstractMatrix; first::Symbol=:top)
    first in (:top, :bottom) || throw(ArgumentError("first must be :top or :bottom"))
    t = @view img[:, 1:2:end]; b = @view img[:, 2:2:end]
    return first === :top ? (t, b) : (b, t)
end
