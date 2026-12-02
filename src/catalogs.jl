# Star catalogues for photometric calibration and plate matching: Gaia DR3 and DR4, ATLAS-RefCat2, APASS DR9, UCAC4.
# Cone searches through the VizieR ASU-TSV interface or the Gaia TAP services (mirrors tried in turn); only the field
# centre, radius and magnitude limit are sent. Gaia DR4 can also be read from HEALPix tiles of the bulk mirror of the
# Deutsches Zentrum für Astrophysik (Parquet files, `using Parquet2`). Results are cached in cachedir()/catalogs.

"""
    VIZIER_MIRRORS

VizieR ASU-TSV endpoints tried in turn by [`fetch_catalog`](@ref): CDS Strasbourg, then the CfA mirror.
"""
const VIZIER_MIRRORS = ["https://vizier.cds.unistra.fr/viz-bin/asu-tsv",
                        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"]

"""
    GAIA_TAP_SERVICES

Gaia TAP (ADQL) endpoints for [`fetch_catalog`](@ref)`(:gaiadr4, …)`, tried in turn with `service=:auto`:
`:esa` (ESA Gaia archive) and `:ari` (ARI Heidelberg).
"""
const GAIA_TAP_SERVICES = [:esa => "https://gea.esac.esa.int/tap-server/tap/sync",
                           :ari => "https://gaia.ari.uni-heidelberg.de/tap/sync"]

"""
    DZA_GAIA_URL

Bulk mirror of Gaia DR4 at the Deutsches Zentrum für Astrophysik (<https://gaia.dzastro.de>): `GaiaSource` as TAR
archives of Parquet files per HEALPix tile (variable resolution, 40–830 MB each). Used by
[`fetch_catalog`](@ref)`(:gaiadr4, …; service=:dza)`.
"""
const DZA_GAIA_URL = "https://xrootd01.desrc.tudastro.de:1095/data-gaia/tiles/GaiaSource"
const DZA_TILE_RANGES_URL = "https://gaia.dzastro.de/healpix-tiles-min-max-source-id.csv"

# One catalogue table: service (:vizier or :tap), source (VizieR catalogue or TAP table), position columns, epoch of
# the positions (Julian year), proper-motion columns (or ""), bands => (magnitude column, error column, error scale;
# scale < 0: the error column is a flux S/N and σ = 1.0857 / S/N), default band for magnitude limit and sorting.
struct _CatalogSpec
    service::Symbol
    source::String
    title::String
    racol::String
    deccol::String
    epoch::Float64
    pmcols::Tuple{String,String}
    bands::Vector{Pair{String,Tuple{String,String,Float64}}}
    default_band::String
    outall::Bool              # VizieR returns no rows for J/ApJ/867/105/refcat2 with an explicit -out list
end

const _GAIADR3 = _CatalogSpec(:vizier, "I/355/gaiadr3", "Gaia DR3 (Gaia Collaboration 2023)", "RA_ICRS", "DE_ICRS",
                              2016.0, ("pmRA", "pmDE"),
                              ["G" => ("Gmag", "e_Gmag", 1.0), "BP" => ("BPmag", "e_BPmag", 1.0),
                               "RP" => ("RPmag", "e_RPmag", 1.0)], "G", false)

const _CATALOGS = Dict{Symbol,_CatalogSpec}(
    :gaia => _GAIADR3,
    :gaiadr3 => _GAIADR3,
    :gaiadr4 => _CatalogSpec(:tap, "gaiadr4.gaia_source", "Gaia DR4 (Gaia Collaboration 2026)", "ra", "dec", 2017.5,
                             ("pmra", "pmdec"),
                             ["G" => ("phot_g_mean_mag", "phot_g_mean_flux_over_error", -1.0),
                              "BP" => ("phot_bp_mean_mag", "phot_bp_mean_flux_over_error", -1.0),
                              "RP" => ("phot_rp_mean_mag", "phot_rp_mean_flux_over_error", -1.0)], "G", false),
    :atlas => _CatalogSpec(:vizier, "J/ApJ/867/105/refcat2", "ATLAS-RefCat2 (Tonry et al. 2018)", "RA_ICRS", "DE_ICRS",
                           2015.5, ("pmRA", "pmDE"),
                           ["g" => ("gmag", "e_gmag", 1.0), "r" => ("rmag", "e_rmag", 1.0),
                            "i" => ("imag", "e_imag", 1.0), "z" => ("zmag", "e_zmag", 1.0),
                            "G" => ("Gmag", "e_Gmag", 1.0), "BP" => ("BPmag", "e_BPmag", 1.0),
                            "RP" => ("RPmag", "e_RPmag", 1.0), "J" => ("Jmag", "e_Jmag", 1.0),
                            "H" => ("Hmag", "e_Hmag", 1.0), "K" => ("Kmag", "e_Kmag", 1.0)], "r", true),
    :apass => _CatalogSpec(:vizier, "II/336/apass9", "APASS DR9 (Henden et al. 2016)", "RAJ2000", "DEJ2000", 2000.0,
                           ("", ""),
                           ["B" => ("Bmag", "e_Bmag", 1.0), "V" => ("Vmag", "e_Vmag", 1.0),
                            "g" => ("g'mag", "e_g'mag", 1.0), "r" => ("r'mag", "e_r'mag", 1.0),
                            "i" => ("i'mag", "e_i'mag", 1.0)], "V", false),
    :ucac4 => _CatalogSpec(:vizier, "I/322A/out", "UCAC4 (Zacharias et al. 2013)", "RAJ2000", "DEJ2000", 2000.0,
                           ("pmRA", "pmDE"),
                           ["f" => ("f.mag", "", 1.0), "a" => ("a.mag", "e_a.mag", 1.0),
                            "B" => ("Bmag", "e_Bmag", 0.01), "V" => ("Vmag", "e_Vmag", 0.01),
                            "g" => ("gmag", "e_gmag", 0.01), "r" => ("rmag", "e_rmag", 0.01),
                            "i" => ("imag", "e_imag", 0.01), "J" => ("Jmag", "e_Jmag", 1.0),
                            "H" => ("Hmag", "e_Hmag", 1.0), "K" => ("Kmag", "e_Kmag", 1.0)], "V", false),
)

_isgaia(name) = name in (:gaia, :gaiadr3, :gaiadr4)

"""
    StarCatalog

Stars from a catalogue cone search ([`fetch_catalog`](@ref)).

Fields: `name` (`:gaia`/`:gaiadr3`, `:gaiadr4`, `:atlas`, `:apass`, `:ucac4`), `epoch` (Julian year of the
positions), `ra`, `dec` [deg], `pmra` (μα cos δ), `pmdec` [mas/yr; 0 where the catalogue has none], `mag` and `err`:
`Dict` band => vector [mag] (NaN where missing).

Bands: Gaia DR3/DR4 `G`, `BP`, `RP`; ATLAS-RefCat2 `g`, `r`, `i`, `z` (Pan-STARRS1 system), `G`, `BP`, `RP`
(Gaia DR2), `J`, `H`, `K` (2MASS); APASS `B`, `V` (Johnson), `g`, `r`, `i` (Sloan); UCAC4 `f` (UCAC model-fit
magnitude, 579–642 nm), `a` (aperture), `B`, `V`, `g`, `r`, `i` (from APASS), `J`, `H`, `K`.

`length(cat)`, `cat[idx]` (subset by indices or mask) and [`propagate`](@ref) work on it; transformed standard
magnitudes from [`standard_magnitude`](@ref).
"""
struct StarCatalog
    name::Symbol
    epoch::Float64
    ra::Vector{Float64}
    dec::Vector{Float64}
    pmra::Vector{Float64}
    pmdec::Vector{Float64}
    mag::Dict{String,Vector{Float64}}
    err::Dict{String,Vector{Float64}}
end

Base.length(c::StarCatalog) = length(c.ra)
Base.getindex(c::StarCatalog, i::Union{AbstractVector,Colon}) =
    StarCatalog(c.name, c.epoch, c.ra[i], c.dec[i], c.pmra[i], c.pmdec[i],
                Dict(k => v[i] for (k, v) in c.mag), Dict(k => v[i] for (k, v) in c.err))
Base.show(io::IO, c::StarCatalog) =
    print(io, "StarCatalog(:", c.name, ", ", length(c), " stars, epoch ", round(c.epoch; digits=3), ", bands ",
          join(sort!(collect(keys(c.mag))), ","), ")")

_jd_to_year(jd) = 2000.0 + (jd - 2451545.0) / 365.25

"""
    propagate(cat::StarCatalog, jd) -> StarCatalog

Positions moved linearly with the proper motions from `cat.epoch` to the epoch `jd` (Julian date). Parallax and
radial velocity are neglected (≤ 1 mas for nearly all photometric comparison stars).
"""
function propagate(c::StarCatalog, jd::Real)
    year = _jd_to_year(jd)
    dt = year - c.epoch
    dec = c.dec .+ c.pmdec .* dt ./ 3.6e6
    ra = mod.(c.ra .+ c.pmra .* dt ./ 3.6e6 ./ cosd.(c.dec), 360.0)
    return StarCatalog(c.name, year, ra, dec, c.pmra, c.pmdec, c.mag, c.err)
end

"""
    fetch_catalog(name, ra, dec, radius; magmax=nothing, band=<default>, jd=nothing, maxrows=50_000,
                  cache=true, mirrors=VIZIER_MIRRORS, service=:auto, dza_maxmb=1000) -> StarCatalog

Cone search of radius `radius` [deg] around (`ra`, `dec`) [deg] in a star catalogue:

| `name` | catalogue | source | positions | default `band` |
|---|---|---|---|---|
| `:gaia`, `:gaiadr3` | Gaia DR3 | VizieR I/355/gaiadr3 | ICRS, epoch 2016.0, proper motions | `G` |
| `:gaiadr4` | Gaia DR4 | TAP `gaiadr4.gaia_source` (ESA, ARI) or DZA tiles | ICRS, epoch 2017.5, proper motions | `G` |
| `:atlas` | ATLAS-RefCat2 (Tonry et al. 2018), complete to m ≈ 19 | VizieR J/ApJ/867/105/refcat2 | ICRS, epoch 2015.5 (Gaia DR2), proper motions | `r` |
| `:apass` | APASS DR9 (Henden et al. 2016), V ≈ 7–17 | VizieR II/336/apass9 | J2000, no proper motions | `V` |
| `:ucac4` | UCAC4 (Zacharias et al. 2013), with APASS B V g r i | VizieR I/322A/out | J2000, epoch 2000.0, proper motions | `V` |

`magmax` limits `band` (`mag[band] < magmax`, stars without that magnitude excluded); the stars are sorted by
`band`, at most `maxrows`. With `jd` the positions are propagated to that epoch ([`propagate`](@ref)).

VizieR catalogues: the `mirrors` are tried in turn. Gaia DR4: `service=:auto` tries the TAP services of
[`GAIA_TAP_SERVICES`](@ref) in turn (`:esa` or `:ari` selects one); `service=:dza` reads the HEALPix tiles that
cover the field from the bulk mirror of the Deutsches Zentrum für Astrophysik ([`DZA_GAIA_URL`](@ref)): the tiles
(40–830 MB each, all 123 columns) are downloaded once to `datadir()/gaiadr4` and need `using Parquet2` (package
extension); a tile larger than `dza_maxmb` MB is refused. Gaia DR4 magnitude errors are 1.0857 / (flux S/N).
APASS DR10 is not on VizieR (the AAVSO download is behind a browser check); use DR9 or the APASS magnitudes of UCAC4.

Results are cached in `cachedir()/catalogs` under a name built from the query (`cache=false` forces a new query).
Only the field centre, radius and magnitude limit are sent.
"""
function fetch_catalog(name::Symbol, ra::Real, dec::Real, radius::Real; magmax=nothing, band=nothing, jd=nothing,
                       maxrows::Integer=50_000, cache::Bool=true, mirrors=VIZIER_MIRRORS, service::Symbol=:auto,
                       dza_maxmb::Real=1000)
    spec = get(_CATALOGS, name) do
        throw(ArgumentError("unknown catalogue :$name; available: $(join(sort!(collect(keys(_CATALOGS))), ", "))"))
    end
    band = band === nothing ? spec.default_band : String(band)
    bandcols = Dict(spec.bands)
    haskey(bandcols, band) || throw(ArgumentError("catalogue :$name has no band $band"))
    0 < radius <= 10 || throw(ArgumentError("radius must be in (0, 10] degrees"))
    ra = mod(Float64(ra), 360.0)
    sortcol = bandcols[band][1]
    file = joinpath(cachedir(), "catalogs",
                    @sprintf("%s_%.5f_%+.5f_r%.5f_%s%s_n%d.%s", name, ra, dec, radius, band,
                             magmax === nothing ? "" : @sprintf("%.2f", magmax), maxrows,
                             spec.service == :vizier ? "tsv" : "csv"))
    if cache && isfile(file)
        txt = read(file, String)
    else
        txt = if spec.service == :vizier
            _vizier_query(_vizier_request(spec, ra, dec, radius, sortcol, magmax, maxrows), mirrors)
        elseif service == :dza
            _dza_cone(spec, ra, dec, radius, sortcol, magmax, maxrows, dza_maxmb)
        else
            _tap_query(_adql(spec, ra, dec, radius, sortcol, magmax, maxrows), service)
        end
        mkpath(dirname(file)); write(file, txt)
    end
    c = _parse_catalog(name, txt)
    return jd === nothing ? c : propagate(c, jd)
end

_columns(spec) = vcat([spec.racol, spec.deccol], spec.pmcols[1] == "" ? String[] : collect(spec.pmcols),
                      [c for (_, (m, e, _)) in spec.bands for c in (m, e) if c != ""])

# ------------------------------------------------------------------------------------------------ VizieR

function _vizier_request(spec, ra, dec, radius, sortcol, magmax, maxrows)
    q = "-source=" * spec.source * "&-c=" * _urlencode(@sprintf("%.6f %+.6f", ra, dec)) *
        "&-c.rd=" * @sprintf("%.6f", radius) *
        (spec.outall ? "&-out.all" : "&-out=" * join(_urlencode.(_columns(spec)), ",")) *
        "&-sort=" * _urlencode(sortcol) * "&-out.max=$(maxrows)"
    magmax === nothing || (q *= "&" * _urlencode(sortcol) * "=" * _urlencode(@sprintf("<%.3f", magmax)))
    return q
end

function _vizier_query(q, mirrors)
    errs = String[]
    for m in mirrors
        try
            txt = _get(m * "?" * q; timeout=180)
            occursin("#Table", txt) || (push!(errs, "$m: no table in the reply"); continue)
            return txt
        catch e
            push!(errs, sprint(showerror, e))
        end
    end
    throw(ErrorException("VizieR query failed on all mirrors:\n  " * join(errs, "\n  ")))
end

# ASU-TSV reply → column name => vector of strings. An empty result has no header line.
function _parse_vizier_tsv(txt::AbstractString)
    occursin("#Table", txt) || throw(ArgumentError("not a VizieR ASU-TSV table"))
    lines = [l for l in split(txt, '\n') if !startswith(l, '#') && !isempty(strip(l))]
    isempty(lines) && return Dict{String,Vector{String}}()
    hdr = String.(strip.(split(lines[1], '\t')))
    out = Dict(h => String[] for h in hdr)
    # line 2: units, line 3: dashes
    for l in lines[4:end]
        p = split(l, '\t')
        length(p) == length(hdr) || continue
        for (h, v) in zip(hdr, p)
            push!(out[h], strip(v))
        end
    end
    return out
end

# ------------------------------------------------------------------------------------------------ TAP (ADQL)

function _adql(spec, ra, dec, radius, sortcol, magmax, maxrows)
    q = "SELECT TOP $maxrows " * join(vcat(_columns(spec), "ref_epoch"), ", ") * " FROM " * spec.source *
        @sprintf(" WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%.7f,%.7f,%.7f))", ra, dec, radius)
    magmax === nothing || (q *= @sprintf(" AND %s < %.3f", sortcol, magmax))
    return q * " ORDER BY " * sortcol
end

function _tap_query(adql, service::Symbol)
    svcs = service == :auto ? GAIA_TAP_SERVICES : filter(s -> first(s) == service, GAIA_TAP_SERVICES)
    isempty(svcs) && throw(ArgumentError("unknown service :$service (:auto, :esa, :ari, :dza)"))
    errs = String[]
    for (s, url) in svcs
        try
            txt = _post(url, ["REQUEST" => "doQuery", "LANG" => "ADQL", "FORMAT" => "csv", "QUERY" => adql])
            startswith(lstrip(txt), "ra,") || (push!(errs, "$s: no CSV table in the reply"); continue)
            return txt
        catch e
            push!(errs, "$s: " * first(sprint(showerror, e), 300))
        end
    end
    throw(ErrorException("Gaia TAP query failed on all services:\n  " * join(errs, "\n  ")))
end

# CSV with a header line and numeric columns only (TAP replies, DZA cut-outs) → column name => vector of strings
function _parse_csv(txt::AbstractString)
    lines = [l for l in split(txt, '\n') if !isempty(strip(l))]
    isempty(lines) && throw(ArgumentError("empty CSV table"))
    hdr = String.(strip.(split(lines[1], ','), Ref([' ', '"', '\r'])))
    out = Dict(h => String[] for h in hdr)
    for l in lines[2:end]
        p = split(l, ',')
        length(p) == length(hdr) || continue
        for (h, v) in zip(hdr, p)
            push!(out[h], strip(v, [' ', '"', '\r']))
        end
    end
    return out
end

# ------------------------------------------------------------------------------------------------ DZA tiles

# HEALPix nested pixel index of (ra, dec) [deg] at nside = 2^order (Górski et al. 2005; healpix_base ang2pix).
function _healpix_nest(order::Integer, ra::Real, dec::Real)
    nside = 1 << order
    z = sind(dec); za = abs(z)
    tt = mod(deg2rad(ra), 2π) / (π / 2)                             # in [0, 4)
    if za <= 2 / 3
        t1 = nside * (0.5 + tt); t2 = nside * z * 0.75
        jp = floor(Int, t1 - t2); jm = floor(Int, t1 + t2)
        ifp = jp >> order; ifm = jm >> order
        face = ifp == ifm ? (ifp | 4) : ifp < ifm ? ifp : ifm + 8
        ix = jm & (nside - 1); iy = nside - (jp & (nside - 1)) - 1
    else
        ntt = min(floor(Int, tt), 3); tp = tt - ntt
        tmp = nside * sqrt(3 * (1 - za))
        jp = min(floor(Int, tp * tmp), nside - 1); jm = min(floor(Int, (1 - tp) * tmp), nside - 1)
        face, ix, iy = z >= 0 ? (ntt, nside - jm - 1, nside - jp - 1) : (ntt + 8, jp, jm)
    end
    spread(v) = (s = 0; for b in 0:order-1; s |= ((v >> b) & 1) << (2b); end; s)
    return face << (2order) + spread(ix) + (spread(iy) << 1)
end

# DZA tile name of a level-12 pixel: base face (0–9, A, B) followed by base-4 digits of the sub-pixel index
function _healpix_digits(ra, dec)
    p = _healpix_nest(12, ra, dec)
    face = p >> 24
    return string("0123456789AB"[face+1]) * string(p & (4^12 - 1); base=4, pad=12)
end

function _dza_tile_names(; cache::Bool=true)
    file = joinpath(cachedir(), "catalogs", "dza-healpix-tiles.csv")
    (cache && isfile(file)) || _download(DZA_TILE_RANGES_URL, file; force=true)
    names = String[]
    for l in eachline(file)
        m = match(r"^region=([0-9AB]+),", l)
        m === nothing || push!(names, m[1])
    end
    isempty(names) && error("no tile names in $file")
    return names
end

# Tiles covering the cone: tile names of the level-12 pixels of a grid of points inside the cone
function _dza_tiles(ra, dec, radius, names)
    step = min(radius / 3, 0.1)
    n = ceil(Int, radius / step)
    tiles = Set{String}()
    for i in -n:n, j in -n:n
        dx, dy = i * step, j * step
        hypot(dx, dy) <= radius + step || continue
        d = clamp(dec + dy, -90, 90)
        a = ra + dx / max(cosd(d), 1e-3)
        digits = _healpix_digits(a, d)
        k = findfirst(t -> startswith(digits, t), names)
        k === nothing && error("no DZA tile for (ra, dec) = ($a, $d)")
        push!(tiles, names[k])
    end
    return sort!(collect(tiles))
end

const _PARQUET_READER = Ref{Any}(nothing)     # set by the Parquet2 extension: (files, columns) -> Dict of vectors

function _dza_tile_files(tile, maxmb)
    dir = joinpath(datadir(), "gaiadr4", tile)
    files = isdir(dir) ? [joinpath(r, f) for (r, _, fs) in walkdir(dir) for f in fs if endswith(f, ".parquet")] : String[]
    isempty(files) || return files
    url = DZA_GAIA_URL * "/GaiaSource-" * tile * ".tar"
    _, resp = _http(url; method="HEAD")
    len = 0
    for (k, v) in resp.headers
        lowercase(k) == "content-length" && (len = parse(Int, v))
    end
    len / 1e6 <= maxmb || throw(ErrorException(@sprintf("DZA tile %s is %.0f MB > dza_maxmb = %g", tile, len / 1e6, maxmb)))
    tar = _download(url, joinpath(datadir(), "gaiadr4", "GaiaSource-" * tile * ".tar"); force=true)
    tmp = mktempdir(dirname(tar))                       # the archive holds the files under a deep path
    Tar.extract(h -> h.type == :directory || endswith(h.path, ".parquet"), tar, tmp)
    mkpath(dir)
    for (r, _, fs) in walkdir(tmp), f in fs
        endswith(f, ".parquet") && mv(joinpath(r, f), joinpath(dir, f); force=true)
    end
    rm(tmp; recursive=true); rm(tar)
    return [joinpath(dir, f) for f in readdir(dir) if endswith(f, ".parquet")]
end

function _dza_cone(spec, ra, dec, radius, sortcol, magmax, maxrows, maxmb)
    _PARQUET_READER[] === nothing &&
        throw(ErrorException("service=:dza reads Parquet files: load the extension with `using Parquet2`"))
    cols = vcat(_columns(spec), "ref_epoch")
    tab = Dict(c => Float64[] for c in cols)
    for tile in _dza_tiles(ra, dec, radius, _dza_tile_names()), f in _dza_tile_files(tile, maxmb)
        t = _PARQUET_READER[](f, cols)
        a, d = t["ra"], t["dec"]
        # angular distance (haversine) from the field centre
        sel = [2asind(sqrt(sind((d[k] - dec) / 2)^2 + cosd(d[k]) * cosd(dec) * sind((a[k] - ra) / 2)^2)) <= radius
               for k in eachindex(a)]
        magmax === nothing || (sel .&= t[sortcol] .< magmax)
        for c in cols
            append!(tab[c], t[c][sel])
        end
    end
    o = sortperm(tab[sortcol])                                          # NaN last
    o = o[1:min(maxrows, length(o))]
    io = IOBuffer()
    println(io, join(cols, ","))
    for k in o
        println(io, join((isfinite(tab[c][k]) ? repr(tab[c][k]) : "" for c in cols), ","))
    end
    return String(take!(io))
end

# ------------------------------------------------------------------------------------------------ parsing

_num(s) = (x = tryparse(Float64, s); x === nothing ? NaN : x)

function _parse_catalog(name::Symbol, txt::AbstractString)
    spec = _CATALOGS[name]
    t = spec.service == :vizier ? _parse_vizier_tsv(txt) : _parse_csv(txt)
    col(k) = haskey(t, k) ? _num.(t[k]) : Float64[]
    ra = col(spec.racol); dec = col(spec.deccol)
    n = length(ra)
    zero_if_nan(v) = length(v) == n ? map(x -> isfinite(x) ? x : 0.0, v) : zeros(n)
    pmra = spec.pmcols[1] == "" ? zeros(n) : zero_if_nan(col(spec.pmcols[1]))
    pmdec = spec.pmcols[1] == "" ? zeros(n) : zero_if_nan(col(spec.pmcols[2]))
    mag = Dict{String,Vector{Float64}}(); err = Dict{String,Vector{Float64}}()
    for (b, (m, e, s)) in spec.bands
        mv = col(m); length(mv) == n || (mv = fill(NaN, n))
        mv[mv .<= 0] .= NaN                                       # UCAC4/APASS: 0 = no magnitude
        ev = e == "" ? fill(NaN, n) : s < 0 ? 1.0857 ./ col(e) : col(e) .* s
        length(ev) == n || (ev = fill(NaN, n))
        mag[b] = mv; err[b] = ev
    end
    ep = filter(isfinite, col("ref_epoch"))
    epoch = isempty(ep) ? spec.epoch : median(ep)
    return StarCatalog(name, epoch, ra, dec, pmra, pmdec, mag, err)
end

# ------------------------------------------------------------------------------------------- transformations

_poly(x, c) = evalpoly(x, c)

"""
    standard_magnitude(cat::StarCatalog, band) -> (mag, err)

Magnitudes of all stars of `cat` in `band`: native catalogue bands as they are; Johnson–Cousins `"V"` and `"R"`
(and `"B"` for ATLAS) by published transformations where the catalogue does not measure them:

- Gaia DR3 (`:gaia`, `:gaiadr3`): G − V and G − R as polynomials in BP − RP (Riello et al. 2021; Gaia DR3
  documentation Table 5.9): σ = 0.030 (V, −0.5 < BP−RP < 5) and 0.032 mag (R, 0 < BP−RP < 4).
- Gaia DR4 (`:gaiadr4`): V − RP = −0.00035 + 0.72659 x + 0.06687 x², x = BP − RP (−0.5 < x < 4.2), and
  R − RP = −0.00026 + 0.53442 y + 0.02300 y² − 0.16829 y³ + 0.38022 y⁴, y = G − RP (−0.4 < y < 1.5) (Gaia DR4
  documentation, section 5.5.1, Table 5.3). The documentation gives no scatter; σ = 0.03 mag is assumed. DR4 G is
  ≈ 0.017 mag fainter than DR3 G, so the DR3 relations must not be used with DR4 magnitudes.
- Gaia magnitudes outside the colour ranges give NaN.
- ATLAS-RefCat2 (Pan-STARRS1 g, r, i): V = r + 0.006 + 0.474 (g−r), R = r − 0.138 − 0.131 (g−r),
  B = g + 0.213 + 0.587 (g−r) (Tonry et al. 2012, Table 6; σ = 0.012, 0.015, 0.034 mag).
- APASS and UCAC4: B and V measured (APASS); R not available (error).

`err` combines the catalogue errors (propagated through the colour term) with the scatter of the transformation;
NaN where an input magnitude is missing.
"""
function standard_magnitude(c::StarCatalog, band::AbstractString)
    z0(v) = map(x -> isfinite(x) ? x : 0.0, v)           # missing errors count as zero, missing magnitudes stay NaN
    if haskey(c.mag, band)
        return copy(c.mag[band]), copy(c.err[band])
    end
    if c.name == :gaiadr4 && band in ("V", "R")
        G, BP, RP = c.mag["G"], c.mag["BP"], c.mag["RP"]
        eG, eBP, eRP = z0(c.err["G"]), z0(c.err["BP"]), z0(c.err["RP"])
        σ = 0.03                                         # not given in the DR4 documentation (provisional)
        if band == "V"                                   # V − RP = f(BP − RP), −0.5 < BP − RP < 4.2
            cf = (-0.00035, 0.72659, 0.06687); x = BP .- RP; lo, hi = -0.5, 4.2
            d = _poly.(x, Ref((0.72659, 2 * 0.06687)))
            e = sqrt.(((1 .- d) .* eRP) .^ 2 .+ (d .* eBP) .^ 2 .+ σ^2)
        else                                             # R − RP = f(G − RP), −0.4 < G − RP < 1.5
            cf = (-0.00026, 0.53442, 0.02300, -0.16829, 0.38022); x = G .- RP; lo, hi = -0.4, 1.5
            d = _poly.(x, Ref((0.53442, 2 * 0.02300, 3 * -0.16829, 4 * 0.38022)))
            e = sqrt.(((1 .- d) .* eRP) .^ 2 .+ (d .* eG) .^ 2 .+ σ^2)
        end
        m = RP .+ _poly.(x, Ref(cf))
        m[.!(lo .< x .< hi)] .= NaN
        return m, e
    elseif _isgaia(c.name) && band in ("V", "R")
        G, BP, RP = c.mag["G"], c.mag["BP"], c.mag["RP"]
        x = BP .- RP
        ex = sqrt.(z0(c.err["BP"]) .^ 2 .+ z0(c.err["RP"]) .^ 2)
        if band == "V"
            cf = (-0.02704, 0.01424, -0.2156, 0.01426); σ = 0.03017; lo, hi = -0.5, 5.0
        else
            cf = (-0.02275, 0.3961, -0.1243, -0.01396, 0.003775); σ = 0.03167; lo, hi = 0.0, 4.0
        end
        dcf = Tuple(k * cf[k+1] for k in 1:length(cf)-1)
        m = G .- _poly.(x, Ref(cf))
        m[.!(lo .< x .< hi)] .= NaN
        e = sqrt.(z0(c.err["G"]) .^ 2 .+ (_poly.(x, Ref(dcf)) .* ex) .^ 2 .+ σ^2)
        return m, e
    elseif c.name == :atlas && band in ("V", "R", "B")
        g, r = c.mag["g"], c.mag["r"]
        gr = g .- r
        if band == "V"
            m = r .+ 0.006 .+ 0.474 .* gr
            e = sqrt.((0.526 .* z0(c.err["r"])) .^ 2 .+ (0.474 .* z0(c.err["g"])) .^ 2 .+ 0.012^2)
        elseif band == "R"
            m = r .- 0.138 .- 0.131 .* gr
            e = sqrt.((1.131 .* z0(c.err["r"])) .^ 2 .+ (0.131 .* z0(c.err["g"])) .^ 2 .+ 0.015^2)
        else
            m = g .+ 0.213 .+ 0.587 .* gr
            e = sqrt.((1.587 .* z0(c.err["g"])) .^ 2 .+ (0.587 .* z0(c.err["r"])) .^ 2 .+ 0.034^2)
        end
        return m, e
    end
    throw(ArgumentError("band $band not available for catalogue :$(c.name)"))
end
