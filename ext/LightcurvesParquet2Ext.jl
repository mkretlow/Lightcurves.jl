# Parquet reader for the Gaia DR4 tiles of the DZA bulk mirror (fetch_catalog(:gaiadr4, …; service=:dza)).
module LightcurvesParquet2Ext

using Lightcurves, Parquet2

# Columns of one Parquet file as Float64 vectors (missing → NaN)
function read_columns(file::AbstractString, cols)
    ds = Parquet2.Dataset(file)
    out = Dict{String,Vector{Float64}}()
    for c in cols
        v = Parquet2.Tables.getcolumn(ds, Symbol(c))
        out[c] = Float64[x === missing ? NaN : Float64(x) for x in v]
    end
    return out
end

__init__() = (Lightcurves._PARQUET_READER[] = read_columns)

end
