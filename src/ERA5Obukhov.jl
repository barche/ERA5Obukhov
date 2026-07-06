module ERA5Obukhov

using CoolProp
using DataFrames
using Dates
using GRIB
using Unitful

export read_fluxes, read_tp, obukhovlength

function interpolate(latm, lonm, valm, lat, lon)
  # Extract grid bounds
  lat1 = latm[1, 1]   # north
  lat2 = latm[1, 2]   # south
  lon1 = lonm[1, 1]   # west
  lon2 = lonm[2, 1]   # east

  # Corner values
  f11 = valm[1, 1]  # NW
  f12 = valm[1, 2]  # SW
  f21 = valm[2, 1]  # NE
  f22 = valm[2, 2]  # SE

  # Normalize coordinates
  x = (lon - lon1) / (lon2 - lon1)
  y = (lat - lat1) / (lat2 - lat1)  # note reversed lat axis

  # Bilinear interpolation
  return (1 - x)*(1 - y)*f11 +
         x*(1 - y)*f21 +
         (1 - x)*y*f12 +
         x*y*f22
end


abstract type GribVar end

factor(::GribVar) = 1

abstract type FluxVar <: GribVar end
struct ewss <: FluxVar end
struct nsss <: FluxVar end
struct sshf <: FluxVar end
factor(::FluxVar) = 1/3600

varname(::T) where {T<:GribVar} = lowercase(string(nameof(T)))
unittype(v::GribVar) = typeof(1.0*unit(v))

# Units after conversion from accumulation to mean
unit(::ewss) = u"N/m^2"
unit(::nsss) = u"N/m^2"
unit(::sshf) = u"W/m^2"

struct temp2 <: GribVar end
struct dew2 <: GribVar end
struct sp <: GribVar end

varname(::temp2) = "2t"
varname(::dew2) = "2d"

unit(::temp2) = u"K"
unit(::dew2) = u"K"
unit(::sp) = u"Pa"

# Read data from grib
function read_grib(filename, lat, lon, variables)
  # Storage
  times = DateTime[]
  values = Dict([varname(var) => unittype(var)[] for var in variables])
  varlookup = Dict([varname(var) => var for var in variables])

  for msg in GribFile(filename)
    name = msg["shortName"]

    if name in keys(values)
      var = varlookup[name]
      # --- Time handling ---
      date = msg["dataDate"]           # e.g. 20240101
      hour = msg["hour"]               # base forecast time (0, 6, 12, 18)
      step = msg["startStep"]          # step in hours

      # Base datetime
      base_dt = DateTime(string(date) * lpad(string(hour), 2, '0'),
        "yyyymmddHH")

      # Valid time = base + step
      dt = base_dt + Hour(step)

      # --- Extract and interpolate ---
      lonmat, latmat, valmat = data(msg)

      val = interpolate(latmat, lonmat, valmat, lat, lon)

      # --- Store value ---
      push!(values[name], val*factor(var)*unit(var)) # Divide by the seconds per hour to get the mean instead of the accumulated flux

      # Only store time once per timestep
      if name == varname(first(variables))
        push!(times, dt)
      end
    end
  end

  # --- Build DataFrame ---
  df = DataFrame(time=times)

  for var in keys(values)
    df[!, Symbol(var)] = values[var]
  end

  return df
end

read_tp(filename, lat, lon) = read_grib(filename, lat, lon, (temp2(), dew2(), sp()))
read_fluxes(filename, lat, lon) = read_grib(filename, lat, lon, (ewss(), nsss(), sshf()))

humrat(T, Tdp, p) = HAPropsSI("HumRat", "T", T, "Tdp", Tdp, "P", p)
Tvirt(T,x) = T*(1+x/0.622)/(1+x)
function frictionvelocity(τx, τy, ρ)
  τw = sqrt(τx^2 + τy^2)
  return sqrt(τw/ρ)
end

function obukhovlength(T, Tdp, p, H, τx, τy)
  r_air = 287.05u"J/(kg*K)"
  cpa = 1004.6u"J/(kg*K)"
  x = humrat(T, Tdp, p)
  Tv = Tvirt(T,x)
  ρ = p/(r_air*Tv)
  κ = 0.41
  g = 9.81u"m/s^2"
  ustar = frictionvelocity(τx, τy, ρ)
  return ρ*cpa*Tv*ustar^3 / (κ*g*H) |> u"m" # No minus since H is downward
end

function obukhovlength(df_tp, df_fluxes)
  df = innerjoin(df_tp, df_fluxes, on=:time)
  df.L = obukhovlength.(df[!,"2t"], df[!,"2d"], df.sp, df.sshf, df.ewss, df.nsss)
  return df
end

end # module ERA5Obukhov
