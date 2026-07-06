using ERA5Obukhov
using Plots
using Dates

datadir = joinpath(@__DIR__, "data")
# GRIB file with surface stress and heat flux
fluxfile =  joinpath(datadir, "obukhov-flux.grib")
# GRIB file with temperature and pressure
tpfile = joinpath(datadir, "obukhov-tp.grib")

# The test is ran to compare with https://www.academia.edu/22322259/The_Stability_of_the_Surface_Layer_as_Indicated_by_Monin_Obukhov_Length_Scale
# Point of interest coordinates, should be within the small grid defined in the MARS request
pk_lon = -(57+2/60)
pk_lat = -(19+58/60)

# Read both files and compute the length
df_flux = read_fluxes(fluxfile, pk_lat, pk_lon)
df_tp = read_tp(tpfile, pk_lat, pk_lon)
df = obukhovlength(df_tp, df_flux)

# Plot results

# Convert UTC -> local time (Pantanal, UTC-4)
df.local_time = df.time .- Hour(4)

# Select the desired local dates
mask = Date.(df.local_time) .∈ Ref([
    Date(1996,10,2),
    #Date(1996,10,3),
])

dfsel = df[mask, :]

# Hour as decimal hour
hour_local = hour.(dfsel.local_time) .+
             minute.(dfsel.local_time) ./ 60 .+
             second.(dfsel.local_time) ./ 3600

p = scatter(
    hour_local,
    dfsel.L,
    xlabel = "Local hour",
    ylabel = "Monin–Obukhov length L (m)",
    label = "",
    markersize = 4,
    legend = false
)

savefig(p, "obukhov_scatter.png")