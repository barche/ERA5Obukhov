# ERA5Obukhov

Compute the Obukhov length based on ERA5 data from ECMWF.

## Usage

1. Get the data in GRIB format using MARS. The folder `test/data` contains example MARS requests. The location and timing should be adapted according to the needs.
2. Follow the workflow outlined in `test/runtests.jl` to compute the Obukhov length.
