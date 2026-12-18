# DEXTER

A code for performing calculations and simulations of particles and magnetic field lines, with reconstructed equilibria from experimental data.

The data must be in [netCDF] format. Use the [check_netcdf] script to check the validity of a `.nc` file.

The bulk computations are implemented in *[Rust]*. The Rust code consists of standalone *[crates]* that can be used independently and as is.

The Python interface directly exposes all underlying objects and routines in the form of a single python package while also providing plotting methods and scripts for handling and converting netCDF files.

## Installation

To run DEXTER, you must clone the repository and build it with [uv]:

``` sh
git clone https://github.com/George-Tsiamasiotis/DEXTER.git
cd DEXTER
uv venv
source .venv/bin/activate
uv sync
```

For long-term builds, consider compiling with Link Time Optimizations:

``` sh
maturin develop --profile release-lto
```

[uv]: https://docs.astral.sh/uv/
[netCDF]: https://www.unidata.ucar.edu/software/netcdf
[Rust]: https://rust-lang.org/
[crates]: https://rustup.dev/fundamentals/crates.html#crates
[check_netcdf]: ./netcdf/#netcdf-check-script
