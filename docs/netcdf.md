# NetCDF Convention

Version 0.0.3

DEXTER reads configuration data from a [netCDF] file. The variables must follow the following conventions:

## Scalars

* `baxis`: The magnetic field strength on the magnetic axis $B_0$ in $[T]$.
* `raxis`: The horizontal position of the magnetic axis $R_0$ $[m]$.
* `zaxis`: The horizontal position of the magnetic axis $[m]$.
* `rgeo`: The geometrical axis (device major radius) in $[m]$.

!!! note "Normalizations"

    For the normalizations, `baxis` and `raxis` should be used. They correspond to the center of the smallest flux surface. `rgeo` is characteristic of the device, while `raxis` depends on the configuration.

## Coordinates

!!! tip

    If either `psit_norm` or `psip_norm` is missing from the netCDF file, it is calculated from the other by integrating $q(\psi_p)$ or $\iota(\psi_t)$ respectively. In the case that the calculated values are monotonic, the other flux can be used as a flux coordinate as well.

* `psit_norm`: The toroidal flux coordinate $\psi_t$ divided by $2\pi$, in Normalized Units.
* `psip_norm`: The poloidal flux coordinate $\psi_p$ divided by $2\pi$, in Normalized Units.
* `theta`: The Boozer theta coordinate $\theta$ in $[rads]$.
* `m`: The poloidal mode number $m$ (*index* coordinate).
* `n`: The toroidal mode number $n$ (*index* coordinate).

## 1D Variables

!!! note "Magnetic flux coordinate"

    Here, $\psi$ denotes either $\psi_t$ or $\psi_p$.

* `q`: The safety factor $q(\psi)$.
* `g_norm`: The toroidal plasma current $g(\psi)$ in Normalized Units.
* `i_norm`: The poloidal plasma current $I(\psi)$ in Normalized Units.

Not used in any calculations, but handy:

* `r`: The radial distance coordinate $r(\psi)$ in $[m]$.

## 2D Variables

* `b_norm`: The magnetic field strength $B(\psi, \theta)$ in Normalized Units.
* `rlab`: The lab horizontal coordinate $R(\psi, \theta)$ in $[m]$.
* `zlab`: The lab vertical coordinate $Z(\psi, \theta)$ in $[m]$.

## 3D Variables

* `alphas_norm`: The harmonic amplitudes $\alpha_{m,n}(\psi)$ in Normalized Units.
* `phases`: The harmonic phases $\phi_{m,n}(\psi)$ in $[rads]$.

## Attributes

Optional file attributes.

* `description`: A short description.
* `date`: The file's creation date.
* `script`: The script used to create the file.
* `flux`: The flux coordinate w.r.t. the quantities are expressed.
* `version`: The *convention* version, using [Semantic Versioning].


## netCDF check script

The `check_netcdf` binary is a useful CLI tool for checking the validity of a netCDF file. It can be run from the command line:

```sh
cargo run --bin check_netcdf -- /path/to/file
```

[netCDF]: https://www.unidata.ucar.edu/software/netcdf
[Semantic Versioning]: https://semver.org/
