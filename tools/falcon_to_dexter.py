# /// script
# requires-python = ">=3.12"
# dependencies = [
#     "semver",
#     "numpy",
#     "xarray",
# ]
# ///

"""Converts a Falcon netCDF to a DEXTER netCDF."""

import argparse
from typing import Any
import xarray as xr
import tomllib
from semver import Version
from pathlib import Path
from datetime import datetime

with open("./Cargo.toml", "rb") as f:
    VERSION = Version.parse(tomllib.load(f)["workspace"]["metadata"]["netcdf_version"])

parser = argparse.ArgumentParser(
    description=__doc__,
    formatter_class=argparse.RawDescriptionHelpFormatter,
    epilog=f"netCDF version {VERSION}",
)
parser.add_argument(
    "input",
    help="the input file name",
    type=str,
)
parser.add_argument(
    "output",
    help="the output file name",
    type=str,
)
args = parser.parse_args()

# ==========================================================================

INPUT = Path(args.input)
OUTPUT = Path(args.output)

BAXIS = "Baxis"
RAXIS = "raxis"
ZAXIS = "zaxis"

THETA = "boozer_theta"
PSIT_NORM = "psi"

Q = "q"
G_NORM = "g_norm"
I_NORM = "I_norm"
RLAB = "R"
ZLAB = "Z"
B_NORM = "b_field_norm"

falcon = xr.open_dataset(INPUT)
shape = getattr(falcon, B_NORM).data.shape


def get(field: str, default: Any):
    raw = getattr(falcon, field, None)
    if raw is not None:
        return raw.data
    else:
        return default


baxis = get(BAXIS, None)
raxis = get(RAXIS, None)
zaxis = get(ZAXIS, None)

theta = getattr(falcon, THETA)
psit_norm = getattr(falcon, PSIT_NORM)

q = getattr(falcon, Q)
g_norm = getattr(falcon, G_NORM)
i_norm = getattr(falcon, G_NORM)

b_norm = getattr(falcon, B_NORM)
rlab = getattr(falcon, RLAB)
zlab = getattr(falcon, ZLAB)

rgeo = (rlab[-1].min() + rlab[-1].max()) / 2  # Geometrical axis [meters]

# ======================= Scalars

baxis_var = xr.Variable(
    data=baxis,
    dims=[],
    attrs=dict(
        description="The magnetic field strength on the axis `B0`",
        units="[T]",
        normalization="This value should be used for normalizations",
    ),
)

raxis_var = xr.Variable(
    data=raxis,
    dims=[],
    attrs=dict(
        description="The horizontal position of the magnetic axis R0",
        units="[m]",
        normalization="This value should be used for normalizations",
    ),
)

zaxis_var = xr.Variable(
    data=zaxis,
    dims=[],
    attrs=dict(description="The vertical position of the magnetic axis", units="[m]"),
)

rgeo_var = xr.Variable(
    data=rgeo,
    dims=[],
    attrs=dict(description="The geometrical axis (device major radius)", units="[m]"),
)

# ======================= Coordinates

theta_coord = xr.Variable(
    data=theta,
    dims=["theta"],
    attrs=dict(description="Boozer theta coordinate", units="[rads]"),
)

psit_norm_coord = xr.Variable(
    data=psit_norm,
    dims=["psit_norm"],
    attrs=dict(description="Toroidal flux coordinate", units="Normalized"),
)

# ======================= Lab coordinates


rlab_var = xr.Variable(
    data=rlab,
    dims=["psit_norm", "theta"],
    attrs=dict(description="Lab horizontal coordinate", units="[m]"),
)

zlab_var = xr.Variable(
    data=zlab,
    dims=["psit_norm", "theta"],
    attrs=dict(description="Lab vertical coordinate", units="[m]"),
)


# ======================= Normalized Variables

q_var = xr.Variable(
    data=q,
    dims=["psit_norm"],
    attrs=dict(description="Magnetic q-factor", units="dimensionless"),
)

g_norm_var = xr.Variable(
    data=g_norm,
    dims=["psit_norm"],
    attrs=dict(description="Toroidal current normalized", units="Normalized"),
)

i_norm_var = xr.Variable(
    data=i_norm,
    dims=["psit_norm"],
    attrs=dict(description="Poloidal current normalized", units="Normalized"),
)

b_norm_var = xr.Variable(
    data=b_norm,
    dims=["psit_norm", "theta"],
    attrs=dict(description="Magnetic field strength", units="Normalized"),
)


# ========================================================


COORDS = {
    "theta": theta_coord,
    "psit_norm": psit_norm_coord,
}

VARIABLES = {
    "baxis": baxis_var,
    "raxis": raxis_var,
    "zaxis": zaxis_var,
    "rgeo": rgeo_var,
    "q": q_var,
    "rlab": rlab_var,
    "zlab": zlab_var,
    "g_norm": g_norm_var,
    "i_norm": i_norm_var,
    "b_norm": b_norm_var,
}

description = "Converted from Falcon output"

ATTRS = {
    "description": description,
    "date": str(datetime.now().astimezone().replace(microsecond=0).isoformat()),
    "script": str(Path(__file__).stem),
    "flux": str("Toroidal"),
    "version": str(VERSION),
}

dataset = xr.Dataset(
    data_vars=VARIABLES,
    coords=COORDS,
    attrs=ATTRS,
)

# makes `ncdump -h` cleaner
for item in dataset.coords | dataset.data_vars:
    dataset[item].attrs["_FillValue"] = False

dataset.to_netcdf(OUTPUT)
GREEN = "\033[92m"
print(f"{GREEN}Stored dataset at '{OUTPUT.absolute()}'")

dataset.close()
raise SystemExit
