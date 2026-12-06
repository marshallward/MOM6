"""Plot the final sea-surface displacement from the single-rank tutorial."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Run directory containing ocean.nc")
    args = parser.parse_args()
    with xr.open_dataset(args.output / "ocean.nc", decode_times=False) as data:
        if data.sizes.get("Time", 0) < 1:
            raise ValueError("ocean.nc contains no output records; check run.log")
        # e is interface elevation: zi=0 is the free surface, not a layer center.
        surface = data.e.isel(Time=-1, zi=0).transpose("yh", "xh").load()
        if not np.isfinite(surface.values).any():
            raise ValueError("The final sea-surface field has no finite values")
        time = float(data.Time.values[-1])
        units = data.Time.attrs.get("units", "model time units")
        fig, ax = plt.subplots(figsize=(7, 6), layout="constrained")
        limit = max(float(np.nanmax(np.abs(surface.values))), 1e-12)
        image = ax.pcolormesh(
            data.xh, data.yh, surface, shading="auto",
            cmap="RdBu_r", vmin=-limit, vmax=limit,
        )
        fig.colorbar(image, ax=ax, label=f"Surface elevation [{surface.attrs.get('units', 'm')}]")
        ax.set(
            xlabel="Longitude [degrees east]", ylabel="Latitude [degrees north]",
            title=f"Double gyre: initial adjustment\nTime = {time:g} {units}",
        )
        # Approximate physical aspect ratio for this small spherical basin.
        ax.set_aspect(1 / np.cos(np.deg2rad(float(data.yh.mean()))))
        destination = args.output / "surface.png"
        fig.savefig(destination, dpi=150)
        plt.close(fig)
        print(destination)


if __name__ == "__main__":
    main()
