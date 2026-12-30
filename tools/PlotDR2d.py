"""Plot a three-column HYDROS dispersion map."""
import argparse
from pathlib import Path
import sys

import numpy as np


def read_map(path):
    """Read the complete rectangular grid, independent of file row ordering."""
    with open(path) as source:
        header = source.readline()
        metadata = dict(token.split("=", 1) for token in header.split() if "=" in token)
        source.seek(0)
        data = np.loadtxt(source, ndmin=2)
    if data.shape[1] != 3 or not np.isfinite(data[:, :2]).all():
        raise ValueError("Expected three columns with finite frequency and growth coordinates")

    x, ix = np.unique(data[:, 0], return_inverse=True)
    y, iy = np.unique(data[:, 1], return_inverse=True)
    nx, ny = len(x), len(y)
    if nx * ny != len(data) or np.unique(iy * nx + ix).size != len(data):
        raise ValueError("Expected each point of a rectangular dispersion grid exactly once")
    if nx != int(metadata.get("nx", nx)) or ny != int(metadata.get("ny", ny)):
        raise ValueError("Grid dimensions do not match the file header")

    normalization = int(metadata.get("normalization", 2))
    scaled = int(metadata.get("scaled", 0))
    if normalization not in (1, 2) or scaled not in (0, 1):
        raise ValueError("Expected normalization 1 or 2 and scaled 0 or 1")
    grid = x[None, :] + 1j * y[:, None]
    magnitude = np.empty((ny, nx))
    magnitude[iy, ix] = data[:, 2]
    return grid, magnitude, normalization, bool(scaled)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("map_file", type=Path)
    parser.add_argument("--save", type=Path, help="save a figure instead of opening a window")
    args = parser.parse_args()
    try:
        data = read_map(args.map_file)
    except (OSError, ValueError) as exc:
        parser.error(f"{args.map_file}: {exc}")

    import matplotlib
    if args.save:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # Support running the script by path from outside the checkout.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from src.plotting import plot_map

    fig = plot_map(*data)
    if args.save:
        fig.savefig(args.save, dpi=160)
    else:
        plt.show()


if __name__ == "__main__":
    main()
