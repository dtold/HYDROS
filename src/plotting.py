"""Plots for the public HYDROS scan and dispersion map results."""
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np


_FREQUENCY_UNIT = {1: r"\Omega_i", 2: r"k_\parallel v_{ti,\parallel}"}


def _scan_coordinate(variable, normalization):
    length = r"d_i" if normalization == 1 else r"\rho_{i,\parallel}"
    labels = {
        "k": rf"$k\,{length}$",
        "kpar": rf"$k_\parallel\,{length}$",
        "kperp": rf"$k_\perp\,{length}$",
        "theta": r"$\theta$ [deg]",
        "beta": r"$\beta_{i,\parallel}$",
        "tau": r"$T_{i,\parallel}/T_e$",
        "Tpar_Tperp": r"$T_{i,\parallel}/T_{i,\perp}$",
        "eta": r"$\eta/(\rho_{i,\parallel}^2\Omega_i)$",
        "nb": "Harmonic cap",
    }
    return labels[variable]


def plot_scan(result):
    """Plot accepted points and the first failed point, if any."""
    count = len(result.roots)
    if len(result.variables) == 1:
        x = result.points[:, 0]
        xlabel = _scan_coordinate(result.variables[0], result.normalization)
        failed_at = result.failed_point[0] if result.failed_point else None
        linestyle = "-"
    else:
        # A Cartesian grid does not follow one physical axis from row to row.
        x = np.arange(1, count + 1)
        xlabel = "Requested point index (1-based)"
        failed_at = count + 1 if not result.complete else None
        linestyle = "None"

    fig, axes = plt.subplots(4, 1, sharex=True, figsize=(7.5, 8),
                             constrained_layout=True)
    w = result.frequency
    recovered = np.asarray(result.tracking, dtype=str) != "primary"
    residual = np.array([abs(root.residual) for root in result.roots])
    unit = rf"${_FREQUENCY_UNIT[result.normalization]}$"
    panels = [
        (w.real, r"Frequency $\mathrm{Re}\,\omega$" + f"\n[{unit}]"),
        (w.imag, r"Signed growth $\mathrm{Im}\,\omega$" + f"\n[{unit}]"),
        (result.overlap, "Polarization overlap"),
        (residual, "Row-normalized\nresidual magnitude"),
    ]

    axes[1].axhline(0, color="0.5", linewidth=0.8, zorder=1)
    for ax, (values, ylabel) in zip(axes, panels):
        values = np.where(np.isfinite(values), values, np.nan)
        ax.set_ylabel(ylabel)
        ax.grid(axis="y", alpha=0.24)
        if failed_at is not None:
            ax.axvline(failed_at, color="#a13b2e", linestyle="--", linewidth=1,
                       label="First unresolved")
        ax.plot(x, values, color="#255a81", linestyle=linestyle, linewidth=1,
                marker=".", markersize=5)
        if recovered.any():
            ax.plot(x[recovered], values[recovered], linestyle="None", marker="D",
                    markersize=5, markerfacecolor="white", markeredgecolor="#a25314",
                    label="Recovered", zorder=3)

    positive = residual[np.isfinite(residual) & (residual > 0)]
    if positive.size:
        if np.any(residual == 0):
            # Keep exact zeros visible without replacing them with a fake residual.
            axes[-1].set_yscale("symlog", linthresh=max(positive.min()/10,
                                                       np.finfo(float).tiny))
        else:
            axes[-1].set_yscale("log")
    if count and not np.isfinite(result.overlap).any():
        axes[2].text(0.5, 0.5, "No preceding polarization", transform=axes[2].transAxes,
                     ha="center", va="center")

    if len(result.variables) != 1:
        axes[-1].xaxis.set_major_locator(MaxNLocator(integer=True))
    elif x.size >= 3 and np.all(x > 0) and (failed_at is None or failed_at > 0):
        log_x = np.log10(x)
        if np.ptp(log_x) >= 2 and np.allclose(np.diff(log_x), log_x[1] - log_x[0]):
            axes[-1].set_xscale("log")
    axes[-1].set_xlabel(xlabel)
    title = f"Mode continuation: {count}/{result.requested} points accepted"
    if not result.complete:
        title += f"\nStopped at point {count + 1}: {result.failure}"
    fig.suptitle(title)
    if recovered.any() or failed_at is not None:
        axes[0].legend(loc="best")
    return fig


def plot_map(grid, magnitude, normalization, scaled):
    """Plot sampled determinant magnitudes, without inferring root locations."""
    fig, ax = plt.subplots(figsize=(7, 5), constrained_layout=True)
    unit = rf"${_FREQUENCY_UNIT[normalization]}$"
    ny, nx = grid.shape
    ax.set(title=f"Dispersion map ({nx} × {ny} samples)",
           xlabel=r"Frequency $\mathrm{Re}\,\omega$" + f" [{unit}]",
           ylabel=r"Signed growth $\mathrm{Im}\,\omega$" + f" [{unit}]")
    ax.set_facecolor("#e6e8ed")

    valid = np.isfinite(magnitude) & (magnitude > 0)
    log_magnitude = np.ma.masked_all(grid.shape)
    log_magnitude[valid] = np.log10(magnitude[valid])
    if min(nx, ny) == 1:
        samples = ax.scatter(grid.real, grid.imag, c=log_magnitude.filled(np.nan),
                             marker="s", cmap="viridis", plotnonfinite=True)
    else:
        samples = ax.pcolormesh(grid.real, grid.imag, log_magnitude, shading="nearest",
                                cmap="viridis")
        # Do not extend the displayed domain past the sampled window.
        ax.set_xlim(grid.real.min(), grid.real.max())
        ax.set_ylim(grid.imag.min(), grid.imag.max())
    kind = "row-normalized" if scaled else "raw"
    if valid.any():
        colorbar = fig.colorbar(samples, ax=ax)
        colorbar.set_label(rf"$\log_{{10}}|\det M|$ ({kind})")
        if not valid.all():
            ax.set_title(ax.get_title() + "\nBlank samples have zero or invalid magnitude")
    else:
        ax.text(0.5, 0.5, f"No finite, positive {kind} magnitudes",
                transform=ax.transAxes, ha="center", va="center")
    return fig
