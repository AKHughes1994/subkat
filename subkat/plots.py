#!/usr/bin/env python3
"""
Diagnostic plots for the MeerKAT sub-array tool (subarray.py).

Each function draws one figure and saves it to the path it is given:

    plot_elevation : source elevation over the day, with the track and the elevation limit
    plot_antennas  : every antenna labelled by name, whole array and core, to choose sub-arrays by hand
    plot_layout    : each band's antennas over the full array, whole array and core
    plot_uv        : uv coverage per band in kλ, full array against the sub-array, all on one uv range
    plot_ellipse   : each sub-array's bottom-of-band coverage with its minimum enclosing ellipse and the uv cut
    plot_radial    : each band's antennas against distance from the array centre, over the whole array
    plot_psf       : PSF of each sub-array (one weighting) with its fitted Gaussian beam
    plot_validation: MS UVW against the UVW computed by utils, and their differences
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.patches import Ellipse
from matplotlib.patheffects import withStroke
from matplotlib.colors import ListedColormap, Normalize

from .utils import C, ANTENNAS

# ==========================================================================
# SETTINGS
# ==========================================================================

MAX_POINTS = 100_000  # rows drawn per uv panel (the track is thinned at random to about this many)
PLOT_CHANNELS = 8     # channels drawn per band in the uv panels
UV_CMAP = "Blues"     # wavelength colours in the uv panels (a single-hue scale, light to dark)
UV_CMAP_RANGE = (1 / 3, 1.0)  # part of UV_CMAP used (0 to 1): leaving out the lightest part, so no point is near-white
BOTTOM_SIZE = 1.5     # point size of the bottom-of-band channel in the uv panels (the others are 0.2)
CORE_KM = 0.6         # half-width of the core zoom in the layout and antennas plots (km)
DPI = 150             # resolution of the saved figures
LEGEND_ZORDER = 10_000  # legends are drawn above everything else (the uv cut and ellipses sit at 1000)

# ==========================================================================
# STYLE
# ==========================================================================

# Shared look for every figure: inward major and minor ticks on all four sides, and legends in solid white
# boxes with a sharp black edge
plt.rcParams.update({
    "font.size": 11,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
    "xtick.minor.visible": True, "ytick.minor.visible": True,
    "xtick.major.size": 6, "ytick.major.size": 6,
    "xtick.minor.size": 3, "ytick.minor.size": 3,
    "legend.frameon": True, "legend.fancybox": False,
    "legend.facecolor": "white", "legend.edgecolor": "black", "legend.framealpha": 1.0,
})


def cut_cmap(name, lo, hi):
    """The part lo to hi (0 to 1) of a matplotlib colour map, as a colour map of its own."""
    return ListedColormap(plt.get_cmap(name)(np.linspace(lo, hi, 256)), name=f"{name}_{lo:.2f}_{hi:.2f}")


# Wavelength colours of the uv panels
UV_COLOURS = cut_cmap(UV_CMAP, *UV_CMAP_RANGE)


def square_axes(ax, lim, xlabel, ylabel):
    """Make a panel square and centred on 0, with the same extent, ±lim, on both axes."""
    ax.set(xlim=(-lim, lim), ylim=(-lim, lim), xlabel=xlabel, ylabel=ylabel, aspect="equal")


def thin(n):
    """
    Indices, in order, of about MAX_POINTS of n rows picked at random, so every baseline still appears
    (a fixed step can line up with the number of baselines per dump and keep only a few of them).
    """
    return np.sort(np.random.default_rng(0).choice(n, min(n, MAX_POINTS), replace=False))

# ==========================================================================
# PLOTS
# ==========================================================================


def plot_elevation(day_t, day_el, t, el, limit, title, path):
    """
    Source elevation over 24 h from the start of the track.

    day_t, day_el : times (astropy Time) and elevations (deg) over the day, drawn in grey
    t, el         : the same at the track's dumps, drawn in blue
    limit         : lowest allowed elevation (deg), drawn as a red dashed line
    """
    # Hours since the start of the day curve
    day_hours = (day_t - day_t[0]).to_value("h")
    track_hours = (t - day_t[0]).to_value("h")

    # Elevation over the day, the track on top, and the limit
    fig, ax = plt.subplots(figsize=(9, 5), layout="constrained")
    ax.plot(day_hours, day_el, color="0.6", label="source")
    ax.plot(track_hours, el, color="C0", lw=3, label="track")
    ax.axhline(limit, color="C3", ls="--", label=f"limit ({limit}°)")

    ax.set(xlabel=f"Hours since {day_t[0].iso[:16]} UTC", ylabel="Elevation (deg)", ylim=(0, 90), title=title)
    ax.legend().set_zorder(LEGEND_ZORDER)
    fig.savefig(path, dpi=DPI)
    plt.close(fig)


def plot_antennas(excluded, title, path):
    """
    Every antenna labelled with its name, to choose sub-arrays by hand (manual mode): the whole array on the left,
    with the core marked as a box, and the core (±CORE_KM) on the right, where its antennas are labelled.

    excluded : antennas excluded from every band, drawn as grey squares with grey labels
    """
    names = list(ANTENNAS)
    enu = np.array(list(ANTENNAS.values())) / 1e3
    out = np.array([name in excluded for name in names])
    in_core = np.abs(enu[:, :2]).max(1) <= CORE_KM
    whole = 1.05 * np.abs(enu[:, :2]).max()

    fig, axes = plt.subplots(1, 2, figsize=(16, 8), layout="constrained")
    for ax, lim, label, labelled in ((axes[0], whole, "Whole array", ~in_core), (axes[1], CORE_KM, "Core", in_core)):

        # Antennas in use (open circles where not labelled, i.e. the core on the whole array), and those excluded
        # from every band
        solid, hollow = ~out & labelled, ~out & ~labelled
        ax.scatter(enu[solid, 0], enu[solid, 1], color="C0", s=25, label=f"in use ({(~out).sum()})")
        ax.scatter(enu[hollow, 0], enu[hollow, 1], s=25, facecolor="none", edgecolor="C0")
        ax.scatter(enu[out, 0], enu[out, 1], c="0.6", marker="s", s=25, label=f"excluded ({out.sum()})")

        # Each antenna's name beside it (the core's only in the core panel, where there is room)
        for name, (e, n, _), gone, show in zip(names, enu, out, labelled):
            if show:
                ax.annotate(name, (e, n), xytext=(3, 3), textcoords="offset points", fontsize=9,
                            color="0.5" if gone else "k", zorder=1000,
                            path_effects=[withStroke(linewidth=3, foreground="white")])  # white outline

        square_axes(ax, lim, "East (km)", "North (km)")
        ax.set_title(label)

    # The core panel's extent, marked on the whole array
    axes[0].add_patch(plt.Rectangle((-CORE_KM, -CORE_KM), 2 * CORE_KM, 2 * CORE_KM, fill=False, ls="--",
                                    color="0.4", label="core (right)"))
    axes[0].legend(loc="upper left").set_zorder(LEGEND_ZORDER)
    fig.suptitle(title)
    fig.savefig(path, dpi=DPI)
    plt.close(fig)


def plot_layout(names, excluded, res, title, path):
    """
    Antenna positions (East, North): the full array as grey rings, each band's sub-array filled in its own
    colour on top (an antenna in no band stays a hollow ring). The whole array on the left, the core (±CORE_KM)
    on the right.

    names    : antennas in the run (after the global exclusions), in the order of the masks in res
    excluded : antennas excluded from every band, drawn as grey squares
    res      : per band, boolean mask "selected" (the antennas in that band's sub-array)
    """
    full = np.array(list(ANTENNAS.values())) / 1e3
    enu = np.array([ANTENNAS[name] for name in names]) / 1e3
    enu_excluded = np.array([ANTENNAS[name] for name in excluded]).reshape(-1, 3) / 1e3
    whole = 1.05 * np.abs(full[:, :2]).max()

    fig, axes = plt.subplots(1, 2, figsize=(13, 6.5), layout="constrained")
    for ax, lim, label in ((axes[0], whole, "Whole array"), (axes[1], CORE_KM, "Core")):

        # The full array, then each band's sub-array in its own colour
        ax.scatter(full[:, 0], full[:, 1], s=70, facecolor="none", edgecolor="0.6", label=f"full array ({len(full)})")
        for i, (band, info) in enumerate(res.items()):
            mask = info["selected"]
            ax.scatter(enu[mask, 0], enu[mask, 1], color=f"C{i}", s=25, label=f"{band} ({mask.sum()})")

        # Antennas excluded from every band
        ax.scatter(enu_excluded[:, 0], enu_excluded[:, 1], c="0.6", marker="s", s=25,
                   label=f"excluded ({len(excluded)})")

        square_axes(ax, lim, "East (km)", "North (km)")
        ax.set_title(label)

    axes[0].legend(loc="upper left").set_zorder(LEGEND_ZORDER)
    fig.suptitle(title)
    fig.savefig(path, dpi=DPI)
    plt.close(fig)


def plot_uv(uvw, res, title, path, uv_cut=None):
    """
    uv coverage in kλ coloured by wavelength: one column per band, the full array (every antenna the band
    may use) on top and the band's sub-array below. Every point is drawn with its conjugate, and every
    panel is square with the same u and v range, so the bands compare directly. Each band has its own
    wavelength scale (colourbar below its column), so its channels are told apart, and its bottom channel
    (longest wavelength, smallest uv extent: the one the enclosing ellipse is fitted to) is drawn on top in
    bigger points.

    uvw    : UVW of every row of the track (m), shape (n_row, 3)
    res    : per band, "freqs" (Hz), boolean antenna masks "allowed" and "selected", and boolean row masks
             "rows_allowed" and "rows_selected" (the track rows on their baselines)
    uv_cut : upper uv cut (wavelengths), drawn on every panel as a black dotted circle; None for no cut.
             With a cut, each band's "ellipse" in res (semi-major, semi-minor in wavelengths, angle from u in
             deg) is drawn dashed on its sub-array panel
    """
    # The track thinned to about MAX_POINTS rows, and the wavelengths (cm) of the channels drawn in each band
    keep = thin(len(uvw))
    uv = uvw[keep, :2]
    lam_cm = {band: C / info["freqs"][:: max(1, len(info["freqs"]) // PLOT_CHANNELS)] * 100
              for band, info in res.items()}

    # One uv range for every panel: the longest full-array baseline at the shortest wavelength drawn
    lim = 1.05 * max(np.abs(uv[info["rows_allowed"][keep]]).max() / lam_cm[band].min() * 100 / 1e3
                     for band, info in res.items())

    fig, axes = plt.subplots(2, len(res), figsize=(6.5 * len(res), 12), squeeze=False, layout="constrained")
    for col, (band, info) in enumerate(res.items()):
        norm = Normalize(lam_cm[band].min(), lam_cm[band].max())
        for row, key in enumerate(("allowed", "selected")):

            # Rows on baselines between two antennas in this set, scaled to kλ at each drawn channel
            on = info[f"rows_{key}"][keep]
            u = uv[on, 0, None] / lam_cm[band] * 100 / 1e3
            v = uv[on, 1, None] / lam_cm[band] * 100 / 1e3

            # Each point and its conjugate: the other channels first, then the bottom of the band (the first
            # channel, longest wavelength) on top in bigger points
            ax = axes[row, col]
            for k, size, label in ((slice(1, None), 0.2, None),
                                   (slice(0, 1), BOTTOM_SIZE, f"bottom of band ({info['freqs'][0] / 1e6:.0f} MHz)")):
                uk, vk = u[:, k].ravel(), v[:, k].ravel()
                colour = np.broadcast_to(lam_cm[band][k], u[:, k].shape).ravel()
                ax.scatter(np.r_[uk, -uk], np.r_[vk, -vk], c=np.tile(colour, 2), s=size, lw=0, cmap=UV_COLOURS,
                           norm=norm, label=label, rasterized=True)

            # The suggested upper uv cut, on top of everything, and on the sub-array the enclosing ellipse
            # of the bottom-of-band coverage, whose semi-minor axis is the cut for the band that sets it
            if uv_cut is not None:
                ax.add_patch(plt.Circle((0, 0), uv_cut / 1e3, facecolor=(0, 0.6, 0, 0.25), edgecolor="k", ls=":",
                                        lw=1.5, zorder=1000, label=f"uv cut {uv_cut / 1e3:.2f} kλ"))
                if key == "selected" and "ellipse" in info:
                    semi_major, semi_minor, angle = info["ellipse"]
                    ax.add_patch(Ellipse((0, 0), 2 * semi_major / 1e3, 2 * semi_minor / 1e3, angle=angle, fill=False,
                                         edgecolor="k", ls="--", lw=1.2, zorder=1000,
                                         label=f"enclosing ellipse of the bottom of band, semi-minor "
                                               f"{semi_minor / 1e3:.2f} kλ"))
            ax.legend(loc="upper right", fontsize=9, markerscale=4).set_zorder(LEGEND_ZORDER)

            square_axes(ax, lim, "u (kλ)", "v (kλ)")
            ax.set_title(f"{band}: {'full array' if key == 'allowed' else 'sub-array'} ({info[key].sum()} antennas)")

        # This band's wavelength scale, below its column
        fig.colorbar(ScalarMappable(norm, UV_COLOURS), ax=axes[:, col], location="bottom", shrink=0.8,
                     label=f"{band} λ (cm)")

    fig.suptitle(title)
    fig.savefig(path, dpi=DPI)
    plt.close(fig)


def plot_ellipse(uvw, res, uv_cut, title, path):
    """
    How the uv cut is chosen (resolution mode), one panel per band: the sub-array's coverage at the
    bottom of the band (where it is smallest in wavelengths), its minimum enclosing ellipse with the
    semi-minor axis drawn in, and the cut circle, the smallest semi-minor axis of all the bands. Every
    panel is square and on the same range.

    uvw    : as in plot_uv
    res    : per band, "freqs" (Hz), "lam_bottom" (bottom-of-band wavelength, m), boolean row mask
             "rows_selected" and "ellipse" (semi-major and semi-minor axes in wavelengths, angle of the major
             axis from u in deg)
    uv_cut : the upper uv cut (wavelengths)
    """
    # The track thinned to about MAX_POINTS rows, and one range for every panel
    keep = thin(len(uvw))
    uv = uvw[keep, :2]
    lim = 1.1 * max(info["ellipse"][0] for info in res.values()) / 1e3

    fig, axes = plt.subplots(1, len(res), figsize=(6.5 * len(res), 7), squeeze=False, layout="constrained")
    for ax, (band, info) in zip(axes[0], res.items()):
        semi_major, semi_minor, angle = info["ellipse"]
        lam_bottom = info["lam_bottom"]

        # The sub-array's coverage at the bottom of the band (kλ), each point with its conjugate
        u, v = uv[info["rows_selected"][keep]].T / lam_bottom / 1e3
        ax.scatter(np.r_[u, -u], np.r_[v, -v], s=0.5, lw=0, color="C0", rasterized=True,
                   label=f"sub-array at {info['freqs'][0] / 1e6:.0f} MHz")

        # The enclosing ellipse, its semi-minor axis, and the cut, all on top of the coverage
        ax.add_patch(Ellipse((0, 0), 2 * semi_major / 1e3, 2 * semi_minor / 1e3, angle=angle, fill=False,
                             edgecolor="k", ls="--", lw=1.5, zorder=1000,
                             label=f"enclosing ellipse, semi-major {semi_major:.0f} λ "
                                   f"({semi_major * lam_bottom:.0f} m)"))
        minor = np.radians(angle + 90)
        ax.plot([0, semi_minor / 1e3 * np.cos(minor)], [0, semi_minor / 1e3 * np.sin(minor)], color="C3", lw=2,
                zorder=1001, label=f"semi-minor {semi_minor:.0f} λ ({semi_minor * lam_bottom:.0f} m)")
        ax.add_patch(plt.Circle((0, 0), uv_cut / 1e3, facecolor=(0, 0.6, 0, 0.25), edgecolor="k", ls=":", lw=1.5,
                                zorder=1000, label=f"uv cut {uv_cut:.0f} λ ({uv_cut * lam_bottom:.0f} m here)"))

        square_axes(ax, lim, "u (kλ)", "v (kλ)")
        ax.set_title(f"{band}: bottom of band{' (sets the cut)' if semi_minor == uv_cut else ''}")
        ax.legend(loc="upper right", fontsize=9, markerscale=6).set_zorder(LEGEND_ZORDER)

    fig.suptitle(f"{title}\nMinimum enclosing ellipse of each sub-array at the bottom of its band")
    fig.savefig(path, dpi=DPI)
    plt.close(fig)


def plot_radial(names, res, title, path):
    """
    Fraction of each band's antennas within a distance of the array centre, against the same for every antenna
    in the run (black dashed). Interlaced sub-arrays follow the dashed curve: the array's layout, thinned; a band
    whose curve lies to the right has more of its antennas further out.

    names : antennas in the run (after the global exclusions), in the order of the masks in res
    res   : per band, boolean antenna mask "selected"
    """
    radius = np.hypot(*np.array([ANTENNAS[name][:2] for name in names]).T)
    curves = [("all antennas", np.ones(len(names), bool), "k", "--")]
    curves += [(band, info["selected"], f"C{i}", "-") for i, (band, info) in enumerate(res.items())]

    # Cumulative fraction against distance, one step per antenna
    fig, ax = plt.subplots(figsize=(9, 6), layout="constrained")
    for label, mask, colour, style in curves:
        r = np.sort(radius[mask])
        ax.step(r, np.arange(1, r.size + 1) / r.size, style, where="post", color=colour, label=f"{label} ({r.size})")

    ax.set(xlabel="Distance from the array centre (m)", ylabel="Fraction of the antennas within it", xscale="log",
           ylim=(0, 1.02), title=f"{title}\nAntennas against distance from the array centre")
    ax.legend(loc="upper left").set_zorder(LEGEND_ZORDER)
    fig.savefig(path, dpi=DPI)
    plt.close(fig)


def plot_psf(res, cell_arcsec, title, path, lim=None):
    """
    PSF of each band's sub-array under one weighting, one column per band, all on the same angular range:
    the main lobe and nearby sidelobes on top, with the fitted Gaussian beam's half-maximum ellipse; below,
    cuts through the PSF along the beam's major and minor axes, against the fitted Gaussian.

    res         : per band, "psf" (peak-1 image, x east, y north), "beam" (bmaj_arcsec, bmin_arcsec, pa_deg) and
                  optionally "note", a line added under the band's title (e.g. the noise change with a uv cut)
    cell_arcsec : PSF pixel size (arcsec)
    lim         : half-width of every panel (arcsec), to put several figures on one scale; by default four
                  times the largest major axis
    """
    # One angular range for every panel, and the image's pixel edges
    lim = lim or 4 * max(info["beam"]["bmaj_arcsec"] for info in res.values())
    npix = next(iter(res.values()))["psf"].shape[0]
    c0 = npix // 2
    edges = np.array([-c0 - 0.5, npix - c0 - 0.5]) * cell_arcsec
    offsets = np.linspace(-lim, lim, 401)

    fig, axes = plt.subplots(2, len(res), figsize=(6.5 * len(res), 12), squeeze=False, layout="constrained")
    for col, (band, info) in enumerate(res.items()):
        bmaj, bmin, pa = info["beam"]["bmaj_arcsec"], info["beam"]["bmin_arcsec"], info["beam"]["pa_deg"]

        # The PSF around its peak, east to the left as on the sky, with the fitted beam at half maximum
        ax = axes[0, col]
        im = ax.imshow(info["psf"], origin="lower", extent=[*edges, *edges], cmap="RdBu_r", vmin=-0.3, vmax=1)
        ax.add_patch(Ellipse((0, 0), bmin, bmaj, angle=-pa, fill=False, color="k", lw=1.5))
        square_axes(ax, lim, "RA offset (arcsec)", "Dec offset (arcsec)")
        ax.invert_xaxis()
        ax.set_title("\n".join(filter(None, [f"{band} PSF: {bmaj:.2f}\" x {bmin:.2f}\", PA {pa:.0f}°",
                                              info.get("note")])))

        # Cuts through the centre along the major and minor axes (nearest pixel), against the Gaussian
        ax = axes[1, col]
        for angle, fwhm, label, colour in ((pa, bmaj, "major", "C0"), (pa + 90, bmin, "minor", "C1")):
            east, north = np.sin(np.radians(angle)), np.cos(np.radians(angle))
            ix = np.clip(np.rint(c0 + offsets * east / cell_arcsec).astype(int), 0, npix - 1)
            iy = np.clip(np.rint(c0 + offsets * north / cell_arcsec).astype(int), 0, npix - 1)
            ax.plot(offsets, info["psf"][iy, ix], color=colour, label=f"PSF, {label} axis")
            ax.plot(offsets, np.exp(-4 * np.log(2) * (offsets / fwhm) ** 2), "--", color=colour,
                    label=f"Gaussian, FWHM {fwhm:.2f}\"")

        ax.axhline(0, color="0.5", lw=0.8)
        ax.set(xlim=(-lim, lim), ylim=(-0.3, 1.05), xlabel="Offset along the axis (arcsec)", ylabel="PSF (peak 1)",
               title=f"{band}: cuts through the PSF")
        ax.legend(fontsize=9).set_zorder(LEGEND_ZORDER)

    fig.colorbar(im, ax=axes[0], label="PSF (peak 1)")
    fig.suptitle(title)
    fig.savefig(path, dpi=DPI)
    plt.close(fig)


def plot_validation(uvw, calc, time, dump_times, offsets, title, path):
    """
    MS UVW against the UVW computed by utils, in three rows: the MS and computed uv tracks (m); the
    differences MS - computed against time, and their size against baseline length (a line through zero
    means a small rotation of the frame, a flat band a position offset); and the rotation fitted at each
    dump, as east, north and roll offsets of the MS frame against time.

    uvw, calc  : MS and computed UVW of every row (m), shape (n_row, 3)
    time       : MS TIME of every row (MJD seconds)
    dump_times : TIME of each dump (MJD seconds)
    offsets    : east, north and roll offset fitted at each dump (arcsec), shape (n_dump, 3)
    """
    # Hours since the first dump, and the rows thinned to about MAX_POINTS
    dump_hours = (dump_times - time.min()) / 3600
    keep = thin(len(uvw))
    uvw, calc, hours = uvw[keep], calc[keep], (time[keep] - time.min()) / 3600
    diff = (uvw - calc) * 1e3

    fig, axes = plt.subplot_mosaic([["ms", "calc"], ["time", "length"], ["offsets", "offsets"]],
                                   figsize=(13, 17), height_ratios=[1, 0.8, 0.5], layout="constrained")

    # The two uv tracks, each point with its conjugate, square and on the same range
    lim = 1.05 * np.abs(uvw[:, :2]).max()
    for key, data, label in (("ms", uvw, "MS UVW"), ("calc", calc, "Computed UVW")):
        axes[key].plot(np.r_[data[:, 0], -data[:, 0]], np.r_[data[:, 1], -data[:, 1]], ".", ms=0.3, color="k",
                       rasterized=True)
        square_axes(axes[key], lim, "u (m)", "v (m)")
        axes[key].set_title(label)

    # Each component of the difference against time
    for k, name in enumerate("uvw"):
        axes["time"].plot(hours, diff[:, k], ".", ms=0.5, label=f"Δ{name}", rasterized=True)
    axes["time"].set(xlabel="Time since start (h)", ylabel="MS − computed (mm)", title="Difference against time")
    axes["time"].legend(markerscale=10).set_zorder(LEGEND_ZORDER)

    # Size of the difference against baseline length
    axes["length"].plot(np.linalg.norm(uvw, axis=1), np.linalg.norm(diff, axis=1), ".", ms=0.5, color="k",
                        rasterized=True)
    axes["length"].set(xlabel="|UVW| (m)", ylabel="|MS − computed| (mm)", title="Difference against baseline length")

    # The rotation fitted at each dump: a roll that jumps while east and north stay flat twists only u and v
    for k, name in enumerate(("east", "north", "roll")):
        axes["offsets"].plot(dump_hours, offsets[:, k], "o-", ms=3, label=name)
    axes["offsets"].axhline(0, color="0.5", lw=0.8)
    axes["offsets"].set(xlabel="Time since start (h)", ylabel="Offset of the MS frame (arcsec)",
                        title="Rotation fitted at each dump")
    axes["offsets"].legend().set_zorder(LEGEND_ZORDER)

    fig.suptitle(title)
    fig.savefig(path, dpi=DPI)
    plt.close(fig)
