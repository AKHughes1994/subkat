#!/usr/bin/env python3
"""
Split the MeerKAT array into sub-arrays for up to three bands observed at the same time, from a simulated
uv track. Every antenna goes to exactly one band (one it is allowed in), so the sub-arrays never share
antennas.

Modes:
    resolution         : split so every band's beam has the same size (sqrt of major x minor, within
                         resolution_tolerance), then make each beam as round, and its uv coverage as free
                         of gaps, as possible.
    antenna            : interlaced sub-arrays: every neighbourhood of the array (an antenna and its
                         INTERLACE_NEIGHBOURS nearest) holds each band in proportion to the band's share of the
                         antennas, so every band has the array's layout in metres, thinned. The highest-frequency
                         band takes the outer antenna of each close pair, so it gets the slightly longer baselines.
    manual             : no search: each band's antennas are read from the first file (by name) in antenna_lists/
                         matching *_<band>_antennas.txt (written by hand, or by an earlier run), and only reported
                         and plotted against the full array. Until every band has a list, the run only makes the
                         output folders and the labelled antennas plot to choose them from, then stops.
The beams are predicted from the second moments of each sub-array's uv coverage under Briggs weighting (the
config's robust; all baselines count, not only the longest), which set the main lobe. The gaps are the
fraction of a polar uv grid (rings x position-angle sectors), out to the sub-array's longest baseline, that no
baseline reaches: round moments alone allow big holes, and so high sidelobes.

Usage:
    subkat               first run writes subarray_config.yaml here; edit it and re-run
    subkat config.yaml   run with that config
    subkat data.ms       validation only: check the UVW calculation reproduces a MeerKAT MS's UVW tracks
                         (needs dask-ms: pip install "subkat[ms]")

Outputs, in sub-folders of output_dir (made if missing), all named <source>_J<coordinates>_<mid-time UTC>_<mode>:
    antenna_lists/  _<band>_antennas.txt   comma-separated antenna names for that band (read, not written, in
                                           manual mode)
    logs/           .log                   everything printed during the run (overwritten by a re-run)
                    _summary.yaml          the settings used and the results for every band
    plots/          _antennas.png          manual: every antenna labelled by name, whole array and core
                    _elevation.png         source elevation over the day, with the track
                    _layout.png            each band's antennas over the full array
                    _uv.png                uv coverage of each band, full array and sub-array
                    _radial.png            each band's antennas against distance from the array centre
                    _psf_<weighting>.png   PSF of each sub-array with its fitted Gaussian beam, one per weighting
                                           (uniform, and Briggs with the config's robust, e.g. _psf_briggs_0.png)
                    _ellipse.png           resolution: each band's minimum enclosing ellipse and the uv cut
                    _psf_uvcut_<weighting>.png  resolution: the PSFs with the uv cut
In resolution mode the run also suggests a common upper uv cut that makes every beam close to circular: the
smallest ellipse enclosing each band's sub-array coverage at the bottom of the band is found, and the
smaller of their semi-minor axes is the cut (as in PolKAT's tools/uv_band_cut.py), so every band fills the
circle out to the cut. It prints the data each band loses.
Validation writes <source>_J<coordinates>_<mid-time UTC>_validation.log to ./subarray_output/logs and _uvw.png
to ./subarray_output/plots, and reports PASS or FAIL.
"""

import sys
import argparse
from functools import partial
from itertools import combinations, count
from pathlib import Path

import numpy as np
import yaml
import astropy.units as u
from astropy.time import Time
from astropy.coordinates import SkyCoord, AltAz

from . import plots
from .utils import (C, BANDS, ANTENNAS, Stopwatch, Tee, antenna_names, antenna_xyz, band_freqs, compute_uvw,
                    observatory_location, simulate_track)

# ==========================================================================
# SETTINGS
# ==========================================================================

CONFIG_NAME = "subarray_config.yaml"  # config written and read in the current directory when none is given
N_RINGS = 20                          # rings of the polar grid for the gap measure (out to the full array's reach)
N_SECTORS = 12                        # position-angle sectors (over 180°) of the polar grid for the gap measure
INTERLACE_NEIGHBOURS = 6              # antenna mode: nearest antennas that, with each antenna, form its neighbourhood
SEARCH_SEED = 20270615                # seed of the random starting splits, so a re-run gives the same split
                                      # (the birth of a legend)
PSF_NPIX = 512                        # PSF image size (pixels); also sets the uv cell of the weightings
PSF_OVERSAMPLE = 10                   # PSF pixels across λ / B_max of the finest band
ELLIPSE_SECTORS = 720                 # resolution: directions in which the outermost uv point is kept for
                                      # the enclosing ellipse (only the outer edge of the coverage can touch it)
VALIDATE_MAX_LAMBDA = 1.0             # validation passes if every |MS - computed UVW| is below this many
                                      # wavelengths at the top of the band

# The defaults, written out as the config on the first run (comments included)
DEFAULT_CONFIG = """\
# MeerKAT sub-array configuration. Edit, then run:  subkat subarray_config.yaml

# ---- Source and observation ----
source: GX_339-4              # source name, used in the output file names
ra: "17h02m49.36s"            # J2000 right ascension: "hh mm ss" style string (keep the quotes) or degrees
dec: "-48d47m07.80s"          # J2000 declination: "dd mm ss" style string (keep the quotes) or degrees
start: "2021-12-11 13:35:00"  # start of the track (UTC)
duration_min: 60              # track length (minutes)
dump_s: 8                     # correlator dump (integration) time (s)
min_elevation_deg: 15         # the source must stay above this for the whole track (MeerKAT's limit)

# ---- Bands ----
bands: [L, S0]                # 1 to 3 of: UHF, L, S0, S1, S2, S3, S4
n_chan: 64                    # channels per band used for the uv coverage (more is slower, barely different)

# ---- Sub-array choice ----
mode: resolution              # resolution (matched, round beams), antenna (interlaced arrays) or manual
min_antennas: 25              # each band's sub-array keeps at least this many (the array is split between the bands)
n_starts: 10                  # resolution and antenna: searches to run, from the balanced start and then random
                              # balanced splits; the lowest cost wins (1 = the balanced start only, fastest)
resolution_tolerance: 0.15    # resolution: beam sizes (sqrt of major x minor) match within this fraction
robust: 0.0                   # Briggs robust of the predicted (and matched) beams: -2 ~ uniform, 2 ~ natural
elongation_weight: 2.0        # resolution: weight of beam elongation, major / minor - 1 (0 = ignore it)
gap_weight: 2.0               # resolution: weight of the uv gap fraction (0 = ignore gaps)
balance_weight: 1.0           # resolution and antenna: weight of unequal antenna numbers (0 = ignore)

# ---- Antenna exclusions ----
exclude: []                   # left out of every band, e.g. [m012, m048]
exclude_band:                 # left out of one band only, e.g. S-band arrays typically operate with fewer antennas
  L: []
  S0: []

# ---- Output ----
output_dir: subarray_output   # antenna lists, summary, plots and log go here (relative to this file)
"""

# ==========================================================================
# CONFIG
# ==========================================================================


def write_defaults(path, message):
    """Write the default config to path, then stop and tell the user to edit it."""
    path.write_text(DEFAULT_CONFIG)
    sys.exit(f"{message} {path}\nEdit it, then run:  subkat {path.name}")


def read_config(path):
    """
    Read a YAML config on top of the defaults, so any setting left out keeps its default value.

    Unknown settings (usually typos) stop the run. Empty exclusion lists may be left blank in the file.
    """
    # Settings from the file, checked against the defaults
    defaults = yaml.safe_load(DEFAULT_CONFIG)
    user = yaml.safe_load(path.read_text()) or {}
    unknown = sorted(set(user) - set(defaults))
    if unknown:
        sys.exit(f"{path.name}: unknown setting(s) {unknown}. Delete the file and re-run to see the defaults.")

    # Merge, turning blank exclusion lists into empty ones
    cfg = {**defaults, **user}
    cfg["exclude"] = list(cfg["exclude"] or [])
    cfg["exclude_band"] = {band: list(names or []) for band, names in (cfg["exclude_band"] or {}).items()}
    return cfg


def read_antenna_list(path):
    """Antenna names in a list file, separated by commas, spaces or new lines (as in the antenna_lists outputs)."""
    return Path(path).read_text().replace(",", " ").split()


def manual_lists(cfg, list_dir):
    """
    manual mode: each band's antennas, from the first file (by name) in list_dir matching *_<band>_antennas.txt,
    or None until every band has one. Stops on a list with fewer than 2 antennas, unknown or excluded ones, or
    antennas in another band's list.
    """
    paths = {band: (sorted(list_dir.glob(f"*_{band}_antennas.txt")) or [None])[0] for band in cfg["bands"]}
    missing = [band for band, path in paths.items() if path is None]
    if missing:
        print(f"\nManual set-up: every band ({', '.join(cfg['bands'])}) needs an antenna list in {list_dir}; "
              f"missing: {', '.join(missing)}\nWrite each band's antennas (names split by commas, spaces or new "
              "lines) to a file there named <anything>_<band>_antennas.txt, choosing them from the labelled "
              "antennas plot, then re-run.")
        return None

    # Every list must hold 2 or more known antennas its band may use, none in another band's list
    lists = {band: read_antenna_list(path) for band, path in paths.items()}
    problems = []
    for band, names in lists.items():
        print(f"{band:<4} antennas from {paths[band].name}")
        excluded = set(cfg["exclude"]) | set(cfg["exclude_band"].get(band, []))
        bad = sorted((set(names) - set(ANTENNAS)) | (set(names) & excluded))
        if bad or len(names) < 2:
            problems.append(f"{paths[band].name}: needs 2 or more antennas, none unknown or excluded (bad: {bad})")
    shared = sorted(set().union(*(set(lists[b1]) & set(lists[b2]) for b1, b2 in combinations(lists, 2))))
    if shared:
        problems.append(f"{shared} in more than one band's list (the bands are observed together)")
    if problems:
        sys.exit("Antenna list problems:\n  - " + "\n  - ".join(problems))
    return lists


def get_config(args):
    """
    Return (config, its path), following the first-run workflow:

        a path given      -> use that config
        no config here    -> write the defaults to ./subarray_config.yaml and stop
        a config is here  -> ask whether to overwrite it with the defaults (then stop), otherwise use it
    """
    # A config given on the command line is used as it is
    if args:
        path = Path(args[0]).resolve()
        if not path.exists():
            sys.exit(f"Config not found: {path}")
        return read_config(path), path

    # First run in this directory: write the defaults
    path = Path.cwd() / CONFIG_NAME
    if not path.exists():
        write_defaults(path, "Wrote the default config to")

    # A config is already here: offer to reset it, otherwise run with it
    try:
        answer = input(f"{CONFIG_NAME} found in this directory. Overwrite with defaults? [y/N] ")
    except EOFError:
        answer = ""
    if answer.strip().lower() == "y":
        write_defaults(path, "Reset to the defaults:")
    return read_config(path), path


def check_config(cfg):
    """Stop with a list of every problem found in the config, so they can all be fixed at once."""
    problems = []

    # Bands, mode and numbers
    bands = cfg["bands"] or []
    if not 1 <= len(bands) <= 3:
        problems.append("bands: give 1 to 3 bands")
    problems += [f"bands: unknown band {b} (choose from {', '.join(BANDS)})" for b in bands if b not in BANDS]
    if cfg["mode"] not in METRICS:
        problems.append(f"mode: {cfg['mode']} is not one of {', '.join(METRICS)}")
    problems += [f"{key}: must be 0 or more" for key in ("resolution_tolerance", "elongation_weight", "gap_weight",
                                                         "balance_weight") if cfg[key] < 0]
    if cfg["n_chan"] < 1:
        problems.append("n_chan: must be at least 1")
    if not isinstance(cfg["n_starts"], int) or cfg["n_starts"] < 1:
        problems.append("n_starts: must be a whole number, at least 1")
    if not -2 <= cfg["robust"] <= 2:
        problems.append("robust: must be from -2 (close to uniform) to 2 (close to natural)")

    # Track length and dump time
    if cfg["duration_min"] * 60 < cfg["dump_s"] or cfg["dump_s"] <= 0:
        problems.append("duration_min / dump_s: the track must hold at least one dump")

    # Every excluded antenna must exist
    for label, names in [("exclude", cfg["exclude"])] + [(f"exclude_band {b}", n)
                                                         for b, n in cfg["exclude_band"].items()]:
        unknown = sorted(set(names) - set(ANTENNAS))
        if unknown:
            problems.append(f"{label}: unknown antenna(s) {unknown}")

    # Search modes: each band must reach min_antennas after its exclusions, and together they need min_antennas each
    # (manual mode checks its antenna lists once the output folders are known, in manual_lists)
    if cfg["mode"] != "manual":
        if cfg["min_antennas"] < 2:
            problems.append("min_antennas: must be at least 2 (one baseline)")
        for band in bands:
            left = len(set(ANTENNAS) - set(cfg["exclude"]) - set(cfg["exclude_band"].get(band, [])))
            if left < cfg["min_antennas"]:
                problems.append(f"{band}: only {left} antennas left after exclusions "
                                f"(min_antennas is {cfg['min_antennas']})")
        usable = {name for name in ANTENNAS if name not in cfg["exclude"]
                  and any(name not in cfg["exclude_band"].get(band, []) for band in bands)}
        if len(usable) < len(bands) * cfg["min_antennas"]:
            problems.append(f"min_antennas: {len(bands)} bands x {cfg['min_antennas']} needs more than the "
                            f"{len(usable)} usable antennas (the array is split between the bands)")

    if problems:
        sys.exit("Config problems:\n  - " + "\n  - ".join(problems))

# ==========================================================================
# OBSERVATION
# ==========================================================================


def source_coord(cfg):
    """Phase centre from the config: sexagesimal strings (RA in hours) or numbers in degrees."""
    if isinstance(cfg["ra"], str):
        return SkyCoord(cfg["ra"], cfg["dec"], unit=(u.hourangle, u.deg))
    return SkyCoord(cfg["ra"], cfg["dec"], unit=u.deg)


def file_stem(name, coord, mid, tag):
    """Name shared by every output: <name>_J<hhmmss.s><+ddmmss>_<mid-time UTC>_<tag>, from a SkyCoord and a Time."""
    ra = coord.ra.to_string(unit=u.hour, sep="", precision=1, pad=True)
    dec = coord.dec.to_string(sep="", precision=0, alwayssign=True, pad=True)
    return f"{str(name).replace(' ', '_')}_J{ra}{dec}_{mid.strftime('%Y%m%dT%H%M')}UTC_{tag}"


def output_dirs(out):
    """The plots, logs and antenna_lists folders inside the output folder out, made if they don't exist."""
    dirs = {name: out / name for name in ("plots", "logs", "antenna_lists")}
    for path in dirs.values():
        path.mkdir(parents=True, exist_ok=True)
    return dirs


def start_log(path):
    """Copy everything printed from now on (output and errors) to the log file at path, overwriting it."""
    log = open(path, "w")
    sys.stdout, sys.stderr = Tee(sys.__stdout__, log), Tee(sys.__stderr__, log)


def elevations(src, t):
    """Source elevation (deg) over 24 h from the start in 5-minute steps, and at each dump of the track."""
    day_t = t[0] + np.arange(0, 24 * 60, 5) * u.min
    day_el = src.transform_to(AltAz(obstime=day_t, location=observatory_location())).alt.deg
    el = src.transform_to(AltAz(obstime=t, location=observatory_location())).alt.deg
    return day_t, day_el, el


def up_windows(day_t, day_el, limit):
    """Text listing when the source is above the elevation limit in the 24 h from the start."""
    # Start and end index of every stretch above the limit
    up = np.r_[False, day_el >= limit, False]
    edges = np.flatnonzero(np.diff(up.astype(int))).reshape(-1, 2)
    return ", ".join(f"{day_t[a].iso[:16]} to {day_t[b - 1].iso[:16]}" for a, b in edges) or "never"

# ==========================================================================
# BASELINE TABLES
# ==========================================================================


def baseline_tables(track, n_ant):
    """
    Per-baseline summaries of the track, so sub-arrays can be scored without going through every row again.

    Returns
        ant1, ant2 : antenna indices of each baseline
        row_bl     : baseline index of each row
        reach      : longest projected length of each baseline over the track (m)
        r_m        : projected length sqrt(u² + v²) of each row (m)
    """
    # Number each antenna pair and find which pair each row belongs to
    ids, row_bl = np.unique(track.ANTENNA1.values * n_ant + track.ANTENNA2.values, return_inverse=True)
    ant1, ant2 = np.divmod(ids, n_ant)

    # Projected length of each row, and the longest of each baseline
    r_m = np.hypot(track.UVW.values[:, 0], track.UVW.values[:, 1])
    reach = np.zeros(ids.size)
    np.maximum.at(reach, row_bl, r_m)
    return ant1, ant2, row_bl, reach, r_m


def baseline_mask(ants, ant1, ant2):
    """Baselines between two of the antennas switched on in ants (boolean per antenna), as a boolean per baseline."""
    return ants[ant1] & ants[ant2]


def coverage_tables(uv_m, row_bl, n_bl, freqs, du, reach, r_outer):
    """
    How many uv samples each baseline puts in each uv cell in one band, so the samples per cell of any
    sub-array, and so its beam under any weighting, are one weighted count over its baselines. Returns a dict of:

        bl, cell, n : every (baseline, cell) pair holding samples, and how many, over the channels in freqs. Every
                      sample is folded onto the v >= 0 half of the uv plane, as its conjugate has the same count
        n_cell      : number of cells (size du, wavelengths) on that half plane
        cell_uv     : u², uv and v² (wavelengths²) of every cell, shape (3, n_cell)
        polar       : polar cells each baseline reaches (N_RINGS rings out to r_outer wavelengths x N_SECTORS
                      position-angle sectors over 180°), shape (n_bl, packed)
        reach       : each baseline's longest reach (reach, m) at the top of the band (wavelengths)
        r_outer     : the outer edge of the polar grid (wavelengths)
    """
    # Half-plane grid of cells within reach of the longest baseline, numbered (iu + h) * (h + 1) + iv
    h = int(np.ceil(np.abs(uv_m).max() * freqs.max() / C / du)) + 1
    n_cell = (2 * h + 1) * (h + 1)
    counts = np.zeros(n_bl * n_cell, np.int32)
    polar = np.zeros((n_bl, N_RINGS * N_SECTORS), bool)

    # Every row folded onto v >= 0, its length, and its position-angle sector (the same at every channel)
    uv_half = uv_m * np.where(uv_m[:, 1] < 0, -1, 1)[:, None]
    r_m = np.hypot(uv_m[:, 0], uv_m[:, 1])
    sector = (np.mod(np.arctan2(uv_m[:, 1], uv_m[:, 0]), np.pi) / np.pi * N_SECTORS).astype(int) % N_SECTORS

    # Count each baseline's samples per cell at every channel, and mark the polar cells it reaches
    for f in freqs:
        iu = np.rint(uv_half[:, 0] * f / C / du).astype(int)
        iv = np.rint(uv_half[:, 1] * f / C / du).astype(int)
        counts += np.bincount(row_bl * n_cell + (iu + h) * (h + 1) + iv, minlength=n_bl * n_cell).astype(np.int32)
        ring = np.minimum((r_m * f / C / r_outer * N_RINGS).astype(int), N_RINGS - 1)
        polar[row_bl, ring * N_SECTORS + sector] = True

    # The (baseline, cell) pairs holding samples, and u and v (wavelengths) of every cell
    pairs = np.flatnonzero(counts)
    bl, cell = np.divmod(pairs, n_cell)
    iu_cell, iv_cell = np.divmod(np.arange(n_cell), h + 1)
    u_cell, v_cell = (iu_cell - h) * du, iv_cell * du
    return {"bl": bl, "cell": cell, "n": counts[pairs].astype(float), "n_cell": n_cell,
            "cell_uv": np.array([u_cell ** 2, u_cell * v_cell, v_cell ** 2]),
            "polar": np.packbits(polar, axis=1), "reach": reach * freqs.max() / C, "r_outer": r_outer}

# ==========================================================================
# SCORING
# ==========================================================================

# What the split minimises in each mode (printed at the start of the run)
METRICS = {
    "antenna": "[how far the highest band falls short of sitting outward of the others (radius ranks), "
                       "neighbourhood mix error (RMS) + balance_weight x antenna imbalance], compared in order",
    "resolution": "[beam size mismatch beyond resolution_tolerance, sum over bands of elongation_weight x "
                          "(major / minor - 1) + gap_weight x uv gap fraction, + balance_weight x antenna imbalance], "
                          "compared in order",
    "manual": "nothing: each band's antennas are read from its list in antenna_lists",
}


def imbalance(assign, n_bands):
    """
    How far a split is from equal antenna numbers in every band: sum over bands of |antennas - mean|,
    divided by the antennas used (0 = equal; 37 / 27 of 64 gives 10 / 64 = 0.16).
    """
    counts = np.bincount(assign[assign >= 0], minlength=n_bands)
    return np.abs(counts - counts.mean()).sum() / counts.sum()


def show_cost(cost):
    """A cost as text: one number, or the parts of a cost that are compared in order."""
    return "[" + ", ".join(f"{c:.4f}" for c in np.atleast_1d(cost)) + "]"


def union(rows, on, n):
    """Cells reached by any baseline switched on: the bitwise OR of their packed rows, as n booleans."""
    return np.unpackbits(np.bitwise_or.reduce(rows[on]), count=n).astype(bool)


def sub_counts(on, cover):
    """Samples per uv cell of the baselines switched on (boolean per baseline), from the band's coverage tables."""
    picked = on[cover["bl"]]
    return np.bincount(cover["cell"][picked], weights=cover["n"][picked], minlength=cover["n_cell"])


def cells_beam(n, cell_uv, robust=None):
    """
    Beam predicted from the samples per uv cell (n; cell_uv holds u², uv, v² of every cell in wavelengths²) under
    uniform (robust None) or Briggs weighting (see cell_weights): major and minor FWHM (arcsec) and position angle
    of the major axis (deg, east of north).

    Near its peak the PSF is 1 - 2π² lᵀ S l, with S the weighted mean of [[u², uv], [uv, v²]] over the cells, the
    same curvature as the Gaussian exp(-2π² lᵀ S l). Along each eigenvector of S (eigenvalue s) that
    Gaussian has FWHM sqrt(2 ln 2) / (π sqrt(s)), so the smallest eigenvalue gives the major axis.
    """
    weights = cell_weights(n, robust)
    su2, suv, sv2 = cell_uv @ weights / weights.sum()
    values, vectors = np.linalg.eigh([[su2, suv], [suv, sv2]])
    bmaj, bmin = np.degrees(np.sqrt(2 * np.log(2)) / (np.pi * np.sqrt(values.clip(1e-12)))) * 3600
    east, north = vectors[:, 0]
    return bmaj, bmin, np.degrees(np.arctan2(east, north)) % 180


def sub_coverage(on, cover, robust):
    """
    Predicted beam (Briggs robust) and gap fraction of the baselines switched on, as (bmaj, bmin, pa, gaps): the
    gaps are the fraction of polar cells, out to the ring of their longest baseline, that none of them reaches.
    """
    bmaj, bmin, pa = cells_beam(sub_counts(on, cover), cover["cell_uv"], robust)
    rings = int(np.clip(np.ceil(cover["reach"][on].max() / cover["r_outer"] * N_RINGS), 1, N_RINGS))
    gaps = 1 - union(cover["polar"], on, N_RINGS * N_SECTORS)[:rings * N_SECTORS].mean()
    return bmaj, bmin, pa, gaps


def split_coverage(assign, ant1, ant2, covers, robust):
    """Predicted (bmaj, bmin, pa, gaps) of every band's sub-array in a split."""
    return [sub_coverage(baseline_mask(assign == b, ant1, ant2), cover, robust) for b, cover in enumerate(covers)]


def enclosing_ellipse(uv, tol=1e-5):
    """
    Smallest ellipse, centred on the origin, enclosing the uv points (wavelengths) and their conjugates.
    Returns the semi-major and semi-minor axes (wavelengths) and the angle of the major axis from the u axis
    (deg, towards v). The points plus conjugates are symmetric, so the smallest ellipse is centred on 0.

    Only the outermost point in each of ELLIPSE_SECTORS directions is kept (only the outer edge can touch the
    ellipse), then Khachiyan's algorithm finds the minimum-area ellipse: it weights the points until every
    point lies inside x^T M^-1 x <= 2, with M the weighted sum of x x^T (Khachiyan 1996). Todd & Yildirim's
    (2007) away steps, which also take weight off points inside the ellipse, make it converge much faster.
    tol is the relative distance from the edge allowed at the end; the axes are then good to about tol / 2.
    """
    # The outermost point in each direction, with the conjugates
    pts = np.r_[uv, -uv]
    sector = ((np.arctan2(pts[:, 1], pts[:, 0]) + np.pi) / (2 * np.pi) * ELLIPSE_SECTORS).astype(int) % ELLIPSE_SECTORS
    order = np.lexsort((-np.hypot(pts[:, 0], pts[:, 1]), sector))
    pts = pts[order[np.r_[True, np.diff(sector[order]) != 0]]]

    # Khachiyan's algorithm with Todd & Yildirim's away steps. g = x^T M^-1 x is 2 on the edge of the current
    # ellipse: each round moves weight onto the point furthest outside it, or off the supporting point (weight
    # > 0) furthest inside it, whichever is further from the edge, until every point is within tol of the edge
    w = np.full(len(pts), 1 / len(pts))
    for _ in range(100_000):
        m_inv = np.linalg.inv((pts.T * w) @ pts)
        g = np.einsum("ij,jk,ik->i", pts, m_inv, pts)
        j, i = g.argmax(), np.where(w > 1e-12, g, np.inf).argmin()
        if max(g[j] / 2 - 1, 1 - g[i] / 2) < tol:
            break

        # The best step towards j, or away from i (at most removing i's weight altogether)
        k = j if g[j] / 2 - 1 >= 1 - g[i] / 2 else i
        step = (g[k] - 2) / (2 * (g[k] - 1)) if g[k] > 1 else -np.inf
        if k == i:
            step = max(step, -w[i] / (1 - w[i]))
        w *= 1 - step
        w[k] = max(w[k] + step, 0.0)
    else:
        print("  Warning: the enclosing ellipse did not converge in 100000 steps; its axes may be slightly large")

    # Axes of the ellipse x^T A x <= 1, scaled so the outermost point sits on it
    values, vectors = np.linalg.eigh(m_inv / g.max())
    return 1 / np.sqrt(values[0]), 1 / np.sqrt(values[1]), np.degrees(np.arctan2(vectors[1, 0], vectors[0, 0])) % 180


def cut_beam(on, cover, r_cut, robust):
    """Predicted beam (bmaj, bmin, pa; Briggs robust) of the baselines switched on, with an upper uv cut (λ)."""
    inside = cover["cell_uv"][0] + cover["cell_uv"][2] <= r_cut ** 2
    return cells_beam(sub_counts(on, cover) * inside, cover["cell_uv"], robust)


def lost_fraction(r_sorted, freqs, cut):
    """
    Fraction of visibilities (rows x channels) beyond an upper uv cut (wavelengths); r_sorted holds the
    sorted row lengths (m).
    """
    return 1 - np.searchsorted(r_sorted, cut * C / freqs, side="right").mean() / r_sorted.size


def band_stats(on, reach, cover, lam, robust):
    """
    Summary of the baselines switched on (boolean per baseline): longest projected baseline (m, and in
    wavelengths at the band-centre wavelength lam, m), the beam predicted from the uv moments (Briggs robust) with
    its axis ratio (major / minor, 1 is round) and the uv gap fraction (0 = no gaps).
    """
    longest = reach[on].max()
    bmaj, bmin, pa, gaps = sub_coverage(on, cover, robust)
    return {"max_baseline_m": round(float(longest), 1),
            "max_baseline_lambda": round(float(longest / lam)),
            "beam_bmaj_arcsec": round(float(bmaj), 2),
            "beam_bmin_arcsec": round(float(bmin), 2),
            "beam_pa_deg": round(float(pa), 1),
            "axis_ratio": round(float(bmaj / bmin), 3),
            "uv_gaps": round(float(gaps), 3)}


# Each search mode's terms function returns the terms of a split: (name, value) of the term compared first on its
# own, then (name, weight, value) of each weighted term.


def neighbourhoods(names, used):
    """
    Each used antenna's neighbourhood, as indices into names, shape (n_used, INTERLACE_NEIGHBOURS + 1): the
    antenna itself and its INTERLACE_NEIGHBOURS nearest used antennas on the ground (East, North).
    """
    en = np.array([ANTENNAS[name][:2] for name in names])
    idx = np.flatnonzero(used)
    dist = np.linalg.norm(en[idx, None] - en[None, idx], axis=-1)
    return idx[np.argsort(dist, axis=1)[:, :INTERLACE_NEIGHBOURS + 1]]


def density_terms(assign, neighbours, rank, top, n_bands, balance_weight):
    """
    antenna mode terms, for interlaced sub-arrays with the same layout in metres:

    first   how far the highest-frequency band (index top) falls short of sitting outward of the others: perfect
            alternation from the centre outwards puts it n_bands / 2 radius ranks (rank: 0 = nearest the centre)
            further out on average, so it takes the outer antenna of each close pair
    mix     RMS over neighbourhoods (from neighbourhoods) and bands of the band's fraction of the neighbourhood
            minus its share of all the antennas: 0 when every patch of the array is split like the whole array
    balance the antenna imbalance
    """
    used = assign >= 0
    counts = np.bincount(assign[used], minlength=n_bands)
    frac = (assign[neighbours][..., None] == np.arange(n_bands)).mean(1)
    mix = np.sqrt(((frac - counts / counts.sum()) ** 2).mean())

    # Mean radius rank of the highest band minus that of the others (nothing to compare with only one band)
    others = used & (assign != top)
    outward = rank[assign == top].mean() - rank[others].mean() if others.any() else n_bands / 2
    return ("highest band outward shortfall", max(0.0, n_bands / 2 - outward)), [
        ("neighbourhood mix error (RMS)", 1.0, mix),
        ("antenna imbalance", balance_weight, imbalance(assign, n_bands))]


def resolution_terms(assign, ant1, ant2, covers, robust, tol, elongation_weight, gap_weight, balance_weight):
    """
    resolution terms: first how far the bands' beam sizes (sqrt of major x minor, Briggs robust) are from
    matching beyond tol, then the beams' elongation, the uv gap fraction (both summed over the bands) and the
    antenna imbalance.
    """
    coverage = split_coverage(assign, ant1, ant2, covers, robust)
    sizes = [np.sqrt(bmaj * bmin) for bmaj, bmin, _, _ in coverage]
    return ("beam size mismatch beyond tolerance", max(0.0, max(sizes) / min(sizes) - 1 - tol)), [
        ("elongation (major / minor - 1)", elongation_weight, sum(bmaj / bmin - 1 for bmaj, bmin, _, _ in coverage)),
        ("uv gap fraction", gap_weight, sum(gaps for *_, gaps in coverage)),
        ("antenna imbalance", balance_weight, imbalance(assign, len(covers)))]


def total_cost(assign, terms):
    """
    Cost of a split from a mode's terms function, [metric 1, metric 2]: the term compared first, then the weighted
    sum of the others (0 is perfect for both).
    """
    (_, first), parts = terms(assign)
    return first, sum(weight * value for _, weight, value in parts)

# ==========================================================================
# SPLITTING THE ARRAY
# ==========================================================================
# The bands are observed at the same time, so every antenna goes to exactly one band it is allowed in.
# A split is one band index per antenna (-1 for an antenna no band may use).


def initial_split(allowed, names, rng=None):
    """
    Balanced starting split. Antennas allowed in only one band go there first; the rest, from the array
    centre outwards (or in a random order, given a numpy Generator rng), each go to the band with the fewest
    antennas so far, so every band gets a similar spread of short and long baselines. allowed has shape
    (n_band, n_ant).
    """
    assign = np.full(len(names), -1)
    counts = np.zeros(len(allowed), int)

    # Antennas with one choice first, then the rest from the centre outwards (or at random)
    radius = np.hypot(*np.array([ANTENNAS[name][:2] for name in names]).T)
    if rng is not None:
        radius = rng.permutation(radius)
    order = sorted(range(len(names)), key=lambda k: (allowed[:, k].sum() > 1, radius[k]))

    for k in order:
        options = np.flatnonzero(allowed[:, k])
        if options.size:
            assign[k] = options[np.argmin(counts[options])]
            counts[assign[k]] += 1

    return assign


def improve_split(assign, allowed, cost, min_ant, names, bands, verbose=True):
    """
    Local search on the split. Each round tries every move of one antenna to another band it is allowed
    in, and every swap of two antennas between bands, then applies the change that lowers the cost most.
    Stops when no change helps. No band drops below min_ant antennas. Returns the split and the number of
    rounds; verbose prints the cost after every round.
    """
    assign = assign.copy()
    current = cost(assign)
    used = np.flatnonzero(assign >= 0)
    if verbose:
        print(f"  start      cost {show_cost(current)}")

    for n in count(1):
        counts = np.bincount(assign[used], minlength=len(allowed))
        changes = []

        # Moves: one antenna to another band, if its own band keeps min_ant antennas
        for k in used:
            changes += [{k: b} for b in np.flatnonzero(allowed[:, k])
                        if b != assign[k] and counts[assign[k]] > min_ant]

        # Swaps: two antennas in different bands trade places, if each may join the other's band
        for k1, k2 in combinations(used, 2):
            b1, b2 = assign[k1], assign[k2]
            if b1 != b2 and allowed[b2, k1] and allowed[b1, k2]:
                changes.append({k1: b2, k2: b1})

        # Keep the change that lowers the cost most; stop when none does
        best = None
        for change in changes:
            trial = assign.copy()
            trial[list(change)] = list(change.values())
            trial_cost = cost(trial)
            if trial_cost < current:
                current, best, best_change = trial_cost, trial, change
        if best is None:
            return assign, n - 1

        # Report the round's change and the new cost
        if verbose:
            moved = ", ".join(f"{names[k]} {bands[assign[k]]}->{bands[b]}" for k, b in best_change.items())
            print(f"  round {n:<4} cost {show_cost(current)}  ({moved})")
        assign = best

# ==========================================================================
# PSF
# ==========================================================================


def grid_samples(uv_m, freqs, cell, uv_max=np.inf):
    """
    Number of uv samples (with their conjugates) in each uv cell of the PSF grid, shape (PSF_NPIX, PSF_NPIX),
    rows v and columns u: what the weightings, PSFs (psf_image) and noise (weighted_noise) work from.

    uv_m   : u, v of every row (m), shape (n_row, 2); each row is sampled at every channel in freqs (Hz)
    cell   : PSF pixel size (rad)
    uv_max : upper uv cut (wavelengths); samples beyond it are left out
    """
    # uv cell size (wavelengths) matching the image size and pixel scale
    du = 1 / (PSF_NPIX * cell)
    counts = np.zeros(PSF_NPIX * PSF_NPIX)
    r_m = np.hypot(uv_m[:, 0], uv_m[:, 1])

    for f in freqs:

        # Each sample and its conjugate in uv cells at this channel (rows are v, columns are u)
        iu = np.rint(np.r_[uv_m[:, 0], -uv_m[:, 0]] * f / C / du).astype(int) + PSF_NPIX // 2
        iv = np.rint(np.r_[uv_m[:, 1], -uv_m[:, 1]] * f / C / du).astype(int) + PSF_NPIX // 2
        ok = (iu >= 0) & (iu < PSF_NPIX) & (iv >= 0) & (iv < PSF_NPIX) & (np.tile(r_m, 2) * f / C <= uv_max)
        counts += np.bincount(iv[ok] * PSF_NPIX + iu[ok], minlength=PSF_NPIX * PSF_NPIX)

    return counts.reshape(PSF_NPIX, PSF_NPIX)


def cell_weights(counts, robust=None):
    """
    Total weight of each uv cell from its number of samples n (counts, 0 for empty cells). Uniform weighting
    (robust None) gives each sample 1 / n, so every filled cell 1; Briggs weighting gives each sample
    1 / (1 + n f²) with f² = (5 x 10^-robust)² N / Σn², N the number of samples, as in CASA and WSClean.
    """
    if robust is None:
        return (counts > 0).astype(float)
    return counts / (1 + counts * (5 * 10 ** -robust) ** 2 * counts.sum() / (counts ** 2).sum())


def weightings(robust):
    """The weightings the PSFs are made with, as name: robust value (None for uniform)."""
    return {"uniform": None, f"briggs_{robust:g}": robust}


def psf_image(counts, robust=None):
    """PSF (peak 1, x east and y north) of the samples per uv cell under a weighting (see cell_weights)."""
    psf = np.fft.fftshift(np.fft.ifft2(np.fft.ifftshift(cell_weights(counts, robust)))).real
    return psf / psf.max()


def weighted_noise(counts, robust=None):
    """
    Image noise under a weighting (see cell_weights), in units of one sample's noise, from the samples per uv
    cell: with W the weight of a cell of n samples, each sample gets W / n, so sqrt(Σ w²) / Σ w is
    sqrt(Σ W² / n) / Σ W over the filled cells.
    """
    filled = counts > 0
    weights = cell_weights(counts, robust)[filled]
    return np.sqrt((weights ** 2 / counts[filled]).sum()) / weights.sum()


def fit_beam(psf, cell, guess_arcsec):
    """
    Fit a centred 2D Gaussian (peak 1) to the main lobe of the PSF: the pixels above half the peak within
    twice the expected beam width (guess_arcsec) of the centre. Done as a linear fit of
    -ln(PSF) = a x² + b xy + c y², whose ellipse gives the beam.

    Returns the FWHM of the major and minor axes (arcsec) and the position angle of the major axis
    (deg, east of north).
    """
    # Pixel offsets (arcsec) around the centre, and the main-lobe pixels among them
    cell_arcsec = np.degrees(cell) * 3600
    h = int(np.ceil(2 * guess_arcsec / cell_arcsec))
    c0 = psf.shape[0] // 2
    y, x = np.mgrid[-h:h + 1, -h:h + 1] * cell_arcsec
    cut = psf[c0 - h:c0 + h + 1, c0 - h:c0 + h + 1]
    lobe = cut > 0.5

    # Fit the quadratic form, then its axes: the Gaussian falls to half at r = sqrt(ln 2 / eigenvalue)
    a, b, c = np.linalg.lstsq(np.c_[x[lobe] ** 2, x[lobe] * y[lobe], y[lobe] ** 2], -np.log(cut[lobe]), rcond=None)[0]
    values, vectors = np.linalg.eigh([[a, b / 2], [b / 2, c]])
    bmaj, bmin = 2 * np.sqrt(np.log(2) / values)
    east, north = vectors[:, 0]
    return {"bmaj_arcsec": round(float(bmaj), 3), "bmin_arcsec": round(float(bmin), 3),
            "pa_deg": round(float(np.degrees(np.arctan2(east, north)) % 180), 1)}

# ==========================================================================
# MS VALIDATION
# ==========================================================================


def load_ms(ms):
    """
    Read what the validation needs from a MeerKAT measurement set (first field, first spectral window):
    the cross-correlation rows (TIME, ANTENNA1, ANTENNA2, UVW), channel frequencies (Hz), phase centre
    (J2000, rad), field name, and antenna names and positions. dask-ms is only needed here.
    """
    from daskms import xds_from_ms, xds_from_table

    # Cross-correlation rows of the first field
    ds = xds_from_ms(str(ms), columns=["TIME", "ANTENNA1", "ANTENNA2", "UVW"], group_cols=[],
                     taql_where="FIELD_ID==0 && ANTENNA1!=ANTENNA2")[0].compute()

    # Frequencies, phase centre and antennas from the sub-tables
    freq = xds_from_table(f"{ms}::SPECTRAL_WINDOW")[0].CHAN_FREQ.values[0]
    field = xds_from_table(f"{ms}::FIELD")[0].compute()
    ant = xds_from_table(f"{ms}::ANTENNA")[0].compute()
    return (ds, freq, field.PHASE_DIR.values[0, 0], str(field.NAME.values[0]), list(ant.NAME.values),
            ant.POSITION.values)


def fit_rotation(uvw, diff):
    """
    Fit diff = φ × uvw for a small rotation φ (rad) about the u, v, w axes, the signature of a pointing or
    timing offset. Returns φ and the RMS difference (m) left once it is removed.
    """
    # Δ = φ × B is linear in φ: one column per rotation axis
    a = np.stack([np.cross(e, uvw) for e in np.eye(3)], axis=-1).reshape(-1, 3)
    phi = np.linalg.lstsq(a, diff.ravel(), rcond=None)[0]
    return phi, np.sqrt(((diff - np.cross(phi, uvw)) ** 2).mean())


def validate(ms):
    """
    Check the UVW calculation in utils (antenna table + compute_uvw) reproduces the UVW tracks of a real
    MeerKAT MS. Prints the differences, saves a log and a plot to ./subarray_output, and passes if every
    |MS - computed| is below VALIDATE_MAX_LAMBDA wavelengths at the top of the band.
    """
    clock = Stopwatch()
    ds, freq, (ra, dec), source, names, positions = load_ms(ms)

    # Output names from the MS's own source, direction and mid-time, and a log of everything printed
    t = Time(np.unique(ds.TIME.values) / 86400, format="mjd", scale="utc")
    src = SkyCoord(ra, dec, unit="rad")
    stem = file_stem(source, src, t[0] + (t[-1] - t[0]) / 2, "validation")
    out = Path.cwd() / yaml.safe_load(DEFAULT_CONFIG)["output_dir"]
    dirs = output_dirs(out)
    start_log(dirs["logs"] / f"{stem}.log")

    print(f"MS:         {ms}")
    print(f"Source:     {source} at {src.to_string('hmsdms', precision=2)} (J2000)")
    print(f"Time:       {t[0].iso[:19]} to {t[-1].iso[:19]} UTC, {t.size} dumps")
    print(f"Data:       {len(names)} antennas, {ds.sizes['row']} rows, "
          f"{freq.min() / 1e6:.1f}-{freq.max() / 1e6:.1f} MHz")
    print(f"Threshold:  PASS if every |MS - computed UVW| < {VALIDATE_MAX_LAMBDA} λ at {freq.max() / 1e6:.0f} MHz "
          f"({VALIDATE_MAX_LAMBDA * C / freq.max() * 1e3:.0f} mm)")
    clock.lap("read MS")

    # The antenna table in utils against the MS's own antenna positions
    xyz = antenna_xyz(names)
    print(f"Antennas:   utils table vs MS ANTENNA table, max offset {np.abs(xyz - positions).max() * 1e3:.1f} mm")

    # UVW computed for every MS row, and its difference from the MS
    uvw = ds.UVW.values
    calc = compute_uvw(ds.TIME.values, ds.ANTENNA1.values, ds.ANTENNA2.values, xyz, ra, dec)
    diff = uvw - calc
    worst = np.linalg.norm(diff, axis=1).max()
    worst_lam = worst * freq.max() / C
    clock.lap("compute UVW")

    # How big the differences are, and how much of them is one small rotation of the frame
    phi, left = fit_rotation(calc, diff)
    pu, pv, pw = np.degrees(phi) * 3600
    print(f"RMS Δu, Δv, Δw:  {np.round(np.sqrt((diff ** 2).mean(0)) * 1e3, 2)} mm")
    print(f"Max |ΔUVW|:      {worst * 1e3:.1f} mm = {worst_lam:.3f} λ at {freq.max() / 1e6:.0f} MHz")
    print(f"Best-fit offset: {-pv:+.2f}\" east, {pu:+.2f}\" north, {-pw:+.2f}\" roll "
          f"(RMS left after removing it: {left * 1e3:.2f} mm)")

    # The same offset fitted at each dump separately, to see how it changes with time
    times, ti = np.unique(ds.TIME.values, return_inverse=True)
    phis = np.array([fit_rotation(calc[ti == i], diff[ti == i])[0] for i in range(times.size)])
    offsets = np.degrees(np.c_[-phis[:, 1], phis[:, 0], -phis[:, 2]]) * 3600  # east, north, roll (arcsec)
    for name, column in zip(("east", "north", "roll"), offsets.T):
        print(f"Per dump {name:<6}  {column.min():+.2f}\" to {column.max():+.2f}\" (std {column.std():.2f}\")")
    clock.lap("fit offsets")

    # Pass or fail
    passed = worst_lam < VALIDATE_MAX_LAMBDA
    print(f"\n{'PASS' if passed else 'FAIL'}: max |ΔUVW| {worst_lam:.3f} λ "
          f"{'<' if passed else '>='} {VALIDATE_MAX_LAMBDA} λ at the top of the band")

    plots.plot_validation(uvw, calc, ds.TIME.values, times, offsets, stem, dirs["plots"] / f"{stem}_uvw.png")
    clock.lap("plot")
    clock.total()
    print(f"Outputs in {out}")

# ==========================================================================
# RUN STAGES
# ==========================================================================
# Each band's results build up in res[band] (info below), stage by stage:
#   band_setup     freqs (Hz), lam and lam_bottom (band-centre and bottom-of-band wavelength, m),
#                  allowed (antennas the band may use), on_allowed and rows_allowed (their baselines and track
#                  rows), reach_full (their longest baseline, m), cover (uv coverage tables, see coverage_tables)
#   band_results   selected (the band's sub-array), on_selected, rows_selected, stats_allowed, stats_selected
#   suggest_uv_cut ellipse (semi-major, semi-minor in wavelengths, angle in deg) and cut (its summary entry)
#   make_psfs      psf and beam (fitted Gaussian), and psf_cut and beam_cut with a uv cut, each a dict by weighting
# The stages print only their progress; print_report prints every result, grouped, at the end.


def check_elevation(cfg, src, t, stem, plot_dir):
    """Plot the source elevation, and stop if the source dips below min_elevation_deg during the track."""
    limit = cfg["min_elevation_deg"]
    day_t, day_el, el = elevations(src, t)
    plots.plot_elevation(day_t, day_el, t, el, limit, stem, plot_dir / f"{stem}_elevation.png")
    print(f"Elevation:  {el.min():.1f} to {el.max():.1f} deg over the track (limit {limit} deg)")
    if el.min() < limit:
        sys.exit(f"Source goes below {limit} deg during the track. Above {limit} deg in the 24 h from the start: "
                 f"{up_windows(day_t, day_el, limit)} UTC")


def band_setup(cfg, names, uvw, ant1, ant2, row_bl, reach):
    """
    Everything per band that does not depend on the split (see the list above), and the PSF pixel (rad): one
    scale for every band, set by the finest full-array resolution, whose uv cell (the weighting cell) is used for
    the predicted beams and the PSF images alike.
    """
    res = {}
    for band in cfg["bands"]:
        freqs = band_freqs(band, cfg["n_chan"])
        allowed = np.array([name not in cfg["exclude_band"].get(band, []) for name in names])
        on = baseline_mask(allowed, ant1, ant2)
        res[band] = {"freqs": freqs, "lam": C / np.mean(BANDS[band]), "lam_bottom": C / freqs.min(),
                     "allowed": allowed, "on_allowed": on, "rows_allowed": on[row_bl], "reach_full": reach[on].max()}
    cell = min(C / info["freqs"].max() / info["reach_full"] for info in res.values()) / PSF_OVERSAMPLE

    # Each band's per-baseline uv coverage: samples per uv cell, and polar cells out to its full-array reach
    for info in res.values():
        info["cover"] = coverage_tables(uvw[:, :2], row_bl, len(ant1), info["freqs"], 1 / (PSF_NPIX * cell), reach,
                                        info["reach_full"] * info["freqs"].max() / C)
    return res, cell


def choose_split(cfg, res, names, ant1, ant2, lists=None):
    """
    The band index of every antenna (-1 for none), and how it was chosen for the report (None in manual mode,
    which takes each band's antenna list from lists, from manual_lists). Otherwise a balanced start is improved
    by a local search on the mode's cost, printing each round.
    """
    bands = list(res)
    if cfg["mode"] == "manual":
        return np.array([next((b for b, band in enumerate(bands) if name in lists[band]), -1) for name in names]), None

    # The cost the split minimises in this mode
    allowed = np.array([res[band]["allowed"] for band in bands])
    note = ""
    if cfg["mode"] == "antenna":
        top = max(range(len(bands)), key=lambda b: np.mean(BANDS[bands[b]]))
        radius = np.hypot(*np.array([ANTENNAS[name][:2] for name in names]).T)
        note = f"{bands[top]} (highest frequency) takes the outer antenna of each close pair"
        terms = partial(density_terms, neighbours=neighbourhoods(names, allowed.any(0)),
                        rank=np.argsort(np.argsort(radius)), top=top, n_bands=len(bands),
                        balance_weight=cfg["balance_weight"])
    else:
        terms = partial(resolution_terms, ant1=ant1, ant2=ant2, covers=[res[band]["cover"] for band in bands],
                        robust=cfg["robust"], tol=cfg["resolution_tolerance"],
                        elongation_weight=cfg["elongation_weight"], gap_weight=cfg["gap_weight"],
                        balance_weight=cfg["balance_weight"])
    cost = partial(total_cost, terms=terms)

    # A local search from the balanced start, printing each round
    start = initial_split(allowed, names)
    print(f"\nSplit search ({cfg['mode']} mode): cost = [metric 1, metric 2]; metric 1 = {terms(start)[0][0]} "
          "(compared first), metric 2 = weighted sum of the other cost terms (only breaks ties)")
    if cfg["n_starts"] > 1:
        print("  Start 1 (balanced, every round shown)")
    results = [improve_split(start, allowed, cost, cfg["min_antennas"], names, bands)[0]]

    # Then from random balanced starts (seeded, so a re-run repeats them), one line each
    rng = np.random.default_rng(SEARCH_SEED)
    for i in range(2, cfg["n_starts"] + 1):
        random_start = initial_split(allowed, names, rng)
        found, rounds = improve_split(random_start, allowed, cost, cfg["min_antennas"], names, bands, verbose=False)
        print(f"  Start {i:<3} (random)  cost {show_cost(cost(random_start))} -> {show_cost(cost(found))} "
              f"after {rounds} rounds")
        results.append(found)

    # The lowest cost wins (the earliest start on a tie); how many starts reached it shows how sure the search is
    costs = [cost(found) for found in results]
    best = min(range(len(results)), key=lambda i: costs[i])
    hits = sum(np.allclose(c, costs[best]) for c in costs)
    if cfg["n_starts"] > 1:
        print(f"  Best: start {best + 1}, cost {show_cost(costs[best])}, reached by {hits} of {len(results)} starts")
    return results[best], {"start": start, "terms": terms, "note": note, "starts": len(results), "best": best + 1,
                           "hits": hits}


def band_results(res, assign, ant1, ant2, row_bl, reach, robust):
    """Add each band's sub-array and the statistics of its full array and sub-array (Briggs robust beams) to res."""
    for b, info in enumerate(res.values()):
        info["selected"] = assign == b
        info["on_selected"] = baseline_mask(info["selected"], ant1, ant2)
        info["rows_selected"] = info["on_selected"][row_bl]
        for key in ("allowed", "selected"):
            info[f"stats_{key}"] = band_stats(info[f"on_{key}"], reach, info["cover"], info["lam"], robust)


def suggest_uv_cut(res, uvw, r_m, robust):
    """
    resolution: a common upper uv cut (wavelengths), the smaller semi-minor axis of the bands' enclosing
    ellipses at the bottom of each band (where the coverage is smallest in wavelengths), so every band fills the
    circle out to it. Adds what the cut costs each band (beams predicted for Briggs robust) to res as "cut".
    """
    for info in res.values():
        info["ellipse"] = enclosing_ellipse(uvw[info["rows_selected"], :2] / info["lam_bottom"])
    r_cut = min(info["ellipse"][1] for info in res.values())
    for info in res.values():

        # The cut as a baseline length (m): shortest at the top of the band, longest at the bottom
        m_top, m_bottom = r_cut * C / info["freqs"].max(), r_cut * info["lam_bottom"]

        # The beam with the cut, the fraction of the sub-array's visibilities it drops, and the noise cost
        bmaj, bmin, _ = cut_beam(info["on_selected"], info["cover"], r_cut, robust)
        lost = lost_fraction(np.sort(r_m[info["rows_selected"]]), info["freqs"], r_cut)
        semi_major, semi_minor, angle = info["ellipse"]
        info["cut"] = {"ellipse_semi_major_lambda": round(float(semi_major)),
                       "ellipse_semi_major_m": round(float(semi_major * info["lam_bottom"]), 1),
                       "ellipse_semi_minor_lambda": round(float(semi_minor)),
                       "ellipse_semi_minor_m": round(float(semi_minor * info["lam_bottom"]), 1),
                       "ellipse_angle_deg_from_u": round(float(angle), 1),
                       "cut_m_top_of_band": round(float(m_top), 1),
                       "cut_m_bottom_of_band": round(float(m_bottom), 1),
                       "beam_bmaj_arcsec": round(float(bmaj), 2),
                       "beam_bmin_arcsec": round(float(bmin), 2),
                       "data_lost_fraction": round(float(lost), 4)}
    return r_cut


def weighted_psfs(counts, cell, robust, guess_arcsec):
    """
    PSF and fitted beam of the samples per uv cell under each weighting (uniform and Briggs robust), as two dicts
    by weighting name; guess_arcsec is the expected major axis, for the fit.
    """
    psfs, beams = {}, {}
    for name, value in weightings(robust).items():
        psfs[name] = psf_image(counts, value)
        beams[name] = fit_beam(psfs[name], cell, guess_arcsec)
    return psfs, beams


def make_psfs(res, uvw, cell, r_cut, robust):
    """
    PSF of each sub-array under uniform and Briggs (robust) weighting, on one pixel scale, with a Gaussian fitted
    to its main lobe, and the same with the uv cut r_cut (wavelengths) if there is one, with the noise change the
    cut brings under each weighting.
    """
    for info in res.values():
        uv = uvw[info["rows_selected"], :2]
        counts = grid_samples(uv, info["freqs"], cell)
        info["psf"], info["beam"] = weighted_psfs(counts, cell, robust, info["stats_selected"]["beam_bmaj_arcsec"])

        # The same with the suggested uv cut applied (resolution mode)
        if r_cut is not None:
            cut = info["cut"]
            counts_cut = grid_samples(uv, info["freqs"], cell, uv_max=r_cut)
            info["psf_cut"], info["beam_cut"] = weighted_psfs(counts_cut, cell, robust, cut["beam_bmaj_arcsec"])

            # The noise rise the cut brings under each weighting (natural from the data lost; Briggs and uniform
            # from the samples per cell, where the sparse outer cells the cut drops weigh most per sample)
            rise = {"natural": 1 / np.sqrt(1 - cut["data_lost_fraction"]) - 1}
            rise |= {name: weighted_noise(counts_cut, value) / weighted_noise(counts, value) - 1
                     for name, value in weightings(robust).items()}
            cut |= {f"{name}_noise_rise_fraction": round(float(value), 4) for name, value in rise.items()}


def save_outputs(cfg, res, names, t_mid, r_cut, cell, uvw, stem, dirs):
    """Write each band's antenna list (not in manual mode, which read them), the summary and the plots."""
    summary = {"config": cfg, "mid_time_utc": t_mid.iso, "bands": {}}
    if r_cut is not None:
        summary["uv_cut_lambda"] = round(float(r_cut))
    for band, info in res.items():
        chosen = [name for name, k in zip(names, info["selected"]) if k]
        if cfg["mode"] != "manual":
            (dirs["antenna_lists"] / f"{stem}_{band}_antennas.txt").write_text(",".join(chosen) + "\n")
        summary["bands"][band] = {"n_antennas": len(chosen), "antennas": chosen,
                                  "excluded": cfg["exclude"] + cfg["exclude_band"].get(band, []),
                                  "full_array": info["stats_allowed"], "sub_array": info["stats_selected"],
                                  "psf": info["beam"]}
        if r_cut is not None:
            summary["bands"][band]["uv_cut"] = {**info["cut"], "psf": info["beam_cut"]}
    (dirs["logs"] / f"{stem}_summary.yaml").write_text(yaml.safe_dump(summary, sort_keys=False))

    # Diagnostic plots
    plot_dir = dirs["plots"]
    plots.plot_layout(names, cfg["exclude"], res, stem, plot_dir / f"{stem}_layout.png")
    plots.plot_uv(uvw, res, stem, plot_dir / f"{stem}_uv.png", uv_cut=r_cut)
    plots.plot_radial(names, res, stem, plot_dir / f"{stem}_radial.png")
    if r_cut is not None:
        plots.plot_ellipse(uvw, res, r_cut, stem, plot_dir / f"{stem}_ellipse.png")

    # PSF plots for each weighting, with and without the uv cut, all on one angular range (four times the largest
    # major axis of any)
    cell_arcsec = np.degrees(cell) * 3600
    lim = 4 * max(beam["bmaj_arcsec"] for info in res.values() for key in ("beam", "beam_cut")
                  for beam in info.get(key, {}).values())
    for name in weightings(cfg["robust"]):
        label = name.replace("_", " ")
        plots.plot_psf({band: {"psf": info["psf"][name], "beam": info["beam"][name]} for band, info in res.items()},
                       cell_arcsec, f"{stem}  ({label})", plot_dir / f"{stem}_psf_{name}.png", lim=lim)
        if r_cut is not None:
            plots.plot_psf({band: {"psf": info["psf_cut"][name], "beam": info["beam_cut"][name],
                                   "note": f"noise {info['cut'][f'{name}_noise_rise_fraction']:+.1%} with the cut"}
                            for band, info in res.items()}, cell_arcsec, f"{stem}  ({label}, uv < {r_cut:.0f} λ)",
                           plot_dir / f"{stem}_psf_uvcut_{name}.png", lim=lim)

def print_report(cfg, res, names, assign, split, r_cut):
    """
    Print the results once every stage has run, grouped: how the split was chosen and the uv cut, then each band
    (its beams, predicted and fitted, side by side for each weighting, and what the uv cut costs it).
    """
    briggs = f"briggs_{cfg['robust']:g}"

    def row(label, text, indent=2):
        print(f"{' ' * indent}{label:<{36 - indent}}{text}")

    def fitted(beam):
        return f"{beam['bmaj_arcsec']:.2f}\" x {beam['bmin_arcsec']:.2f}\" at PA {beam['pa_deg']:.0f}°"

    def predicted(stats):
        return f"{stats['beam_bmaj_arcsec']:.2f}\" x {stats['beam_bmin_arcsec']:.2f}\""

    # How the split was chosen: the cost at the balanced start and for the chosen split, term by term
    print(f"\n{' RESULTS ':=^110}")
    row("Mode", cfg["mode"] if split else f"{cfg['mode']}: {METRICS[cfg['mode']]}", 0)
    if split:
        (name, first_start), parts_start = split["terms"](split["start"])
        (_, first_end), parts_end = split["terms"](assign)
        sum_start, sum_end = (sum(weight * value for _, weight, value in parts) for parts in (parts_start, parts_end))
        row("Split cost", "[metric 1, metric 2], each 0 when perfect: metric 1 is compared first, metric 2 only "
            "breaks ties" + (f"; {split['note']}" if split["note"] else ""), 0)
        if split["starts"] > 1:
            row("Search", f"{split['starts']} starts (balanced, then random): the chosen split is from start "
                f"{split['best']}; {split['hits']} of {split['starts']} starts reached its cost")
        row("Metric 1", f"{name}: {first_start:.4f} at the balanced start -> {first_end:.4f} for the chosen split")
        row("Metric 2", f"weighted sum of these terms: {sum_start:.4f} -> {sum_end:.4f}")

        # Each term of metric 2 as weight x value = contribution (share of metric 2), start -> chosen split
        for (term, weight, start), (_, _, end) in zip(parts_start, parts_end):
            row(term, f"{weight:g} x {start:.4f} = {weight * start:.4f} ({weight * start / max(sum_start, 1e-12):.0%})"
                f" -> {weight:g} x {end:.4f} = {weight * end:.4f} ({weight * end / max(sum_end, 1e-12):.0%})", 4)
    unused = [name for name, b in zip(names, assign) if b < 0]
    if unused:
        row("Unused antennas", ", ".join(unused), 0)

    # The uv cut, and the band that sets it
    if r_cut is not None:
        setter = min(res, key=lambda band: res[band]["ellipse"][1])
        row("uv cut", f"uv < {r_cut:.0f} λ, the semi-minor axis of {setter}'s enclosing ellipse (the smaller): "
            f"CASA uvrange='<{r_cut:.0f}lambda', WSClean -maxuv-l {r_cut:.0f}", 0)

    # Each band: the sub-array, its beams under each weighting, and what the uv cut costs it
    for band, info in res.items():
        a, s = info["stats_allowed"], info["stats_selected"]
        print(f"\n{f' {band}: {info['selected'].sum()} antennas ':-^110}")
        row("Longest baseline", f"{s['max_baseline_m']:.0f} m ({s['max_baseline_lambda']} λ at band centre)")
        row(f"Beam, {briggs.replace('_', ' ')}", f"predicted {predicted(s)} | fitted {fitted(info['beam'][briggs])}")
        row("Beam, uniform", f"fitted {fitted(info['beam']['uniform'])}")
        row("Full array -> sub-array", f"axis ratio {a['axis_ratio']:.2f} -> {s['axis_ratio']:.2f} | "
            f"uv gaps {a['uv_gaps']:.2f} -> {s['uv_gaps']:.2f}")
        if r_cut is None:
            continue

        c = info["cut"]
        row("Enclosing ellipse", f"at {info['freqs'].min() / 1e6:.0f} MHz (bottom of band): semi-major "
            f"{c['ellipse_semi_major_lambda']} λ ({c['ellipse_semi_major_m']:.0f} m), semi-minor "
            f"{c['ellipse_semi_minor_lambda']} λ ({c['ellipse_semi_minor_m']:.0f} m), "
            f"major axis {c['ellipse_angle_deg_from_u']:.0f}° from u")
        row("With the uv cut", f"drops baselines longer than {c['cut_m_top_of_band']:.0f} m (top of band) to "
            f"{c['cut_m_bottom_of_band']:.0f} m (bottom), {c['data_lost_fraction']:.1%} of the visibilities")
        row(f"Beam, {briggs.replace('_', ' ')}", f"predicted {predicted(c)} | fitted "
            f"{fitted(info['beam_cut'][briggs])}", 4)
        row("Beam, uniform", f"fitted {fitted(info['beam_cut']['uniform'])}", 4)
        row("Noise change", ", ".join(f"{name.replace('_', ' ')} {c[f'{name}_noise_rise_fraction']:+.1%}"
                                      for name in ("natural", briggs, "uniform")) + "  (+ = noisier)", 4)

        # Why a weighting can get quieter with less data: the core is downweighted less once the cut is applied
        quieter = [name.replace("_", " ") for name in (briggs, "uniform") if c[f"{name}_noise_rise_fraction"] < 0]
        if quieter:
            row("", f"{' and '.join(quieter)} noise drops because the core is less downweighted after the cut: "
                "every filled uv cell gets about the same total weight, so the many sparse outer cells the cut "
                "removes were taking weight from the densely sampled core, whose samples now count for more", 4)

# ==========================================================================
# MAIN
# ==========================================================================


def main():
    """The subkat command: read the config, check the source is up, simulate the track, choose the sub-arrays and
    save everything (or, given a measurement set, validate the UVW calculation against it)."""
    parser = argparse.ArgumentParser(
        prog="subkat", description="Split the MeerKAT array between up to three bands observed at the same time.")
    parser.add_argument("input", nargs="?", help=f"config to run (default ./{CONFIG_NAME}, written on the first "
                                                 "run), or a MeerKAT .ms to validate the UVW calculation against")
    arg = parser.parse_args().input

    # A measurement set as the input: validate the UVW calculation against it, then stop
    if arg and arg.rstrip("/").endswith(".ms"):
        validate(Path(arg).resolve())
        return
    cfg, cfg_path = get_config([arg] if arg else [])
    check_config(cfg)

    # Source, dump times, output names, and a log of everything printed
    src = source_coord(cfg)
    dump = cfg["dump_s"]
    t = Time(cfg["start"], scale="utc") + (np.arange(int(cfg["duration_min"] * 60 // dump)) + 0.5) * dump * u.s
    t_mid = t[0] + (t[-1] - t[0]) / 2
    stem = file_stem(cfg["source"], src, t_mid, cfg["mode"])
    out = cfg_path.parent / cfg["output_dir"]
    dirs = output_dirs(out)
    start_log(dirs["logs"] / f"{stem}.log")
    clock = Stopwatch()

    print(f"Config:     {cfg_path}")
    print(f"Source:     {cfg['source']} at {src.to_string('hmsdms', precision=2)} (J2000)")
    print(f"Track:      {t[0].iso[:19]} UTC, {cfg['duration_min']} min, {t.size} dumps of {dump} s")

    # manual: the labelled antennas plot, then each band's list from antenna_lists (none yet: stop to fill them in)
    lists = None
    if cfg["mode"] == "manual":
        plots.plot_antennas(cfg["exclude"], stem, dirs["plots"] / f"{stem}_antennas.png")
        lists = manual_lists(cfg, dirs["antenna_lists"])
        if lists is None:
            print(f"Outputs in {out}")
            return

    # The source must stay above the elevation limit for the whole track
    check_elevation(cfg, src, t, stem, dirs["plots"])
    clock.lap("elevation check")

    # Simulate the track for every antenna not excluded globally, and summarise it per baseline
    names = antenna_names(cfg["exclude"])
    track = simulate_track(src.ra.rad, src.dec.rad, cfg["start"], cfg["duration_min"] * 60, dump, names)
    uvw = track.UVW.values
    ant1, ant2, row_bl, reach, r_m = baseline_tables(track, len(names))
    print(f"Array:      {len(names)} antennas, {len(ant1)} baselines, {track.sizes['row']} rows; "
          f"excluded everywhere: {', '.join(cfg['exclude']) or 'none'}")
    clock.lap("simulate track")

    # Per band: what does not depend on the split, then the split itself and each band's statistics
    res, cell = band_setup(cfg, names, uvw, ant1, ant2, row_bl, reach)
    clock.lap("coverage tables")
    assign, split = choose_split(cfg, res, names, ant1, ant2, lists)
    clock.lap("read antenna lists" if cfg["mode"] == "manual" else "split search")
    band_results(res, assign, ant1, ant2, row_bl, reach, cfg["robust"])
    clock.lap("statistics")

    # resolution: a common uv cut that makes every beam close to round
    r_cut = None
    if cfg["mode"] == "resolution":
        r_cut = suggest_uv_cut(res, uvw, r_m, cfg["robust"])
        clock.lap("enclosing ellipses and uv cut")

    # PSFs, then the summary, antenna lists and plots
    make_psfs(res, uvw, cell, r_cut, cfg["robust"])
    clock.lap("PSFs and beam fits")
    save_outputs(cfg, res, names, t_mid, r_cut, cell, uvw, stem, dirs)
    clock.lap("summary and plots")
    clock.total()

    # Every result, grouped, once the run is done
    print_report(cfg, res, names, assign, split, r_cut)
    print(f"\nOutputs in {out}")


if __name__ == "__main__":
    main()
