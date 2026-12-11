#!/usr/bin/env python3
"""
MeerKAT array utilities for simulating and checking uv tracks.

Holds the array (antenna positions and array centre), the receiver bands, and the UVW
calculation, checked against a real MeerKAT measurement set (1.7 mm RMS per component; repeat the
check with subkat data.ms). Import what you need, for example:

    from subkat.utils import antenna_names, band_freqs, simulate_track
"""

from time import perf_counter

import erfa
import numpy as np
import xarray as xr
from astropy.time import Time
from astropy.utils import iers
from astropy.coordinates import EarthLocation, SkyCoord, GCRS

# ==========================================================================
# CONSTANTS
# ==========================================================================

# Speed of light (m/s)
C = 299792458.0

# Array phase centre on the WGS84 ellipsoid: 30° 42' 39.8" S, 21° 26' 38.0" E, 1086.6 m (known to ±1 m)
#   https://skaafrica.atlassian.net/wiki/spaces/ESDKB/pages/277315585/MeerKAT+specifications (Table 1, Key specifications)
#   The height above the ellipsoid (HAE) and the ±1 m come from the katconfig antenna file of 22 April 2020
ARRAY_LAT = -(30 + 42 / 60 + 39.8 / 3600)  # latitude (degrees, south is negative)
ARRAY_LON = 21 + 26 / 60 + 38.0 / 3600     # longitude (degrees, east is positive)
ARRAY_ALT = 1086.6                         # height above the ellipsoid (m)

# UVW conventions that reproduce the UVW in MeerKAT measurement sets (see diagnostic_01_uv_tracks.py)
SIGN = -1          # baseline direction: -1 = ant1 - ant2 (MeerKAT/katdal MS), +1 = ant2 - ant1
DIURNAL = True     # include diurnal aberration from the Earth's rotation (<= 0.3") in the aberration correction
UT1_IS_UTC = True  # Earth rotation from UTC, ignoring UT1 - UTC, as pyephem/katpoint (and so the MS) do

# Planned (future) dates lie beyond astropy's Earth-rotation (IERS) tables: warn and carry on, don't stop
iers.conf.iers_degraded_accuracy = "warn"

# ==========================================================================
# ANTENNAS
# ==========================================================================

# MeerKAT receptor positions (katconfig, 22 April 2020): East, North, Up in metres relative to the array
# centre, on a plane tangent to the ellipsoid and aligned with true north; each known to ±50 mm.
#   https://skaafrica.atlassian.net/wiki/spaces/ESDKB/pages/277315585/MeerKAT+specifications#Array-layout
# MeerKAT+: add the extra dishes to this table (name: (East, North, Up)). Everything else works from it,
#   so a person or an LLM can extend it without touching any other code.
ANTENNAS = {
    "m000": (   -8.264,  -207.290,   8.597),
    "m001": (    1.121,  -171.762,   8.471),
    "m002": (  -32.113,  -224.236,   8.645),
    "m003": (  -66.518,  -202.276,   8.285),
    "m004": ( -123.624,  -252.946,   8.513),
    "m005": ( -102.088,  -283.120,   8.875),
    "m006": (  -18.232,  -295.428,   9.188),
    "m007": (  -89.592,  -402.732,   9.769),
    "m008": (  -93.527,  -535.026,  10.445),
    "m009": (   32.357,  -371.056,  10.140),
    "m010": (   88.095,  -511.872,  11.186),
    "m011": (   84.012,  -352.078,  10.151),
    "m012": (  140.019,  -368.267,  10.449),
    "m013": (  236.792,  -393.460,  11.124),
    "m014": (  280.669,  -285.792,  10.547),
    "m015": (  210.644,  -219.142,   9.738),
    "m016": (  288.159,  -185.873,   9.795),
    "m017": (  199.624,  -112.263,   8.955),
    "m018": (  105.727,  -245.870,   9.529),
    "m019": (  170.787,  -285.223,  10.071),
    "m020": (   97.016,  -299.638,   9.877),
    "m021": ( -295.966,  -327.241,   8.117),
    "m022": ( -373.002,     0.544,   5.649),
    "m023": ( -322.306,  -142.185,   6.825),
    "m024": ( -351.046,   150.088,   4.845),
    "m025": ( -181.978,   225.617,   5.068),
    "m026": (  -99.004,    17.045,   6.811),
    "m027": (   40.475,   -23.112,   7.694),
    "m028": (  -51.179,   -87.170,   7.636),
    "m029": (  -88.762,  -124.111,   7.700),
    "m030": (  171.281,   113.949,   7.278),
    "m031": (  246.567,    93.756,   7.469),
    "m032": (  461.275,   175.505,   7.367),
    "m033": (  580.678,   863.959,   3.600),
    "m034": (  357.811,   -28.308,   8.972),
    "m035": (  386.152,  -180.894,  10.290),
    "m036": (  388.257,  -290.759,  10.812),
    "m037": (  380.286,  -459.309,  12.172),
    "m038": (  213.308,  -569.080,  11.946),
    "m039": (  253.748,  -592.147,  12.441),
    "m040": (  -26.858,  -712.219,  11.833),
    "m041": ( -287.545,  -661.678,   9.949),
    "m042": ( -361.714,  -460.318,   8.497),
    "m043": ( -629.853,  -128.326,   5.264),
    "m044": ( -896.164,   600.497,  -0.640),
    "m045": (-1832.860,   266.750,   0.108),
    "m046": (-1467.341,  1751.923,  -7.078),
    "m047": ( -578.296,  -517.297,   7.615),
    "m048": (-2805.653,  2686.863,  -9.755),
    "m049": (-3605.957,   436.462,   2.696),
    "m050": (-2052.336,  -843.715,   5.338),
    "m051": ( -850.255,  -769.359,   7.614),
    "m052": ( -593.192, -1148.652,  10.550),
    "m053": (    9.365, -1304.462,  15.032),
    "m054": (  871.980,  -499.812,  13.364),
    "m055": ( 1201.780,    96.492,  10.023),
    "m056": ( 1598.403,   466.668,   6.990),
    "m057": (  294.645,  3259.915, -10.637),
    "m058": ( 2805.764,  2686.873,  -3.660),
    "m059": ( 3686.427,   758.895,  11.822),
    "m060": ( 3419.683, -1840.478,  23.697),
    "m061": (  -16.409, -2323.779,  21.304),
    "m062": (-1440.632, -2503.773,  21.683),
    "m063": (-3419.585, -1840.480,  16.383),
}


def antenna_names(exclude=()):
    """
    Antenna names in table order (also the antenna index order used in an MS), leaving out any excluded ones.

    exclude : names to leave out, e.g. ("m012", "m048") for dishes that are down or lack a receiver
              (subarray.py's config check catches unknown names).
    """
    return [name for name in ANTENNAS if name not in exclude]


def observatory_location():
    """
    The array centre as an astropy EarthLocation (WGS84).

    Use it wherever astropy needs the observatory, e.g. sidereal time, source elevation or aberration.
    """
    return EarthLocation.from_geodetic(ARRAY_LON, ARRAY_LAT, ARRAY_ALT)


def antenna_xyz(names):
    """
    Earth-centred (ITRF) positions of the named antennas, X, Y, Z in metres, shape (n_ant, 3).

    The East, North, Up offsets in ANTENNAS are rotated into Earth-centred axes at the array centre
    and added to the centre's position. This matches the ANTENNA table of a MeerKAT MS to about 1 mm.
    """
    # Rotation from East, North, Up offsets to Earth-centred X, Y, Z at the array centre
    lat, lon = np.radians(ARRAY_LAT), np.radians(ARRAY_LON)
    sp, cp, sl, cl = np.sin(lat), np.cos(lat), np.sin(lon), np.cos(lon)
    enu_to_xyz = np.array([[-sl, -sp * cl, cp * cl],
                           [cl, -sp * sl, cp * sl],
                           [0, cp, sp]])

    # Rotate each antenna's offset and add the array centre's position
    centre = observatory_location()
    enu = np.array([ANTENNAS[name] for name in names])
    return np.array([centre.x.value, centre.y.value, centre.z.value]) + enu @ enu_to_xyz.T

# ==========================================================================
# BANDS
# ==========================================================================

# Digitised edges (lowest, highest frequency in Hz) of each receiver band, from the specifications page above.
# The usable ranges are narrower: UHF 580-1015 MHz, L 900-1670 MHz.
# S-band is wider than can be digitised at once, so it is observed in one of five overlapping 875 MHz
# sub-bands, S0-S4. Every dish has all three receivers, but fewer S-band receivers work at any time
# (SARAO advise assuming >= 56 antennas), so exclude the dishes without S-band per band.
BANDS = {
    "UHF": (544e6, 1088e6),
    "L":   (856e6, 1712e6),
    "S0":  (1750e6, 2625e6),
    "S1":  (1968e6, 2843e6),
    "S2":  (2187e6, 3062e6),
    "S3":  (2406e6, 3281e6),
    "S4":  (2625e6, 3500e6),
}


def band_freqs(band, n_chan=4096):
    """
    Channel centre frequencies (Hz) of a band split into n_chan equal channels.

    band   : a key of BANDS, e.g. "L" or "S2".
    n_chan : 4096 (4k) or 32768 (32k) for the correlator modes; archived data are often averaged to 1024.

    The first channel centre sits half a channel above the band edge, as in MeerKAT MSs
    (L-band with 1024 channels runs from 856.418 to 1711.582 MHz).
    """
    # Equal channels across the digitised band, each frequency at its channel's centre
    low, high = BANDS[band]
    width = (high - low) / n_chan
    return low + (np.arange(n_chan) + 0.5) * width

# ==========================================================================
# UVW CALCULATION
# ==========================================================================


def uvw_axes(ra, dec, t, aberration=True):
    """
    u, v, w unit vectors at each time, shape (n_time, 3, 3), in J2000 (GCRS) axes.

    ra, dec    : phase centre, J2000, in radians.
    t          : astropy Time array of the dump times.
    aberration : move the phase centre to its apparent position at each time, as MeerKAT MSs do (with diurnal
                 aberration if DIURNAL). False gives the plain J2000 axes.

    Built as katpoint's Target.uvw_basis: w points at the phase centre, and u (east) comes from a point
    0.03 rad towards the equator, so v points north.
        https://github.com/ska-sa/katpoint/blob/master/katpoint/target.py
    The apparent positions come from astropy's ICRS -> GCRS transform (annual + diurnal aberration and
    solar light bending), as AstKAT utils._apparent_minus_true_gcrs does.
    """
    # The phase centre and the offset point towards the equator, at every time
    s = 1 if dec < 0 else -1  # +1 when the equator is north of the source
    n = len(t)
    idx = np.tile(np.arange(n), 2)
    pts = SkyCoord(np.full(2 * n, ra), np.r_[np.full(n, dec), np.full(n, dec + s * 0.03)], unit="rad")

    # Move both to their apparent positions as seen from the array (or the Earth's centre without diurnal)
    if aberration:
        observer = {}
        if DIURNAL:
            observer = dict(zip(("obsgeoloc", "obsgeovel"), observatory_location().get_gcrs_posvel(t[idx])))
        pts = pts.transform_to(GCRS(obstime=t[idx], **observer))

    # w towards the phase centre, u east (perpendicular to w and the offset point), v north
    w, z = pts.cartesian.xyz.value.T.reshape(2, n, 3)
    u = s * np.cross(z, w)
    u /= np.linalg.norm(u, axis=-1, keepdims=True)
    return np.stack([u, np.cross(w, u), w], axis=1)


def compute_uvw(time, a1, a2, xyz, ra, dec, aberration=True):
    """
    UVW (metres) of every row, shape (n_row, 3), from antenna positions, phase centre and times, with the
    conventions SIGN, DIURNAL and UT1_IS_UTC set at the top of this file.

    time       : MJD seconds (UTC) of each row, as the MS TIME column.
    a1, a2     : antenna indices of each row, into xyz.
    xyz        : Earth-centred antenna positions (m), shape (n_ant, 3), e.g. from antenna_xyz().
    ra, dec    : phase centre, J2000, in radians.
    aberration : see uvw_axes().

    Antennas are rotated from Earth-fixed into J2000 axes with the IAU 2006/2000A celestial-to-terrestrial
    matrix (precession, nutation, Earth rotation), then projected onto u, v, w.
        SOFA/ERFA c2t06a: https://www.iausofa.org, https://github.com/liberfa/erfa/blob/master/src/c2t06a.c
        u, v, w axes: Thompson, Moran & Swenson (2017), ch. 4, https://doi.org/10.1007/978-3-319-44431-4
    """
    # Each unique dump time, and which one each row belongs to
    times, ti = np.unique(time, return_inverse=True)
    t = Time(times / 86400, format="mjd", scale="utc")

    # Rotation from J2000 to Earth-fixed axes at each time (polar motion ignored, < 1 cm)
    ut = t.utc if UT1_IS_UTC else t.ut1
    c2t = erfa.c2t06a(t.tt.jd1, t.tt.jd2, ut.jd1, ut.jd2, 0.0, 0.0)

    # Each antenna's u, v, w at each time, relative to the array's mean position
    axes = uvw_axes(ra, dec, t, aberration)
    ant_uvw = np.einsum("tki,tji,aj->tak", axes, c2t, xyz - xyz.mean(0))

    # Baselines are differences of antenna UVW
    return SIGN * (ant_uvw[ti, a2] - ant_uvw[ti, a1])


def simulate_track(ra, dec, start, duration, dump=8.0, names=None):
    """
    Simulate the uv track of a MeerKAT observation, laid out like an MS loaded with dask-ms.

    ra, dec     : phase centre, J2000, in radians.
    start       : start time in UTC, e.g. "2021-12-11 13:35:00" or an astropy Time.
    duration    : length of the observation (s).
    dump        : correlator dump (integration) time (s); 8 s is typical.
    names       : antennas to use, in order (default: the whole array), e.g. from antenna_names().

    Returns an xarray Dataset with one row per cross-correlation baseline per dump:
    TIME (MJD seconds, UTC, at dump centres), ANTENNA1 and ANTENNA2 (indices into names) and UVW (m),
    with the antenna names in attrs["names"].
    """
    # Default to the whole array
    names = list(ANTENNAS) if names is None else list(names)

    # Dump centres in MJD seconds (UTC), as in the MS TIME column
    t0 = Time(start, scale="utc").mjd * 86400
    times = t0 + (np.arange(int(duration // dump)) + 0.5) * dump

    # Every cross-correlation pair (ant1 < ant2) at every dump
    pair1, pair2 = np.triu_indices(len(names), k=1)
    time = np.repeat(times, pair1.size)
    a1, a2 = np.tile(pair1, times.size), np.tile(pair2, times.size)

    # UVW of every row, with the conventions checked against a real MeerKAT MS
    uvw = compute_uvw(time, a1, a2, antenna_xyz(names), ra, dec)

    return xr.Dataset({"TIME": ("row", time), "ANTENNA1": ("row", a1), "ANTENNA2": ("row", a2),
                       "UVW": (("row", "uvw"), uvw)}, attrs={"names": names})

# ==========================================================================
# LOGGING
# ==========================================================================


class Tee:
    """
    Send printed text to several places at once, e.g. the terminal and a log file:

        sys.stdout = Tee(sys.__stdout__, open("run.log", "w"))
    """

    def __init__(self, *streams):
        self.streams = streams

    def write(self, text):
        for stream in self.streams:
            stream.write(text)

    def flush(self):
        for stream in self.streams:
            stream.flush()


class Stopwatch:
    """
    Time the stages of a run: lap(label) prints how long the stage just finished took, and total() the
    time since the stopwatch was made.

        clock = Stopwatch()
        ...
        clock.lap("simulate track")   # prints "  [simulate track: 1.2 s]"
    """

    def __init__(self):
        self.start = self.last = perf_counter()

    def lap(self, label):
        now = perf_counter()
        print(f"  [{label}: {now - self.last:.1f} s]")
        self.last = now

    def total(self):
        print(f"Total time: {perf_counter() - self.start:.1f} s")
