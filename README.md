# subkat

Plan how to split the MeerKAT array between up to three receiver bands observed at the same time (for example
L-band and S0 together). Every antenna goes to exactly one band.

`subkat` simulates the uv track of your observation and either chooses each band's sub-array or reads your own.
It then reports and plots what each band gets:
- uv coverage;
- predicted and fitted beams, under uniform and Briggs weighting;
- in `resolution` mode, a common upper uv cut that matches the beams and makes them close to round, with the data
  and noise that cut costs.

## Contents

- [Installation](#installation)
- [Quick start](#quick-start)
- [What a run does](#what-a-run-does)
- [Configuration](#configuration)
- [Modes and their metrics](#modes-and-their-metrics)
- [Shared measures](#shared-measures)
- [Outputs](#outputs)
- [Reading the report](#reading-the-report)
- [Checking the UVW calculation](#checking-the-uvw-calculation)
- [Limitations](#limitations)

## Installation

Make a virtual environment and install `subkat` straight from GitHub:

```bash
python3 -m venv ~/venvs/subkat && source ~/venvs/subkat/bin/activate
pip install "git+https://github.com/AKHughes1994/subkat.git"
```

That's all: the `subkat` command is now available whenever the environment is active. To also check against a
measurement set (this adds dask-ms):

```bash
pip install "subkat[ms] @ git+https://github.com/AKHughes1994/subkat.git"
```

To update to the latest version, run the same `pip install` with `--upgrade`.

`requirements.txt` pins a set of versions known to work on Python 3.12.3. To install those instead:

```bash
pip install -r https://raw.githubusercontent.com/AKHughes1994/subkat/main/requirements.txt
pip install --no-deps "git+https://github.com/AKHughes1994/subkat.git"
```

## Quick start

```bash
mkdir my_observation && cd my_observation
subkat                          # first run: writes subarray_config.yaml here, then stops
# edit subarray_config.yaml: source, start time, bands, mode ...
subkat subarray_config.yaml     # run it
subkat --help
```

If you run `subkat` with no arguments in a folder that already has a `subarray_config.yaml`, it asks whether to
reset that file to the defaults. Answer `N` to run with it. `python -m subkat` works the same as `subkat`.

The default config runs the example used throughout this README: GX 339-4 with L-band and S0, for one hour from
2021-12-11 13:35 UTC.

## What a run does

1. **Config.** Your settings are read on top of the defaults; anything you leave out keeps its default. Every
   problem found (an unknown band, a misspelt antenna, an impossible `min_antennas` ...) is reported at once, before
   anything runs. Unknown settings stop the run.
2. **Elevation.** The source must stay above `min_elevation_deg` for the whole track. If it doesn't, the run stops
   and lists when the source is up in the 24 h from the start.
3. **Track.** The uv track of every antenna not excluded is simulated, dump by dump.
4. **Split.**
   - In `resolution` and `antenna` mode, the search starts from a balanced split: antennas are dealt in turn from the
     array centre outwards. It then improves the split by local search. Each round tries moving each antenna to
     another band, and swapping each pair of antennas between bands, then applies the one change that lowers the
     cost most. The search stops when no change helps. No band drops below `min_antennas`.
   - In `manual` mode, each band's antennas are read from a list file instead (see [manual](#manual)).
5. **Statistics, uv cut and PSFs.** For each band, the run works out:
   - its statistics;
   - the uv cut (`resolution` mode only);
   - its PSFs and fitted Gaussian beams, under uniform and Briggs weighting, with and without the cut.
6. **Outputs.** The run writes the antenna lists, a YAML summary, the log and the plots. It prints how long each
   stage took, then one grouped **RESULTS** report (see [Reading the report](#reading-the-report)).

A two-band, one-hour run takes about 20 s.

## Configuration

| Setting | Default | Meaning |
|---|---|---|
| `source` | `GX_339-4` | Source name, used in the output file names |
| `ra`, `dec` | `"17h02m49.36s"`, `"-48d47m07.80s"` | J2000 phase centre: sexagesimal strings (keep the quotes) or degrees |
| `start` | `"2021-12-11 13:35:00"` | Start of the track (UTC) |
| `duration_min` | `60` | Track length (minutes) |
| `dump_s` | `8` | Correlator dump time (s) |
| `min_elevation_deg` | `15` | The source must stay above this for the whole track |
| `bands` | `[L, S0]` | 1 to 3 of `UHF`, `L`, `S0`–`S4` |
| `n_chan` | `64` | Channels per band used for the coverage (more is slower and barely different) |
| `mode` | `resolution` | `resolution`, `antenna` or `manual` (below) |
| `min_antennas` | `25` | Fewest antennas any band may have (`resolution` and `antenna`) |
| `resolution_tolerance` | `0.15` | `resolution`: beam sizes must match within this fraction |
| `robust` | `0.0` | Briggs robust of the predicted beams (and, in `resolution` mode, the matched beams); -2 is close to uniform, 2 to natural |
| `elongation_weight` | `2.0` | `resolution`: weight of beam elongation |
| `gap_weight` | `2.0` | `resolution`: weight of the uv gap fraction |
| `balance_weight` | `1.0` | `resolution` and `antenna`: weight of unequal antenna numbers |
| `exclude` | `[]` | Antennas left out of every band, e.g. `[m012, m048]` |
| `exclude_band` | `L: []`, `S0: []` | Antennas left out of one band only (e.g. dishes without a working S-band receiver) |
| `output_dir` | `subarray_output` | Where the outputs go, relative to the config file |

Set a weight to 0 to ignore that term.

## Modes and their metrics

In `resolution` and `antenna` mode, a split's cost is a pair of metrics, `[metric 1, metric 2]`. Each is 0 for a
perfect split.

The search compares metric 1 first and uses metric 2 only to choose between splits with equal metric 1. So it will
accept a worse metric 2 to lower metric 1, and once metric 1 reaches 0, every later round only improves metric 2.

Metric 2 has no units: use it only to compare splits within one run.

### resolution

Matched, round beams: every band gets the same resolution, with beams as round and uv coverage as gap-free as
possible.

**Metric 1: beam size mismatch beyond the tolerance**

```math
\max\left(0,\ \frac{\max_b s_b}{\min_b s_b} - 1 - \texttt{resolution\_tolerance}\right), \qquad s_b = \sqrt{\theta_\mathrm{maj}\,\theta_\mathrm{min}}
```

Here $`\theta_\mathrm{maj}`$ and $`\theta_\mathrm{min}`$ are band $`b`$'s predicted Briggs (`robust`) beam axes. For
example:
- 0 means the beam sizes agree within the tolerance;
- 0.67 means the largest beam is 1 + 0.15 + 0.67 ≈ 1.8× the size of the smallest.

With the same antennas, L's beam is about twice the size of S0's, so the search gives L the long baselines and S0
the short ones.

**Metric 2: a weighted sum over the bands**

```math
\texttt{elongation\_weight}\sum_b\left(\frac{\theta_\mathrm{maj}}{\theta_\mathrm{min}} - 1\right) + \texttt{gap\_weight}\sum_b g_b + \texttt{balance\_weight}\times\text{imbalance}
```

where $`g_b`$ is the band's [uv gap fraction](#uv-gap-fraction); the [imbalance](#antenna-imbalance) is defined
under [Shared measures](#shared-measures).

**Suggested uv cut.** The run fits, for each band, the smallest origin-centred ellipse that encloses the
sub-array's uv coverage at the bottom of the band. That is where the coverage is smallest in wavelengths. The cut
is the smallest of these ellipses' semi-minor axes. Every band then fills the circle out to the cut, so its beam
comes out close to round.

The cut is printed ready to use, e.g. `CASA uvrange='<14541lambda'`, `WSClean -maxuv-l 14541`. For each band, the
run also reports:
- the enclosing ellipse, in λ and metres;
- the baselines the cut drops (shortest at the top of the band, longest at the bottom), and the fraction of
  visibilities lost;
- the predicted and fitted beams with the cut;
- the noise change under natural, Briggs and uniform weighting.

The noise always rises under natural weighting, by $`1/\sqrt{1-f_\mathrm{lost}} - 1`$, where $`f_\mathrm{lost}`$ is the
fraction of visibilities lost. Under uniform weighting the noise can *fall*. Every filled uv cell gets about the
same total weight, so the many sparse outer cells that the cut removes were taking weight away from the densely
sampled core. Without them, the core is downweighted less and its samples count for more.

The ellipse is fitted with Khachiyan's algorithm, using Todd & Yildirim's away steps.

### antenna

Interlaced arrays: every band gets the same layout on the ground, thinned. In metres, L and S0 look alike; in
wavelengths, S0's coverage is a scaled-up copy of L's.

The highest-frequency band takes the outer antenna of each close pair, so it gets slightly longer baselines.

**Metric 1: how far the highest-frequency band falls short of sitting outward**

```math
\max\left(0,\ \frac{n_\mathrm{bands}}{2} - \Delta\right)
```

Antennas are ranked by distance from the array centre (rank 0 is nearest), and $`\Delta`$ is the mean rank of the
highest-frequency band's antennas minus the mean rank of the other bands'. If the bands alternated strictly from
the centre outwards, the highest band would sit $`n_\mathrm{bands}/2`$ ranks further out on average. Metric 1 is 0
when it is at least that far out.

**Metric 2:** the neighbourhood mix error (weight 1) plus `balance_weight` × imbalance.

Each antenna's neighbourhood is that antenna and its 6 nearest neighbours on the ground. For each neighbourhood
and each band, the mismatch is:

```math
\left(\text{band's fraction of the neighbourhood}\right) - \left(\text{band's share of all antennas}\right)
```

The neighbourhood mix error is the RMS of this mismatch over every neighbourhood and every band. It is 0 when
every patch of the array is split in the same proportions as the whole array.

`resolution_tolerance`, `elongation_weight` and `gap_weight` are not used in this mode.

### manual

No search: you choose the antennas.

1. Set `mode: manual` and run. Until **every** band has a list, the run only makes the output folders and
   `plots/<stem>_antennas.png` (every antenna labelled by name, whole array and core), then stops and says which
   lists are missing.
2. Write each band's antennas (names separated by commas, spaces or new lines) to a file in
   `subarray_output/antenna_lists/` whose name ends in `_<band>_antennas.txt`, e.g. `my_L_antennas.txt`. The
   antenna lists written by a `resolution` or `antenna` run can be used as they are. If several files match a band,
   the first by name is used, and the log says which.
3. Run again to get the full breakdown of your sub-arrays against the full array: statistics, beams, PSFs and plots.

Each list needs at least 2 antennas, none of them unknown or excluded from that band. No antenna may be in two
bands' lists, as the bands are observed at the same time.

## Shared measures

### Predicted beam

Near its peak, the PSF is $`1 - 2\pi^2\,\mathbf{l}^\mathsf{T} S\,\mathbf{l}`$, where $`\mathbf{l}`$ is the sky
position offset from the phase centre and $`S`$ is the weighted mean of
$`\begin{pmatrix}u^2 & uv\\ uv & v^2\end{pmatrix}`$ over the uv cells. That matches the peak of a Gaussian whose
FWHM along each eigenvector of $`S`$ (eigenvalue $`s`$) is $`\sqrt{2\ln 2}/(\pi\sqrt{s})`$.

Because every baseline counts, not just the longest, this predicts the main lobe well. In the example run, L's
Briggs 0 beam is predicted at 8.98″ × 6.07″ and fitted at 8.93″ × 6.04″.

### Weighting

The weights use the PSF image's uv grid. A uv cell holding $`n`$ samples gives each sample the weight:

- **uniform**: $`1/n`$, so every filled cell weighs the same;
- **Briggs**: $`1/(1 + n f^2)`$ with $`f^2 = (5\times10^{-R})^2\,N/\sum n^2`$, where $`R`$ is `robust` and $`N`$ is the
  number of samples. This is Briggs weighting as in CASA and WSClean.

The image noise, relative to the noise of one sample, is $`\sqrt{\sum w^2}/\sum w`$.

### uv gap fraction

The uv plane is divided into a polar grid: 20 rings out to the full array's reach, by 12 position-angle sectors
over 180°. The gap fraction is the fraction of these cells that no baseline reaches, counting only the rings
within the sub-array's longest baseline.

A beam can be round on average yet have big holes in its uv coverage, and so high sidelobes; this term penalises
those holes.

### Antenna imbalance

$`\sum_b |n_b - \bar n| / N`$, where $`n_b`$ is the number of antennas in band $`b`$, $`\bar n`$ is the mean over
the bands, and $`N`$ is the total. It is 0 for an equal split. For example, with 64 antennas:
- 33/31 gives 2/64 ≈ 0.031;
- 37/27 gives 0.156.

## Outputs

Every output is named `<source>_J<hhmmss.s±ddmmss>_<mid-time UTC>_<mode>` and goes in a sub-folder of
`output_dir`:

```
subarray_output/
├── antenna_lists/   <stem>_<band>_antennas.txt   each band's antennas, comma-separated (read, not written, in manual mode)
├── logs/            <stem>.log                   everything printed (overwritten by a re-run)
│                    <stem>_summary.yaml          the settings used and every result, per band
└── plots/           see below
```

Examples of the plots, from the default config, are in [`example_images/`](example_images/) (the `resolution_*`,
`antenna_*` and `manual_*` files are from runs in each mode).

| Plot | Shows | Example |
|---|---|---|
| `_elevation.png` | Source elevation over the day, with the track and the elevation limit | `elevation.png` |
| `_layout.png` | Each band's antennas over the full array: whole array and core | `resolution_layout.png`, `antenna_layout.png` |
| `_uv.png` | Each band's uv coverage in kλ, coloured by wavelength: full array on top, sub-array below. The bottom of the band is drawn with bigger points; in `resolution` mode the cut and each sub-array's enclosing ellipse are overlaid | `resolution_uv.png`, `antenna_uv.png` |
| `_radial.png` | Fraction of each band's antennas within a given distance of the array centre, against the whole array | `antenna_radial.png` |
| `_psf_uniform.png`, `_psf_briggs_<robust>.png` | Each sub-array's PSF with its fitted Gaussian (top) and cuts along the major and minor axes (bottom) | `resolution_psf_briggs_0.png` |
| `_ellipse.png` | `resolution`: each band's minimum enclosing ellipse and the uv cut | `resolution_ellipse.png` |
| `_psf_uvcut_uniform.png`, `_psf_uvcut_briggs_<robust>.png` | `resolution`: the PSFs with the uv cut, each panel noting the noise change | `resolution_psf_uvcut_briggs_0.png` |
| `_antennas.png` | `manual`: every antenna labelled by name | `manual_antennas.png` |

All PSF plots from one run share the same angular range, so you can compare them directly.

## Reading the report

While it runs, `subkat` prints only its progress: the search rounds and how long each stage took. All the results
are printed once, grouped, at the end. Part of the report from the example `resolution` run:

```
================================================== RESULTS ===================================================
Mode                                resolution
Split cost                          [metric 1, metric 2], each 0 when perfect: metric 1 is compared first, metric 2 only breaks ties
  Metric 1                          beam size mismatch beyond tolerance: 0.6739 at the balanced start -> 0.0000 for the chosen split
  Metric 2                          weighted sum of these terms: 2.6191 -> 2.0419
    elongation (major / minor - 1)  2 x 0.9175 = 1.8349 (70%) -> 2 x 0.5959 = 1.1919 (58%)
    uv gap fraction                 2 x 0.3921 = 0.7842 (30%) -> 2 x 0.4250 = 0.8500 (42%)
    antenna imbalance               1 x 0.0000 = 0.0000 (0%) -> 1 x 0.0000 = 0.0000 (0%)
uv cut                              uv < 14541 λ, the semi-minor axis of L's enclosing ellipse (the smaller): CASA uvrange='<14541lambda', WSClean -maxuv-l 14541

----------------------------------------------- L: 32 antennas -----------------------------------------------
  Longest baseline                  7611 m (32596 λ at band centre)
  Beam, briggs 0                    predicted 8.98" x 6.07" | fitted 8.93" x 6.04" at PA 72°
  Beam, uniform                     fitted 6.30" x 3.52" at PA 70°
  Full array -> sub-array           axis ratio 1.41 -> 1.48 | uv gaps 0.19 -> 0.22
  Enclosing ellipse                 at 863 MHz (bottom of band): semi-major 22037 λ (7658 m), semi-minor 14541 λ (5053 m), major axis 102° from u
  With the uv cut                   drops baselines longer than 2556 m (top of band) to 5053 m (bottom), 16.5% of the visibilities
    Beam, briggs 0                  predicted 11.66" x 10.79" | fitted 11.31" x 10.24" at PA 54°
    Beam, uniform                   fitted 9.78" x 9.61" at PA 52°
    Noise change                    natural +9.4%, briggs 0 +10.2%, uniform -65.8%  (+ = noisier)
```

- **Split cost, Metric 1 and Metric 2:** see [Modes and their metrics](#modes-and-their-metrics). Each term of
  metric 2 is shown as weight × value = contribution, with its share of metric 2: first at the balanced start, then
  for the chosen split.
- **Beams:** each fitted beam is shown next to the predicted beam for the same weighting. The uniform beam is
  smaller because uniform weighting gives the sparse long baselines more weight.
- **Full array → sub-array:** the beam's axis ratio and the uv gap fraction the band would get with every antenna
  it is allowed, then with its sub-array.

## Checking the UVW calculation

```bash
pip install "subkat[ms] @ git+https://github.com/AKHughes1994/subkat.git"   # once: adds dask-ms
subkat path/to/observation.ms
```

This recomputes the UVW of every row of the measurement set (first field, first spectral window) and compares
them with the UVW in the MS. It writes a log to `./subarray_output/logs` and a plot to `./subarray_output/plots`.
The check passes if every |MS − computed| is below 1 λ at the top of the band.

The calculation reproduces a MeerKAT L-band observation of GX 339-4:
- maximum error 0.108 λ at 1712 MHz (18.8 mm);
- 1.7 mm RMS per component.

To do this it uses:
- baselines ant1 − ant2;
- the phase centre at its apparent (aberrated) position;
- Earth rotation from UTC.

An example of the plot is `example_images/validation_uvw.png`.

## Limitations

- **The search finds a good split, not necessarily the best one.** The local search stops at the first split that
  no single move or swap improves. A different starting split could do better.
- **Uniform weighting depends on the uv cell size.** The weights use the cells of the 512-pixel PSF image, a field
  about 50 beams across. A real image with a wider field has smaller uv cells, which changes the uniform results,
  especially the noise. Briggs weighting depends much less on the cell size, so its numbers carry over to real
  imaging better.
- **Fewer S-band receivers.** Not every dish has a working S-band receiver at any given time. Check the current
  number with SARAO and use `exclude_band` for the dishes without one.
- **The noise estimates are relative.** They give the change from the uv cut, not absolute sensitivities, and they
  assume every visibility has the same noise.
- **One track per run.** Each run covers a single track of one source with the MeerKAT dishes.
