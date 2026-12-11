# subkat

MeerKAT can split its dishes between receiver bands and observe in all of them at once, e.g. half the array at
L-band and half at S0. That gets you a much wider frequency coverage in one go, but you have to decide which dishes
go where, and that choice sets what each band can see. I wrote `subkat` to make that choice for me (or to check
mine), for up to three bands at once.

You give it your source and observing time. It simulates the uv track, splits the antennas between the bands
(every antenna goes to exactly one), and tells you what each band gets:
- its uv coverage;
- its beam, predicted and fitted, under uniform and Briggs weighting;
- in the default `resolution` mode, a uv cut that gives every band the same round beam, and how much data and
  noise that cut costs you.

## Contents

- [Installation](#installation)
- [Quick start](#quick-start)
- [What a run does](#what-a-run-does)
- [Configuration](#configuration)
- [Which mode should I use?](#which-mode-should-i-use) (in full: [MODES.md](MODES.md))
- [PSFs and beams](#psfs-and-beams)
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

That's it: you'll have the `subkat` command whenever the environment is active. If you also want to check the uv
calculation against one of your own measurement sets, install the extra (it adds dask-ms):

```bash
pip install "subkat[ms] @ git+https://github.com/AKHughes1994/subkat.git"
```

To update to the latest version, run the same `pip install` with `--upgrade`.

`requirements.txt` pins the package versions I developed and tested `subkat` with, on my laptop (Python 3.12.3).
If the latest versions give you trouble, install those instead:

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
subkat path/to/observation.ms   # optional: check the simulated uv tracks against a real MeerKAT MS (needs the [ms] extra)
subkat --help
```

If you run `subkat` with no arguments in a folder that already has a `subarray_config.yaml`, it asks whether you
want to reset it to the defaults; answer `N` to just run with it. `python -m subkat` does the same as `subkat`.
For the measurement-set check, see [Checking the UVW calculation](#checking-the-uvw-calculation).

The default config is the example I use throughout this README: GX 339-4 at L-band and S0, for one hour from
2021-12-11 13:35 UTC. Run it as is first to see what you get.

## What a run does

1. **Config.** Your settings are read on top of the defaults, so anything you leave out keeps its default. I check
   everything before running and list every problem at once (an unknown band, a misspelt antenna, an impossible
   `min_antennas` ...), so you can fix them in one go. Unknown settings stop the run, so typos can't slip through.
2. **Elevation.** The source has to stay above `min_elevation_deg` for the whole track. If it doesn't, the run
   stops and tells you when the source is up in the 24 h from your start time.
3. **Track.** I simulate the uv track of every antenna you haven't excluded, dump by dump.
4. **Split.**
   - In `resolution` and `antenna` mode, I start from a balanced split, dealing the antennas out in turn from the
     array centre outwards. Then I improve it one step at a time: each round tries moving every antenna to another
     band and swapping every pair between bands, keeps the single change that helps most, and stops when nothing
     helps. No band drops below `min_antennas`.
   - A search like this can get stuck on a split that's good but not the best, so I run it `n_starts` times
     (default 10): once from the balanced start, then from random balanced splits, and keep the one with the lowest
     cost. The random starts are seeded, so re-running the same config gives the same split.
   - In `manual` mode, I read your antenna lists instead (see [MODES.md](MODES.md#manual)).
5. **Statistics, uv cut and PSFs.** For each band I work out its statistics, the uv cut (`resolution` mode only),
   and its PSFs and fitted beams under uniform and Briggs weighting, with and without the cut.
6. **Outputs.** I save the antenna lists, a YAML summary, the log and the plots, then print one grouped
   **RESULTS** report at the end (see [Reading the report](#reading-the-report)).

A two-band, one-hour run takes about 20 s with `n_starts: 1`. Each extra start adds a few seconds in `resolution`
mode (about 3 s from the balanced start; random starts usually need more rounds) and well under a second in
`antenna` mode.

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
| `n_starts` | `10` | `resolution` and `antenna`: how many times to run the search, from the balanced start and then from random ones; the lowest cost wins (1 = balanced start only, fastest) |
| `resolution_tolerance` | `0.15` | `resolution`: beam sizes must match within this fraction |
| `robust` | `0.0` | Briggs robust of the predicted beams (and, in `resolution` mode, the matched beams); -2 is close to uniform, 2 to natural |
| `elongation_weight` | `2.0` | `resolution`: weight of beam elongation |
| `gap_weight` | `2.0` | `resolution`: weight of the uv gap fraction |
| `balance_weight` | `1.0` | `resolution` and `antenna`: weight of unequal antenna numbers |
| `exclude` | `[]` | Antennas left out of every band, e.g. `[m012, m048]` |
| `exclude_band` | `L: []`, `S0: []` | Antennas left out of one band only (e.g. dishes without a working S-band receiver) |
| `output_dir` | `subarray_output` | Where the outputs go, relative to the config file |

Set a weight to 0 to ignore that term.

## Which mode should I use?

It depends on why you're splitting the array. Set it with `mode:` in the config. This section is the thinking
behind each mode; [MODES.md](MODES.md) has the details: the metrics, what the numbers mean, and how the uv cut
works.

### `resolution` (the default): the same view in every band

This is the mode I built `subkat` for. I work on spectropolarimetry, and for that the point of observing several
bands at once is a broader band: I want to follow the emission (and its polarisation) smoothly in frequency across
all of them. That only works if every band sees the source the same way. If L-band has a 9″ beam and S0 a 5″
beam, emission that is resolved in one band is blended together in the other, and that difference can look like
spectral evolution between the bands.

So `resolution` mode aims for two arrays with the same spectral information. With the same antennas, L's beam is
about twice the size of S0's, so I give L the longer baselines and S0 the shorter ones until their beams match,
then make the beams as round, and the uv coverage as free of gaps, as I can. Finally I suggest a common uv cut so
you can image every band at the same, round resolution, and tell you how much data and noise that cut costs.

### `antenna`: the same layout in every band

This one just makes evenly interlaced arrays: every patch of the array is split evenly between the bands, so each
band gets the whole array's layout, thinned out. In wavelengths, the higher band's uv coverage is then a scaled-up
copy of the lower band's, so it has proportionally finer resolution (about twice as fine for S0 against L).

I'd use this if I wanted that extra angular resolution, e.g. to compare the structure of a source on different
scales, with the difference between the bands coming only from frequency, not from which dishes each band got.

### `manual`: your own split

For doing your own thing. You write each band's antenna list, and `subkat` reports and plots what those sub-arrays
give you, against the full array. The first run makes a plot with every antenna labelled by name to choose from;
[MODES.md](MODES.md#manual) has the steps.

### Reading the cost

In `resolution` and `antenna` mode the report shows the split's cost as `[metric 1, metric 2]`, each 0 for a
perfect split. Metric 1 is the mode's main goal (matched beam sizes, or the higher band sitting on the outside);
metric 2 is everything else, and only decides between splits with equal metric 1.

## PSFs and beams

I estimate each sub-array's PSF by:
1. gridding its simulated uv samples (every dump, over `n_chan` channels across the band) onto a 512 × 512 uv grid;
2. weighting them, uniform or Briggs (`robust`), as CASA and WSClean do;
3. Fourier transforming the weighted grid into the PSF image.

The beam is a 2D Gaussian fitted to the PSF's main lobe, and the noise changes from the uv cut come from the same
weights.

Fitting a PSF for every split the search tries would be far too slow, so during the search I predict the beam
straight from the uv coverage instead. The report shows the predicted and fitted beams side by side, so you can
see how well they agree; see [MODES.md](MODES.md#predicted-beam) for how the prediction works.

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

You'll find examples of every plot, from the default config, in [`example_images/`](example_images/); the
`resolution_*`, `antenna_*` and `manual_*` files come from runs in each mode.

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

While it runs, `subkat` only prints its progress (the search rounds and how long each stage took), then gives you
all the results at the end, grouped by band. Here's part of the report from the example `resolution` run:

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

- **Split cost, Metric 1 and Metric 2:** see [MODES.md](MODES.md). Each term of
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

Everything above relies on the simulated uv tracks being right, so I checked them against a real observation. If
you want to check them yourself, give `subkat` a MeerKAT measurement set. It recomputes the UVW of every row (first
field, first spectral window), compares them with the MS, and passes if every |MS − computed| is below 1 λ at the
top of the band. It writes a log to `./subarray_output/logs` and a plot to `./subarray_output/plots` (example:
`example_images/validation_uvw.png`).

On a MeerKAT L-band observation of GX 339-4 the calculation matches to 0.108 λ at worst (18.8 mm at 1712 MHz),
and 1.7 mm RMS per component. To get there it uses baselines ant1 − ant2, the phase centre at its apparent
(aberrated) position, and Earth rotation from UTC, the same conventions as MeerKAT's measurement sets.

## Limitations

A few things to keep in mind:

- **The search finds a good split, not necessarily the best one.** Each search stops at the first split that no
  single move or swap improves. Running it from several starts (`n_starts`) makes a poor result much less likely,
  and the report tells you how many starts reached the winning cost: if most of them did, you can be fairly
  confident there isn't a better split to find. If only one did, try a larger `n_starts`.
- **Uniform weighting depends on the uv cell size.** My weights use the cells of a 512-pixel PSF image, a field
  about 50 beams across. Your real image will probably cover a wider field, with smaller uv cells, and that changes
  the uniform results, especially the noise. Briggs weighting barely depends on the cell size, so trust its
  numbers more.
- **Not every dish has a working S-band receiver.** Check the current number with SARAO and put the ones that
  don't in `exclude_band`.
- **The noise estimates are relative.** They tell you how the uv cut changes the noise, not your actual
  sensitivity, and they assume every visibility has the same noise.
- **One track per run.** Each run covers a single track of one source with the MeerKAT dishes.
