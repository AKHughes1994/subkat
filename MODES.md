# subkat modes and metrics

How each mode chooses the sub-arrays, and what the numbers in the report mean. For installing and running
`subkat`, see the [README](README.md).

## Contents

- [How a split is scored](#how-a-split-is-scored)
- [resolution](#resolution)
- [antenna](#antenna)
- [manual](#manual)
- [Measures used by the metrics](#measures-used-by-the-metrics)

## How a split is scored

In `resolution` and `antenna` mode, every possible split gets a cost made of two numbers, `[metric 1, metric 2]`.
Each is 0 for a perfect split.

The two are compared in order. A split with a lower metric 1 always wins, whatever its metric 2; metric 2 only
decides between splits whose metric 1 is equal. So the search will accept a worse metric 2 to lower metric 1, and
once metric 1 reaches 0, every later round only improves metric 2.

Metric 2 has no units. Use it to compare splits within one run, not between runs.

**The search.** It starts from a balanced split: antennas are dealt in turn to each band, from the array centre
outwards. Each round then tries:
- moving each antenna to another band;
- swapping each pair of antennas between bands.

It applies the single change that lowers the cost most, and stops when no change helps. No band drops below
`min_antennas`.

**Several starts.** A search like this stops at a local optimum: a split that no single move or swap improves,
which isn't necessarily the best split. So the search runs `n_starts` times (default 10): first from the balanced
start, where every round is printed, then from random balanced splits, each printed on one line. The split with
the lowest cost wins, and the earliest start wins a tie. The random starts are seeded, so the same config always
gives the same split.

The report also says how many starts reached the winning cost:
- **Most of them:** the search keeps finding the same answer, so a better split is unlikely to exist.
- **Only one:** the cost landscape is rugged, and a larger `n_starts` might find something better.

Starts can also reach the same cost with different splits. Those are equally good, and `subkat` keeps the earliest.
In `antenna` mode this is common, as many splits reach the lowest possible mix error (see
[below](#metric-2-is-every-patch-of-the-array-split-the-same-way)).

## resolution

**Goal:** every band gets the same resolution, with beams as round, and uv coverage as free of gaps, as possible.

### Metric 1: beam size mismatch beyond the tolerance

```math
\max\left(0,\ \frac{\max_b s_b}{\min_b s_b} - 1 - \texttt{resolution\_tolerance}\right), \qquad s_b = \sqrt{\theta_\mathrm{maj}\,\theta_\mathrm{min}}
```

$`s_b`$ is the size of band $`b`$'s beam: the geometric mean of its [predicted](#predicted-beam) Briggs (`robust`)
beam axes.

- **0**: the beam sizes agree within `resolution_tolerance`.
- **0.67** (with the default tolerance of 0.15): the largest beam is 1 + 0.15 + 0.67 ≈ 1.8× the size of the
  smallest.

With the same antennas, L's beam is about twice the size of S0's. To match them, the search gives L the long
baselines and S0 the short ones.

### Metric 2: shape, gaps and balance

```math
\texttt{elongation\_weight}\sum_b\left(\frac{\theta_\mathrm{maj}}{\theta_\mathrm{min}} - 1\right) + \texttt{gap\_weight}\sum_b g_b + \texttt{balance\_weight}\times\text{imbalance}
```

- **Elongation:** each beam's axis ratio minus 1, which is 0 for a round beam.
- **Gaps:** $`g_b`$ is the band's [uv gap fraction](#uv-gap-fraction).
- **Balance:** the [antenna imbalance](#antenna-imbalance).

The report shows each term as weight × value = contribution, with its share of metric 2.

### Suggested uv cut

For each band, the run fits the smallest ellipse, centred on the origin, that encloses the sub-array's uv coverage
at the bottom of the band (where the coverage is smallest in wavelengths). The cut is the smallest of these
ellipses' semi-minor axes. Every band then fills the circle out to the cut, so its beam comes out close to round.

The ellipse is fitted with Khachiyan's algorithm, using Todd & Yildirim's away steps.

The cut is printed ready to use, e.g. `CASA uvrange='<14541lambda'`, `WSClean -maxuv-l 14541`. For each band, the
run also reports:
- the enclosing ellipse, in λ and metres;
- the baselines the cut drops (shortest at the top of the band, longest at the bottom), and the fraction of
  visibilities lost;
- the predicted and fitted beams with the cut;
- the noise change under natural, Briggs and uniform weighting.

**Why uniform noise can fall.** Under natural weighting the noise always rises, by
$`1/\sqrt{1-f_\mathrm{lost}} - 1`$, where $`f_\mathrm{lost}`$ is the fraction of visibilities lost. Under uniform
weighting it can *fall*. Every filled uv cell gets about the same total weight, so the many sparse outer cells the
cut removes were taking weight away from the densely sampled core. Without them, the core is downweighted less and
its samples count for more.

## antenna

**Goal:** every band gets the same layout on the ground, thinned out. In metres, L and S0 look alike; in
wavelengths, S0's coverage is a scaled-up copy of L's.

`resolution_tolerance`, `elongation_weight` and `gap_weight` are not used in this mode: it matches layouts, not
beam sizes.

### Metric 1: is the highest-frequency band on the outside?

Sort every antenna by its distance from the array centre and number them: rank 0 is the closest, rank 1 the next,
and so on. In the ideal two-band interlacing, the antennas are paired off going outwards, (0, 1), (2, 3),
(4, 5) …, and the outer antenna of each pair goes to the higher-frequency band:

```
rank:  0   1   2   3   4   5   6   7 ...
band:  L   S0  L   S0  L   S0  L   S0
```

S0 then has ranks 1, 3, 5 … and L has 0, 2, 4 …, so S0's average rank is exactly 1 higher than L's. With three
bands, each group of three gives its outermost antenna to the top band, which ends up 1.5 ranks further out than
the others on average. In general the target is $`n_\mathrm{bands}/2`$.

Metric 1 is how far the split falls short of that:

```math
\max\left(0,\ \frac{n_\mathrm{bands}}{2} - \Delta\right)
```

where $`\Delta`$ is the mean rank of the highest-frequency band's antennas minus the mean rank of the other bands'.

- **0**: the highest band sits at least that far out on average, so it has slightly longer baselines. The
  difference is small, because neighbouring antennas are at similar distances from the centre.
- **0.4** (two bands): the highest band is only 0.6 ranks further out on average, instead of 1.

This is an average over the whole array: individual pairs can be the other way round. The balanced start already
alternates the bands from the centre outwards, so metric 1 is usually 0 from the start, and the search's job is to
keep it there while improving metric 2.

### Metric 2: is every patch of the array split the same way?

Metric 2 is the **neighbourhood mix error** plus `balance_weight` × the [antenna imbalance](#antenna-imbalance).

**Neighbourhood mix error.** Each antenna and its 6 nearest neighbours on the ground form a patch of 7 antennas.
For each patch and each band, the mismatch is:

```math
\left(\text{band's fraction of the patch}\right) - \left(\text{band's share of all antennas}\right)
```

For a 32/32 split, each band's share is 0.5:

| Patch split (L/S0) | L mismatch | S0 mismatch |
|---|---|---|
| 4/3 | 4/7 − 0.5 = +0.071 | 3/7 − 0.5 = −0.071 |
| 5/2 | +0.214 | −0.214 |
| 7/0 (a clump of L) | +0.5 | −0.5 |

The mix error is the RMS of these mismatches over every patch and every band. It is 0 when every patch is split in
the same proportions as the whole array.

**The best possible value.** A patch of 7 can't split evenly between two bands, so with two equal bands the best
any patch can do is 4/3, and the mix error can't go below 1/14 ≈ **0.0714**. Reaching it means every patch in the
array is split 4/3 or 3/4, with no clumps of one band anywhere. The example run (GX 339-4, L and S0) goes from
0.1637 at the balanced start to 0.0714.

When every patch holds about half of each band, each band samples the core, the arms and the outskirts in the same
proportions as the full array. The `_radial.png` plot shows this: each band's curve follows the whole array's.

## manual

No search: you choose the antennas.

1. Set `mode: manual` and run. Until **every** band has a list, the run only makes the output folders and
   `plots/<stem>_antennas.png` (every antenna labelled by name, whole array and core), then stops and says which
   lists are missing.
2. Write each band's antennas to a file in `subarray_output/antenna_lists/` whose name ends in
   `_<band>_antennas.txt`, e.g. `my_L_antennas.txt`. Separate the names with commas, spaces or new lines. The lists
   written by a `resolution` or `antenna` run can be used as they are. If several files match a band, the first by
   name is used, and the log says which.
3. Run again to get the full breakdown of your sub-arrays against the full array: statistics, beams, PSFs and
   plots.

Each list needs at least 2 antennas, none of them unknown or excluded from that band. No antenna may be in two
bands' lists, as the bands are observed at the same time.

## Measures used by the metrics

### Predicted beam

Fitting a PSF for every split the search tries would be too slow, so the metrics use a beam predicted straight
from the uv coverage.

Near its peak, the PSF is $`1 - 2\pi^2\,\mathbf{l}^\mathsf{T} S\,\mathbf{l}`$, where $`\mathbf{l}`$ is the sky
position offset from the phase centre and $`S`$ is the weighted mean of
$`\begin{pmatrix}u^2 & uv\\ uv & v^2\end{pmatrix}`$ over the uv cells. That matches the peak of a Gaussian whose
FWHM along each eigenvector of $`S`$ (eigenvalue $`s`$) is $`\sqrt{2\ln 2}/(\pi\sqrt{s})`$.

Every baseline counts, not just the longest, so this predicts the main lobe well. In the example run, L's Briggs 0
beam is predicted at 8.98″ × 6.07″ and fitted at 8.93″ × 6.04″.

The weights are those of the PSF: a uv cell holding $`n`$ samples gives each sample the weight
- **uniform**: $`1/n`$, so every filled cell weighs the same;
- **Briggs**: $`1/(1 + n f^2)`$ with $`f^2 = (5\times10^{-R})^2\,N/\sum n^2`$, where $`R`$ is `robust` and $`N`$ is
  the number of samples, as in CASA and WSClean.

### uv gap fraction

The uv plane is divided into a polar grid: 20 rings out to the full array's reach, by 12 position-angle sectors
over 180°. The gap fraction is the fraction of these cells that no baseline reaches, counting only the rings within
the sub-array's longest baseline.

A beam can be round on average yet have big holes in its uv coverage, and so high sidelobes; this term penalises
those holes.

### Antenna imbalance

$`\sum_b |n_b - \bar n| / N`$, where $`n_b`$ is the number of antennas in band $`b`$, $`\bar n`$ is the mean over
the bands, and $`N`$ is the total. It is 0 for an equal split. With 64 antennas:
- 33/31 gives 2/64 ≈ 0.031: each antenna moved off an equal split adds about 0.031 × `balance_weight`;
- 37/27 gives 0.156.
