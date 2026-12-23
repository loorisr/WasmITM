# Fast mode

`crates/itm/src/fast.rs` computes ITM along a radial for increasing distances,
reusing the same terrain profile. It is the browser equivalent of Signal-Server's
`-fast N` option.

## What is accelerated

- **Horizons from the previous one.** Seen from one end, the horizon is the
  tangency point of the upper convex hull of `(x_i, z_i - x_i² / 2a)`. The hull is
  built incrementally along the radial, and each query climbs along it from the
  previous horizon, which rarely moves far. For `N ≥ 2`
  (`crates/itm/src/walk.rs`) this is simpler still: the transmitter's horizon is a
  running maximum, the hull may be 2 % off in curvature, and the effective Earth
  radius is only recomputed when the mean height moves by 20 m.
- **Δh recomputed every N points** (`N = 20` by default). The values at the anchors
  `k = N, 2N, …` are linearly interpolated in between. `N = 1` keeps Δh exact at
  every point.
- **Anchors shared between radials** (`N ≥ 5`): only one radial out of `2N/5` (at
  most 8) computes its anchors, the others interpolate them in azimuth. A block of
  radials computes the anchors it needs, so the map does not depend on the number
  of workers.
- **Vectorised Δh** (`crates/itm/src/delta_h.rs`, all fast modes): the resampled
  profile, its linear fit and its 10 % and 90 % quantiles are computed in `f32`.
  Each quantile is searched for in a narrow band around the previous one. Less than
  2 cm off the `f64` reference. The two functions that RustITM writes with SSE
  instructions also have a WebAssembly SIMD version here (same result to the bit).
- **Prefix sums** for the mean path height and the linear regressions, in O(1)
  instead of O(n).
- **Longley-Rice and variability in batches** (`crates/itm/src/batch.rs`): the same
  formulas in branch-free `f32`, on up to 64 points at a time, which the compiler
  vectorises. In the browser this uses WebAssembly SIMD (4 points at once), enabled
  in `.cargo/config.toml`. For `N ≥ 2`, points with and without a blocked line of
  sight go to separate batches. The difference with the `f64` reference is at most
  0.004 dB.
- **Approximate geometry** (`N ≥ 2`, `geo.rs` and `coverage.rs` in
  `crates/itm-wasm`): positions along a radial are exact every 16 points and
  interpolated in between (less than 1 m off), and the DEM is read by 16-point
  segments. The radial and step of each pixel come from vectorised approximations.

The exact mode and point-to-point links keep the `f64` reference code.

## Accuracy

Against the exact mode, 145 MHz, 100 km around 46.0° N 6.0° E (Alps):

- `N = 1` (near-exact): within 0.02 dB (mean error 10⁻⁵ dB), but **not
  bit-identical** to the exact mode.
- `N = 20` (fast): mean error 0.11 dB, 99.96 % of the pixels within 3 dB. A few
  isolated pixels are much further off (16 dB here).

The accuracy depends on the terrain and the frequency. The worst map measured in
RustITM is flat country at 868 MHz with 15 m of clutter: 98.5 % of the pixels within
3 dB, 79 % within 1 dB, and isolated errors up to 50 dB in such clutter maps. Beyond
`N = 20` there is almost no time left to gain.

Timings are in the README. More measurements, and the ideas tried and rejected, are in
RustITM: [FAST_MODE.md](https://github.com/loorisr/RustITM/blob/main/docs/FAST_MODE.md)
and [IDEES_PERF.md](https://github.com/loorisr/RustITM/blob/main/docs/IDEES_PERF.md)
(in French).

The UI labels `N = 1` “Near-exact”, not “same result”.
