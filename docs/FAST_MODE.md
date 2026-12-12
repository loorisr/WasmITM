# Fast mode

`crates/itm/src/fast.rs` computes ITM along a radial for increasing distances,
reusing the same terrain profile. It is the browser equivalent of Signal-Server's
`-fast N` option.

## What is accelerated

- **Horizons in O(log n) instead of O(n).** Seen from one end, the horizon is the
  tangency point of the upper convex hull of `(x_i, z_i - x_i² / 2a)`. The hull is
  built incrementally along the radial.
- **Δh recomputed every N points** (`N = 50` by default, like `-fast`). The values
  at the anchors `k = N, 2N, …` are exact; between two anchors they are linearly
  interpolated. `N = 1` keeps Δh exact at every point and only accelerates the
  horizons and the prefix sums (near-exact mode).
- **Prefix sums** for the mean path height and the linear regressions, in O(1)
  instead of O(n).

Everything else (Longley-Rice, variability) is the reference computation.

## Accuracy

- `N = 1` (near-exact): horizons are computed on a convex hull built for a
  reference curvature. The effective curvature can differ by up to
  `QC_REBUILD_TOL = 1e-3` in relative value, so a point that would be the exact
  horizon for the true curvature can be missed. The error is of the order of
  0.6 m at 100 km; the result is very close, but **not bit-identical** to exact
  mode. The tests use tolerances (`1e-9` on θ, `1e-6` dB).
- `N = 50` (fast): about 99.7 % of the pixels of a 100 km Alpine coverage are
  within 3 dB of exact mode, and the computation is 2.5 to 3× faster.

The UI labels the first option “Near-exact”, not “same result”.
