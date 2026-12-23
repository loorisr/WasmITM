# WasmITM

**Live: https://loorisr.github.io/WasmITM/**

Radio propagation with **ITM (Longley-Rice) v1.3** on the **Copernicus GLO-90** DEM, running
entirely in the browser (WebAssembly) with no server: a static site hosted on GitHub Pages.

WasmITM is the browser port of [RustITM](https://github.com/loorisr/RustITM) (from commit
`e4995c0`):
- the ITM model (`crates/itm`) is the same, with English messages and one more output (`gamma_e`);
- the computation part of the RustITM server (DEM, profiles, coverage, fast mode) is adapted in `crates/itm-wasm`;
- the web UI is the same, translated into English.

What it offers:
- point-to-point links with a terrain profile;
- coverage maps on the native GLO-90 grid, in fast (default in the UI), near-exact or exact mode (`fast`, see [docs/FAST_MODE.md](docs/FAST_MODE.md));
- directional transmit antennas (dipole, verticals, Yagis, panels, dish or custom) and uniform ground clutter;
- GeoTIFF and PNG export (EPSG:4326, the PNG comes with a `.pgw` world file), plus site import and export.

It needs a browser with WebAssembly SIMD (Chrome 91, Firefox 89, Safari 16.4 or later).

## How it works

```
index.html / app.js     UI (Leaflet), identical to RustITM except for the API calls
backend.js              /v1/info, /v1/elevation, /v1/p2p, /v1/coverage served locally
worker.js               one Web Worker = one wasm instance with its own tiles
tiles.js                tile download, browser cache, local file import
pkg/                    wasm module built by build.sh (crates/itm-wasm)
```

- **DEM tiles**
  - The AWS bucket `copernicus-dem-90m` used by RustITM does not allow CORS, so a browser cannot read it.
  - Tiles therefore come from the **OpenTopography** GLO-90 mirror (`opentopography.s3.sdsc.edu/raster/COP90/COP90_hh/`), which does.
  - They are kept in the browser cache (Cache API). Each tile is about 6 MB, and a 100 km radius coverage uses 8 of them.
  - The official Copernicus tile list is embedded in `web/tile-list.js` (about 8 KB). A tile absent from it (open sea) counts as 0 m, with no network request. A listed tile that the mirror answers with 403/404 is an error, never a silent 0 m.
  - The *Radio* tab can import tiles already on disk (AWS or OpenTopography names) and clear the cache.
- **Parallelism**
  - A coverage is computed in three phases:
    1. **Plan.** One worker works out, for each pixel, the polar point (radial, step) whose value it takes.
    2. **ITM.** All the workers share the radials, taking blocks on demand. This is the expensive phase. In fast mode, Δh is computed on one radial out of 8 and shared with its neighbours; a block holds whole groups of 8, and the result does not depend on how the blocks are cut.
    3. **Assembly.** The first worker maps the polar values onto the grid.
  - WebAssembly threads are not used: they need COOP/COEP headers, which GitHub Pages cannot send.
  - The page starts `min(cores, 8)` workers by default; `?workers=N` in the URL overrides this. The cap exists because each worker holds its own copy of the tiles.
- **Same API as RustITM**
  - Requests are validated as in the server, and the JSON responses are the same.
  - Coverage `format` is `f32` or `geotiff`; `png`, `json` and `i16` are not available (`i16` halves the HTTP transfer of the server; here the grid never leaves the browser).
  - `fast` is off by default, as in the server API; `true` means `20`.
  - The result does not depend on the number of workers: it is bit-identical.
  - `clutter_height_m` (0–100 m) raises the terrain between the antennas, except at their foot and on water. Links with clutter always use the 3″ step of the coverage grid. GLO-90 already includes part of the buildings and trees, so use it for what the DEM misses, and keep it less than about 18 m above the lower antenna: beyond that, ITM leaves its domain.
  - `tx_antenna` (`azimuth_deg`, `pattern`, `h_beamwidth_deg`, `v_beamwidth_deg`, `front_back_db`, `downtilt_deg`) applies a 3GPP TR 38.901 pattern to received power and field strength, never to `path_loss`. `eirp_dbm` is then the EIRP on the main axis; the UI computes it as power + antenna gain. The fields are described in the RustITM README.
- **Coverage grid limitations**
  - The longitude step is the GLO-90 step at the transmitter latitude (the latitude step is always 3″). A coverage that crosses 50°, 60°, 70°, 80° or 85° keeps that step on both sides, so it is not strictly on the native GLO-90 grid beyond the boundary.
  - The number of radials is capped at `max_radials` (7200). Above about 105 km at mid-latitudes, the angular spacing at the rim exceeds one pixel, so `nearest` mode can show sectors at the edge.

## Comparison with the native server

Benchmark case: a 100 km coverage around 46.0° N 6.0° E. Settings and grid:
- 145 MHz, 30 m mast, 2 m receiver, `nearest` mode;
- native grid of 3109 × 2161 px, which takes 4.49 M ITM calls;
- the same OpenTopography tiles on both sides.

**Accuracy against the `itm-server` (RustITM `e4995c0`) output:**
- **Coverage:** of the 5.3 M pixels in the disc, 15 differ in exact mode (by at most 1.5·10⁻⁵ dB, the last bit of an `f32`), 993 with `fast: 1` (3·10⁻⁵ dB) and 211 000 with `fast: 20` (8·10⁻⁵ dB).
- **Point-to-point:** values differ at about 10⁻¹³ relative.
- **Cause:** the trigonometric functions of the WebAssembly runtime do not always round the last bit exactly like the native system library.

**Time** (4 virtual cores of a 2.3 GHz server Xeon: keep the ratios, not the milliseconds):

| Run | Exact | `fast: 1` | `fast: 20` |
|---|---:|---:|---:|
| RustITM native, 1 thread | 22.3 s | 4.9 s | 0.81 s |
| WasmITM, 1 worker (Node) | 29.9 s | 6.9 s | 1.15 s |
| RustITM native, 4 threads | 6.0 s | 1.6 s | 0.26 s |
| WasmITM in Chromium, 4 workers | 7.5 s | 2.4 s | 0.49 s |

What the last two updates brought, in Chromium with 4 workers:
- **RustITM `e754922`:** the default fast mode went from 1.28 s (`fast: 50`) to 0.42 s (`fast: 20`), with 99.96 % of pixels within 3 dB of the exact map instead of 99.88 %.
- **RustITM `e4995c0`** (Δh vectorised): `fast: 1` went from 4.2 s to 2.4 s. `fast: 20` hardly changes, and the maps are the same.

Reading these numbers:
- **Best of 2 to 6 runs** (one run for the exact mode in Node). Timings on this shared machine vary by 10 to 30 % from one session to the next: only compare numbers from the same table or the same line.
- **Native rows.** They are the computation time reported by the server (`elapsed_ms`), without the HTTP transfer of the grid.
- **Browser rows.** They are the same `elapsed_ms`, with the tiles already loaded; the page receives the grid about 0.15 s later.
- **Serial steps.** The plan and the assembly run on one worker (about 0.13 s together in fast mode), so they weigh more as the number of workers grows.
- **First run on a page.** It also loads the tiles into each worker, which adds about 1.3 s here. It also downloads them if they are not cached yet: about 50 MB for 8 tiles.

## Building

Requirements:
- Rust stable with the `wasm32-unknown-unknown` target
- `wasm-bindgen-cli`, at the same version as the crate: `cargo install --locked wasm-bindgen-cli --version 0.2.130`
- optionally `wasm-opt` (binaryen)

```sh
./build.sh                               # builds crates/itm-wasm into web/pkg/
cargo test --release                     # ITM model and port tests
cd web && python3 -m http.server 8000    # then open http://localhost:8000/
```

ES modules do not load from `file://`, so serve `web/` over HTTP.

`scripts/node_run.mjs` runs an API request in Node (worker threads) from a folder of
OpenTopography tiles. It is used for the comparisons with the native server:

```sh
node scripts/node_run.mjs <tiles> coverage request.json out.f32 [workers]
node scripts/node_run.mjs <tiles> p2p request.json out.json
```

## Deployment

The workflow `.github/workflows/pages.yml` runs the tests, builds the wasm module and publishes
`web/` to GitHub Pages on every push to `main`.
- **Repository settings:** *Settings → Pages → Source* must be set to *GitHub Actions*.
- **Paths:** all paths are relative, so the site also works from a sub-folder or at the root of a domain.

## Licence and data

- **Code:** AGPL-3.0 (see `LICENSE`), like RustITM. Leaflet is BSD-2 (`web/vendor/leaflet/LICENSE`).
- **DEM:** Copernicus GLO-90. Credits:
  - © DLR e.V. 2010-2014 and © Airbus Defence and Space GmbH 2014-2018;
  - provided under the Copernicus programme by ESA and the European Union;
  - served here through OpenTopography.
- **Base maps:** © OpenStreetMap contributors, OpenTopoMap.
