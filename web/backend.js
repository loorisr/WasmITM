// Local "server": the RustITM HTTP API routes, executed in the browser by a pool
// of WebAssembly Web Workers. `handle(path, opts)` returns a `Response` like
// `fetch`, with the same headers and bodies as the native server.
import { getTiles } from './tiles.js';

const params = new URLSearchParams(location.search);
const cores = navigator.hardwareConcurrency || 4;
const deviceMemory = navigator.deviceMemory;
const autoWorkers = deviceMemory && deviceMemory <= 2 ? 2 : deviceMemory && deviceMemory <= 4 ? 4 : Math.min(cores, 8);
export const POOL_SIZE = Math.max(1, Math.min(+params.get('workers') || autoWorkers, 32));

// ---------------------------------------------------------------- worker pool

class Worker1 {
  constructor() {
    this.w = new Worker(new URL('./worker.js', import.meta.url), { type: 'module' });
    this.seq = 0;
    this.pending = new Map();
    this.dead = false;
    this.deadError = new Error('worker terminated');
    this.w.onmessage = ({ data }) => {
      const p = this.pending.get(data.id);
      if (!p) return;
      this.pending.delete(data.id);
      data.ok ? p.resolve(data.result) : p.reject(apiError(data.error));
    };
    this.w.onerror = e => {
      this.dead = true;
      this.deadError = new Error(`worker: ${e.message || 'error'}`);
      for (const p of this.pending.values()) p.reject(this.deadError);
      this.pending.clear();
      // A crashed worker is not reusable: the next request gets a fresh pool.
      resetPool();
    };
  }
  send(msg, transfer = []) {
    if (this.dead) return Promise.reject(this.deadError);
    const id = ++this.seq;
    return new Promise((resolve, reject) => {
      this.pending.set(id, { resolve, reject });
      this.w.postMessage({ ...msg, id }, transfer);
    });
  }
  call(fn, ...args) { return this.send({ op: 'call', fn, args }); }
  callTransfer(fn, args, transfer = []) { return this.send({ op: 'call', fn, args }, transfer); }
  /** Loads the tiles and pins them with `pin` until `unpin`. Retries a tile that
   * was evicted between the `missing` query and the `tiles` message. */
  async tiles(list, pin = null) {
    let pending = list;
    for (let attempt = 0; attempt < 3; attempt++) {
      const key = t => `${t.lat},${t.lon}`;
      const missing = await this.send({ op: 'missing', tiles: pending.map(t => ({ lat: t.lat, lon: t.lon })) });
      const want = new Set(missing.map(key));
      const res = await this.send({
        op: 'tiles', pin,
        tiles: pending.map(t => want.has(key(t)) ? t : { lat: t.lat, lon: t.lon, have: true }),
      });
      const stale = res?.stale || [];
      if (!stale.length) return;
      const byKey = new Map(pending.map(t => [key(t), t]));
      pending = stale.map(t => byKey.get(key(t))).filter(Boolean);
      if (!pending.length) return;
    }
    throw new Error('DEM tile evicted repeatedly while loading');
  }
  terminate(err = new Error('worker terminated')) {
    this.dead = true;
    this.deadError = err;
    this.w.terminate();
    for (const p of this.pending.values()) p.reject(err);
    this.pending.clear();
  }
}

let pool = [];
function getPool() {
  if (!pool.length) pool = Array.from({ length: POOL_SIZE }, () => new Worker1());
  return pool;
}
function resetPool(reason = new Error('worker terminated')) {
  pool.forEach(w => w.terminate(reason));
  pool = [];
}

let pinSeq = 0;
const nextPin = () => `pin-${++pinSeq}`;

/** Drop tiles changed by an import or a cache clear from every worker. */
export function invalidateTiles(keys = null) {
  if (!pool.length) return;
  if (!keys) { resetPool(); return; }
  const tiles = keys.map(k => ({ lat: k.lat, lon: k.lon }));
  for (const w of pool) w.send({ op: 'unload', tiles }).catch(() => { });
}

// ---------------------------------------------------------------- errors and responses

class ApiError extends Error {
  constructor(status, message, itm_code = null) {
    super(message);
    this.status = status;
    this.itm_code = itm_code;
  }
}

/** Error returned by wasm (`{"status","error","itm_code"}`) or by JavaScript. */
function apiError(e) {
  if (e instanceof ApiError) return e;
  const s = typeof e === 'string' ? e : e?.message;
  try {
    const j = JSON.parse(s);
    if (j && j.status) return new ApiError(j.status, j.error, j.itm_code);
  } catch { }
  return new ApiError(500, s || String(e));
}

const STATUS_TEXT = { 200: 'OK', 400: 'Bad Request', 404: 'Not Found', 422: 'Unprocessable Entity', 500: 'Internal Server Error', 502: 'Bad Gateway', 503: 'Service Unavailable' };

function jsonResponse(obj, status = 200, headers = {}) {
  return new Response(typeof obj === 'string' ? obj : JSON.stringify(obj), {
    status, statusText: STATUS_TEXT[status] || '', headers: { 'content-type': 'application/json', ...headers },
  });
}

function errorResponse(e) {
  const a = apiError(e);
  return jsonResponse({ error: a.message, itm_code: a.itm_code }, a.status);
}

/** Tile keys (`[{lat, lon, name}]`) → bytes loaded in the given workers and pinned with `pin`. */
async function withTiles(keysJson, workers, onProgress, pin = null, cacheOnly = false) {
  const keys = JSON.parse(keysJson);
  let list;
  try {
    list = await getTiles(keys, onProgress, { cacheOnly });
  } catch (e) {
    throw new ApiError(502, `DEM access: ${e.message}`);
  }
  if (list.some(t => t.bytes === undefined)) {
    // `undefined` only comes from a cache-only lookup; never let a worker load
    // it as sea (0 m).
    if (cacheOnly) throw new ApiError(404, 'DEM tile not in cache');
    throw new ApiError(500, 'DEM tile not loaded');
  }
  await Promise.all(workers.map(w => w.tiles(list, pin)));
}

// ---------------------------------------------------------------- routes

function readBody(opts) {
  return typeof opts.body === 'string' ? opts.body : '{}';
}

async function elevation(points, cacheOnly = false) {
  const w = getPool()[0];
  const body = JSON.stringify({ points });
  const pin = nextPin();
  try {
    await withTiles(await w.call('elevation_tiles', body), [w], undefined, pin, cacheOnly);
    return JSON.parse(await w.call('elevation', body));
  } finally {
    w.send({ op: 'unpin', pin }).catch(() => { });
  }
}

async function p2p(body) {
  const w = getPool()[0];
  const pin = nextPin();
  try {
    await withTiles(await w.call('p2p_tiles', body), [w], undefined, pin);
    return await w.call('p2p', body);
  } finally {
    w.send({ op: 'unpin', pin }).catch(() => { });
  }
}

let covBusy = false;

async function coverage(bodyStr, signal, onProgress) {
  const req = JSON.parse(bodyStr);
  const format = req.format || 'png';
  delete req.format;
  const body = JSON.stringify(req);
  if (!['f32', 'geotiff'].includes(format)) {
    throw new ApiError(400, `format "${format}" is not available in the browser version (f32 or geotiff)`);
  }
  if (covBusy) throw new ApiError(503, 'a coverage is already being computed');
  covBusy = true;
  const onAbort = () => resetPool(new DOMException('Computation cancelled', 'AbortError'));
  signal?.addEventListener('abort', onAbort);
  let res;
  try {
    if (signal?.aborted) throw new DOMException('Computation cancelled', 'AbortError');
    res = await computeCoverage(body, onProgress, signal);
  } finally {
    signal?.removeEventListener('abort', onAbort);
    covBusy = false;
  }
  const m = res.meta, b = m.bounds;
  const headers = {
    'x-bounds': `${b.west},${b.south},${b.east},${b.north}`,
    'x-unit': m.unit,
    'x-coverage-stats': JSON.stringify(m.stats),
    'x-width': String(m.width),
    'x-height': String(m.height),
  };
  if (format === 'geotiff') {
    const tif = await getPool()[0].call('grid_geotiff', m.width, m.height, m.west, m.north, m.dlon, m.dlat, res.data.slice());
    return new Response(tif, { headers: { ...headers, 'content-type': 'image/tiff' } });
  }
  return new Response(res.data.slice().buffer, { headers: { ...headers, 'content-type': 'application/octet-stream' } });
}

/** GeoTIFF of an already computed layer, without recomputing the coverage. */
export async function geotiff(ly) {
  const data = ly.data.slice();
  const dlon = (ly.bounds.east - ly.bounds.west) / ly.width;
  const dlat = (ly.bounds.north - ly.bounds.south) / ly.height;
  const tif = await getPool()[0].callTransfer('grid_geotiff',
    [ly.width, ly.height, ly.bounds.west, ly.bounds.north, dlon, dlat, data], [data.buffer]);
  return new Blob([tif], { type: 'image/tiff' });
}

async function computeCoverage(body, onProgress, signal) {
  const t0 = performance.now();
  const workers = getPool();
  const w0 = workers[0];
  const pin = nextPin();
  let failed = false;
  try {
    const keysJson = await w0.call('coverage_tiles', body); // validation + tile list
    onProgress?.({ phase: 'tiles', done: 0, total: JSON.parse(keysJson).length });
    await withTiles(keysJson, workers, (done, total, downloads) => onProgress?.({ phase: 'tiles', done, total, downloads }), pin);

    // 1) Plan (one worker), then the useful polar-point mask to every worker.
    const plan = JSON.parse(await w0.call('coverage_plan', body));
    const needed = await w0.call('coverage_needed');
    await Promise.all(workers.map(w => w.send({ op: 'needed', needed })));

    // 2) Radials, distributed block by block on demand.
    const n = plan.radials, nk = plan.nk;
    const polar = new Float32Array(n * nk).fill(NaN);
    // Whole groups of radials sharing their Δh anchors (`block`), to avoid computing them twice.
    const chunk = Math.ceil(Math.max(4, n / (workers.length * 24)) / plan.block) * plan.block;
    let next = 0, done = 0, calls = 0, errors = 0, missing = 0;
    onProgress?.({ phase: 'itm', done: 0, total: n });
    await Promise.all(workers.map(async w => {
      while (!failed && next < n) {
        if (signal?.aborted) {
          failed = true;
          throw new DOMException('Computation cancelled', 'AbortError');
        }
        const j0 = next;
        next = Math.min(n, next + chunk);
        let r;
        try {
          r = await w.send({ op: 'radials', body, j0, j1: next });
        } catch (e) {
          // Stop the other loops too: their next block would use the new state.
          failed = true;
          resetPool();
          throw e;
        }
        polar.set(r.values, j0 * nk);
        calls += r.calls;
        errors += r.errors;
        missing += r.missing || 0;
        done += r.values.length / nk;
        onProgress?.({ phase: 'itm', done, total: n });
      }
    }));
    if (missing > 0) {
      throw new ApiError(500, `${missing} DEM sample(s) fell on unloaded tiles; the coverage would be wrong`);
    }

    // 3) Grid assembly (plan worker).
    const data = await w0.call('coverage_finish', body, polar, calls, errors, missing, performance.now() - t0);
    const meta = JSON.parse(await w0.call('coverage_meta'));
    return { data, meta };
  } finally {
    await Promise.all(workers.map(w => w.send({ op: 'unpin', pin }).catch(() => { })));
  }
}

/** Equivalent of `fetch(path, opts)` for the API routes. */
export async function handle(path, opts = {}) {
  const url = new URL(path, 'http://local/');
  const method = (opts.method || 'GET').toUpperCase();
  try {
    switch (`${method} ${url.pathname}`) {
      case 'GET /v1/info':
        return jsonResponse(await getPool()[0].call('info'));
      case 'GET /v1/elevation': {
        const latS = url.searchParams.get('lat'), lonS = url.searchParams.get('lon');
        if (latS == null || lonS == null || latS.trim() === '' || lonS.trim() === '') {
          return jsonResponse({ error: 'lat and lon are required' }, 400);
        }
        const lat = +latS, lon = +lonS;
        if (!Number.isFinite(lat) || !Number.isFinite(lon)) {
          return jsonResponse({ error: 'lat and lon must be numbers' }, 400);
        }
        // Hover readout: never download a DEM tile just to show an elevation.
        const j = await elevation([{ lat, lon }], true);
        return jsonResponse(j.results[0]);
      }
      case 'POST /v1/elevation': {
        const b = JSON.parse(readBody(opts));
        return jsonResponse(await elevation(b.points || []));
      }
      case 'POST /v1/p2p':
        return jsonResponse(await p2p(readBody(opts)));
      case 'POST /v1/tile-key': // browser-specific: import of local tiles
        return jsonResponse(await getPool()[0].call('tile_key_of', new Uint8Array(opts.body)));
      case 'POST /v1/coverage':
        return await coverage(readBody(opts), opts.signal, opts.onProgress);
      default:
        return jsonResponse({ error: 'not found' }, 404);
    }
  } catch (e) {
    if (e?.name === 'AbortError') throw e;
    return errorResponse(e);
  }
}
