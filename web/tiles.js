// Copernicus GLO-90 tiles: download from the OpenTopography mirror (which allows
// CORS, unlike the AWS bucket), persistent cache (Cache API) and local file
// import. A tile missing from the official Copernicus set (open sea) is returned
// as `null` (sea, 0 m) without any network request. A tile present in the set
// but unavailable from the mirror is an error, never a silent 0 m.

import { isLandTile } from './tile-list.js';

export const TILE_BASE = 'https://opentopography.s3.sdsc.edu/raster/COP90/COP90_hh/';
const CACHE_NAME = 'glo90-v1';
const deviceMemory = navigator.deviceMemory;
const MEM_MAX = deviceMemory && deviceMemory <= 2 ? 8 : deviceMemory && deviceMemory <= 4 ? 16 : 32;

const mem = new Map(); // name -> ArrayBuffer | null (order = last use)
const inflight = new Map(); // name -> Promise

export const tileUrl = name => `${TILE_BASE}${name}.tif`;

async function openCache() {
  try { return 'caches' in self ? await caches.open(CACHE_NAME) : null; } catch { return null; }
}

function remember(name, buf) {
  mem.delete(name);
  mem.set(name, buf);
  while (mem.size > MEM_MAX) mem.delete(mem.keys().next().value);
}

function storedResponse(buf) {
  const headers = { 'content-type': 'image/tiff', 'x-size': String(buf.byteLength) };
  return new Response(buf, { headers });
}

/** Loads a tile: ArrayBuffer, null (sea), or undefined when `cacheOnly` and not cached. */
async function load(key, onEvent, cacheOnly) {
  const { name, lat, lon } = key;
  const url = tileUrl(name);
  const cache = await openCache();
  const hit = cache && await cache.match(url);
  if (hit) {
    if (hit.headers.get('x-sea')) {
      // Legacy entry: the old code cached a 403/404 as sea forever. Drop it and
      // let the official tile list decide (a land tile is downloaded again).
      await cache.delete(url).catch(() => { });
    } else {
      onEvent?.('cache', name);
      return await hit.arrayBuffer();
    }
  }
  // A tile absent from the official Copernicus set is open sea: 0 m, no request.
  if (!isLandTile(lat, lon)) return null;
  if (cacheOnly) return undefined;
  onEvent?.('download', name);
  let r;
  try {
    r = await fetch(url);
  } catch (e) {
    throw new Error(`cannot download ${name} (${e.message})`);
  }
  if (r.status === 403 || r.status === 404) {
    throw new Error(`${name}: the mirror returned HTTP ${r.status} for a tile that exists in the official Copernicus set`);
  }
  if (!r.ok) throw new Error(`downloading ${name}: HTTP ${r.status}`);
  const buf = await r.arrayBuffer();
  if (buf.byteLength < 2) throw new Error(`${name}: truncated download (${buf.byteLength} bytes)`);
  const magic = new Uint8Array(buf, 0, 2);
  if (!((magic[0] === 0x49 && magic[1] === 0x49) || (magic[0] === 0x4d && magic[1] === 0x4d))) {
    throw new Error(`${name}: invalid downloaded file`);
  }
  await cache?.put(url, storedResponse(buf.slice(0))).catch(() => { });
  return buf;
}

/** Tile key `{lat, lon, name}`: ArrayBuffer (not detached, copy before transfer), null (sea),
 * or undefined when `cacheOnly` and the tile is neither in memory nor in the browser cache. */
export function getTile(key, onEvent, cacheOnly = false) {
  const { name } = key;
  if (mem.has(name)) {
    const b = mem.get(name);
    remember(name, b);
    return Promise.resolve(b);
  }
  // A full load must never share a cache-only lookup: that promise may resolve
  // to `undefined` (not cached), which a worker would load as sea (0 m).
  // A cache-only lookup may share a full load (it just waits for the download).
  const full = inflight.get(name);
  if (full) return full;
  const ik = cacheOnly ? `${name}|cache` : name;
  if (!inflight.has(ik)) {
    inflight.set(ik, load(key, onEvent, cacheOnly)
      .then(b => { if (b !== undefined) remember(name, b); return b; })
      .finally(() => inflight.delete(ik)));
  }
  return inflight.get(ik);
}

/** Loads a tile list (at most 4 downloads in parallel). */
export async function getTiles(keys, onProgress, { cacheOnly = false } = {}) {
  const out = new Array(keys.length);
  let next = 0, done = 0, downloads = 0;
  const ev = kind => { if (kind === 'download') downloads++; };
  async function run() {
    while (next < keys.length) {
      const i = next++;
      out[i] = {
        lat: keys[i].lat, lon: keys[i].lon, name: keys[i].name,
        bytes: await getTile(keys[i], ev, cacheOnly),
      };
      done++;
      onProgress?.(done, keys.length, downloads);
    }
  }
  await Promise.all(Array.from({ length: Math.min(4, keys.length) }, run));
  return out;
}

/** Stores an imported tile (local file) under its OpenTopography name. */
export async function importTile(name, buf) {
  remember(name, buf);
  const cache = await openCache();
  await cache?.put(tileUrl(name), storedResponse(buf.slice(0)));
}

/** Number of tiles and size of the persistent cache, from headers only for new entries. */
export async function cacheInfo() {
  const cache = await openCache();
  if (!cache) return { tiles: 0, bytes: 0 };
  const reqs = await cache.keys();
  let bytes = 0, tiles = 0;
  for (const q of reqs) {
    const r = await cache.match(q);
    if (!r || r.headers.get('x-sea')) continue;
    tiles++;
    let size = +(r.headers.get('x-size') || 0);
    if (!size) {
      // Entries written before `x-size` existed: read the tile once, then store
      // the size so that later page loads only read headers.
      const body = await r.clone().arrayBuffer();
      size = body.byteLength;
      await cache.put(q, storedResponse(body)).catch(() => { });
    }
    bytes += size;
  }
  return { tiles, bytes };
}

export async function clearCache() {
  mem.clear();
  if ('caches' in self) await caches.delete(CACHE_NAME);
}
