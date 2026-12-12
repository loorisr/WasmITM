// Web Worker: one WebAssembly instance of itm-wasm, with its own tile set.
//
// Messages: { id, op, ... } ; reply: { id, ok: true, result } or { id, ok: false, error }.
//   op 'call'    : call an exported function, { fn, args }
//   op 'tiles'   : load { tiles: [{lat, lon, bytes: ArrayBuffer|null|absent, have}] }
//                  and optionally pin them with { pin: token }; reply { stale: [...] }
//   op 'missing' : [{lat, lon}] not resident in this worker
//   op 'unpin'   : release the tiles pinned with { pin: token }
//   op 'unload'  : forget { tiles: [{lat, lon}] } (import or cache clear)
//   op 'needed'  : store the polar-point mask of the current coverage
//   op 'radials' : { body, j0, j1 } → { values: Float32Array, calls, errors, missing }
import init, * as wasm from './pkg/itm_wasm.js';

const ready = init({ module_or_path: new URL('./pkg/itm_wasm_bg.wasm', import.meta.url) });

// Tiles resident in this worker, oldest use first. Pinned tiles are never
// evicted; the limit can be exceeded temporarily while a request is pinned.
const deviceMemory = navigator.deviceMemory;
const MAX_RESIDENT = deviceMemory && deviceMemory <= 2 ? 6 : deviceMemory && deviceMemory <= 4 ? 10 : 16;
const resident = new Map(); // "lat,lon" -> {lat, lon, pins:Set<token>}

function trim(keep = new Set()) {
  for (const [k, v] of resident) {
    if (resident.size <= MAX_RESIDENT) break;
    if (v.pins.size || keep.has(k)) continue;
    wasm.unload_tile(v.lat, v.lon);
    resident.delete(k);
  }
}

function useTiles(list, pin) {
  const stale = [];
  for (const t of list) {
    const k = `${t.lat},${t.lon}`;
    let v = resident.get(k);
    if (!v) {
      // A tile announced as present but no longer resident: report it instead
      // of silently treating it as sea (0 m).
      if (t.have) { stale.push({ lat: t.lat, lon: t.lon }); continue; }
      wasm.load_tile(t.lat, t.lon, t.bytes ? new Uint8Array(t.bytes) : undefined);
      v = { lat: t.lat, lon: t.lon, pins: new Set() };
      resident.set(k, v);
    } else {
      resident.delete(k);
      resident.set(k, v);
    }
    if (pin) v.pins.add(pin);
  }
  trim(new Set(list.map(t => `${t.lat},${t.lon}`)));
  return stale;
}

function unpin(pin) {
  for (const v of resident.values()) v.pins.delete(pin);
  trim();
}

function unload(list) {
  for (const t of list) {
    const k = `${t.lat},${t.lon}`;
    const v = resident.get(k);
    if (!v) continue;
    wasm.unload_tile(v.lat, v.lon);
    resident.delete(k);
  }
}

function transferables(x) {
  return ArrayBuffer.isView(x) ? [x.buffer] : x && x.values && ArrayBuffer.isView(x.values) ? [x.values.buffer] : [];
}

self.onmessage = async ({ data: m }) => {
  try {
    await ready;
    let result;
    switch (m.op) {
      case 'call': result = wasm[m.fn](...(m.args || [])); break;
      case 'tiles': result = { stale: useTiles(m.tiles, m.pin) }; break;
      case 'missing': result = m.tiles.filter(t => !resident.has(`${t.lat},${t.lon}`)); break;
      case 'unpin': unpin(m.pin); result = true; break;
      case 'unload': unload(m.tiles); result = true; break;
      case 'needed': wasm.coverage_set_needed(new Uint8Array(m.needed)); result = true; break;
      case 'radials': {
        const values = wasm.coverage_radials(m.body, m.j0, m.j1);
        const [calls, errors, missing] = wasm.last_counts();
        result = { values, calls, errors, missing };
        break;
      }
      default: throw new Error(`unknown operation: ${m.op}`);
    }
    self.postMessage({ id: m.id, ok: true, result }, transferables(result));
  } catch (e) {
    self.postMessage({ id: m.id, ok: false, error: typeof e === 'string' ? e : (e && e.message) || String(e) });
  }
};
