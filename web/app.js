/* ITM web UI — plain JavaScript (Leaflet only), no build step.
 * Browser version: the /v1/* routes are served locally by backend.js (WebAssembly). */
import { handle, POOL_SIZE, geotiff, invalidateTiles } from './backend.js';
import { importTile, cacheInfo, clearCache } from './tiles.js';

(() => {
  // ---------------------------------------------------------------- utilitaires
  const $ = (s, r = document) => r.querySelector(s);
  const $$ = (s, r = document) => [...r.querySelectorAll(s)];
  const STORE = 'itm-ui-v1';
  const fmt = (v, d = 1) => (v == null || !isFinite(v)) ? '—' : v.toLocaleString('en-US', { minimumFractionDigits: d, maximumFractionDigits: d });
  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  const uid = () => Date.now().toString(36) + Math.random().toString(36).slice(2, 8);
  const num = (el) => parseFloat(el.value);

  // Palette identique à celle du serveur (faible → fort)
  const RAMP = [[0, [48, 18, 59]], [0.2, [70, 107, 227]], [0.4, [40, 187, 236]], [0.6, [100, 253, 106]], [0.8, [249, 189, 37]], [1, [205, 32, 8]]];
  const LUT = new Uint8ClampedArray(256 * 3);
  for (let k = 0; k < 256; k++) {
    const t = k / 255;
    let i = 0;
    while (i < RAMP.length - 2 && t > RAMP[i + 1][0]) i++;
    const [t0, c0] = RAMP[i], [t1, c1] = RAMP[i + 1];
    const f = (t - t0) / (t1 - t0);
    for (let c = 0; c < 3; c++) LUT[k * 3 + c] = c0[c] + (c1[c] - c0[c]) * f;
  }
  const GRADIENT = 'linear-gradient(to right,' + RAMP.map(([t, c]) => `rgb(${c}) ${t * 100}%`).join(',') + ')';

  const SITE_COLORS = ['#2563eb', '#dc2626', '#16a34a', '#9333ea', '#ea580c', '#0891b2', '#be185d', '#4d7c0f'];
  const BANDS = [
    ['FM broadcast (98 MHz)', 98, 'horizontal'], ['Aviation VHF (125 MHz)', 125], ['Amateur 2 m (145 MHz)', 145],
    ['Marine VHF (156.8 MHz)', 156.8], ['Professional VHF (160 MHz)', 160], ['TETRA (390 MHz)', 390],
    ['Amateur 70 cm (433 MHz)', 433], ['PMR446 (446.1 MHz)', 446.1], ['DVB-T (600 MHz)', 600, 'horizontal'],
    ['LTE 800 (806 MHz)', 806], ['LoRa EU868 (868 MHz)', 868], ['LoRa US915 (915 MHz)', 915], ['GSM 900 (942 MHz)', 942],
    ['GSM / LTE 1800 (1842 MHz)', 1842], ['UMTS / LTE 2100 (2140 MHz)', 2140], ['Wi-Fi 2.4 GHz (2437 MHz)', 2437],
    ['LTE 2600 (2655 MHz)', 2655], ['Wi-Fi 5 GHz (5500 MHz)', 5500],
  ];
  const DEFAULT_RADIO = {
    frequency_mhz: 446.1, polarization: 'vertical', climate: 'continental_temperate', epsilon: 15, sigma: 0.005,
    n0: 301, mdvar: 12, time: 50, location: 50, situation: 50, rx_gain_dbi: 0, default_eirp_dbm: 30, clutter_height_m: 0,
  };
  // Directional antenna: [field, label, default, min, max]; same bounds as the Rust code,
  // except the gain, which is only used here to compute the EIRP.
  const ANTENNA = [
    ['gain_dbi', 'Gain (dBi)', 0, -20, 60],
    ['azimuth_deg', 'Azimuth (°)', 0, 0, 360], ['h_beamwidth_deg', 'Horiz. beam (°)', 65, 1, 180], ['v_beamwidth_deg', 'Vert. beam (°)', 65, 1, 180],
    ['front_back_db', 'Front/back (dB)', 30, 0, 60], ['downtilt_deg', 'Downtilt (°)', 0, -90, 90],
  ];
  const PATTERNS = { directional: 'One lobe', bidirectional: 'Two opposite lobes', omni: 'All azimuths' };
  const makeAntenna = (src = {}) => ({
    ...Object.fromEntries(ANTENNA.map(([k, , def, lo, hi]) => [k, typeof src[k] === 'number' && src[k] >= lo && src[k] <= hi ? src[k] : def])),
    pattern: Object.hasOwn(PATTERNS, src.pattern) ? src.pattern : 'directional',
  });
  // Models: [typical gain (dBi), horizontal polarization? => [pattern, horiz. beam, vert. beam, max attenuation]].
  // Indicative free-space values. A Yagi is narrower in the plane of its elements, so its
  // beamwidths swap with the polarization.
  const beam = (e, h, fb) => horiz => horiz ? ['directional', e, h, fb] : ['directional', h, e, fb];
  const fixed = (...shape) => () => shape;
  const ANTENNA_MODELS = {
    'Dipole λ/2': [2, horiz => horiz ? ['bidirectional', 78, 180, 20] : ['omni', 180, 78, 20]],
    'Vertical λ/4 (ground plane)': [2, fixed('omni', 180, 78, 20)],
    'Short collinear vertical': [6, fixed('omni', 180, 30, 20)],
    'Long collinear vertical': [9, fixed('omni', 180, 14, 20)],
    'HB9CV (2 elements)': [6, beam(68, 120, 15)],
    'Yagi 3 elements': [7.5, beam(62, 90, 18)],
    'Yagi 5 elements': [9.5, beam(52, 68, 18)],
    'Yagi 7 elements': [11.5, beam(45, 52, 20)],
    'Yagi 10 elements': [13, beam(37, 41, 20)],
    'Yagi 15 elements': [15, beam(30, 32, 22)],
    'Log-periodic': [7, beam(65, 100, 20)],
    'Patch': [8, fixed('directional', 70, 70, 20)],
    'Sector panel 65°': [17, fixed('directional', 65, 8, 28)],
    'Sector panel 120°': [15, fixed('directional', 120, 7, 25)],
    'Dish 10°': [25, fixed('directional', 10, 10, 30)],
  };
  const RADIO_RANGES = {
    frequency_mhz: [20, 20000], epsilon: [1, 1000], sigma: [1e-6, 100], n0: [250, 400],
    time: [0.01, 99.99], location: [0.01, 99.99], situation: [0.01, 99.99],
    rx_gain_dbi: [-100, 100], default_eirp_dbm: [-100, 200], clutter_height_m: [0, 100],
  };
  const CLIMATES = ['equatorial', 'continental_subtropical', 'maritime_subtropical', 'desert',
    'continental_temperate', 'maritime_temperate_over_land', 'maritime_temperate_over_sea'];
  const MDVARS = [0, 1, 2, 3, 12, 13, 23];
  /** Keeps only valid radio parameters (also sanitizes an old localStorage state). */
  function sanitizeRadio(src) {
    const r = { ...DEFAULT_RADIO };
    if (!src || typeof src !== 'object') return r;
    for (const [k, [lo, hi]] of Object.entries(RADIO_RANGES)) {
      const v = +src[k];
      if (Number.isFinite(v) && v >= lo && v <= hi) r[k] = v;
    }
    if (src.polarization === 'vertical' || src.polarization === 'horizontal') r.polarization = src.polarization;
    if (CLIMATES.includes(src.climate)) r.climate = src.climate;
    const mdvar = +src.mdvar;
    if (MDVARS.includes(mdvar)) r.mdvar = mdvar;
    return r;
  }
  const QUANTITIES = {
    rx_power: { label: 'Received power', unit: 'dBm', weak: -120, strong: -40 },
    field_strength: { label: 'Field strength', unit: 'dBµV/m', weak: 20, strong: 100 },
    path_loss: { label: 'Path loss', unit: 'dB', weak: 180, strong: 80 },
  };
  const MODE_LABEL = { line_of_sight: 'Line of sight (ITM curve)', diffraction: 'Diffraction', troposcatter: 'Troposcatter', not_set: '—' };
  const GEOM = { line_of_sight: ['Line of sight', 'ok'], single_horizon: ['One obstacle', 'warn'], double_horizon: ['Two horizons', 'bad'] };

  // ---------------------------------------------------------------- état persistant
  let state;
  try { state = JSON.parse(localStorage.getItem(STORE)) || {}; } catch { state = {}; }
  state.sites ??= [];
  state.radio = sanitizeRadio(state.radio || {});
  state.view ??= { center: [46.6, 2.4], zoom: 6 };
  state.sites.forEach(s => {
    if (s.eirp_dbm !== undefined) { s.power_dbm ??= s.eirp_dbm; delete s.eirp_dbm; } // old name
    if (s.antenna) s.antenna = makeAntenna(s.antenna);
  });
  const save = () => { try { localStorage.setItem(STORE, JSON.stringify(state)); } catch { /* stockage indisponible */ } };

  let info = { limits: { max_radius_km: 150, max_grid_side: 6001, max_radials: 7200 } };
  let mode = null;            // null | 'add-site' | 'pick-rx'
  let selectedSite = null;
  let rxPoint = null;         // {lat, lon}
  const layers = [];          // couvertures calculées
  const markers = new Map();  // id de site -> marqueur Leaflet

  // ---------------------------------------------------------------- API
  async function api(path, opts = {}) {
    const r = await handle(path, { headers: { 'content-type': 'application/json' }, ...opts });
    if (!r.ok) {
      let msg = `${r.status} ${r.statusText}`;
      try { const t = await r.text(); try { msg = JSON.parse(t).error || t; } catch { msg = t || msg; } } catch { }
      throw new Error(msg);
    }
    return r;
  }
  function radioParams() {
    const p = state.radio;
    return {
      frequency_mhz: p.frequency_mhz, polarization: p.polarization, climate: p.climate, n0: p.n0,
      epsilon: p.epsilon, sigma: p.sigma, mdvar: +p.mdvar, time: p.time, location: p.location, situation: p.situation,
      rx_gain_dbi: p.rx_gain_dbi, clutter_height_m: p.clutter_height_m,
    };
  }

  function toast(msg, kind = '') {
    const el = document.createElement('div');
    el.className = 'toast ' + kind;
    el.textContent = msg;
    $('#toasts').append(el);
    setTimeout(() => el.remove(), kind === 'error' ? 9000 : 5000);
  }
  function download(blob, name) {
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = name;
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 5000);
  }

  // ---------------------------------------------------------------- carte
  const map = L.map('map', { zoomControl: true }).setView(state.view.center, state.view.zoom);
  const bases = {
    'OpenStreetMap': L.tileLayer('https://tile.openstreetmap.org/{z}/{x}/{y}.png', { maxZoom: 19, attribution: '© OpenStreetMap contributors' }),
    'Terrain (OpenTopoMap)': L.tileLayer('https://{s}.tile.opentopomap.org/{z}/{x}/{y}.png', { maxZoom: 17, attribution: '© OpenStreetMap, SRTM · style © OpenTopoMap (CC-BY-SA)' }),
  };
  bases['OpenStreetMap'].addTo(map);
  L.control.layers(bases, null, { position: 'topright' }).addTo(map);
  L.control.scale({ imperial: false }).addTo(map);
  map.attributionControl.addAttribution('DEM Copernicus GLO-90 © DLR/Airbus, ESA/EU, via <a href="https://opentopography.org">OpenTopography</a>');
  map.on('moveend', () => { const c = map.getCenter(); state.view = { center: [c.lat, c.lng], zoom: map.getZoom() }; save(); });

  function setMode(m) {
    mode = m;
    const b = $('#mode-banner');
    b.hidden = !m;
    b.textContent = m === 'add-site' ? 'Click on the map to place the site — Esc to cancel'
      : m === 'pick-rx' ? 'Click on the map to place the receiver — Esc to cancel' : '';
    map.getContainer().classList.toggle('picking', !!m);
  }
  document.addEventListener('keydown', e => { if (e.key === 'Escape') setMode(null); });

  map.on('click', e => {
    const p = { lat: e.latlng.lat, lon: e.latlng.lng };
    if (mode === 'add-site') { setMode(null); addSite(p); return; }
    if (mode === 'pick-rx') { setMode(null); setRxPoint(p); computeLink(); return; }
    if (e.originalEvent.shiftKey) {
      if (!state.sites.length) { toast('Add a transmitter site first.'); return; }
      showTab('link'); setRxMode('point'); setRxPoint(p); computeLink();
    }
  });

  // ---------------------------------------------------------------- onglets
  function showTab(name) {
    $$('#tabs button').forEach(b => b.classList.toggle('active', b.dataset.tab === name));
    $$('.tab').forEach(s => { s.hidden = s.id !== 'tab-' + name; });
  }
  $$('#tabs button').forEach(b => b.addEventListener('click', () => showTab(b.dataset.tab)));

  // ---------------------------------------------------------------- sites
  function siteIcon(s) {
    const a = s.antenna;
    const w = a && (a.pattern === 'omni' ? 360 : a.h_beamwidth_deg);
    const back = a?.pattern === 'bidirectional' ? ` 180deg, ${s.color} 0 ${180 + w}deg, transparent 0` : '';
    const lobe = a ? `<div class="site-beam" style="background:conic-gradient(from ${a.azimuth_deg - w / 2}deg, ${s.color} ${w}deg, transparent 0${back})"></div>` : '';
    return L.divIcon({ className: '', html: `${lobe}<div class="site-icon${s.id === selectedSite ? ' sel' : ''}" style="background:${s.color}"></div>`, iconSize: [18, 18], iconAnchor: [9, 9] });
  }
  // Recomputes the shape of antennas chosen by model (it depends on the polarization).
  function applyAntennaModels() {
    for (const s of state.sites) {
      const m = ANTENNA_MODELS[s.antenna_model];
      if (!m || !s.antenna) continue;
      const [pattern, h_beamwidth_deg, v_beamwidth_deg, front_back_db] = m[1](state.radio.polarization === 'horizontal');
      Object.assign(s.antenna, { pattern, h_beamwidth_deg, v_beamwidth_deg, front_back_db });
      syncMarker(s);
    }
  }
  // `s.power_dbm` is the power at the antenna input; without an antenna (0 dBi), it is the EIRP.
  const eirp = s => s.power_dbm + (s.antenna?.gain_dbi ?? 0);
  function txParams(s) {
    const { gain_dbi, ...tx_antenna } = s.antenna || {};
    return { eirp_dbm: eirp(s), tx_antenna: s.antenna ? tx_antenna : null };
  }
  function antennaFields(s) {
    const a = s.antenna, opt = (v, label, sel) => `<option value="${esc(v)}"${sel ? ' selected' : ''}>${esc(label)}</option>`;
    const model = a ? s.antenna_model || 'custom' : '';
    const omni = a?.pattern === 'omni';
    return `<label>Antenna</label>
          <select data-f="antenna_model" aria-label="Antenna">${opt('', 'Isotropic (0 dBi)', model === '')}${Object.entries(ANTENNA_MODELS).map(([k, [g]]) =>
            opt(k, `${k} · ~${fmt(g, g % 1 ? 1 : 0)} dBi`, model === k)).join('')}${opt('custom', 'Custom', model === 'custom')}</select>
          ${a ? `<div class="card-fields">
            <div><label>Pattern</label><select data-f="pattern" aria-label="Pattern">${Object.entries(PATTERNS).map(([k, l]) => opt(k, l, a.pattern === k)).join('')}</select></div>
            ${ANTENNA.filter(([k]) => !omni || (k !== 'azimuth_deg' && k !== 'h_beamwidth_deg')).map(([k, l, , lo, hi]) => {
              const label = k === 'front_back_db' && a.pattern !== 'directional' ? 'Max atten. (dB)' : l;
              return `<div><label>${label}</label><input type="number" data-f="${k}" aria-label="${label}" value="${a[k]}" min="${lo}" max="${hi}" step="any"></div>`;
            }).join('')}
          </div>
          <p class="hint"><b>Max EIRP: ${fmt(eirp(s))} dBm</b> (power + gain; deduct cable losses from the power). Typical values, to adjust with the antenna datasheet.</p>` : ''}`;
  }
  function syncMarker(s) {
    let m = markers.get(s.id);
    if (!m) {
      m = L.marker([s.lat, s.lon], { draggable: true, icon: siteIcon(s), zIndexOffset: 1000 }).addTo(map);
      m.bindTooltip(esc(s.name), { permanent: true, direction: 'right', offset: [10, 0], className: 'site-label' });
      m.on('dragend', () => {
        const ll = m.getLatLng();
        Object.assign(s, { lat: ll.lat, lon: ll.lng });
        save(); renderSites();
      });
      m.on('click', () => { selectSite(s.id); showTab('sites'); });
      markers.set(s.id, m);
    }
    m.setLatLng([s.lat, s.lon]);
    m.setIcon(siteIcon(s));
    m.setTooltipContent(esc(s.name));
  }
  function addSite(p, extra = {}) {
    const n = state.sites.length;
    const s = { id: uid(), name: `Site ${n + 1}`, lat: p.lat, lon: p.lon, height_m: 20, power_dbm: state.radio.default_eirp_dbm, color: SITE_COLORS[n % SITE_COLORS.length], ...extra };
    state.sites.push(s);
    save(); selectSite(s.id);
    toast(`${s.name} added.`, 'ok');
  }
  function selectSite(id) {
    selectedSite = id;
    state.sites.forEach(syncMarker);
    renderSites();
    const el = $(`#site-list li[data-id="${id}"]`);
    el?.scrollIntoView({ block: 'nearest' });
  }
  function deleteSite(id) {
    const s = state.sites.find(x => x.id === id);
    if (!s || !confirm(`Delete “${s.name}”?`)) return;
    state.sites = state.sites.filter(x => x.id !== id);
    markers.get(id)?.remove(); markers.delete(id);
    save(); renderSites();
  }
  function renderSites() {
    const ul = $('#site-list');
    if (!state.sites.length) {
      ul.innerHTML = '<li class="empty">No sites. Add a transmitter on the map.</li>';
    } else {
      ul.innerHTML = state.sites.map(s => `
        <li data-id="${s.id}" class="${s.id === selectedSite ? 'selected' : ''}">
          <div class="card-head"><span class="swatch" style="background:${s.color}"></span>
            <input class="name" data-f="name" value="${esc(s.name)}" aria-label="Site name"></div>
          <div class="mono muted">${s.lat.toFixed(5)}, ${s.lon.toFixed(5)}</div>
          <div class="card-fields">
            <div><label>Height (m)</label><input type="number" data-f="height_m" value="${s.height_m}" min="0.5" max="3000" step="0.5"></div>
            <div><label>Power (dBm)</label><input type="number" data-f="power_dbm" value="${s.power_dbm}" step="0.1"></div>
            <div><label>Colour</label><input type="color" data-f="color" value="${s.color}"></div>
          </div>
          ${antennaFields(s)}
          <div class="card-actions small">
            <button data-a="center">Centre</button><button data-a="link">Link</button>
            <button data-a="coverage">Coverage</button><button data-a="delete" class="danger">Delete</button>
          </div>
        </li>`).join('');
    }
    for (const sel of ['#link-tx', '#link-rx-sitesel', '#cov-site']) {
      const el = $(sel), prev = el.value;
      el.innerHTML = state.sites.map(s => `<option value="${s.id}">${esc(s.name)}</option>`).join('') || '<option value="">(no site)</option>';
      if (state.sites.some(s => s.id === prev)) el.value = prev;
      else if (selectedSite && sel !== '#link-rx-sitesel') el.value = selectedSite;
    }
    updateEstimate();
  }
  $('#site-list').addEventListener('change', e => {
    const li = e.target.closest('li[data-id]'), f = e.target.dataset.f;
    if (!li || !f) return;
    const s = state.sites.find(x => x.id === li.dataset.id);
    let v = e.target.value;
    if (f === 'height_m' || f === 'power_dbm') { v = parseFloat(v); if (!isFinite(v)) return; }
    const ant = ANTENNA.find(a => a[0] === f);
    if (f === 'antenna_model') {
      s.antenna = v ? s.antenna || makeAntenna() : null;
      s.antenna_model = Object.hasOwn(ANTENNA_MODELS, v) ? v : null;
      if (s.antenna_model) s.antenna.gain_dbi = ANTENNA_MODELS[v][0];
      applyAntennaModels();
    } else if (f === 'pattern') { s.antenna.pattern = v; s.antenna_model = null; }
    else if (ant) {
      v = parseFloat(v);
      if (v >= ant[3] && v <= ant[4]) {
        s.antenna[f] = v;
        if (!['azimuth_deg', 'downtilt_deg', 'gain_dbi'].includes(f)) s.antenna_model = null; // shape changed
      } else toast(`${ant[1]}: between ${ant[3]} and ${ant[4]}.`, 'error');
    } else s[f] = v;
    save(); syncMarker(s); renderSites();
  });
  $('#site-list').addEventListener('click', e => {
    const li = e.target.closest('li[data-id]');
    if (!li) return;
    const id = li.dataset.id, a = e.target.dataset.a, s = state.sites.find(x => x.id === id);
    if (!a) { if (selectedSite !== id && !['INPUT', 'SELECT', 'OPTION'].includes(e.target.tagName)) selectSite(id); return; }
    if (a === 'center') map.setView([s.lat, s.lon], Math.max(map.getZoom(), 12));
    if (a === 'delete') deleteSite(id);
    if (a === 'link') { $('#link-tx').value = id; showTab('link'); }
    if (a === 'coverage') { $('#cov-site').value = id; showTab('coverage'); updateEstimate(); }
  });
  $('#btn-add-site').addEventListener('click', () => setMode(mode === 'add-site' ? null : 'add-site'));
  $('#btn-export-sites').addEventListener('click', () => {
    download(new Blob([JSON.stringify({ format: 'itm-sites', version: 1, sites: state.sites, radio: state.radio }, null, 2)], { type: 'application/json' }), 'itm-sites.json');
  });
  $('#file-import').addEventListener('change', async e => {
    const f = e.target.files[0];
    e.target.value = '';
    if (!f) return;
    try {
      const j = JSON.parse(await f.text());
      const list = Array.isArray(j) ? j : j.sites;
      if (!Array.isArray(list)) throw new Error('file has no "sites" list');
      let n = 0, skipped = 0;
      for (const s of list) {
        if (!s || typeof s !== 'object') { skipped++; continue; }
        const lat = +s.lat, lon = +s.lon;
        if (!Number.isFinite(lat) || !Number.isFinite(lon) || Math.abs(lat) > 85 || Math.abs(lon) > 180) {
          skipped++;
          continue;
        }
        const height = +s.height_m, power = +(s.power_dbm ?? s.eirp_dbm); // old name
        state.sites.push({
          id: uid(), name: String(s.name || `Site ${state.sites.length + 1}`), lat, lon,
          height_m: Number.isFinite(height) ? Math.min(3000, Math.max(0.5, height)) : 20,
          power_dbm: Number.isFinite(power) ? Math.min(200, Math.max(-100, power)) : state.radio.default_eirp_dbm,
          color: /^#[0-9a-f]{6}$/i.test(s.color) ? s.color : SITE_COLORS[state.sites.length % SITE_COLORS.length],
          antenna: s.antenna ? makeAntenna(s.antenna) : null,
          antenna_model: Object.hasOwn(ANTENNA_MODELS, s.antenna_model) ? s.antenna_model : null,
        });
        n++;
      }
      if (j.radio && confirm('The file also contains radio parameters. Apply them?')) {
        state.radio = sanitizeRadio(j.radio);
        loadRadioForm();
      }
      applyAntennaModels();
      save(); state.sites.forEach(syncMarker); renderSites();
      toast(`${n} site(s) imported.${skipped ? ` ${skipped} skipped (invalid coordinates).` : ''}`, skipped ? '' : 'ok');
      if (n) map.fitBounds(L.latLngBounds(state.sites.map(s => [s.lat, s.lon])).pad(0.2));
    } catch (err) { toast('Import failed: ' + err.message, 'error'); }
  });

  // ---------------------------------------------------------------- liaison
  let rxMode = 'point', rxMarker = null, linkLine = null, profileCursor = null, profile = null;
  function setRxMode(m) {
    rxMode = m;
    $$('#link-rx-mode button').forEach(b => b.classList.toggle('active', b.dataset.v === m));
    $('#link-rx-point').hidden = m !== 'point';
    $('#link-rx-site').hidden = m !== 'site';
  }
  $$('#link-rx-mode button').forEach(b => b.addEventListener('click', () => setRxMode(b.dataset.v)));
  function setRxPoint(p) {
    rxPoint = p;
    $('#rx-coords').textContent = `${p.lat.toFixed(5)}, ${p.lon.toFixed(5)}`;
    const icon = L.divIcon({ className: '', html: '<div class="rx-icon"></div>', iconSize: [12, 12], iconAnchor: [6, 6] });
    if (!rxMarker) {
      rxMarker = L.marker([p.lat, p.lon], { icon, draggable: true }).addTo(map);
      rxMarker.on('dragend', () => { const ll = rxMarker.getLatLng(); setRxPoint({ lat: ll.lat, lon: ll.lng }); computeLink(); });
    } else rxMarker.setLatLng([p.lat, p.lon]);
  }
  $('#btn-pick-rx').addEventListener('click', () => setMode('pick-rx'));

  async function computeLink() {
    const tx = state.sites.find(s => s.id === $('#link-tx').value);
    if (!tx) { toast('Choose a transmitter site (Sites tab).', 'error'); return; }
    let rx;
    if (rxMode === 'site') {
      const s = state.sites.find(x => x.id === $('#link-rx-sitesel').value);
      if (!s || s.id === tx.id) { toast('Choose a receiver other than the transmitter.', 'error'); return; }
      rx = { lat: s.lat, lon: s.lon };
    } else {
      if (!rxPoint) { setMode('pick-rx'); return; }
      rx = rxPoint;
    }
    const hr = num($('#link-rx-h'));
    const body = { ...radioParams(), tx: { lat: tx.lat, lon: tx.lon, height_m: tx.height_m }, rx: { ...rx, height_m: hr }, ...txParams(tx), include_profile: true };
    const btn = $('#btn-link');
    btn.disabled = true;
    btn.innerHTML = '<span class="spinner"></span> Computing…';
    try {
      const j = await (await api('/v1/p2p', { method: 'POST', body: JSON.stringify(body) })).json();
      linkLine?.remove();
      linkLine = L.polyline(greatCircle(tx, rx, 64), { color: tx.color, weight: 3, opacity: 0.85, dashArray: '6 4' }).addTo(map);
      profile = { elev: j.profile.elevations_m, top: j.profile.obstacles_m, step: j.profile.step_m, ht: tx.height_m, hr, f: body.frequency_mhz, clutter: body.clutter_height_m, tx, rx, gamma_e: j.intermediate?.gamma_e };
      const clr = fresnelClearance(profile);
      renderLinkResult(j, tx, clr);
      openProfile();
    } catch (err) {
      toast('Link: ' + err.message, 'error');
    } finally {
      btn.disabled = false;
      btn.textContent = 'Compute the link';
    }
  }
  $('#btn-link').addEventListener('click', computeLink);

  function renderLinkResult(j, tx, clr) {
    const [gLabel, gCls] = GEOM[j.path_geometry] || [j.path_geometry, ''];
    const fCls = clr.min >= 0.6 ? 'ok' : clr.min >= 0 ? 'warn' : 'bad';
    const head = j.rx_power_dbm != null
      ? `<div class="muted">Received power</div><div class="v">${fmt(j.rx_power_dbm)} dBm</div><div class="muted">Max EIRP ${fmt(eirp(tx))} dBm · RX gain ${fmt(state.radio.rx_gain_dbi)} dBi</div>`
      : `<div class="muted">Path loss</div><div class="v">${fmt(j.path_loss_db)} dB</div>`;
    $('#link-result').innerHTML = `
      <div class="result">
        <div class="big">${head}</div>
        <table>
          <tr><td>Distance</td><td>${fmt(j.distance_km, 2)} km</td></tr>
          <tr><td>Bearing</td><td>${fmt(j.bearing_deg)}°</td></tr>
          <tr><td>ITM path loss</td><td>${fmt(j.path_loss_db)} dB</td></tr>
          <tr><td>Free space</td><td>${fmt(j.free_space_loss_db)} dB</td></tr>
          <tr><td>Excess loss</td><td>${fmt(j.excess_loss_db)} dB</td></tr>
          <tr><td>Departure angle</td><td>${fmt(j.departure_angle_deg)}°</td></tr>
          ${j.tx_antenna_attenuation_db != null ? `<tr><td>TX antenna attenuation</td><td>${fmt(j.tx_antenna_attenuation_db)} dB</td></tr>` : ''}
          <tr><td>Field strength</td><td>${fmt(j.field_strength_dbuvm)} dBµV/m</td></tr>
          <tr><td>Path geometry</td><td><span class="badge ${gCls}">${gLabel}</span></td></tr>
          <tr><td>Min. Fresnel clearance</td><td><span class="badge ${fCls}">${clr.min < 0 ? 'Obstructed' : fmt(clr.min * 100, 0) + ' % F1'}</span></td></tr>
          <tr><td>ITM mode</td><td>${MODE_LABEL[j.mode] || j.mode}</td></tr>
          <tr><td>TX / RX ground elevation</td><td>${fmt(j.tx_ground_m, 0)} / ${fmt(j.rx_ground_m, 0)} m</td></tr>
          <tr><td>Terrain irregularity Δh</td><td>${fmt(j.intermediate.delta_h_m, 0)} m</td></tr>
        </table>
        ${j.warnings.messages.length ? `<div class="warnings">⚠ ${j.warnings.messages.map(esc).join('<br>⚠ ')}</div>` : ''}
      </div>`;
  }

  // Grand cercle (pour tracer la liaison et positionner le curseur du profil)
  function interp(a, b, f) {
    const r = Math.PI / 180, p1 = a.lat * r, l1 = a.lon * r, p2 = b.lat * r, l2 = b.lon * r;
    const d = 2 * Math.asin(Math.sqrt(Math.sin((p2 - p1) / 2) ** 2 + Math.cos(p1) * Math.cos(p2) * Math.sin((l2 - l1) / 2) ** 2));
    if (d < 1e-12) return [a.lat, a.lon];
    const A = Math.sin((1 - f) * d) / Math.sin(d), B = Math.sin(f * d) / Math.sin(d);
    const x = A * Math.cos(p1) * Math.cos(l1) + B * Math.cos(p2) * Math.cos(l2);
    const y = A * Math.cos(p1) * Math.sin(l1) + B * Math.cos(p2) * Math.sin(l2);
    const z = A * Math.sin(p1) + B * Math.sin(p2);
    return [Math.atan2(z, Math.hypot(x, y)) / r, Math.atan2(y, x) / r];
  }
  const greatCircle = (a, b, n) => Array.from({ length: n + 1 }, (_, i) => interp(a, b, i / n));

  // ---------------------------------------------------------------- terrain profile
  const RE_EFF_DEFAULT = 6371000 * 4 / 3;
  function profileSeries(p) {
    const n = p.elev.length - 1, D = n * p.step, lambda = 299.792458 / p.f;
    const z0 = p.elev[0] + p.ht, z1 = p.elev[n] + p.hr;
    const re = p.gamma_e > 0 ? 1 / p.gamma_e : RE_EFF_DEFAULT;
    const xs = [], ground = [], ter = [], los = [], r1 = [];
    for (let i = 0; i <= n; i++) {
      const x = i * p.step;
      xs.push(x);
      const bulge = x * (D - x) / (2 * re);
      ground.push(p.elev[i] + bulge);
      ter.push(p.top[i] + bulge);
      los.push(z0 + (z1 - z0) * x / D);
      r1.push(Math.sqrt(lambda * x * (D - x) / D));
    }
    return { xs, ground, ter, los, r1, D, n };
  }
  function fresnelClearance(p) {
    const s = profileSeries(p);
    let min = Infinity, at = 0;
    for (let i = 1; i < s.n; i++) {
      if (s.r1[i] <= 0) continue;
      const c = (s.los[i] - s.ter[i]) / s.r1[i];
      if (c < min) { min = c; at = s.xs[i]; }
    }
    return { min: isFinite(min) ? min : 1, at };
  }
  function openProfile() {
    $('#profile-panel').hidden = false;
    $('#mapwrap').classList.add('with-profile');
    map.invalidateSize();
    drawProfile();
  }
  $('#btn-profile-close').addEventListener('click', () => {
    $('#profile-panel').hidden = true;
    $('#mapwrap').classList.remove('with-profile');
    profileCursor?.remove(); profileCursor = null;
    map.invalidateSize();
  });
  function niceStep(range, target) {
    const raw = range / target, p = 10 ** Math.floor(Math.log10(raw)), m = raw / p;
    return (m < 1.5 ? 1 : m < 3 ? 2 : m < 7 ? 5 : 10) * p;
  }
  function drawProfile(hoverX) {
    if (!profile) return;
    const cv = $('#profile'), dpr = window.devicePixelRatio || 1;
    const W = cv.clientWidth, H = cv.clientHeight;
    if (!W || !H) return;
    cv.width = W * dpr; cv.height = H * dpr;
    const ctx = cv.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, W, H);
    const s = profileSeries(profile);
    const pad = { l: 52, r: 14, t: 10, b: 26 };
    let ymin = Infinity, ymax = -Infinity;
    for (let i = 0; i <= s.n; i++) {
      ymin = Math.min(ymin, s.ground[i], s.los[i] - s.r1[i]);
      ymax = Math.max(ymax, s.ter[i], s.los[i] + s.r1[i]);
    }
    const span = Math.max(ymax - ymin, 10);
    ymin -= span * 0.08; ymax += span * 0.08;
    const X = x => pad.l + (x / s.D) * (W - pad.l - pad.r);
    const Y = y => pad.t + (1 - (y - ymin) / (ymax - ymin)) * (H - pad.t - pad.b);
    // grille
    ctx.font = '11px system-ui, sans-serif'; ctx.fillStyle = '#6b7280'; ctx.strokeStyle = '#eef1f4'; ctx.lineWidth = 1;
    const ys = niceStep(ymax - ymin, 5);
    for (let y = Math.ceil(ymin / ys) * ys; y <= ymax; y += ys) {
      ctx.beginPath(); ctx.moveTo(pad.l, Y(y)); ctx.lineTo(W - pad.r, Y(y)); ctx.stroke();
      ctx.textAlign = 'right'; ctx.fillText(`${Math.round(y)} m`, pad.l - 6, Y(y) + 4);
    }
    const xsStep = niceStep(s.D / 1000, 8);
    for (let x = 0; x <= s.D / 1000 + 1e-9; x += xsStep) {
      ctx.beginPath(); ctx.moveTo(X(x * 1000), pad.t); ctx.lineTo(X(x * 1000), H - pad.b); ctx.stroke();
      ctx.textAlign = 'center'; ctx.fillText(`${+x.toFixed(2)} km`, X(x * 1000), H - 8);
    }
    // zone de Fresnel
    ctx.beginPath();
    for (let i = 0; i <= s.n; i++) ctx[i ? 'lineTo' : 'moveTo'](X(s.xs[i]), Y(s.los[i] + s.r1[i]));
    for (let i = s.n; i >= 0; i--) ctx.lineTo(X(s.xs[i]), Y(s.los[i] - s.r1[i]));
    ctx.closePath(); ctx.fillStyle = 'rgba(37,99,235,.10)'; ctx.fill();
    ctx.strokeStyle = 'rgba(37,99,235,.45)'; ctx.setLineDash([4, 3]); ctx.stroke(); ctx.setLineDash([]);
    // clutter (green), then the terrain over it
    for (const [ys, fill, line] of [...(profile.clutter ? [[s.ter, '#a9c99a', '#5b8a50']] : []), [s.ground, '#c8b99a', '#8a7650']]) {
      ctx.beginPath(); ctx.moveTo(X(0), H - pad.b);
      for (let i = 0; i <= s.n; i++) ctx.lineTo(X(s.xs[i]), Y(ys[i]));
      ctx.lineTo(X(s.D), H - pad.b); ctx.closePath();
      ctx.fillStyle = fill; ctx.fill(); ctx.strokeStyle = line; ctx.stroke();
    }
    // obstructions (terrain dans 60 % de F1)
    ctx.fillStyle = 'rgba(220,38,38,.75)';
    for (let i = 1; i < s.n; i++) {
      if (s.ter[i] > s.los[i] - 0.6 * s.r1[i]) ctx.fillRect(X(s.xs[i]) - 1, Y(s.ter[i]) - 1, Math.max(2, X(profile.step) - X(0)), 3);
    }
    // ligne de visée et antennes
    ctx.strokeStyle = '#1d4ed8'; ctx.lineWidth = 1.5;
    ctx.beginPath(); ctx.moveTo(X(0), Y(s.los[0])); ctx.lineTo(X(s.D), Y(s.los[s.n])); ctx.stroke();
    ctx.strokeStyle = '#111'; ctx.lineWidth = 2;
    ctx.beginPath(); ctx.moveTo(X(0), Y(s.ter[0])); ctx.lineTo(X(0), Y(s.los[0])); ctx.moveTo(X(s.D), Y(s.ter[s.n])); ctx.lineTo(X(s.D), Y(s.los[s.n])); ctx.stroke();
    // curseur
    if (hoverX != null) {
      const i = Math.max(0, Math.min(s.n, Math.round(hoverX / profile.step)));
      const x = X(s.xs[i]);
      ctx.strokeStyle = 'rgba(0,0,0,.4)'; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(x, pad.t); ctx.lineTo(x, H - pad.b); ctx.stroke();
      const clr = s.r1[i] > 0 ? (s.los[i] - s.ter[i]) / s.r1[i] * 100 : null;
      const lines = [`${fmt(s.xs[i] / 1000, 2)} km`, `ground ${fmt(profile.elev[i], 0)} m`, `LOS ${fmt(s.los[i], 0)} m`, clr == null ? '' : `F1 ${fmt(clr, 0)} %`].filter(Boolean);
      const bw = 112, bh = lines.length * 15 + 8, bx = x + 8 + bw > W ? x - bw - 8 : x + 8;
      ctx.fillStyle = 'rgba(255,255,255,.95)'; ctx.strokeStyle = '#dfe3e8';
      ctx.fillRect(bx, pad.t + 4, bw, bh); ctx.strokeRect(bx, pad.t + 4, bw, bh);
      ctx.fillStyle = '#1d2430'; ctx.textAlign = 'left';
      lines.forEach((l, k) => ctx.fillText(l, bx + 6, pad.t + 18 + k * 15));
      const ll = interp(profile.tx, profile.rx, s.xs[i] / s.D);
      if (!profileCursor) profileCursor = L.circleMarker(ll, { radius: 5, color: '#111', weight: 2, fillColor: '#fff', fillOpacity: 1 }).addTo(map);
      else profileCursor.setLatLng(ll);
    }
  }
  $('#profile').addEventListener('mousemove', e => {
    if (!profile) return;
    const r = e.currentTarget.getBoundingClientRect();
    const D = (profile.elev.length - 1) * profile.step;
    const f = (e.clientX - r.left - 52) / (r.width - 52 - 14);
    drawProfile(Math.max(0, Math.min(1, f)) * D);
  });
  $('#profile').addEventListener('mouseleave', () => { drawProfile(); profileCursor?.remove(); profileCursor = null; });
  new ResizeObserver(() => drawProfile()).observe($('#profile'));

  // ---------------------------------------------------------------- couverture
  let covAbort = null;
  // Même géométrie que le serveur : grille calée sur les pixels GLO-90 (3" en latitude).
  const M_PER_DEG = 6371008.8 * Math.PI / 180;
  function glo90PixelDeg(lat) {
    const a = Math.abs(lat);
    const cols = a < 50 ? 1200 : a < 60 ? 800 : a < 70 ? 600 : a < 80 ? 400 : a < 85 ? 240 : 120;
    return [1 / 1200, 1 / cols];
  }
  function gridGeometry(lat, R, ds) {
    const [dlat0, dlon0] = glo90PixelDeg(lat);
    const dy = dlat0 * ds * M_PER_DEG, dx = dlon0 * ds * M_PER_DEG * Math.max(Math.cos(lat * Math.PI / 180), 0.01);
    const nLat = Math.ceil(R / dy), nLon = Math.ceil(R / dx);
    const radials = Math.min(Math.max(Math.ceil(2 * Math.PI * R / Math.min(dx, dy)), 8), info.limits.max_radials || 7200);
    return { w: 2 * nLon + 1, h: 2 * nLat + 1, dx, dy, radials, steps: nLat };
  }
  function updateEstimate() {
    const R = num($('#cov-radius')) * 1000, ds = +$('#cov-ds').value, lim = info.limits;
    const site = state.sites.find(s => s.id === $('#cov-site').value);
    const el = $('#cov-estimate'), btn = $('#btn-coverage');
    let err = '';
    if (!site) err = 'Add a site first.';
    else if (!(R > 0) || R / 1000 > lim.max_radius_km) err = `Radius: 1 to ${lim.max_radius_km} km.`;
    const g = site && !err ? gridGeometry(site.lat, R, ds) : null;
    if (!err && Math.max(g.w, g.h) > lim.max_grid_side) err = `Grid too large (${g.w} × ${g.h} px, max ${lim.max_grid_side}). Reduce the radius or pick a preview grid.`;
    if (err) { el.textContent = err; el.style.color = 'var(--danger)'; btn.disabled = true; return; }
    // Bilinéaire : ITM à tous les pas de chaque radiale. Par pixel : au plus un appel par
    // pixel du disque (un peu moins en bordure, où les radiales sont plus serrées que les pixels).
    const allSteps = g.radials * (g.steps - 1);
    const calls = $('#cov-interp').value === 'bilinear' ? allSteps : Math.min(allSteps, Math.PI * R * R / (g.dx * g.dy));
    el.style.color = '';
    el.textContent = `Pixel ${fmt(g.dy, 0)} × ${fmt(g.dx, 0)} m · grid ${g.w} × ${g.h} px · ${g.radials} radials · ~${calls >= 1e6 ? fmt(calls / 1e6, 1) + ' M' : fmt(calls / 1e3, 0) + ' k'} ITM calls`;
    btn.disabled = !!covAbort;
  }
  ['#cov-radius', '#cov-ds', '#cov-site', '#cov-interp'].forEach(s => $(s).addEventListener('input', updateEstimate));

  const mercY = lat => Math.log(Math.tan(Math.PI / 4 + lat * Math.PI / 360));
  const invMercY = y => (2 * Math.atan(Math.exp(y)) - Math.PI / 2) * 180 / Math.PI;

  // Colorise la grille (EPSG:4326, lignes linéaires en latitude) en la reprojetant
  // ligne par ligne en Web Mercator pour un calage exact sous Leaflet.
  const MAX_CANVAS_PIXELS = 16_000_000; // Safari / iOS limit canvas area (about 16 M px)
  const MAX_CANVAS_SIDE = 4096;
  function renderLayer(ly) {
    const { width: W, height: H, data, bounds: b } = ly;
    const cv = ly.canvas || (ly.canvas = document.createElement('canvas'));
    // Full-resolution GeoTIFF export is unaffected; the screen overlay is
    // downsampled when the grid exceeds the platform canvas limits.
    const scale = Math.min(1, MAX_CANVAS_SIDE / W, MAX_CANVAS_SIDE / H, Math.sqrt(MAX_CANVAS_PIXELS / (W * H)));
    const CW = Math.max(1, Math.round(W * scale)), CH = Math.max(1, Math.round(H * scale));
    ly.display_scale = scale;
    cv.width = CW; cv.height = CH;
    const ctx = cv.getContext('2d'), img = ctx.createImageData(CW, CH), px = img.data;
    const yN = mercY(b.north), yS = mercY(b.south), dlat = (b.north - b.south) / H, span = ly.strong - ly.weak;
    for (let j = 0; j < CH; j++) {
      const lat = invMercY(yN - (j + 0.5) * (yN - yS) / CH);
      const r = Math.min(H - 1, Math.max(0, Math.floor((b.north - lat) / dlat)));
      const src = r * W, dst = j * CW * 4;
      for (let i = 0; i < CW; i++) {
        const c = Math.min(W - 1, Math.floor((i + 0.5) * W / CW));
        const v = data[src + c], o = dst + i * 4;
        const t = (v - ly.weak) / span;
        if (!(t >= 0)) { px[o + 3] = 0; continue; } // NaN ou sous le seuil : transparent
        const k = (t >= 1 ? 255 : (t * 255) | 0) * 3;
        px[o] = LUT[k]; px[o + 1] = LUT[k + 1]; px[o + 2] = LUT[k + 2]; px[o + 3] = 255;
      }
    }
    ctx.putImageData(img, 0, 0);
    cv.toBlob(blob => {
      const url = URL.createObjectURL(blob), old = ly.url;
      ly.url = url;
      if (ly.overlay) ly.overlay.setUrl(url);
      else {
        ly.overlay = L.imageOverlay(url, [[b.south, b.west], [b.north, b.east]], { opacity: ly.opacity, interactive: false });
        if (ly.visible) ly.overlay.addTo(map);
      }
      if (old) setTimeout(() => URL.revokeObjectURL(old), 1000);
    });
  }

  // Georeferenced PNG export: rows linear in latitude (EPSG:4326), without the Web Mercator
  // reprojection used only for the Leaflet display.
  function exportCoveragePng(ly) {
    const { width: W, height: H, data, bounds: b } = ly;
    const tooLarge = () => toast('PNG: grid too large for this browser. Use GeoTIFF or a preview grid.', 'error');
    const cv = document.createElement('canvas');
    cv.width = W; cv.height = H;
    const ctx = cv.getContext('2d');
    if (!ctx) { tooLarge(); return; }
    const img = ctx.createImageData(W, H), px = img.data, span = ly.strong - ly.weak;
    for (let i = 0; i < W * H; i++) {
      const t = (data[i] - ly.weak) / span, o = i * 4;
      if (!(t >= 0)) continue; // NaN or below the threshold: transparent
      const k = (t >= 1 ? 255 : (t * 255) | 0) * 3;
      px[o] = LUT[k]; px[o + 1] = LUT[k + 1]; px[o + 2] = LUT[k + 2]; px[o + 3] = 255;
    }
    ctx.putImageData(img, 0, 0);
    const base = `coverage_${ly.site}_${ly.quantity}`;
    const dx = (b.east - b.west) / W, dy = (b.north - b.south) / H;
    // World file: pixel size, then the centre of pixel (0,0), north-west corner.
    const pgw = [dx, 0, 0, -dy, b.west + dx / 2, b.north - dy / 2].join('\n') + '\n';
    cv.toBlob(bl => {
      if (!bl) { tooLarge(); return; }
      download(bl, `${base}.png`);
      download(new Blob([pgw], { type: 'text/plain' }), `${base}.pgw`);
    });
  }

  async function computeCoverage() {
    const site = state.sites.find(s => s.id === $('#cov-site').value);
    if (!site) return;
    const output = $('#cov-output').value, q = QUANTITIES[output];
    const body = {
      ...radioParams(), tx: { lat: site.lat, lon: site.lon, height_m: site.height_m }, rx_height_m: num($('#cov-rx-h')),
      radius_km: num($('#cov-radius')), downsample: +$('#cov-ds').value, interp: $('#cov-interp').value, fast: +$('#cov-fast').value, output, ...txParams(site), format: 'f32',
    };
    // ITM leaves its domain (horizon > 200 mrad) when an antenna is buried too deep: 18 m at the 93 m step.
    const maxBuried = 18 * body.downsample;
    const buried = body.clutter_height_m - Math.min(site.height_m, body.rx_height_m);
    if (buried > maxBuried) toast(`Clutter ${fmt(buried, 0)} m above an antenna: outside ITM's domain, unreliable result over land. Keep it under ${maxBuried} m.`, 'error');
    covAbort = new AbortController();
    const btn = $('#btn-coverage'), t0 = performance.now();
    btn.disabled = true;
    $('#btn-cov-cancel').hidden = false;
    let progress = 'Computing…';
    const tick = setInterval(() => { btn.innerHTML = `<span class="spinner"></span> ${progress} · ${((performance.now() - t0) / 1000).toFixed(0)} s`; }, 250);
    try {
      const onProgress = p => {
        progress = p.phase === 'tiles'
          ? `Tiles ${p.done}/${p.total}${p.downloads ? ` (${p.downloads} downloaded)` : ''}`
          : `ITM ${Math.round(100 * p.done / Math.max(1, p.total))} %`;
      };
      const r = await api('/v1/coverage', { method: 'POST', body: JSON.stringify(body), signal: covAbort.signal, onProgress });
      const [west, south, east, north] = r.headers.get('x-bounds').split(',').map(Number);
      const W = +r.headers.get('x-width'), H = +r.headers.get('x-height');
      const stats = JSON.parse(r.headers.get('x-coverage-stats') || '{}');
      const data = new Float32Array(await r.arrayBuffer());
      if (data.length !== W * H) throw new Error('incomplete response');
      let min = Infinity, max = -Infinity;
      for (const v of data) if (v === v) { if (v < min) min = v; if (v > max) max = v; }
      const ly = {
        id: uid(), name: `${site.name} · ${fmt(state.radio.frequency_mhz, 1)} MHz · ${body.radius_km} km${site.antenna && output !== 'path_loss' ? ` · ${site.antenna_model || 'custom antenna'}${site.antenna.pattern === 'omni' ? '' : ` · az. ${fmt(site.antenna.azimuth_deg, 0)}°`}` : ''}${body.clutter_height_m ? ` · clutter ${body.clutter_height_m} m` : ''}${body.downsample > 1 ? ' · preview ×' + body.downsample : ''}`, site: site.name, color: site.color,
        req: body, quantity: output, unit: q.unit, bounds: { west, south, east, north }, width: W, height: H, data,
        weak: q.weak, strong: q.strong, opacity: 0.7, visible: true, min, max, stats, secs: (performance.now() - t0) / 1000,
      };
      layers.unshift(ly);
      renderLayer(ly);
      renderLayers();
      toast(`Coverage computed: ${fmt(stats.itm_calls / 1e6, 2)} M ITM calls in ${fmt(ly.secs, 1)} s.`, 'ok');
    } catch (err) {
      if (err.name === 'AbortError') toast('Computation cancelled.');
      else toast('Coverage: ' + err.message, 'error');
    } finally {
      clearInterval(tick);
      covAbort = null;
      btn.textContent = 'Compute coverage';
      $('#btn-cov-cancel').hidden = true;
      updateEstimate();
    }
  }
  $('#btn-coverage').addEventListener('click', computeCoverage);
  $('#btn-cov-cancel').addEventListener('click', () => covAbort?.abort());

  function renderLayers() {
    const ul = $('#layer-list');
    if (!layers.length) { ul.innerHTML = '<li class="empty">No coverage computed yet.</li>'; return; }
    ul.innerHTML = layers.map(ly => `
      <li data-id="${ly.id}">
        <div class="card-head"><input type="checkbox" data-a="visible" ${ly.visible ? 'checked' : ''} title="Show">
          <span class="swatch" style="background:${ly.color}"></span><strong>${esc(ly.name)}</strong></div>
        <div class="legend" style="background:${GRADIENT}"></div>
        <div class="legend-labels"><span>${fmt(ly.weak, 0)}</span><span>${QUANTITIES[ly.quantity].label} (${ly.unit})</span><span>${fmt(ly.strong, 0)}</span></div>
        <div class="layer-ctrl">
          <span>Opacity</span><input type="range" data-a="opacity" min="0" max="1" step="0.05" value="${ly.opacity}">
          <span>Palette</span><div class="pair"><input type="number" data-a="weak" value="${ly.weak}" step="1" title="Low value (below: transparent)"><input type="number" data-a="strong" value="${ly.strong}" step="1" title="High value"></div>
        </div>
        <div class="hint">Values ${fmt(ly.min, 1)} to ${fmt(ly.max, 1)} ${ly.unit} · ${ly.width}×${ly.height} px · ${fmt(ly.secs, 1)} s</div>
        <div class="card-actions small">
          <button data-a="zoom">Zoom</button><button data-a="geotiff">GeoTIFF</button><button data-a="png" title="EPSG:4326 PNG + .pgw world file">PNG</button>
          <button data-a="delete" class="danger">Delete</button>
        </div>
      </li>`).join('');
  }
  const layerOf = el => layers.find(l => l.id === el.closest('li[data-id]')?.dataset.id);
  let paletteTimer = null;
  $('#layer-list').addEventListener('input', e => {
    const ly = layerOf(e.target), a = e.target.dataset.a;
    if (!ly) return;
    if (a === 'opacity') { ly.opacity = +e.target.value; ly.overlay?.setOpacity(ly.opacity); }
    if (a === 'visible') { ly.visible = e.target.checked; if (ly.visible) ly.overlay?.addTo(map); else ly.overlay?.remove(); }
    if (a === 'weak' || a === 'strong') {
      const v = parseFloat(e.target.value);
      if (!isFinite(v)) return;
      ly[a] = v;
      clearTimeout(paletteTimer);
      paletteTimer = setTimeout(() => {
        renderLayer(ly);
        const labels = e.target.closest('li').querySelector('.legend-labels').children;
        labels[0].textContent = fmt(ly.weak, 0); labels[2].textContent = fmt(ly.strong, 0);
      }, 200);
    }
  });
  $('#layer-list').addEventListener('click', async e => {
    const ly = layerOf(e.target), a = e.target.dataset.a;
    if (!ly || !a) return;
    const b = ly.bounds;
    if (a === 'zoom') map.fitBounds([[b.south, b.west], [b.north, b.east]]);
    if (a === 'delete') {
      ly.overlay?.remove();
      if (ly.url) URL.revokeObjectURL(ly.url);
      layers.splice(layers.indexOf(ly), 1);
      renderLayers();
    }
    if (a === 'png') exportCoveragePng(ly);
    if (a === 'geotiff') {
      e.target.disabled = true;
      e.target.innerHTML = '<span class="spinner" style="border-color:#ccc;border-top-color:#2563eb"></span>';
      try {
        // The grid is already in memory: no coverage recomputation, no 503.
        const blob = await geotiff(ly);
        download(blob, `coverage_${ly.site}_${ly.quantity}_${ly.req.frequency_mhz}MHz.tif`);
      } catch (err) { toast('GeoTIFF: ' + err.message, 'error'); }
      e.target.disabled = false;
      e.target.textContent = 'GeoTIFF';
    }
  });

  // Valeur sous le curseur (couche visible la plus haute) + altitude
  function layerValueAt(lat, lon) {
    for (const ly of layers) {
      if (!ly.visible) continue;
      const b = ly.bounds;
      if (lat < b.south || lat > b.north || lon < b.west || lon > b.east) continue;
      const r = Math.min(ly.height - 1, Math.floor((b.north - lat) / (b.north - b.south) * ly.height));
      const c = Math.min(ly.width - 1, Math.floor((lon - b.west) / (b.east - b.west) * ly.width));
      const v = ly.data[r * ly.width + c];
      if (v === v) return `${fmt(v, 1)} ${ly.unit}`;
    }
    return '';
  }
  let elevTimer = null, elevCtrl = null, lastMove = null;
  map.on('mousemove', e => {
    lastMove = e.latlng;
    $('#st-pos').textContent = `${e.latlng.lat.toFixed(5)}, ${e.latlng.lng.toFixed(5)}`;
    const v = layerValueAt(e.latlng.lat, e.latlng.lng);
    $('#st-val').textContent = v ? '· ' + v : '';
    clearTimeout(elevTimer);
    elevTimer = setTimeout(async () => {
      // Never query a worker that is busy with a coverage (and never download a
      // DEM tile just for the hover readout; the GET route only uses the cache).
      if (covAbort) { $('#st-elev').textContent = ''; return; }
      const ll = lastMove;
      elevCtrl?.abort();
      elevCtrl = new AbortController();
      try {
        const r = await api(`/v1/elevation?lat=${ll.lat}&lon=${ll.lng}`, { signal: elevCtrl.signal });
        const j = await r.json();
        if (ll === lastMove && j.elevation_m != null) $('#st-elev').textContent = `· elev. ${fmt(j.elevation_m, 0)} m`;
      } catch {
        if (ll === lastMove) $('#st-elev').textContent = '';
      }
    }, 300);
  });

  // ---------------------------------------------------------------- paramètres radio
  const RF = { '#p-freq': 'frequency_mhz', '#p-pol': 'polarization', '#p-climate': 'climate', '#p-eps': 'epsilon', '#p-sigma': 'sigma',
    '#p-n0': 'n0', '#p-mdvar': 'mdvar', '#p-time': 'time', '#p-location': 'location', '#p-situation': 'situation',
    '#p-rxgain': 'rx_gain_dbi', '#p-eirp': 'default_eirp_dbm', '#p-clutter': 'clutter_height_m' };
  $('#band-preset').innerHTML = '<option value="">— Choose —</option>' + BANDS.map((b, i) => `<option value="${i}">${b[0]}</option>`).join('');
  function loadRadioForm() {
    applyAntennaModels(); save(); renderSites();
    for (const [sel, k] of Object.entries(RF)) $(sel).value = state.radio[k];
    const g = `${state.radio.epsilon},${state.radio.sigma}`;
    $('#ground-preset').value = [...$('#ground-preset').options].some(o => o.value === g) ? g : 'custom';
    const bi = BANDS.findIndex(b => b[1] === state.radio.frequency_mhz);
    $('#band-preset').value = bi >= 0 ? String(bi) : '';
  }
  for (const [sel, k] of Object.entries(RF)) {
    $(sel).addEventListener('change', e => {
      const el = e.target;
      let v = el.tagName === 'SELECT' && k !== 'mdvar' ? el.value : parseFloat(el.value);
      if (typeof v === 'number') {
        if (!isFinite(v)) { el.value = state.radio[k]; return; }
        const [lo, hi] = RADIO_RANGES[k] || [-Infinity, Infinity];
        v = Math.min(hi, Math.max(lo, v));
      }
      state.radio[k] = v;
      loadRadioForm();
    });
  }
  $('#band-preset').addEventListener('change', e => {
    const b = BANDS[+e.target.value];
    if (!b) return;
    state.radio.frequency_mhz = b[1];
    state.radio.polarization = b[2] || 'vertical';
    loadRadioForm();
  });
  $('#ground-preset').addEventListener('change', e => {
    if (e.target.value === 'custom') return;
    const [eps, sig] = e.target.value.split(',').map(Number);
    state.radio.epsilon = eps; state.radio.sigma = sig;
    loadRadioForm();
  });
  $('#btn-reset-radio').addEventListener('click', () => { state.radio = { ...DEFAULT_RADIO }; loadRadioForm(); });

  // ---------------------------------------------------------------- démarrage
  loadRadioForm();
  state.sites.forEach(syncMarker);
  renderSites();
  renderLayers();
  setRxMode('point');
  api('/v1/info').then(r => r.json()).then(j => {
    info = j;
    $('#version').textContent = `v${j.version} · WebAssembly · ${POOL_SIZE} workers`;
    $('#cov-radius').max = j.limits.max_radius_km;
    updateEstimate();
  }).catch(e => toast('WebAssembly module unavailable: ' + e.message, 'error'));

  // ---------------------------------------------------------------- MNE (cache, import)
  async function showDemCache() {
    try {
      const c = await cacheInfo();
      $('#dem-cache-info').textContent = `Cache: ${c.tiles} tile${c.tiles === 1 ? '' : 's'}, ${fmt(c.bytes / 1e6, 0)} MB`;
    } catch { $('#dem-cache-info').textContent = 'Browser cache unavailable.'; }
  }
  $('#dem-import').addEventListener('change', async e => {
    let ok = 0;
    const keys = [];
    for (const f of e.target.files) {
      try {
        const buf = await f.arrayBuffer();
        const [key] = JSON.parse(await handleTileKey(buf));
        await importTile(key.name, buf);
        keys.push(key);
        ok++;
      } catch (err) { toast(`${f.name}: ${err.message}`, 'error'); }
    }
    e.target.value = '';
    if (ok) {
      // A running coverage holds the old tiles (and would fail on unload).
      covAbort?.abort();
      invalidateTiles(keys);
      toast(`${ok} tile${ok === 1 ? '' : 's'} imported.`, 'ok');
    }
    showDemCache();
  });
  async function handleTileKey(buf) {
    const r = await api('/v1/tile-key', { method: 'POST', body: buf });
    return r.text();
  }
  $('#btn-dem-clear').addEventListener('click', async () => {
    covAbort?.abort();
    await clearCache();
    invalidateTiles();
    toast('Tile cache cleared.');
    showDemCache();
  });
  showDemCache();
  if (state.sites.length === 0) showTab('sites');
  // Keep the tile cache when the browser is under storage pressure.
  navigator.storage?.persist?.().catch(() => { });
})();
