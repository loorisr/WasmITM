//! Carte de couverture calculée par ITM point à point le long de radiales.
//!
//! Pour chaque radiale, le profil complet (émetteur → rayon max) est extrait une seule fois,
//! puis ITM P2P est appelé pour chaque distance avec le sous-profil [0..k]. C'est la méthode
//! de SPLAT!/Signal-Server : chaque pixel reçoit un vrai calcul point à point avec le terrain
//! réel, et non le mode « zone » statistique d'ITM.
//! Les résultats polaires sont ensuite reportés sur une grille lat/lon (EPSG:4326) :
//! - `Interp::Nearest` (défaut) : chaque pixel prend le point (radiale, pas) le plus proche,
//!   et ITM n'est appelé qu'aux points utilisés par au moins un pixel (un appel par pixel
//!   au plus) ;
//! - `Interp::Bilinear` : ITM à tous les pas, puis interpolation bilinéaire en
//!   (azimut, distance).

//!
//! Version navigateur : le calcul est découpé en trois phases pour être réparti sur plusieurs
//! Web Workers — `plan` (pixel → point polaire, points utiles), `radials` (ITM sur une plage
//! de radiales, la partie coûteuse) et `assemble` (report sur la grille).

use std::f64::consts::TAU;

use serde::{Deserialize, Serialize};

use crate::dem::TileSet;
use crate::geo::{radial_profile_approx, radial_profile_with, step_trig, LatLon, EARTH_R};
use crate::radio::TxAntenna;

pub struct CoverageSpec {
    pub tx: LatLon,
    pub radius_m: f64,
    /// 1 = grille native GLO-90 ; 2, 4… = un pixel GLO-90 sur N (aperçu rapide)
    pub downsample: u32,
    pub params: itm::P2pParams,
    /// Sursol uniforme (m), voir `itm::raise_clutter` ; 0 = aucun
    pub clutter_m: f64,
    /// Antenne directive : son atténuation est ajoutée à l'affaiblissement de chaque point
    pub antenna: Option<TxAntenna>,
    pub max_radials: usize,
    pub interp: Interp,
    /// Mode ITM rapide, approché (comme `-fast N` de Signal-Server) : 0 = exact (défaut) ;
    /// N ≥ 1 = horizons accélérés et Δh recalculé tous les N pas, interpolé entre deux et, pour
    /// N ≥ 5, partagé entre radiales voisines ([`SharedDeltaH`]).
    pub fast: u32,
}

/// Évaluation ITM le long d'une radiale, au pas k croissant : exacte ou rapide.
enum RadialItm<'a> {
    Exact {
        params: &'a itm::P2pParams,
        ground: &'a [f64],
        /// Profil avec sursol
        elev: Vec<f64>,
        step: f64,
        hint: itm::DeltaHHint,
    },
    Fast(Box<itm::FastRadial<'a>>),
}

impl<'a> RadialItm<'a> {
    /// `shared` : ancres de Δh communes à la carte, et indice de cette radiale.
    fn new(
        spec: &'a CoverageSpec,
        ground: &'a [f64],
        step: f64,
        shared: Option<(&SharedDeltaH, usize)>,
    ) -> Self {
        if spec.fast > 0 {
            if let Ok(mut f) =
                itm::FastRadial::new(&spec.params, ground, step, spec.fast, spec.clutter_m)
            {
                if let Some((s, j)) = shared {
                    let (a, b, w) = s.around(j);
                    f.set_anchors(a, b, w);
                }
                return RadialItm::Fast(Box::new(f));
            }
        }
        RadialItm::Exact {
            params: &spec.params,
            ground,
            elev: itm::raise_clutter(ground, spec.clutter_m),
            step,
            hint: itm::DeltaHHint::default(),
        }
    }

    /// Affaiblissement aux pas `ks` (croissants), antenne comprise, écrit dans `out[k]` ; NaN
    /// si ITM échoue. Renvoie (appels, erreurs).
    fn losses(
        &mut self,
        ks: impl Iterator<Item = usize>,
        antenna: Option<&TxAntenna>,
        azimuth: f64,
        out: &mut [f32],
    ) -> (u64, u64) {
        let (mut calls, mut errors) = (0, 0);
        let mut store = |k: usize, loss: f64, theta: f64| {
            calls += 1;
            errors += u64::from(loss.is_nan());
            let att = antenna.map_or(0.0, |a| a.attenuation_db(azimuth, theta));
            out[k] = (loss + att) as f32;
        };
        match self {
            RadialItm::Exact {
                params,
                ground,
                elev,
                step,
                hint,
            } => {
                for k in ks {
                    let raised = std::mem::replace(&mut elev[k], ground[k]);
                    let r = itm::p2p_hinted(params, &elev[..=k], *step, hint);
                    elev[k] = raised;
                    match r {
                        Ok(r) => store(k, r.loss_db, r.intermediate.terrain_theta_hzn[0]),
                        Err(_) => store(k, f64::NAN, 0.0),
                    }
                }
            }
            RadialItm::Fast(f) => f.losses(ks, |k, loss, theta| store(k, loss.into(), theta)),
        }
        (calls, errors)
    }
}

/// Δh aux ancres, calculé sur une radiale sur `every` et interpolé en azimut pour les autres.
/// Limité aux radiales d'un bloc : les ancres ne dépendent pas du découpage entre workers.
struct SharedDeltaH {
    every: usize,
    n_rad: usize,
    /// Indice (en multiples de `every`) de la première radiale calculée
    first: usize,
    anchors: Vec<Vec<f64>>,
}

/// Une radiale sur combien calcule ses ancres de Δh (1 : pas de partage). Le nombre de radiales
/// sautées suit le pas N : la précision en azimut reste cohérente avec celle le long de la
/// radiale.
pub fn shared_stride(spec: &CoverageSpec, n_steps: usize) -> usize {
    let every = (spec.fast as usize * 2 / 5).min(8);
    if every < 2 || n_steps <= spec.fast as usize {
        1
    } else {
        every
    }
}

impl SharedDeltaH {
    /// Ancres utiles aux radiales `j0..j1` ; `None` quand le partage ne sert à rien.
    fn new(
        tiles: &TileSet,
        spec: &CoverageSpec,
        g: &GridGeom,
        trig: &[(f64, f64)],
        (j0, j1): (usize, usize),
    ) -> Option<Self> {
        let every = shared_stride(spec, trig.len() - 1);
        if every < 2 || j0 >= j1 {
            return None;
        }
        let first = j0 / every;
        let anchors = (first..=(j1 - 1) / every + 1)
            .map(|i| {
                // Le dernier intervalle revient à la radiale 0.
                let j = if i * every < g.n_radials {
                    i * every
                } else {
                    0
                };
                let brg = TAU * j as f64 / g.n_radials as f64;
                let elev = profile(tiles, spec, brg, trig);
                itm::FastRadial::new(&spec.params, &elev, g.step_m, spec.fast, spec.clutter_m)
                    .map_or(Vec::new(), |f| f.anchors())
            })
            .collect();
        Some(Self {
            every,
            n_rad: g.n_radials,
            first,
            anchors,
        })
    }

    /// Radiales calculées de part et d'autre de `j`, et position de `j` entre les deux.
    fn around(&self, j: usize) -> (&[f64], &[f64], f64) {
        let i = j / self.every;
        let start = i * self.every;
        // Le dernier intervalle, qui revient à la radiale 0, peut être plus court.
        let len = self.every.min(self.n_rad - start);
        let w = (j - start) as f64 / len as f64;
        let i = i - self.first;
        (&self.anchors[i], &self.anchors[i + 1], w)
    }
}

/// Report des résultats polaires sur la grille.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Interp {
    /// Point polaire le plus proche ; ITM seulement aux points utilisés (le plus rapide)
    #[default]
    Nearest,
    /// Interpolation bilinéaire en (azimut, distance) ; ITM à tous les pas
    Bilinear,
}

/// 3 secondes d'arc en mètres (pas en latitude de GLO-90).
pub const ARCSEC3_M: f64 = EARTH_R * std::f64::consts::PI / 180.0 / 1200.0;

/// Taille de pixel GLO-90 (degrés lat, degrés lon) : 3" en latitude ; en longitude 3" sous 50°
/// puis 4,5", 6", 9", 15", 30" vers les pôles (tuiles de 1200, 800, 600, 400, 240, 120 colonnes).
pub fn glo90_pixel_deg(lat: f64) -> (f64, f64) {
    let a = lat.abs();
    let cols = if a < 50.0 {
        1200.0
    } else if a < 60.0 {
        800.0
    } else if a < 70.0 {
        600.0
    } else if a < 80.0 {
        400.0
    } else if a < 85.0 {
        240.0
    } else {
        120.0
    };
    (1.0 / 1200.0, 1.0 / cols)
}

/// Géométrie de la grille de sortie, calée sur les centres de pixels GLO-90.
#[derive(Debug, Clone, Copy)]
pub struct GridGeom {
    pub width: usize,
    pub height: usize,
    pub west: f64,
    pub north: f64,
    pub dlon: f64,
    pub dlat: f64,
    /// Pas radial (m) = taille du pixel en latitude
    pub step_m: f64,
    pub n_radials: usize,
}

pub fn grid_geometry(tx: LatLon, radius_m: f64, downsample: u32, max_radials: usize) -> GridGeom {
    let ds = downsample.max(1) as f64;
    // The GLO-90 longitude step changes at 50°, 60°, 70°, 80° and 85°. The grid
    // uses the step at the transmitter latitude for the whole extent: a coverage
    // that spans one of these boundaries is not strictly "native GLO-90" on the
    // other side. The latitude step is always 3".
    let (dlat0, dlon0) = glo90_pixel_deg(tx.lat);
    let (dlat, dlon) = (dlat0 * ds, dlon0 * ds);
    let m_per_deg = EARTH_R * std::f64::consts::PI / 180.0;
    let coslat = tx.lat.to_radians().cos().max(0.01);
    let step_m = dlat * m_per_deg;
    let dx_m = dlon * m_per_deg * coslat;
    // GLO-90 pixel centres: integer multiples of the step, in lat and lon.
    let lat_c = (tx.lat / dlat).round() * dlat;
    let lon_c = (tx.lon / dlon).round() * dlon;
    let n_lat = (radius_m / step_m).ceil() as usize;
    let n_lon = (radius_m / dx_m).ceil() as usize;
    // The number of radials is capped, like Signal-Server. Above about 105 km at
    // mid-latitudes the angular spacing at the rim exceeds one pixel, so
    // `nearest` may show sectors at the edge (the UI estimate accounts for it).
    let n_radials =
        ((TAU * radius_m / step_m.min(dx_m)).ceil() as usize).clamp(8, max_radials.max(8));
    GridGeom {
        width: 2 * n_lon + 1,
        height: 2 * n_lat + 1,
        west: lon_c - (n_lon as f64 + 0.5) * dlon,
        north: lat_c + (n_lat as f64 + 0.5) * dlat,
        dlon,
        dlat,
        step_m,
        n_radials,
    }
}

/// Grille géoréférencée (EPSG:4326). `west`/`north` = bords extérieurs du pixel (0,0).
pub struct Grid {
    pub width: usize,
    pub height: usize,
    pub west: f64,
    pub north: f64,
    pub dlon: f64,
    pub dlat: f64,
    /// Valeurs ligne par ligne du nord au sud ; NaN = pas de donnée
    pub data: Vec<f32>,
}

impl Grid {
    pub fn bounds(&self) -> Bounds {
        Bounds {
            west: self.west,
            south: self.north - self.height as f64 * self.dlat,
            east: self.west + self.width as f64 * self.dlon,
            north: self.north,
        }
    }
}

#[derive(Debug, Clone, Copy, Serialize)]
pub struct Bounds {
    pub west: f64,
    pub south: f64,
    pub east: f64,
    pub north: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct CoverageStats {
    pub radials: usize,
    pub steps_per_radial: usize,
    pub step_m: f64,
    pub pixel_arcsec: [f64; 2],
    pub interp: Interp,
    /// 0 = ITM exact ; N = mode rapide, Δh tous les N pas
    pub fast: u32,
    pub itm_calls: u64,
    pub itm_errors: u64,
    /// Profile samples that landed on an unloaded tile (should always be 0).
    pub missing_tile_samples: u64,
    pub width: usize,
    pub height: usize,
    /// Rempli côté JavaScript (pas d'horloge en wasm32-unknown-unknown)
    pub elapsed_ms: u128,
}

/// Position polaire des pixels de la grille vus de l'émetteur : mêmes formules que
/// [`crate::geo::distance`] et [`crate::geo::bearing`], sinus et cosinus calculés une fois par
/// ligne et par colonne.
struct PolarMap<'a> {
    g: &'a GridGeom,
    radius_m: f64,
    n_steps: usize,
    p1: f64,
    sin_p1: f64,
    cos_p1: f64,
    /// Par colonne : (sin²(Δλ/2), sin Δλ, cos Δλ)
    cols: Vec<(f64, f64, f64)>,
}

impl<'a> PolarMap<'a> {
    fn new(spec: &CoverageSpec, g: &'a GridGeom, n_steps: usize) -> Self {
        let p1 = spec.tx.lat.to_radians();
        let (sin_p1, cos_p1) = p1.sin_cos();
        let cols = (0..g.width)
            .map(|c| {
                let lon = g.west + (c as f64 + 0.5) * g.dlon;
                let dl = (lon - spec.tx.lon).to_radians();
                ((dl / 2.0).sin().powi(2), dl.sin(), dl.cos())
            })
            .collect();
        Self {
            g,
            radius_m: spec.radius_m,
            n_steps,
            p1,
            sin_p1,
            cos_p1,
            cols,
        }
    }

    /// Pour chaque pixel de la ligne `r` : position fractionnaire (indice de radiale, indice
    /// de pas), ou `None` au-delà du rayon.
    fn row(&self, r: usize) -> impl Iterator<Item = Option<(f64, f64)>> + '_ {
        let g = self.g;
        let p2 = (g.north - (r as f64 + 0.5) * g.dlat).to_radians();
        let (sin_p2, cos_p2) = p2.sin_cos();
        let hav_lat = ((p2 - self.p1) / 2.0).sin().powi(2);
        self.cols.iter().map(move |&(hav_lon, sin_dl, cos_dl)| {
            let h = hav_lat + self.cos_p1 * cos_p2 * hav_lon;
            let d = 2.0 * EARTH_R * h.sqrt().min(1.0).asin();
            if d > self.radius_m {
                return None;
            }
            let fk = (d / g.step_m).min(self.n_steps as f64);
            let fj = if d < 1e-6 {
                0.0
            } else {
                let y = sin_dl * cos_p2;
                let x = self.cos_p1 * sin_p2 - self.sin_p1 * cos_p2 * cos_dl;
                y.atan2(x).rem_euclid(TAU) / TAU * g.n_radials as f64
            };
            Some((fj, fk))
        })
    }
}

/// Pixel hors du rayon, dans la table [`Plan::keys`].
const OUTSIDE: u32 = u32::MAX;

/// atan2 dans [0, 2π], à 1e-6 rad près et sans branche (vectorisable) ; NaN en (0, 0).
#[inline(always)]
fn atan2_approx(y: f64, x: f64) -> f64 {
    let (ax, ay) = (x.abs(), y.abs());
    let steep = ay > ax;
    let t = if steep { ax / ay } else { ay / ax };
    let z = t * t;
    let p = 0.0028662257 * z - 0.0161657367;
    let p = p * z + 0.0429096138;
    let p = p * z - 0.0752896400;
    let p = p * z + 0.1065626393;
    let p = p * z - 0.1420889944;
    let p = p * z + 0.1999355085;
    let p = p * z - 0.3333314528;
    let r = t + t * z * p;
    let r = if steep { TAU / 4.0 - r } else { r };
    let r = if x < 0.0 { TAU / 2.0 - r } else { r };
    if y < 0.0 {
        TAU - r
    } else {
        r
    }
}

/// Point polaire `j·nk + k` le plus proche de chaque pixel de la ligne `r`, comme avec
/// [`PolarMap::row`] mais par formules approchées et vectorisées (mode rapide).
fn row_keys_approx(m: &PolarMap, r: usize, nk: usize, row: &mut [u32]) {
    let g = m.g;
    let p2 = (g.north - (r as f64 + 0.5) * g.dlat).to_radians();
    let (sin_p2, cos_p2) = p2.sin_cos();
    let hav_lat = ((p2 - m.p1) / 2.0).sin().powi(2);
    let (cc, cs, sc) = (m.cos_p1 * cos_p2, m.cos_p1 * sin_p2, m.sin_p1 * cos_p2);
    let per_rad = g.n_radials as f64 / TAU;
    let (n_rad, nk) = (g.n_radials as i32, nk as u32);
    let k_max = m.n_steps as f64;
    for (key, &(hav_lon, sin_dl, cos_dl)) in row.iter_mut().zip(&m.cols) {
        let h = hav_lat + cc * hav_lon;
        // asin(√h) développé en série : h < 0,01 jusqu'à 1000 km
        let d = 2.0 * EARTH_R * h.sqrt() * (1.0 + h * (1.0 / 6.0 + h * 0.075));
        let fj = atan2_approx(sin_dl * cos_p2, cs - sc * cos_dl) * per_rad;
        // Conversions : NaN → 0 (pixel de l'émetteur).
        let j = (fj + 0.5) as i32;
        let j = if j >= n_rad { j - n_rad } else { j };
        let k = (d / g.step_m + 0.5).clamp(2.0, k_max) as i32;
        let v = (j as u32).wrapping_mul(nk).wrapping_add(k as u32);
        *key = if d > m.radius_m { OUTSIDE } else { v };
    }
}

/// Profil d'une radiale : positions approchées en mode rapide (`fast` ≥ 2).
fn profile(tiles: &TileSet, spec: &CoverageSpec, brg: f64, trig: &[(f64, f64)]) -> Vec<f64> {
    if spec.fast > 1 {
        radial_profile_approx(tiles, spec.tx, brg, trig)
    } else {
        radial_profile_with(tiles, spec.tx, brg, trig)
    }
}

/// Phase 1 : géométrie et, en mode `Nearest`, point polaire (j·nk + k) de chaque pixel et
/// masque des points réellement utilisés.
pub struct Plan {
    pub geom: GridGeom,
    pub n_steps: usize,
    /// Nombre de pas par radiale dans le tableau polaire (n_steps + 1)
    pub nk: usize,
    /// `Nearest` : point polaire de chaque pixel (OUTSIDE au-delà du rayon) ; vide sinon
    pub keys: Vec<u32>,
    /// `Nearest` : 1 si le point polaire est utilisé par au moins un pixel ; vide sinon
    pub needed: Vec<u8>,
}

pub fn plan(spec: &CoverageSpec) -> Plan {
    let g = grid_geometry(spec.tx, spec.radius_m, spec.downsample, spec.max_radials);
    // Au moins 2 pas : ITM n'est appelé qu'à partir du pas 2.
    let n_steps = ((spec.radius_m / g.step_m).ceil() as usize).max(2);
    let nk = n_steps + 1;
    let (mut keys, mut needed) = (Vec::new(), Vec::new());
    if spec.interp == Interp::Nearest {
        let (w, h, n_rad) = (g.width, g.height, g.n_radials);
        assert!(n_rad * nk < OUTSIDE as usize);
        let polar_map = PolarMap::new(spec, &g, n_steps);
        keys = vec![0u32; w * h];
        for (r, row) in keys.chunks_mut(w).enumerate() {
            if spec.fast > 1 {
                row_keys_approx(&polar_map, r, nk, row);
                continue;
            }
            for (key, pos) in row.iter_mut().zip(polar_map.row(r)) {
                *key = pos.map_or(OUTSIDE, |(fj, fk)| {
                    let j = (fj.round() as usize) % n_rad;
                    // Les deux premiers pas (< 2 pas de l'émetteur) reprennent la valeur du pas 2.
                    let k = (fk.round() as usize).clamp(2, n_steps);
                    (j * nk + k) as u32
                });
            }
        }
        needed = vec![0u8; n_rad * nk];
        for &key in &keys {
            if key != OUTSIDE {
                needed[key as usize] = 1;
            }
        }
    }
    Plan {
        geom: g,
        n_steps,
        nk,
        keys,
        needed,
    }
}

/// Phase 2 : affaiblissement aux points polaires des radiales `j0..j1`, à plat
/// (`(j1 - j0) · nk` valeurs, NaN = non calculé). `needed` : masque de [`Plan::needed`]
/// (vide = tous les pas, mode `Bilinear`). Renvoie aussi (appels ITM, erreurs ITM).
pub fn radials(
    tiles: &TileSet,
    spec: &CoverageSpec,
    geom: &GridGeom,
    n_steps: usize,
    needed: &[u8],
    j0: usize,
    j1: usize,
) -> (Vec<f32>, u64, u64) {
    let (step, n_rad) = (geom.step_m, geom.n_radials);
    let nk = n_steps + 1;
    let j1 = j1.min(n_rad);
    let mut out = vec![f32::NAN; j1.saturating_sub(j0) * nk];
    let (mut calls, mut errors) = (0u64, 0u64);
    let trig = step_trig(step, n_steps);
    let shared = SharedDeltaH::new(tiles, spec, geom, &trig, (j0, j1));
    for j in j0..j1 {
        let row = &mut out[(j - j0) * nk..(j - j0 + 1) * nk];
        let brg = TAU * j as f64 / n_rad as f64;
        if needed.is_empty() {
            // Bilinear : ITM à chaque pas de la radiale.
            let elev = profile(tiles, spec, brg, &trig);
            let around = shared.as_ref().map(|s| (s, j));
            let (c, e) = RadialItm::new(spec, &elev, step, around).losses(
                2..=n_steps,
                spec.antenna.as_ref(),
                brg,
                row,
            );
            calls += c;
            errors += e;
            // Les deux premiers pas (< 2 pas de l'émetteur) reprennent la valeur du pas 2.
            row[0] = row[2];
            row[1] = row[2];
        } else {
            // Nearest : ITM uniquement aux points utilisés ; profil jusqu'au dernier d'entre eux.
            let need = &needed[j * nk..(j + 1) * nk];
            let Some(k_max) = need.iter().rposition(|&b| b != 0) else {
                continue;
            };
            // Les ancres partagées valent pour la radiale entière.
            let end = if shared.is_some() { n_steps } else { k_max };
            let elev = profile(tiles, spec, brg, &trig[..=end]);
            let around = shared.as_ref().map(|s| (s, j));
            let (c, e) = RadialItm::new(spec, &elev, step, around).losses(
                (2..=k_max).filter(|&k| need[k] != 0),
                spec.antenna.as_ref(),
                brg,
                row,
            );
            calls += c;
            errors += e;
        }
    }
    (out, calls, errors)
}

/// Phase 3 : report des valeurs polaires (`n_radials · nk`, à plat) sur la grille lat/lon.
pub fn assemble(spec: &CoverageSpec, plan: &Plan, polar: &[f32]) -> Grid {
    let g = &plan.geom;
    let (w, h, nk) = (g.width, g.height, plan.nk);
    let mut data = vec![f32::NAN; w * h];
    match spec.interp {
        Interp::Nearest => {
            for (cell, &key) in data.iter_mut().zip(plan.keys.iter()) {
                *cell = polar.get(key as usize).copied().unwrap_or(f32::NAN);
            }
        }
        Interp::Bilinear => {
            let (n_rad, n_steps) = (g.n_radials, plan.n_steps);
            let polar_map = PolarMap::new(spec, g, n_steps);
            let at = |j: usize, k: usize| polar[j * nk + k];
            for (r, row) in data.chunks_mut(w).enumerate() {
                for (cell, pos) in row.iter_mut().zip(polar_map.row(r)) {
                    let Some((fj, fk)) = pos else {
                        continue;
                    };
                    let k0 = (fk.floor() as usize).min(n_steps);
                    let k1 = (k0 + 1).min(n_steps);
                    let wk = fk - k0 as f64;
                    let j0 = (fj.floor() as usize) % n_rad;
                    let j1 = (j0 + 1) % n_rad;
                    let wj = fj - fj.floor();
                    let samples = [
                        (at(j0, k0), (1.0 - wj) * (1.0 - wk)),
                        (at(j0, k1), (1.0 - wj) * wk),
                        (at(j1, k0), wj * (1.0 - wk)),
                        (at(j1, k1), wj * wk),
                    ];
                    let (mut acc, mut wsum) = (0.0f64, 0.0f64);
                    for (v, w) in samples {
                        if v.is_finite() && w > 0.0 {
                            acc += v as f64 * w;
                            wsum += w;
                        }
                    }
                    if wsum > 0.0 {
                        *cell = (acc / wsum) as f32;
                    } else if let Some(v) = samples.iter().map(|s| s.0).find(|v| v.is_finite()) {
                        *cell = v;
                    }
                }
            }
        }
    }
    Grid {
        width: w,
        height: h,
        west: g.west,
        north: g.north,
        dlon: g.dlon,
        dlat: g.dlat,
        data,
    }
}

pub fn stats(
    spec: &CoverageSpec,
    plan: &Plan,
    itm_calls: u64,
    itm_errors: u64,
    missing_tile_samples: u64,
) -> CoverageStats {
    let g = &plan.geom;
    CoverageStats {
        radials: g.n_radials,
        steps_per_radial: plan.n_steps,
        step_m: g.step_m,
        pixel_arcsec: [g.dlat * 3600.0, g.dlon * 3600.0],
        interp: spec.interp,
        fast: spec.fast,
        itm_calls,
        itm_errors,
        missing_tile_samples,
        width: g.width,
        height: g.height,
        elapsed_ms: 0,
    }
}

/// Calcul complet en une seule fois (tests et outils natifs).
pub fn compute(tiles: &TileSet, spec: &CoverageSpec) -> (Grid, CoverageStats) {
    let p = plan(spec);
    let (polar, calls, errors) = radials(
        tiles,
        spec,
        &p.geom,
        p.n_steps,
        &p.needed,
        0,
        p.geom.n_radials,
    );
    let grid = assemble(spec, &p, &polar);
    (grid, stats(spec, &p, calls, errors, 0))
}

/// Point utile aux tests : position d'un pixel.
#[allow(dead_code)]
pub fn pixel_center(g: &Grid, r: usize, c: usize) -> LatLon {
    LatLon {
        lat: g.north - (r as f64 + 0.5) * g.dlat,
        lon: g.west + (c as f64 + 0.5) * g.dlon,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geo::radial_profile;

    #[test]
    fn atan2_approx_matches() {
        for i in 0..100_000 {
            let a = TAU * i as f64 / 100_000.0;
            let e = atan2_approx(a.sin(), a.cos()) - a;
            // 2π au lieu de 0 : même radiale.
            let e = e.abs().min((e.abs() - TAU).abs());
            assert!(e < 1e-6, "{a} : {e}");
        }
        // Pixel de l'émetteur : NaN, lu comme la radiale 0.
        assert_eq!(atan2_approx(0.0, 0.0) as i32, 0);
    }

    #[test]
    fn grid_aligned_on_glo90_pixels() {
        let tx = LatLon {
            lat: 45.123456,
            lon: 5.654321,
        };
        let g = grid_geometry(tx, 10_000.0, 1, 7200);
        // Centre du pixel (0,0) sur la grille des centres Copernicus (multiples de 1/1200°)
        let lat0 = g.north - g.dlat / 2.0;
        let lon0 = g.west + g.dlon / 2.0;
        assert!(((lat0 * 1200.0) - (lat0 * 1200.0).round()).abs() < 1e-6);
        assert!(((lon0 * 1200.0) - (lon0 * 1200.0).round()).abs() < 1e-6);
        assert!((g.step_m - 92.66).abs() < 0.05, "{}", g.step_m);
        // 10 km / 92,7 m -> 108 pixels de part et d'autre en latitude
        assert_eq!(g.height, 2 * 108 + 1);
        // Au nord de 50° : 800 colonnes par degré
        let g2 = grid_geometry(
            LatLon {
                lat: 55.3,
                lon: 10.1,
            },
            5_000.0,
            1,
            7200,
        );
        assert!((g2.dlon - 1.0 / 800.0).abs() < 1e-12);
        // Aperçu x4
        let g4 = grid_geometry(tx, 10_000.0, 4, 7200);
        assert!((g4.dlat - 4.0 / 1200.0).abs() < 1e-12);
    }

    fn synthetic_tiles() -> TileSet {
        // Tuile 45..46 N, 5..6 E : relief ondulé, PixelIsPoint, 1201 x 1201.
        let n = 1201;
        let mut data = vec![0f32; n * n];
        for r in 0..n {
            for c in 0..n {
                let (x, y) = (c as f64 / 40.0, r as f64 / 55.0);
                data[r * n + c] =
                    (300.0 + 250.0 * x.sin() * y.cos() + 80.0 * (x * 3.1 + y).sin()) as f32;
            }
        }
        let mut ts = TileSet::default();
        ts.insert(
            crate::dem::TileKey { lat: 45, lon: 5 },
            Some(crate::dem::Tile {
                width: n,
                height: n,
                lon0: 5.0,
                lat0: 46.0,
                dlon: 1.0 / 1200.0,
                dlat: 1.0 / 1200.0,
                data,
            }),
        );
        ts
    }

    #[test]
    fn chunked_radials_match_whole() {
        let ts = synthetic_tiles();
        for (interp, fast) in [
            (Interp::Nearest, 0),
            (Interp::Bilinear, 0),
            (Interp::Nearest, 5),
            (Interp::Nearest, 20),
            (Interp::Bilinear, 50),
        ] {
            let spec = CoverageSpec {
                tx: LatLon {
                    lat: 45.5,
                    lon: 5.5,
                },
                radius_m: 15_000.0,
                downsample: 2,
                params: itm::P2pParams {
                    h_tx_m: 30.0,
                    h_rx_m: 2.0,
                    climate: itm::Climate::ContinentalTemperate,
                    n0: 301.0,
                    f_mhz: 145.0,
                    polarization: itm::Polarization::Vertical,
                    epsilon: 15.0,
                    sigma: 0.005,
                    mdvar: 12,
                    time: 50.0,
                    location: 50.0,
                    situation: 50.0,
                },
                clutter_m: 0.0,
                antenna: None,
                max_radials: 7200,
                interp,
                fast,
            };
            let (whole, st) = compute(&ts, &spec);
            assert!(st.itm_calls > 0 && st.itm_errors == 0);
            let p = plan(&spec);
            let (n, nk) = (p.geom.n_radials, p.nk);
            let mut polar = vec![f32::NAN; n * nk];
            let mut j0 = 0;
            while j0 < n {
                let j1 = (j0 + 37).min(n);
                let (v, _, _) = radials(&ts, &spec, &p.geom, p.n_steps, &p.needed, j0, j1);
                polar[j0 * nk..j1 * nk].copy_from_slice(&v);
                j0 = j1;
            }
            let g = assemble(&spec, &p, &polar);
            assert_eq!(g.data.len(), whole.data.len());
            assert!(g
                .data
                .iter()
                .zip(&whole.data)
                .all(|(a, b)| a.to_bits() == b.to_bits()));
            assert!(whole.data.iter().filter(|v| v.is_finite()).count() > 1000);
        }
    }

    /// Clutter and antenna, exact and fast: each pixel equals a link computed by hand.
    #[test]
    fn clutter_and_antenna_match_p2p() {
        let ts = synthetic_tiles();
        let tx = LatLon {
            lat: 45.5,
            lon: 5.5,
        };
        let ant = TxAntenna {
            azimuth_deg: 70.0,
            pattern: Default::default(),
            h_beamwidth_deg: 60.0,
            v_beamwidth_deg: 15.0,
            front_back_db: 25.0,
            downtilt_deg: 3.0,
        };
        for fast in [0, 1] {
            let spec = CoverageSpec {
                tx,
                radius_m: 15_000.0,
                downsample: 1,
                params: itm::P2pParams {
                    h_tx_m: 30.0,
                    h_rx_m: 2.0,
                    f_mhz: 446.0,
                    ..Default::default()
                },
                clutter_m: 15.0,
                antenna: Some(ant),
                max_radials: 7200,
                interp: Interp::Nearest,
                fast,
            };
            let p = plan(&spec);
            let (polar, _, errors) = radials(
                &ts,
                &spec,
                &p.geom,
                p.n_steps,
                &p.needed,
                0,
                p.geom.n_radials,
            );
            assert_eq!(errors, 0);
            let (mut front, mut back) = (0, 0);
            for i in (0..polar.len()).step_by(199) {
                let (j, k) = (i / p.nk, i % p.nk);
                if p.needed[i] == 0 || k < 2 {
                    continue;
                }
                let az = TAU * j as f64 / p.geom.n_radials as f64;
                let ground = radial_profile(&ts, tx, az, p.geom.step_m, k);
                let mut z = itm::raise_clutter(&ground, 15.0);
                z[k] = ground[k];
                let r = itm::p2p(&spec.params, &z, p.geom.step_m).unwrap();
                let att = ant.attenuation_db(az, r.intermediate.terrain_theta_hzn[0]);
                let want = r.loss_db + att;
                assert!(
                    (polar[i] as f64 - want).abs() < 0.01,
                    "fast={fast} {j} {k}: {} vs {want}",
                    polar[i]
                );
                front += (att < 3.0) as usize;
                back += (att == 25.0) as usize;
            }
            assert!(front > 20 && back > 20, "{front} {back}");
        }
    }

    #[test]
    fn geotiff_roundtrip() {
        let data: Vec<f32> = (0..1201 * 1201).map(|i| (i % 977) as f32).collect();
        let geo = crate::raster_out::GeoRef {
            west: 5.0 - 0.5 / 1200.0,
            north: 46.0 + 0.5 / 1200.0,
            dlon: 1.0 / 1200.0,
            dlat: 1.0 / 1200.0,
            pixel_is_point: false,
        };
        let tif = crate::raster_out::geotiff_f32(1201, 1201, &data, &geo, None).unwrap();
        let t = crate::dem::read_geotiff_bytes(&tif).unwrap();
        assert_eq!((t.width, t.height), (1201, 1201));
        assert!((t.lon0 - 5.0).abs() < 1e-12 && (t.lat0 - 46.0).abs() < 1e-12);
        assert_eq!(t.data, data);
    }

    #[test]
    fn geotiff_pixel_is_point_roundtrip() {
        let data: Vec<f32> = (0..7 * 5).map(|i| i as f32).collect();
        let geo = crate::raster_out::GeoRef {
            west: 5.0,
            north: 46.0,
            dlon: 1.0 / 1200.0,
            dlat: 1.0 / 1200.0,
            pixel_is_point: true,
        };
        let tif = crate::raster_out::geotiff_f32(7, 5, &data, &geo, None).unwrap();
        let t = crate::dem::read_geotiff_bytes(&tif).unwrap();
        // PixelIsPoint: the tiepoint is the centre of the (0,0) pixel, so no
        // half-pixel shift is applied when reading it back.
        assert!((t.lon0 - 5.0).abs() < 1e-12);
        assert!((t.lat0 - 46.0).abs() < 1e-12);
        assert_eq!(t.data, data);
    }
}
