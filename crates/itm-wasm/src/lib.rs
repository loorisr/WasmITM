//! ITM (Longley-Rice) + MNE Copernicus GLO-90 en WebAssembly.
//!
//! Portage navigateur de l'API HTTP de RustITM : mêmes requêtes JSON, mêmes réponses, mêmes
//! validations. Chaque Web Worker a sa propre instance (état global ci-dessous : tuiles
//! chargées et plan de la couverture en cours). Les tuiles sont téléchargées côté JavaScript.
//!
//! Les erreurs sont renvoyées sous forme de chaîne JSON `{"status", "error", "itm_code"}`.

pub mod coverage;
pub mod dem;
pub mod error;
pub mod geo;
pub mod radio;
pub mod raster_out;

use std::cell::RefCell;

use serde::de::Error as _;
use serde::{Deserialize, Serialize};
use serde_json::json;
use wasm_bindgen::prelude::*;

use crate::coverage::{CoverageSpec, Plan};
use crate::dem::{keys_for_bbox, TileKey, TileSet};
use crate::error::AppError;
use crate::geo::LatLon;
use crate::radio::{field_strength_dbuvm, rx_power_dbm, ItmInput, LinkBudget};

// ---------------------------------------------------------------- limites

#[derive(Debug, Clone)]
pub struct Limits {
    pub max_p2p_km: f64,
    pub max_radius_km: f64,
    pub max_grid_side: usize,
    pub max_tiles: usize,
    pub max_radials: usize,
    pub profile_step_m: f64,
    pub max_elevation_points: usize,
}

pub const LIMITS: Limits = Limits {
    max_p2p_km: 1000.0,
    max_radius_km: 150.0,
    max_grid_side: 6001,
    max_tiles: 64,
    max_radials: 7200,
    profile_step_m: coverage::ARCSEC3_M,
    max_elevation_points: 10_000,
};

// ---------------------------------------------------------------- état du worker

struct CoverageState {
    body: String,
    req: CoverageRequest,
    spec: CoverageSpec,
    plan: Plan,
}

#[derive(Default)]
struct State {
    tiles: TileSet,
    cov: Option<CoverageState>,
    /// Polar-point mask of the current coverage, set once per worker (avoids
    /// copying several MB into the wasm memory for every radial block).
    needed: Vec<u8>,
    /// (ITM calls, ITM errors, samples on unloaded tiles) of the last `coverage_radials`
    counts: (u64, u64, u64),
    /// Metadata of the last `coverage_finish`
    meta: String,
}

thread_local! {
    static ST: RefCell<State> = RefCell::new(State::default());
}

fn js_err(e: AppError) -> JsValue {
    JsValue::from_str(&e.to_json())
}

type JsResult<T> = Result<T, JsValue>;

// ---------------------------------------------------------------- validations

fn check_point(p: LatLon, what: &str) -> Result<(), AppError> {
    if !(-90.0..=90.0).contains(&p.lat)
        || !(-180.0..=180.0).contains(&p.lon)
        || !p.lat.is_finite()
        || !p.lon.is_finite()
    {
        return Err(AppError::bad_request(format!(
            "{what}: invalid coordinates"
        )));
    }
    if p.lat.abs() > 85.0 {
        return Err(AppError::bad_request(format!(
            "{what}: latitudes beyond ±85° are not supported"
        )));
    }
    Ok(())
}

fn keys_checked(bbox: (f64, f64, f64, f64), max_tiles: usize) -> Result<Vec<TileKey>, AppError> {
    let keys = keys_for_bbox(bbox.0, bbox.1, bbox.2, bbox.3);
    if keys.len() > max_tiles {
        return Err(AppError::bad_request(format!(
            "area too large: {} tiles needed (max {max_tiles})",
            keys.len()
        )));
    }
    Ok(keys)
}

fn keys_json(keys: &[TileKey]) -> String {
    let v: Vec<serde_json::Value> = keys
        .iter()
        .map(|k| json!({"lat": k.lat, "lon": k.lon, "name": k.name_ot()}))
        .collect();
    serde_json::to_string(&v).unwrap()
}

// ---------------------------------------------------------------- tuiles

/// Charge une tuile décodée dans ce worker. `bytes` absent = tuile inexistante (mer).
#[wasm_bindgen]
pub fn load_tile(lat: i32, lon: i32, bytes: Option<Box<[u8]>>) -> JsResult<()> {
    let tile = match bytes {
        Some(b) => Some(dem::read_geotiff_bytes(&b).map_err(|e| js_err(AppError::internal(e)))?),
        None => None,
    };
    ST.with_borrow_mut(|s| s.tiles.insert(TileKey { lat, lon }, tile));
    Ok(())
}

#[wasm_bindgen]
pub fn has_tile(lat: i32, lon: i32) -> bool {
    ST.with_borrow(|s| s.tiles.contains(TileKey { lat, lon }))
}

#[wasm_bindgen]
pub fn unload_tile(lat: i32, lon: i32) {
    ST.with_borrow_mut(|s| s.tiles.remove(TileKey { lat, lon }));
}

/// Vérifie qu'un fichier est une tuile lisible et renvoie la clé de la tuile qui contient
/// son centre (import de fichiers locaux).
#[wasm_bindgen]
pub fn tile_key_of(bytes: &[u8]) -> JsResult<String> {
    let t = dem::read_geotiff_bytes(bytes).map_err(|e| js_err(AppError::bad_request(e)))?;
    let lat = t.lat0 - (t.height as f64 - 1.0) * t.dlat / 2.0;
    let lon = t.lon0 + (t.width as f64 - 1.0) * t.dlon / 2.0;
    Ok(keys_json(&[TileKey::containing(lat, lon)]))
}

// ---------------------------------------------------------------- info

#[wasm_bindgen]
pub fn info() -> String {
    let l = &LIMITS;
    json!({
        "version": env!("CARGO_PKG_VERSION"),
        "runtime": "wasm",
        "limits": {
            "max_p2p_km": l.max_p2p_km,
            "max_radius_km": l.max_radius_km,
            "max_grid_side": l.max_grid_side,
            "max_tiles": l.max_tiles,
            "profile_step_m": l.profile_step_m,
            "max_downsample": 8,
            "max_radials": l.max_radials,
        },
        "grid": {
            "kind": "native GLO-90 (Copernicus pixel centres)",
            "dlat_arcsec": 3.0,
            "dlon_arcsec_by_abs_lat": [[0, 3.0], [50, 4.5], [60, 6.0], [70, 9.0], [80, 15.0], [85, 30.0]],
            "arcsec3_m": coverage::ARCSEC3_M,
        },
        "dem": { "source": "Copernicus GLO-90 (OpenTopography mirror)", "download": true }
    })
    .to_string()
}

// ---------------------------------------------------------------- altitude

#[derive(Deserialize, Serialize, Clone, Copy)]
struct Point {
    lat: f64,
    lon: f64,
}

#[derive(Deserialize)]
struct ElevationBody {
    points: Vec<Point>,
}

fn elevation_bbox(b: &ElevationBody) -> Result<(f64, f64, f64, f64), AppError> {
    let max = LIMITS.max_elevation_points;
    if b.points.is_empty() || b.points.len() > max {
        return Err(AppError::bad_request(format!("1 to {max} points")));
    }
    for p in &b.points {
        check_point(
            LatLon {
                lat: p.lat,
                lon: p.lon,
            },
            "point",
        )?;
    }
    let s = b.points.iter().map(|p| p.lat).fold(f64::MAX, f64::min) - 0.01;
    let n = b.points.iter().map(|p| p.lat).fold(f64::MIN, f64::max) + 0.01;
    let w = b.points.iter().map(|p| p.lon).fold(f64::MAX, f64::min) - 0.01;
    let e = b.points.iter().map(|p| p.lon).fold(f64::MIN, f64::max) + 0.01;
    Ok((s, w, n, e))
}

/// Tiles needed by `POST /v1/elevation` (`{"points": [{lat, lon}, …]}`).
#[wasm_bindgen]
pub fn elevation_tiles(body: &str) -> JsResult<String> {
    let run = || -> Result<String, AppError> {
        let b: ElevationBody = serde_json::from_str(body)?;
        let max = if b.points.len() == 1 {
            4
        } else {
            LIMITS.max_tiles
        };
        elevation_bbox(&b)?;
        // Only the tiles containing the points (plus their bilinear neighbours),
        // not the rectangular bounding box of scattered points.
        let mut keys = Vec::new();
        for p in &b.points {
            geo::add_point_tiles(
                &mut keys,
                LatLon {
                    lat: p.lat,
                    lon: p.lon,
                },
            );
        }
        if keys.len() > max {
            return Err(AppError::bad_request(format!(
                "area too large: {} tiles needed (max {max})",
                keys.len()
            )));
        }
        Ok(keys_json(&keys))
    };
    run().map_err(js_err)
}

/// `POST /v1/elevation` : `{"results": [{lat, lon, elevation_m}, …]}`.
#[wasm_bindgen]
pub fn elevation(body: &str) -> JsResult<String> {
    let run = || -> Result<String, AppError> {
        let b: ElevationBody = serde_json::from_str(body)?;
        elevation_bbox(&b)?;
        let (out, missing) = ST.with_borrow(|s| {
            let out: Vec<serde_json::Value> = b
                .points
                .iter()
                .map(|p| json!({"lat": p.lat, "lon": p.lon, "elevation_m": s.tiles.elevation(p.lat, p.lon)}))
                .collect();
            (out, s.tiles.take_missing())
        });
        if let (n, Some(key)) = missing {
            if n > 0 {
                return Err(AppError::internal(format!(
                    "tile not loaded: {} ({n} samples)",
                    key.name_ot()
                )));
            }
        }
        Ok(json!({ "results": out }).to_string())
    };
    run().map_err(js_err)
}

// ---------------------------------------------------------------- point à point

#[derive(Deserialize, Clone, Copy)]
struct Terminal {
    lat: f64,
    lon: f64,
    /// Hauteur d'antenne au-dessus du sol (m)
    height_m: f64,
}

#[derive(Deserialize)]
struct P2pRequest {
    tx: Terminal,
    rx: Terminal,
    #[serde(flatten)]
    itm: ItmInput,
    #[serde(flatten)]
    budget: LinkBudget,
    #[serde(default)]
    include_profile: bool,
    profile_step_m: Option<f64>,
}

#[derive(Serialize)]
struct P2pResponse {
    path_loss_db: f64,
    free_space_loss_db: f64,
    excess_loss_db: f64,
    mode: &'static str,
    path_geometry: &'static str,
    distance_km: f64,
    bearing_deg: f64,
    /// Élévation du trajet au départ : vers le récepteur, ou vers l'horizon s'il est masqué
    departure_angle_deg: f64,
    /// Atténuation de l'antenne directive dans cette direction, déjà comptée dans la puissance
    /// et le champ mais pas dans `path_loss_db`
    #[serde(skip_serializing_if = "Option::is_none")]
    tx_antenna_attenuation_db: Option<f64>,
    tx_ground_m: f64,
    rx_ground_m: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    rx_power_dbm: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    field_strength_dbuvm: Option<f64>,
    warnings: WarningsOut,
    intermediate: serde_json::Value,
    #[serde(skip_serializing_if = "Option::is_none")]
    profile: Option<ProfileOut>,
}

#[derive(Serialize)]
struct WarningsOut {
    flags: u32,
    messages: Vec<&'static str>,
}

#[derive(Serialize)]
struct ProfileOut {
    step_m: f64,
    /// Altitudes du MNE, sans le sursol
    elevations_m: Vec<f64>,
    /// Profil utilisé par le calcul, sursol compris
    obstacles_m: Vec<f64>,
}

struct P2pChecked {
    req: P2pRequest,
    a: LatLon,
    b: LatLon,
    params: itm::P2pParams,
    step: f64,
}

fn p2p_check(body: &str) -> Result<P2pChecked, AppError> {
    let req: P2pRequest = serde_json::from_str(body)?;
    let a = LatLon {
        lat: req.tx.lat,
        lon: req.tx.lon,
    };
    let b = LatLon {
        lat: req.rx.lat,
        lon: req.rx.lon,
    };
    check_point(a, "tx")?;
    check_point(b, "rx")?;
    let params = req.itm.to_params(req.tx.height_m, req.rx.height_m)?;
    if let Some(ant) = &req.budget.tx_antenna {
        ant.validate()?;
    }
    let d = geo::distance(a, b);
    if d < 100.0 {
        return Err(AppError::bad_request("tx-rx distance too short (< 100 m)"));
    }
    if d > LIMITS.max_p2p_km * 1000.0 {
        return Err(AppError::bad_request(format!(
            "distance > {} km",
            LIMITS.max_p2p_km
        )));
    }
    // Avec du sursol, toujours le pas de la carte : le dégagement au pied des antennes fait un
    // pas, donc la perte dépendrait du pas demandé.
    let step = if req.itm.clutter_height_m > 0.0 {
        coverage::ARCSEC3_M
    } else {
        req.profile_step_m
            .unwrap_or(LIMITS.profile_step_m)
            .clamp(10.0, 1000.0)
    };
    Ok(P2pChecked {
        req,
        a,
        b,
        params,
        step,
    })
}

/// Tiles needed by `POST /v1/p2p`.
#[wasm_bindgen]
pub fn p2p_tiles(body: &str) -> JsResult<String> {
    let run = || -> Result<String, AppError> {
        let c = p2p_check(body)?;
        let keys = geo::path_tiles(c.a, c.b);
        if keys.len() > LIMITS.max_tiles {
            return Err(AppError::bad_request(format!(
                "path too long: {} tiles needed (max {})",
                keys.len(),
                LIMITS.max_tiles
            )));
        }
        Ok(keys_json(&keys))
    };
    run().map_err(js_err)
}

/// `POST /v1/p2p`.
#[wasm_bindgen]
pub fn p2p(body: &str) -> JsResult<String> {
    let run = || -> Result<String, AppError> {
        let P2pChecked {
            req,
            a,
            b,
            params,
            step,
        } = p2p_check(body)?;
        let (elev, real_step, dist, missing) = ST.with_borrow(|s| {
            let (elev, real_step, dist) = geo::path_profile(&s.tiles, a, b, step);
            (elev, real_step, dist, s.tiles.take_missing())
        });
        if let (n, Some(key)) = missing {
            if n > 0 {
                return Err(AppError::internal(format!(
                    "tile not loaded: {} ({n} samples)",
                    key.name_ot()
                )));
            }
        }
        let mut raised = itm::raise_clutter(&elev, req.itm.clutter_height_m);
        raised[elev.len() - 1] = elev[elev.len() - 1];
        let r = itm::p2p(&params, &raised, real_step)?;
        let iv = r.intermediate;
        let brg = geo::bearing(a, b);
        let departure = iv.terrain_theta_hzn[0];
        let att = req
            .budget
            .tx_antenna
            .map(|ant| ant.attenuation_db(brg, departure));
        let link_loss = r.loss_db + att.unwrap_or(0.0);
        let rx_power = req
            .budget
            .eirp_dbm
            .map(|p| rx_power_dbm(p, req.budget.rx_gain_dbi, link_loss));
        let field = req
            .budget
            .eirp_dbm
            .map(|p| field_strength_dbuvm(p, link_loss, params.f_mhz));
        let resp = P2pResponse {
            path_loss_db: r.loss_db,
            free_space_loss_db: iv.a_fs_db,
            excess_loss_db: r.loss_db - iv.a_fs_db,
            mode: iv.mode.as_str(),
            path_geometry: iv.path_geometry.as_str(),
            distance_km: dist / 1000.0,
            bearing_deg: brg.to_degrees(),
            departure_angle_deg: departure.to_degrees(),
            tx_antenna_attenuation_db: att,
            tx_ground_m: elev[0],
            rx_ground_m: *elev.last().unwrap(),
            rx_power_dbm: rx_power,
            field_strength_dbuvm: field,
            warnings: WarningsOut {
                flags: r.warnings.0,
                messages: r.warnings.descriptions(),
            },
            intermediate: json!({
                "reference_attenuation_db": iv.a_ref_db,
                "delta_h_m": iv.delta_h_m,
                "horizon_distance_m": iv.d_hzn_m,
                "terrain_horizon_distance_m": iv.terrain_d_hzn_m,
                "effective_height_m": iv.h_e_m,
                "horizon_angle_rad": iv.theta_hzn,
                "surface_refractivity": iv.n_s,
                "gamma_e": iv.gamma_e,
            }),
            profile: req.include_profile.then_some(ProfileOut {
                step_m: real_step,
                elevations_m: elev,
                obstacles_m: raised,
            }),
        };
        Ok(serde_json::to_string(&resp)?)
    };
    run().map_err(js_err)
}

// ---------------------------------------------------------------- couverture

#[derive(Deserialize, Clone, Copy, PartialEq, Eq, Serialize, Default)]
#[serde(rename_all = "snake_case")]
enum Quantity {
    #[default]
    PathLoss,
    RxPower,
    FieldStrength,
}

fn d_rx_h() -> f64 {
    2.0
}
fn d_ds() -> u32 {
    1
}

#[derive(Deserialize)]
struct CoverageRequest {
    tx: Terminal,
    #[serde(default = "d_rx_h")]
    rx_height_m: f64,
    radius_km: f64,
    /// 1 = grille native GLO-90 (défaut) ; N = un pixel GLO-90 sur N (aperçu)
    #[serde(default = "d_ds")]
    downsample: u32,
    /// `nearest` (défaut, un appel ITM par pixel) ou `bilinear` (ancien rendu lissé)
    #[serde(default)]
    interp: coverage::Interp,
    /// ITM rapide, approché : absent / `false` / 0 = exact (défaut) ; `true` = N=20 ;
    /// entier N ≥ 1 = Δh recalculé tous les N pas (1 : quasi exact)
    #[serde(default)]
    fast: FastOpt,
    #[serde(flatten)]
    itm: ItmInput,
    #[serde(flatten)]
    budget: LinkBudget,
    #[serde(default)]
    output: Quantity,
}

/// Option `fast` : booléen ou pas N (0 = exact).
#[derive(Default, Clone, Copy)]
enum FastOpt {
    #[default]
    Off,
    Flag(bool),
    Stride(u32),
}

impl<'de> Deserialize<'de> for FastOpt {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let v = serde_json::Value::deserialize(d)?;
        match v {
            serde_json::Value::Null => Ok(FastOpt::Off),
            serde_json::Value::Bool(false) => Ok(FastOpt::Off),
            serde_json::Value::Bool(true) => Ok(FastOpt::Flag(true)),
            serde_json::Value::Number(n) => match n.as_u64() {
                Some(i) if i <= 100_000 => Ok(FastOpt::Stride(i as u32)),
                _ => Err(D::Error::custom(
                    "fast must be false, true or an integer between 0 and 100000",
                )),
            },
            _ => Err(D::Error::custom(
                "fast must be false, true or an integer between 0 and 100000",
            )),
        }
    }
}

impl FastOpt {
    fn stride(self) -> u32 {
        match self {
            FastOpt::Off | FastOpt::Flag(false) => 0,
            FastOpt::Flag(true) => itm::FAST_DEFAULT_STRIDE,
            FastOpt::Stride(n) => n,
        }
    }
}

fn coverage_check(body: &str) -> Result<(CoverageRequest, CoverageSpec), AppError> {
    let req: CoverageRequest = serde_json::from_str(body)?;
    let tx = LatLon {
        lat: req.tx.lat,
        lon: req.tx.lon,
    };
    check_point(tx, "tx")?;
    let lim = &LIMITS;
    if !(req.radius_km > 0.0 && req.radius_km <= lim.max_radius_km) {
        return Err(AppError::bad_request(format!(
            "radius_km must be in (0, {}]",
            lim.max_radius_km
        )));
    }
    if !(1..=8).contains(&req.downsample) {
        return Err(AppError::bad_request(
            "downsample must be between 1 (native GLO-90) and 8",
        ));
    }
    let g = coverage::grid_geometry(tx, req.radius_km * 1000.0, req.downsample, lim.max_radials);
    if g.width.max(g.height) > lim.max_grid_side {
        return Err(AppError::bad_request(format!(
            "grid too large ({}x{}, max {2}x{2}): reduce radius_km or use downsample",
            g.width, g.height, lim.max_grid_side
        )));
    }
    if req.output != Quantity::PathLoss && req.budget.eirp_dbm.is_none() {
        return Err(AppError::bad_request(
            "eirp_dbm is required for rx_power and field_strength",
        ));
    }
    let params = req.itm.to_params(req.tx.height_m, req.rx_height_m)?;
    if let Some(ant) = &req.budget.tx_antenna {
        ant.validate()?;
    }
    let fast = req.fast.stride();
    if fast > 100_000 {
        return Err(AppError::bad_request(
            "fast must be a boolean or an integer between 0 and 100000",
        ));
    }
    let spec = CoverageSpec {
        tx,
        radius_m: req.radius_km * 1000.0,
        downsample: req.downsample,
        params,
        clutter_m: req.itm.clutter_height_m,
        // `path_loss` reste la perte de propagation seule.
        antenna: req
            .budget
            .tx_antenna
            .filter(|_| req.output != Quantity::PathLoss),
        max_radials: lim.max_radials,
        interp: req.interp,
        fast,
    };
    Ok((req, spec))
}

/// Valide une requête `POST /v1/coverage` et renvoie
/// `{"tiles": [...], "radials": n, "nk": n}`. Sans calcul.
#[wasm_bindgen]
pub fn coverage_tiles(body: &str) -> JsResult<String> {
    let run = || -> Result<String, AppError> {
        let (_, spec) = coverage_check(body)?;
        let keys = keys_checked(geo::circle_bbox(spec.tx, spec.radius_m), LIMITS.max_tiles)?;
        Ok(keys_json(&keys))
    };
    run().map_err(js_err)
}

/// Phase 1 (un seul worker) : plan de la couverture, gardé dans l'état du worker.
/// Renvoie `{"radials", "block", "nk", "width", "height"}`. `block` : les blocs de radiales
/// gagnent à en être des multiples (ancres de Δh partagées) ; le résultat n'en dépend pas.
#[wasm_bindgen]
pub fn coverage_plan(body: &str) -> JsResult<String> {
    let run = || -> Result<String, AppError> {
        let (req, spec) = coverage_check(body)?;
        let plan = coverage::plan(&spec);
        let out = json!({
            "radials": plan.geom.n_radials,
            "block": coverage::shared_stride(&spec, plan.n_steps),
            "nk": plan.nk,
            "width": plan.geom.width,
            "height": plan.geom.height,
        })
        .to_string();
        ST.with_borrow_mut(|s| {
            s.cov = Some(CoverageState {
                body: body.to_string(),
                req,
                spec,
                plan,
            })
        });
        Ok(out)
    };
    run().map_err(js_err)
}

/// Masque des points polaires utiles du plan courant (vide en mode `bilinear`).
#[wasm_bindgen]
pub fn coverage_needed() -> Vec<u8> {
    ST.with_borrow_mut(|s| {
        s.cov
            .as_mut()
            .map(|c| c.plan.needed.clone())
            .unwrap_or_default()
    })
}

/// Stores the polar-point mask once for the following [`coverage_radials`] calls.
#[wasm_bindgen]
pub fn coverage_set_needed(needed: &[u8]) {
    ST.with_borrow_mut(|s| s.needed = needed.to_vec());
}

/// Phase 2 (tous les workers) : radiales `j0..j1`, `(j1 - j0) · nk` valeurs à plat.
/// The mask is the one stored by [`coverage_set_needed`] (empty in `bilinear` mode).
/// The counters (calls, errors, missing samples) are read with [`last_counts`].
#[wasm_bindgen]
pub fn coverage_radials(body: &str, j0: usize, j1: usize) -> JsResult<Vec<f32>> {
    let run = || -> Result<Vec<f32>, AppError> {
        let (_, spec) = coverage_check(body)?;
        let geom =
            coverage::grid_geometry(spec.tx, spec.radius_m, spec.downsample, spec.max_radials);
        let n_steps = ((spec.radius_m / geom.step_m).ceil() as usize).max(2);
        let mask_len = ST.with_borrow(|s| s.needed.len());
        if mask_len != 0 && mask_len != geom.n_radials * (n_steps + 1) {
            return Err(AppError::internal("inconsistent polar point mask"));
        }
        let ((out, calls, errors), (missing, _)) = ST.with_borrow(|s| {
            let r = coverage::radials(&s.tiles, &spec, &geom, n_steps, &s.needed, j0, j1);
            (r, s.tiles.take_missing())
        });
        ST.with_borrow_mut(|s| s.counts = (calls, errors, missing));
        Ok(out)
    };
    run().map_err(js_err)
}

/// `[ITM calls, ITM errors, samples on unloaded tiles]` of the last
/// [`coverage_radials`] of this worker.
#[wasm_bindgen]
pub fn last_counts() -> Vec<f64> {
    ST.with_borrow(|s| vec![s.counts.0 as f64, s.counts.1 as f64, s.counts.2 as f64])
}

/// Phase 3 (le worker du plan) : report sur la grille et conversion de grandeur.
/// Renvoie la grille (float32, nord → sud, NaN = pas de donnée) ; les métadonnées
/// (`bounds`, `unit`, `width`, `height`, `stats`) sont lues avec [`coverage_meta`].
#[wasm_bindgen]
pub fn coverage_finish(
    body: &str,
    polar: &[f32],
    itm_calls: f64,
    itm_errors: f64,
    missing_samples: f64,
    elapsed_ms: f64,
) -> JsResult<Vec<f32>> {
    let run = || -> Result<Vec<f32>, AppError> {
        let cov = ST.with_borrow_mut(|s| s.cov.take());
        let cov = match cov {
            Some(c) if c.body == body => c,
            _ => return Err(AppError::internal("no plan for this coverage")),
        };
        let p = &cov.plan;
        if polar.len() != p.geom.n_radials * p.nk {
            return Err(AppError::internal("inconsistent polar array size"));
        }
        if missing_samples > 0.0 {
            return Err(AppError::internal(format!(
                "{} DEM sample(s) fell on unloaded tiles; the coverage would be wrong",
                missing_samples
            )));
        }
        let mut grid = coverage::assemble(&cov.spec, p, polar);
        let mut stats = coverage::stats(
            &cov.spec,
            p,
            itm_calls as u64,
            itm_errors as u64,
            missing_samples as u64,
        );
        stats.elapsed_ms = elapsed_ms.max(0.0) as u128;

        let req = &cov.req;
        let f = cov.spec.params.f_mhz;
        let unit = match req.output {
            Quantity::PathLoss => "dB",
            Quantity::RxPower => {
                let (pw, g) = (req.budget.eirp_dbm.unwrap(), req.budget.rx_gain_dbi);
                grid.data
                    .iter_mut()
                    .for_each(|v| *v = rx_power_dbm(pw, g, *v as f64) as f32);
                "dBm"
            }
            Quantity::FieldStrength => {
                let pw = req.budget.eirp_dbm.unwrap();
                grid.data
                    .iter_mut()
                    .for_each(|v| *v = field_strength_dbuvm(pw, *v as f64, f) as f32);
                "dBuV/m"
            }
        };
        let meta = json!({
            "bounds": grid.bounds(),
            "unit": unit,
            "width": grid.width,
            "height": grid.height,
            "west": grid.west,
            "north": grid.north,
            "dlon": grid.dlon,
            "dlat": grid.dlat,
            "stats": stats,
        })
        .to_string();
        ST.with_borrow_mut(|s| s.meta = meta);
        Ok(grid.data)
    };
    run().map_err(js_err)
}

#[wasm_bindgen]
pub fn coverage_meta() -> String {
    ST.with_borrow(|s| s.meta.clone())
}

/// GeoTIFF float32 (EPSG:4326, Deflate, nodata −9999) d'une grille.
#[wasm_bindgen]
pub fn grid_geotiff(
    width: usize,
    height: usize,
    west: f64,
    north: f64,
    dlon: f64,
    dlat: f64,
    data: Vec<f32>,
) -> JsResult<Vec<u8>> {
    if data.len() != width * height {
        return Err(js_err(AppError::bad_request("inconsistent grid size")));
    }
    let g = coverage::Grid {
        width,
        height,
        west,
        north,
        dlon,
        dlat,
        data,
    };
    raster_out::grid_geotiff(&g).map_err(|e| js_err(AppError::internal(format!("GeoTIFF: {e}"))))
}

#[cfg(test)]
mod tests {
    use super::*;

    const P2P: &str = r#"{"tx":{"lat":45,"lon":5,"height_m":30},"radius_km":1,"frequency_mhz":145"#;

    /// 10 km link to the north over synthetic relief, with the `extra` JSON fields.
    fn link(extra: &str) -> serde_json::Value {
        let n = 1201;
        ST.with_borrow_mut(|s| {
            s.tiles.insert(
                TileKey { lat: 45, lon: 5 },
                Some(dem::Tile {
                    width: n,
                    height: n,
                    lon0: 5.0,
                    lat0: 46.0,
                    dlon: 1.0 / 1200.0,
                    dlat: 1.0 / 1200.0,
                    data: (0..n * n)
                        .map(|i| 300.0 + 30.0 * ((i / n) as f32 / 9.0).sin())
                        .collect(),
                }),
            )
        });
        let body = format!(
            r#"{{"tx":{{"lat":45.5,"lon":5.3,"height_m":20}},"rx":{{"lat":45.59,"lon":5.3,"height_m":2}},
            "frequency_mhz":446,"eirp_dbm":50,"include_profile":true{extra}}}"#
        );
        serde_json::from_str(&p2p(&body).unwrap()).unwrap()
    }

    #[test]
    fn link_antenna_and_clutter() {
        let num = |v: &serde_json::Value, k: &str| v[k].as_f64().unwrap();
        let bare = link("");
        // Antenna pointing away: 30 dB less power and field, same path loss.
        let back = link(r#","tx_antenna":{"azimuth_deg":180}"#);
        assert_eq!(num(&back, "path_loss_db"), num(&bare, "path_loss_db"));
        for k in ["rx_power_dbm", "field_strength_dbuvm"] {
            assert!((num(&bare, k) - num(&back, k) - 30.0).abs() < 1e-9, "{k}");
        }
        // Clutter: none at the foot of the antennas, whatever the requested step.
        let clutter = link(r#","clutter_height_m":15"#);
        assert!(num(&clutter, "path_loss_db") > num(&bare, "path_loss_db"));
        let get = |k: &str| -> Vec<f64> {
            serde_json::from_value(clutter["profile"][k].clone()).unwrap()
        };
        let (ground, top) = (get("elevations_m"), get("obstacles_m"));
        let n = ground.len() - 1;
        assert_eq!((top[0], top[n]), (ground[0], ground[n]));
        assert_eq!(top[n / 2], ground[n / 2] + 15.0);
        let other = link(r#","clutter_height_m":15,"profile_step_m":10"#);
        assert_eq!(num(&other, "path_loss_db"), num(&clutter, "path_loss_db"));
    }

    #[test]
    fn coverage_antenna_only_affects_power_and_field() {
        let ant = r#""eirp_dbm":30,"tx_antenna":{"azimuth_deg":10}"#;
        let spec = |out: &str| {
            coverage_check(&format!(r#"{P2P},{ant},"output":"{out}"}}"#))
                .unwrap_or_else(|e| panic!("{}", e.message))
                .1
        };
        assert!(spec("rx_power").antenna.is_some());
        assert!(spec("path_loss").antenna.is_none());
        for bad in [
            r#""clutter_height_m":101"#,
            r#""tx_antenna":{"azimuth_deg":400}"#,
        ] {
            assert!(coverage_check(&format!("{P2P},{bad}}}")).is_err(), "{bad}");
        }
    }

    #[test]
    fn fast_option_error_is_clear() {
        let err = coverage_check(&format!(r#"{P2P},"fast":-1}}"#))
            .err()
            .expect("negative fast must be rejected");
        assert!(err.message.contains("fast must be"), "{}", err.message);
    }

    #[test]
    fn fast_option_accepts_bool_and_integer() {
        for (value, stride) in [("true", 20), ("false", 0), ("0", 0), ("12", 12)] {
            let (_, spec) =
                coverage_check(&format!(r#"{P2P},"fast":{value}}}"#)).expect("valid fast value");
            assert_eq!(spec.fast, stride);
        }
        let (_, spec) = coverage_check(&format!("{P2P}}}")).expect("missing fast is exact");
        assert_eq!(spec.fast, 0);
    }
}
