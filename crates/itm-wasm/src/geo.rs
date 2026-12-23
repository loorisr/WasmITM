//! Géométrie sphérique (grand cercle) et extraction de profils de terrain.

use crate::coverage::glo90_pixel_deg;
use crate::dem::{normalize_lon, TileKey, TileSet};

/// Rayon terrestre moyen (m).
pub const EARTH_R: f64 = 6_371_008.8;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LatLon {
    pub lat: f64,
    pub lon: f64,
}

/// Distance orthodromique (m), formule de haversine.
pub fn distance(a: LatLon, b: LatLon) -> f64 {
    let (p1, p2) = (a.lat.to_radians(), b.lat.to_radians());
    let dp = p2 - p1;
    let dl = (b.lon - a.lon).to_radians();
    let h = (dp / 2.0).sin().powi(2) + p1.cos() * p2.cos() * (dl / 2.0).sin().powi(2);
    2.0 * EARTH_R * h.sqrt().min(1.0).asin()
}

/// Azimut initial (radians, 0 = nord, sens horaire, dans [0, 2π)).
pub fn bearing(a: LatLon, b: LatLon) -> f64 {
    let (p1, p2) = (a.lat.to_radians(), b.lat.to_radians());
    let dl = (b.lon - a.lon).to_radians();
    let y = dl.sin() * p2.cos();
    let x = p1.cos() * p2.sin() - p1.sin() * p2.cos() * dl.cos();
    y.atan2(x).rem_euclid(std::f64::consts::TAU)
}

/// Grand cercle partant de `a` selon un azimut (rad), sinus et cosinus fixes déjà calculés.
struct Ray {
    l1: f64,
    sin_p1: f64,
    cos_p1: f64,
    sin_brg: f64,
    cos_brg: f64,
}

impl Ray {
    fn new(a: LatLon, brg: f64) -> Self {
        let (sin_p1, cos_p1) = a.lat.to_radians().sin_cos();
        let (sin_brg, cos_brg) = brg.sin_cos();
        Self {
            l1: a.lon.to_radians(),
            sin_p1,
            cos_p1,
            sin_brg,
            cos_brg,
        }
    }

    /// Point à la distance angulaire δ, donnée par (sin δ, cos δ).
    fn at(&self, (sin_d, cos_d): (f64, f64)) -> LatLon {
        let sp2 = self.sin_p1 * cos_d + self.cos_p1 * sin_d * self.cos_brg;
        let p2 = sp2.clamp(-1.0, 1.0).asin();
        let l2 = self.l1 + (self.sin_brg * sin_d * self.cos_p1).atan2(cos_d - self.sin_p1 * sp2);
        LatLon {
            lat: p2.to_degrees(),
            lon: normalize_lon(l2.to_degrees()),
        }
    }
}

/// Point atteint depuis `a` selon un azimut (rad) et une distance (m).
pub fn destination(a: LatLon, brg: f64, d: f64) -> LatLon {
    Ray::new(a, brg).at((d / EARTH_R).sin_cos())
}

/// Emprise (sud, ouest, nord, est) d'un cercle de rayon `r` (m) — avec une marge.
pub fn circle_bbox(c: LatLon, r: f64) -> (f64, f64, f64, f64) {
    let dlat = (r / EARTH_R).to_degrees() * 1.02 + 0.01;
    let coslat = (c.lat.abs() + dlat).min(89.0).to_radians().cos();
    let dlon = (dlat / coslat).min(180.0);
    (
        (c.lat - dlat).max(-90.0),
        c.lon - dlon,
        (c.lat + dlat).min(90.0),
        c.lon + dlon,
    )
}

/// Adds the 1° tiles whose pixels are needed for bilinear interpolation at `p`:
/// the containing tile, plus each neighbour when `p` is within about one pixel
/// of an edge or a corner.
pub fn add_point_tiles(keys: &mut Vec<TileKey>, p: LatLon) {
    add_point_tiles_margin(keys, p, 0.0);
}

/// Like [`add_point_tiles`], for any point within `margin_m` metres of `p`:
/// a neighbour is added when `p` is closer than one pixel plus `margin_m` to
/// the shared edge or corner.
fn add_point_tiles_margin(keys: &mut Vec<TileKey>, p: LatLon, margin_m: f64) {
    fn add(keys: &mut Vec<TileKey>, key: TileKey) {
        if !keys.contains(&key) {
            keys.push(key);
        }
    }
    add(keys, TileKey::containing(p.lat, p.lon));
    let (dlat, dlon) = glo90_pixel_deg(p.lat);
    let m_lat = (margin_m / EARTH_R).to_degrees();
    let m_lon = m_lat / p.lat.to_radians().cos().max(0.01);
    let (tol_lat, tol_lon) = (1.01 * dlat + m_lat, 1.01 * dlon + m_lon);
    let fy = p.lat - p.lat.floor();
    let fx = p.lon - p.lon.floor();
    let south = fy < tol_lat;
    let north = 1.0 - fy < tol_lat;
    let west = fx < tol_lon;
    let east = 1.0 - fx < tol_lon;
    for dy in -1..=1 {
        for dx in -1..=1 {
            if dy == 0 && dx == 0 {
                continue;
            }
            if (dy < 0 && !south) || (dy > 0 && !north) || (dx < 0 && !west) || (dx > 0 && !east) {
                continue;
            }
            // Centre of the neighbouring tile row/column: robust whatever the margin.
            let lat = if dy == 0 {
                p.lat
            } else {
                p.lat.floor() + 0.5 + dy as f64
            };
            let lon = if dx == 0 {
                p.lon
            } else {
                p.lon.floor() + 0.5 + dx as f64
            };
            if !(-90.0..90.0).contains(&lat) {
                continue;
            }
            add(keys, TileKey::containing(lat, normalize_lon(lon)));
        }
    }
}

/// Tiles actually crossed by the great circle `a` → `b` (and their bilinear
/// neighbours), instead of the whole rectangular bounding box.
pub fn path_tiles(a: LatLon, b: LatLon) -> Vec<TileKey> {
    const SAMPLE_M: f64 = 500.0;
    let d = distance(a, b);
    let brg = bearing(a, b);
    let n = ((d / SAMPLE_M).ceil() as usize).max(1);
    // Every profile sample lies within half a sampling step of one of these
    // points: the margin catches a tile corner clipped between two samples.
    let margin = 0.5 * d / n as f64;
    let mut keys = Vec::new();
    for i in 0..=n {
        let p = destination(a, brg, d * i as f64 / n as f64);
        add_point_tiles_margin(&mut keys, p, margin);
    }
    keys
}

/// (sin, cos) de la distance angulaire des points 0 à `n` d'une radiale au pas `step` (m).
pub fn step_trig(step: f64, n: usize) -> Vec<(f64, f64)> {
    (0..=n)
        .map(|i| (step * i as f64 / EARTH_R).sin_cos())
        .collect()
}

/// Profil le long d'une radiale : `n + 1` altitudes espacées de `step` à partir de `a`.
pub fn radial_profile(tiles: &TileSet, a: LatLon, brg: f64, step: f64, n: usize) -> Vec<f64> {
    radial_profile_with(tiles, a, brg, &step_trig(step, n))
}

/// Comme [`radial_profile`], avec les distances de [`step_trig`], communes à toute une carte.
pub fn radial_profile_with(tiles: &TileSet, a: LatLon, brg: f64, trig: &[(f64, f64)]) -> Vec<f64> {
    let ray = Ray::new(a, brg);
    let mut last = None;
    trig.iter()
        .map(|&t| {
            let p = ray.at(t);
            tiles.elevation_near(p.lat, p.lon, &mut last)
        })
        .collect()
}

/// Comme [`radial_profile_with`], mais la position n'est exacte que tous les 16 points et
/// interpolée entre eux : moins d'un mètre d'écart au pas de 3", bien moins qu'un pixel.
pub fn radial_profile_approx(
    tiles: &TileSet,
    a: LatLon,
    brg: f64,
    trig: &[(f64, f64)],
) -> Vec<f64> {
    let mut last = None;
    let mut out = vec![0.0; trig.len()];
    let mut rest = &mut out[..];
    approx_positions(a, brg, trig, |p, step, n| {
        let (line, tail) = std::mem::take(&mut rest).split_at_mut(n);
        tiles.elevation_line((p.lat, p.lon), step, line, &mut last);
        rest = tail;
    });
    out
}

/// Découpe la radiale en segments : `f(premier point, pas (Δlat, Δlon), nombre de points)`.
fn approx_positions(
    a: LatLon,
    brg: f64,
    trig: &[(f64, f64)],
    mut f: impl FnMut(LatLon, (f64, f64), usize),
) {
    const BLOCK: usize = 16;
    let Some(&first) = trig.first() else { return };
    let ray = Ray::new(a, brg);
    let mut p0 = ray.at(first);
    for block in trig[1..].chunks(BLOCK) {
        let p1 = ray.at(block[block.len() - 1]);
        let n = block.len() as f64;
        let dlat = (p1.lat - p0.lat) / n;
        // Différence ramenée dans [-180, 180) : la radiale peut franchir l'antiméridien.
        let dlon = normalize_lon(p1.lon - p0.lon) / n;
        f(p0, (dlat, dlon), block.len());
        p0 = p1;
    }
    f(p0, (0.0, 0.0), 1);
}

/// Profil entre deux points avec un pas proche de `target_step` (m).
/// Renvoie (altitudes, pas réel, distance totale).
pub fn path_profile(
    tiles: &TileSet,
    a: LatLon,
    b: LatLon,
    target_step: f64,
) -> (Vec<f64>, f64, f64) {
    let d = distance(a, b);
    let n = ((d / target_step).ceil() as usize).max(2);
    let step = d / n as f64;
    let brg = bearing(a, b);
    (radial_profile(tiles, a, brg, step, n), step, d)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn distance_paris_lyon() {
        let paris = LatLon {
            lat: 48.8566,
            lon: 2.3522,
        };
        let lyon = LatLon {
            lat: 45.7640,
            lon: 4.8357,
        };
        let d = distance(paris, lyon);
        assert!((d - 392_000.0).abs() < 3_000.0, "{d}");
        let back = destination(paris, bearing(paris, lyon), d);
        assert!((back.lat - lyon.lat).abs() < 1e-6 && (back.lon - lyon.lon).abs() < 1e-6);
    }

    #[test]
    fn path_tiles_follow_the_path() {
        let a = LatLon {
            lat: 45.5,
            lon: 0.5,
        };
        let b = LatLon {
            lat: 45.5,
            lon: 0.6,
        };
        let keys = path_tiles(a, b);
        assert_eq!(keys, vec![TileKey { lat: 45, lon: 0 }]);
    }

    #[test]
    fn path_tiles_cross_antimeridian() {
        let a = LatLon {
            lat: 0.5,
            lon: 179.5,
        };
        let b = LatLon {
            lat: 0.5,
            lon: -179.5,
        };
        let keys = path_tiles(a, b);
        assert!(keys.contains(&TileKey { lat: 0, lon: 179 }));
        assert!(keys.contains(&TileKey { lat: 0, lon: -180 }));
        assert!(keys.len() <= 4);
    }

    #[test]
    fn point_tiles_include_bilinear_neighbours() {
        // At the exact south-west corner of tile (45, 5), interpolation also
        // reads the south, west and south-west tiles.
        let mut keys = Vec::new();
        add_point_tiles(
            &mut keys,
            LatLon {
                lat: 45.0,
                lon: 5.0,
            },
        );
        for k in [
            TileKey { lat: 45, lon: 5 },
            TileKey { lat: 44, lon: 5 },
            TileKey { lat: 45, lon: 4 },
            TileKey { lat: 44, lon: 4 },
        ] {
            assert!(keys.contains(&k), "missing {k:?} in {keys:?}");
        }
    }

    #[test]
    fn approx_positions_stay_close() {
        let step = 92.66;
        for (lat, lon) in [(45.5, 6.0), (-0.2, 179.9), (84.0, -20.0)] {
            let a = LatLon { lat, lon };
            for n in [1, 2, 16, 17, 1079] {
                for deg in [0.0_f64, 33.0, 90.0, 200.0, 271.0] {
                    let brg = deg.to_radians();
                    let mut i = 0;
                    approx_positions(a, brg, &step_trig(step, n), |p0, (dlat, dlon), len| {
                        for q in 0..len {
                            let p = LatLon {
                                lat: p0.lat + q as f64 * dlat,
                                lon: p0.lon + q as f64 * dlon,
                            };
                            let e = distance(p, destination(a, brg, step * i as f64));
                            assert!(e < 1.0, "{a:?} {deg}° point {i}/{n} : {e} m");
                            i += 1;
                        }
                    });
                    assert_eq!(i, n + 1);
                }
            }
        }
    }

    /// Every tile read by `path_profile` (bilinear neighbours included) is in
    /// `path_tiles`, including paths that clip a tile corner between samples.
    #[test]
    fn path_tiles_cover_every_profile_sample() {
        let mut seed = 12345u64;
        let mut rnd = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut cases = Vec::new();
        // Paths passing within a few hundred metres of a tile corner: they may
        // clip the corner tile between two 500 m samples.
        for _ in 0..400 {
            let c = LatLon {
                lat: 46.0,
                lon: 6.0,
            };
            let brg = std::f64::consts::TAU * rnd();
            let off = destination(c, brg + std::f64::consts::FRAC_PI_2, 400.0 * (rnd() - 0.5));
            let a = destination(off, brg + std::f64::consts::PI, 5_000.0 + 20_000.0 * rnd());
            let b = destination(off, brg, 5_000.0 + 20_000.0 * rnd());
            cases.push((a, b));
        }
        for _ in 0..300 {
            let a = LatLon {
                lat: -60.0 + 140.0 * rnd(),
                lon: -180.0 + 360.0 * rnd(),
            };
            let brg = std::f64::consts::TAU * rnd();
            let d = 1_000.0 + 300_000.0 * rnd();
            cases.push((a, destination(a, brg, d)));
        }
        for (a, b) in cases {
            let keys = path_tiles(a, b);
            let d = distance(a, b);
            let n = ((d / 90.0).ceil() as usize).max(2);
            let brg = bearing(a, b);
            for i in 0..=n {
                let p = destination(a, brg, d * i as f64 / n as f64);
                let mut need = Vec::new();
                add_point_tiles(&mut need, p);
                for k in need {
                    assert!(
                        keys.contains(&k),
                        "{a:?} -> {b:?}: {k:?} missing at sample {i}"
                    );
                }
            }
        }
    }
}
