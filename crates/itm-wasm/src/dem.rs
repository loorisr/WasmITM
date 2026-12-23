//! MNE Copernicus GLO-90 (tuiles COG de 1°x1°), décodé depuis des octets.
//!
//! Version navigateur du module `dem` de RustITM : le téléchargement et le cache sont faits
//! côté JavaScript (fetch + Cache API) ; ici on ne fait que décoder et interroger les tuiles.
//! Les tuiles absentes du jeu Copernicus (océan ouvert) sont traitées comme altitude 0 m.
//! Les altitudes sont des hauteurs orthométriques (géoïde EGM2008) du modèle de *surface*
//! (bâtiments et végétation inclus).

use std::cell::{Cell, RefCell};
use std::collections::HashMap;
use std::io::Cursor;

use tiff::decoder::{Decoder, DecodingResult};
use tiff::tags::Tag;

/// Identifiant d'une tuile : coin sud-ouest en degrés entiers.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct TileKey {
    pub lat: i32,
    pub lon: i32,
}

impl TileKey {
    pub fn containing(lat: f64, lon: f64) -> Self {
        let mut lon_i = lon.floor() as i32;
        if lon_i >= 180 {
            lon_i -= 360;
        }
        if lon_i < -180 {
            lon_i += 360;
        }
        Self {
            lat: (lat.floor() as i32).clamp(-90, 89),
            lon: lon_i,
        }
    }

    /// Nom officiel Copernicus, ex. `Copernicus_DSM_COG_30_N45_00_E005_00_DEM`.
    pub fn name(&self) -> String {
        let ns = if self.lat >= 0 { 'N' } else { 'S' };
        let ew = if self.lon >= 0 { 'E' } else { 'W' };
        format!(
            "Copernicus_DSM_COG_30_{}{:02}_00_{}{:03}_00_DEM",
            ns,
            self.lat.abs(),
            ew,
            self.lon.abs()
        )
    }

    /// Nom de la tuile sur le miroir OpenTopography, ex. `Copernicus_DSM_30_N45_00_E005_00_DEM`.
    pub fn name_ot(&self) -> String {
        self.name().replace("_COG_", "_")
    }
}

/// Tuile décodée en mémoire.
#[derive(Debug)]
pub struct Tile {
    pub width: usize,
    pub height: usize,
    /// Longitude du centre du pixel (0,0)
    pub lon0: f64,
    /// Latitude du centre du pixel (0,0)
    pub lat0: f64,
    pub dlon: f64,
    pub dlat: f64,
    /// Altitudes (m), valeurs aberrantes ramenées à 0
    pub data: Vec<f32>,
}

impl Tile {
    #[inline]
    fn px(&self, row: usize, col: usize) -> f32 {
        self.data[row * self.width + col]
    }

    /// Plus proche voisin (utilisé aux bords pour aller chercher dans la tuile voisine).
    #[inline]
    fn nearest(&self, lat: f64, lon: f64) -> f32 {
        let c = ((lon - self.lon0) / self.dlon)
            .round()
            .clamp(0.0, (self.width - 1) as f64) as usize;
        let r = ((self.lat0 - lat) / self.dlat)
            .round()
            .clamp(0.0, (self.height - 1) as f64) as usize;
        self.px(r, c)
    }
}

fn clean(v: f32) -> f32 {
    // Copernicus n'a pas de nodata officiel ; on protège quand même contre les valeurs aberrantes.
    if v.is_finite() && v > -1000.0 && v < 9000.0 {
        v
    } else {
        0.0
    }
}

/// Décode une tuile GeoTIFF (COG ou non) en mémoire.
pub fn read_geotiff_bytes(bytes: &[u8]) -> Result<Tile, String> {
    read_geotiff_inner(bytes).map_err(|e| format!("GeoTIFF decoding: {e}"))
}

fn read_geotiff_inner(bytes: &[u8]) -> Result<Tile, Box<dyn std::error::Error>> {
    let mut dec = Decoder::new(Cursor::new(bytes))?;
    let (w, h) = dec.dimensions()?;
    let scale = dec.get_tag_f64_vec(Tag::ModelPixelScaleTag)?;
    let tie = dec.get_tag_f64_vec(Tag::ModelTiepointTag)?;
    if scale.len() < 2 || tie.len() < 6 {
        return Err("invalid GeoTIFF georeferencing".into());
    }
    let mut pixel_is_point = false;
    if let Ok(keys) = dec.get_tag_u16_vec(Tag::GeoKeyDirectoryTag) {
        for k in keys.chunks(4).skip(1) {
            if k.len() == 4 && k[0] == 1025 && k[1] == 0 {
                pixel_is_point = k[3] == 2;
            }
        }
    }
    let nodata: Option<f32> = dec
        .get_tag_ascii_string(Tag::GdalNodata)
        .ok()
        .and_then(|s| s.trim_matches(char::from(0)).trim().parse().ok());

    let (dlon, dlat) = (scale[0], scale[1]);
    let (i, j, x, y) = (tie[0], tie[1], tie[3], tie[4]);
    let mut lon0 = x - i * dlon;
    let mut lat0 = y + j * dlat;
    if !pixel_is_point {
        lon0 += dlon / 2.0;
        lat0 -= dlat / 2.0;
    }

    let mut data: Vec<f32> = match dec.read_image()? {
        DecodingResult::F32(v) => v,
        DecodingResult::F64(v) => v.into_iter().map(|x| x as f32).collect(),
        DecodingResult::I16(v) => v.into_iter().map(|x| x as f32).collect(),
        DecodingResult::U16(v) => v.into_iter().map(|x| x as f32).collect(),
        DecodingResult::I32(v) => v.into_iter().map(|x| x as f32).collect(),
        _ => return Err("unsupported pixel type".into()),
    };
    if data.len() != (w as usize) * (h as usize) {
        return Err("unexpected data size (multiple bands?)".into());
    }
    for v in data.iter_mut() {
        *v = if Some(*v) == nodata { 0.0 } else { clean(*v) };
    }
    Ok(Tile {
        width: w as usize,
        height: h as usize,
        lon0,
        lat0,
        dlon,
        dlat,
        data,
    })
}

pub fn keys_for_bbox(south: f64, west: f64, north: f64, east: f64) -> Vec<TileKey> {
    let mut keys = Vec::new();
    let lat_a = south.floor() as i32;
    let lat_b = north.floor() as i32;
    let lon_a = west.floor() as i32;
    let mut lon_b = east.floor() as i32;
    // A bbox may cross the antimeridian without being unwrapped (west > east).
    if lon_b < lon_a {
        lon_b += 360;
    }
    for lat in lat_a.max(-90)..=lat_b.min(89) {
        for lon in lon_a..=lon_b {
            let k = TileKey::containing(lat as f64 + 0.5, lon as f64 + 0.5);
            if !keys.contains(&k) {
                keys.push(k);
            }
        }
    }
    keys
}

/// Dernière tuile utilisée (`None` : mer), pour ne pas la rechercher à chaque point.
type LastTile<'a> = Option<(TileKey, Option<&'a Tile>)>;

/// Ensemble de tuiles chargées. `None` = tuile inexistante (mer).
#[derive(Default)]
pub struct TileSet {
    tiles: HashMap<TileKey, Option<Tile>>,
    /// Samples that landed on a tile that was never loaded (a bug or a race,
    /// unlike sea tiles, which are explicitly stored as `None`).
    missing_samples: Cell<u64>,
    first_missing: RefCell<Option<TileKey>>,
}

impl TileSet {
    pub fn insert(&mut self, key: TileKey, tile: Option<Tile>) {
        self.tiles.insert(key, tile);
    }

    pub fn contains(&self, key: TileKey) -> bool {
        self.tiles.contains_key(&key)
    }

    pub fn remove(&mut self, key: TileKey) {
        self.tiles.remove(&key);
    }

    pub fn clear(&mut self) {
        self.tiles.clear();
    }

    pub fn len(&self) -> usize {
        self.tiles.len()
    }

    pub fn is_empty(&self) -> bool {
        self.tiles.is_empty()
    }

    #[inline]
    fn note_missing(&self, key: TileKey) -> f64 {
        self.missing_samples.set(self.missing_samples.get() + 1);
        let mut first = self.first_missing.borrow_mut();
        if first.is_none() {
            *first = Some(key);
        }
        f64::NAN
    }

    /// Number of samples that hit an unloaded tile since the last call, and the
    /// first such tile. Sea tiles are not counted.
    pub fn take_missing(&self) -> (u64, Option<TileKey>) {
        let n = self.missing_samples.replace(0);
        let key = self.first_missing.borrow_mut().take();
        (n, key)
    }

    fn nearest_global(&self, lat: f64, lon: f64, dlat: f64) -> f64 {
        // Les centres de pixels sont sur `k/1200` : à une latitude entière (46,0 par
        // exemple), c'est la première ligne de la tuile du dessous (N45), pas N46.
        let key = TileKey::containing(lat - 0.5 * dlat, lon);
        match self.tiles.get(&key) {
            Some(Some(t)) => f64::from(t.nearest(lat, lon)),
            Some(None) => 0.0,
            None => self.note_missing(key),
        }
    }

    /// Altitude (m) by bilinear interpolation; 0 m for the sea, NaN when the
    /// containing tile is not loaded (see [`TileSet::take_missing`]).
    pub fn elevation(&self, lat: f64, lon: f64) -> f64 {
        self.elevation_near(lat, lon, &mut None)
    }

    /// Like [`TileSet::elevation`] for a run of neighbouring points: `last` keeps the
    /// last tile used, to avoid looking it up again for each point.
    pub fn elevation_near<'a>(&'a self, lat: f64, lon: f64, last: &mut LastTile<'a>) -> f64 {
        let lon = normalize_lon(lon);
        let key = TileKey::containing(lat, lon);
        let t = match self.tile_near(key, last) {
            Some(Some(t)) => t,
            Some(None) => return 0.0,
            None => return self.note_missing(key),
        };
        let fc = (lon - t.lon0) / t.dlon;
        let fr = (t.lat0 - lat) / t.dlat;
        let c0 = fc.floor();
        let r0 = fr.floor();
        let (wx, wy) = (fc - c0, fr - r0);
        let (c0, r0) = (c0 as i64, r0 as i64);
        let get = |r: i64, c: i64| -> f64 {
            if r >= 0 && c >= 0 && (r as usize) < t.height && (c as usize) < t.width {
                f64::from(t.px(r as usize, c as usize))
            } else {
                // Pixel dans une tuile voisine
                let la = t.lat0 - r as f64 * t.dlat;
                let lo = normalize_lon(t.lon0 + c as f64 * t.dlon);
                self.nearest_global(la, lo, t.dlat)
            }
        };
        let v00 = get(r0, c0);
        let v01 = get(r0, c0 + 1);
        let v10 = get(r0 + 1, c0);
        let v11 = get(r0 + 1, c0 + 1);
        let top = v00 * (1.0 - wx) + v01 * wx;
        let bot = v10 * (1.0 - wx) + v11 * wx;
        top * (1.0 - wy) + bot * wy
    }

    /// Tuile de clé `key` : `None` si elle n'est pas chargée, `Some(None)` en mer.
    fn tile_near<'a>(&'a self, key: TileKey, last: &mut LastTile<'a>) -> Option<Option<&'a Tile>> {
        match *last {
            Some((k, t)) if k == key => Some(t),
            _ => {
                let t = self.tiles.get(&key)?.as_ref();
                *last = Some((key, t));
                Some(t)
            }
        }
    }

    /// Altitudes des points `lat + q·dlat, lon + q·dlon`, comme [`TileSet::elevation_near`] à
    /// l'arrondi `f32` près. Plus rapide : un segment qui tient dans une tuile n'est testé
    /// qu'une fois.
    pub fn elevation_line<'a>(
        &'a self,
        (lat, lon): (f64, f64),
        (dlat, dlon): (f64, f64),
        out: &mut [f64],
        last: &mut LastTile<'a>,
    ) {
        if let Some(Some(t)) = self.tile_near(TileKey::containing(lat, lon), last) {
            let (c0, r0) = ((lon - t.lon0) / t.dlon, (t.lat0 - lat) / t.dlat);
            let (dc, dr) = (dlon / t.dlon, -dlat / t.dlat);
            let at = |q: usize| (c0 + q as f64 * dc, r0 + q as f64 * dr);
            // Positions monotones : les deux bouts suffisent à garantir les points intermédiaires.
            let inside = |(c, r): (f64, f64)| {
                c >= 0.0 && r >= 0.0 && c < (t.width - 1) as f64 && r < (t.height - 1) as f64
            };
            if inside(at(0)) && inside(at(out.len().saturating_sub(1))) {
                for (q, o) in out.iter_mut().enumerate() {
                    let (c, r) = at(q);
                    let (ci, ri) = (c as i32, r as i32);
                    let (wx, wy) = ((c - f64::from(ci)) as f32, (r - f64::from(ri)) as f32);
                    let i = ri as usize * t.width + ci as usize;
                    let (a, b) = (&t.data[i..i + 2], &t.data[i + t.width..i + t.width + 2]);
                    let top = a[0] + (a[1] - a[0]) * wx;
                    let bot = b[0] + (b[1] - b[0]) * wx;
                    *o = f64::from(top + (bot - top) * wy);
                }
                return;
            }
        }
        for (q, o) in out.iter_mut().enumerate() {
            let q = q as f64;
            *o = self.elevation_near(lat + q * dlat, lon + q * dlon, last);
        }
    }
}

pub fn normalize_lon(lon: f64) -> f64 {
    let mut l = lon;
    while l >= 180.0 {
        l -= 360.0;
    }
    while l < -180.0 {
        l += 360.0;
    }
    l
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tile_names() {
        assert_eq!(
            TileKey::containing(45.5, 5.2).name(),
            "Copernicus_DSM_COG_30_N45_00_E005_00_DEM"
        );
        assert_eq!(
            TileKey::containing(-0.5, -0.5).name(),
            "Copernicus_DSM_COG_30_S01_00_W001_00_DEM"
        );
        assert_eq!(
            TileKey::containing(-0.5, -0.5).name_ot(),
            "Copernicus_DSM_30_S01_00_W001_00_DEM"
        );
        assert_eq!(
            TileKey::containing(48.85, 2.35).name(),
            "Copernicus_DSM_COG_30_N48_00_E002_00_DEM"
        );
        assert_eq!(
            TileKey::containing(-33.9, 151.2).name(),
            "Copernicus_DSM_COG_30_S34_00_E151_00_DEM"
        );
    }

    #[test]
    fn bbox_keys() {
        let k = keys_for_bbox(45.2, 5.8, 46.1, 6.3);
        assert_eq!(k.len(), 4);
    }

    #[test]
    fn bbox_across_antimeridian() {
        let k = keys_for_bbox(-0.5, 179.5, 0.5, 180.5);
        assert!(k.contains(&TileKey { lat: 0, lon: 179 }));
        assert!(k.contains(&TileKey { lat: 0, lon: -180 }));
        // Unwrapped form (west > east) is accepted too.
        let k2 = keys_for_bbox(-0.5, 179.5, 0.5, -179.5);
        assert!(k2.contains(&TileKey { lat: 0, lon: 179 }));
        assert!(k2.contains(&TileKey { lat: 0, lon: -180 }));
    }

    fn flat_tile(value: f32, lon0: f64, lat0: f64, dlon: f64, dlat: f64) -> Tile {
        Tile {
            width: 4,
            height: 4,
            lon0,
            lat0,
            dlon,
            dlat,
            data: vec![value; 16],
        }
    }

    #[test]
    fn missing_tile_is_nan_and_counted() {
        let ts = TileSet::default();
        assert!(ts.elevation(45.5, 5.5).is_nan());
        let (n, key) = ts.take_missing();
        assert_eq!(n, 1);
        assert_eq!(key, Some(TileKey { lat: 45, lon: 5 }));
        // The counter is reset by take_missing.
        assert_eq!(ts.take_missing().0, 0);
    }

    #[test]
    fn sea_tile_is_zero_and_not_missing() {
        let mut ts = TileSet::default();
        ts.insert(TileKey { lat: 45, lon: 5 }, None);
        assert_eq!(ts.elevation(45.5, 5.5), 0.0);
        assert_eq!(ts.take_missing().0, 0);
    }

    #[test]
    fn elevation_reads_neighbour_tiles_at_edges() {
        // 1° x 1° tiles with 4 x 4 pixels of 0.25° (PixelIsArea centres).
        let mut ts = TileSet::default();
        ts.insert(
            TileKey { lat: 45, lon: 5 },
            Some(Tile {
                width: 4,
                height: 4,
                lon0: 5.125,
                lat0: 45.875,
                dlon: 0.25,
                dlat: 0.25,
                data: (1..=16).map(|v| v as f32).collect(),
            }),
        );
        // Sea neighbours: bilinear at (45.0, 5.0) looks across both edges.
        ts.insert(
            TileKey { lat: 44, lon: 5 },
            Some(flat_tile(0.0, 5.125, 44.875, 0.25, 0.25)),
        );
        ts.insert(
            TileKey { lat: 45, lon: 4 },
            Some(flat_tile(200.0, 4.125, 45.875, 0.25, 0.25)),
        );
        ts.insert(
            TileKey { lat: 44, lon: 4 },
            Some(flat_tile(300.0, 4.125, 44.875, 0.25, 0.25)),
        );
        // v00 = 200, v01 = z[12] = 13, v10 = 300, v11 = 0; wx = wy = 0.5.
        let expected = ((200.0 + 13.0) / 2.0 + (300.0 + 0.0) / 2.0) / 2.0;
        assert!((ts.elevation(45.0, 5.0) - expected).abs() < 1e-9);
        assert_eq!(ts.take_missing().0, 0);
    }
    /// Copernicus layout: pixel centres on `k/1200`, the first row on the north edge.
    fn copernicus_tile(lat: i32, lon: i32, f: impl Fn(f64, f64) -> f32) -> (TileKey, Option<Tile>) {
        const N: usize = 1200;
        let d = 1.0 / N as f64;
        let (lon0, lat0) = (f64::from(lon), f64::from(lat) + 1.0);
        let data = (0..N * N)
            .map(|i| f(lat0 - (i / N) as f64 * d, lon0 + (i % N) as f64 * d))
            .collect();
        let tile = Tile {
            width: N,
            height: N,
            lon0,
            lat0,
            dlon: d,
            dlat: d,
            data,
        };
        (TileKey { lat, lon }, Some(tile))
    }

    /// Just above an integer latitude, the lower pixels are the first row of the tile below.
    #[test]
    fn south_edge_reads_the_tile_below() {
        let plane = |lat: f64, lon: f64| ((lat - 44.0) * 1000.0 + (lon - 5.0) * 300.0) as f32;
        let mut ts = TileSet::default();
        for (la, lo) in [(44, 5), (45, 5)] {
            let (k, t) = copernicus_tile(la, lo, plane);
            ts.insert(k, t);
        }
        for q in 0..=10 {
            let lat = 45.0 + f64::from(q) * 0.2 / 1200.0;
            let (z, want) = (ts.elevation(lat, 5.5), f64::from(plane(lat, 5.5)));
            assert!((z - want).abs() < 1e-3, "{lat}: {z} vs {want}");
        }
        assert_eq!(ts.take_missing().0, 0);
    }

    /// Same elevations by segment as point by point, across tiles, sea and unloaded tiles.
    #[test]
    fn elevation_line_matches_elevation() {
        let relief =
            |lat: f64, lon: f64| (400.0 + 300.0 * (lat * 900.0).sin() * (lon * 700.0).cos()) as f32;
        let mut ts = TileSet::default();
        for (la, lo) in [(44, 5), (45, 5), (45, 6)] {
            let (k, t) = copernicus_tile(la, lo, relief);
            ts.insert(k, t);
        }
        ts.insert(TileKey { lat: 44, lon: 6 }, None); // sea; (43, 5) is not loaded
        let px = 1.0 / 1200.0;
        for (lat, lon) in [
            (45.2, 5.75),
            (45.0 + 3.0 * px, 5.5),
            (45.0, 6.0),
            (44.5, 6.0 - 3.0 * px),
            (44.5, 6.5),
            (44.0 + 3.0 * px, 5.5),
        ] {
            for (dy, dx) in [
                (0.7, 0.3),
                (-0.7, 0.7),
                (-1.0, 0.0),
                (0.0, 1.0),
                (0.4, -0.9),
            ] {
                let (dlat, dlon) = (dy * px, dx * px);
                let mut line = [-1.0; 16];
                ts.elevation_line((lat, lon), (dlat, dlon), &mut line, &mut None);
                let missing = ts.take_missing().0;
                for (q, z) in line.iter().enumerate() {
                    let q = q as f64;
                    let want = ts.elevation(lat + q * dlat, lon + q * dlon);
                    assert!(
                        (z - want).abs() < 1e-3 || (z.is_nan() && want.is_nan()),
                        "({lat},{lon}) {q}: {z} vs {want}"
                    );
                }
                assert_eq!(ts.take_missing().0, missing);
            }
        }
    }
}
