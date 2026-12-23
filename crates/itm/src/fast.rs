//! Mode rapide, approché, pour les cartes de couverture : ITM le long d'une radiale, à des
//! distances croissantes (sous-profils `[0..=k]` d'un même profil).
//!
//! Même principe que l'option `-fast N` de Signal-Server :
//! - **horizons repris de l'appel précédent** au lieu d'un parcours en O(n) : vu d'une extrémité, l'horizon est le point de
//!   tangence de l'enveloppe convexe supérieure des points `(x_i, z_i − x_i²/2a)` ; l'enveloppe
//!   est construite au fil de la radiale. Elle dépend du rayon terrestre effectif `a`, qui varie
//!   un peu d'un sous-profil à l'autre (via la hauteur moyenne) : elle est construite pour un
//!   `a` de référence et reconstruite quand l'écart dépasse [`QC_REBUILD_TOL`]. L'angle et la
//!   distance d'horizon sont ensuite recalculés avec le `a` exact du sous-profil ;
//! - **Δh recalculé tous les N points** (« ancres » k = N, 2N, 3N…) et interpolé linéairement
//!   entre deux ancres ; exact sur les N premiers points de la radiale. `N = 1` : Δh exact à
//!   chaque point, seul le reste est accéléré (mode quasi exact). Les ancres peuvent venir de
//!   radiales voisines ([`FastRadial::anchors`], [`FastRadial::set_anchors`]) ;
//! - **sommes préfixées** pour la hauteur moyenne du trajet et les régressions linéaires
//!   (O(1) au lieu de O(n)).
//!
//! Le reste (Longley-Rice, variabilité) est le calcul de référence avec [`FastRadial::loss`], et
//! sa version vectorisée en `f32` (`batch.rs`, et `delta_h.rs` pour Δh) avec
//! [`FastRadial::losses`]. Pour `N` ≥ 2, `losses` approche aussi l'analyse du relief (`walk.rs`).

use crate::batch::{self, Batch, Kind, BATCH};
use crate::core::{compute_delta_h_hinted, fdim, quick_pfl_finish, DeltaHHint, QuickPflOut};
use crate::delta_h::{self, DeltaH};
use crate::walk::{Relief, Walker};
use crate::Warnings;
use crate::{
    finish, raise_clutter, refractivity, validate, ItmError, LinkConsts, P2pParams, P2pResult,
};

/// Pas des ancres de Δh par défaut. Voir les mesures dans `docs/FAST_MODE.md`.
pub const FAST_DEFAULT_STRIDE: u32 = 20;

/// Écart relatif de courbure (`1/2a`) au-delà duquel l'enveloppe convexe est reconstruite.
const QC_REBUILD_TOL: f64 = 1e-3;

const NO_HORIZON: (f64, f64, usize) = (f64::NEG_INFINITY, 0.0, 1);

/// Évaluateur ITM rapide pour une radiale. Les appels à [`FastRadial::loss`] doivent se faire
/// à `k` croissant (sinon les structures sont reconstruites, ce qui reste correct mais lent).
pub struct FastRadial<'a> {
    p: P2pParams,
    w0: Warnings,
    consts: LinkConsts,
    /// Sol nu, qui sert au pied du récepteur
    ground: &'a [f64],
    /// Profil avec sursol ; le point récepteur est ramené à `ground` le temps d'un calcul
    z: Vec<f64>,
    xi: f64,
    stride: usize,
    /// `sums[i]` = (Σ z[j], Σ j·z[j]) pour j < i
    sums: Vec<(f64, f64)>,
    /// Distance du point i à l'émetteur, accumulée comme dans `find_horizons` (`d += xi`)
    d_tx: Vec<f64>,
    /// Enveloppe convexe supérieure des points intérieurs `1..added`, pour la courbure `qc_ref`
    hull: Vec<u32>,
    hull_y: Vec<f64>,
    qc_ref: f64,
    /// Positions des horizons précédents sur l'enveloppe, point de départ des suivants
    tangent: [usize; 2],
    added: usize,
    rebuilds: u64,
    delta_h: DeltaH,
    hint: delta_h::Hint,
    anchor_hint: delta_h::Hint,
    /// Pour Δh en `f64` ([`Self::loss`])
    ref_hint: DeltaHHint,
    /// Δh aux ancres (indice m → ancre m·stride), NaN = pas encore calculé
    anchors: Vec<f64>,
    /// Horizon de l'émetteur à la dernière ancre : (angle, distance, points déjà vus)
    anchor_hzn: (f64, f64, usize),
}

impl<'a> FastRadial<'a> {
    /// `ground` : profil complet de la radiale (émetteur en 0), au pas `xi` (m). `stride` : pas
    /// des ancres de Δh (≥ 1). `clutter_m` : sursol, voir [`raise_clutter`] (0 = aucun).
    pub fn new(
        p: &P2pParams,
        ground: &'a [f64],
        xi: f64,
        stride: u32,
        clutter_m: f64,
    ) -> Result<Self, ItmError> {
        let mut w0 = Warnings::default();
        validate(p, &mut w0)?;
        if ground.len() < 2 || xi.is_nan() || xi <= 0.0 {
            return Err(ItmError::PathDistance);
        }
        let z = raise_clutter(ground, clutter_m);
        let n = z.len();
        let mut sums = Vec::with_capacity(n + 1);
        let mut d_tx = Vec::with_capacity(n);
        let (mut a, mut b, mut d) = (0.0, 0.0, 0.0);
        sums.push((0.0, 0.0));
        for (j, &v) in z.iter().enumerate() {
            a += v;
            b += j as f64 * v;
            sums.push((a, b));
            d_tx.push(d);
            d += xi;
        }
        let stride = stride.max(1) as usize;
        Ok(Self {
            p: *p,
            w0,
            consts: LinkConsts::new(p),
            ground,
            z,
            xi,
            stride,
            sums,
            d_tx,
            hull: Vec::new(),
            hull_y: Vec::new(),
            qc_ref: f64::NAN,
            tangent: [0; 2],
            added: 1,
            rebuilds: 0,
            delta_h: DeltaH::new(n),
            hint: delta_h::Hint::default(),
            anchor_hint: delta_h::Hint::default(),
            ref_hint: DeltaHHint::default(),
            anchors: vec![f64::NAN; (n - 1) / stride + 2],
            anchor_hzn: NO_HORIZON,
        })
    }

    /// Nombre de reconstructions de l'enveloppe convexe (diagnostic).
    pub fn rebuilds(&self) -> u64 {
        self.rebuilds
    }

    /// Hauteur moyenne du sous-profil `[0..=np]`, 10 % ignorés à chaque bout.
    #[inline]
    fn h_sys(&self, np: usize) -> f64 {
        let p10 = (0.1 * np as f64) as usize;
        // Trajet court : le point récepteur, sans sursol, entre dans la moyenne.
        let top = if p10 == 0 {
            self.sums[np].0 + self.ground[np]
        } else {
            self.sums[np - p10 + 1].0
        };
        (top - self.sums[p10].0) / (np - 2 * p10 + 1) as f64
    }

    /// `LinearLeastSquaresFit` sur `z[0..=np]`, par sommes préfixées.
    #[inline]
    fn lls(&self, np: usize, d_start: f64, d_end: f64) -> (f64, f64) {
        let (z, xi) = (&self.z, self.xi);
        let np_i = np as i64;
        let mut i_start = fdim(d_start / xi, 0.0) as i64;
        let mut i_end = np_i - fdim(np as f64, d_end / xi) as i64;
        if i_end <= i_start {
            i_start = fdim(i_start as f64, 1.0) as i64;
            i_end = np_i - fdim(np as f64, (i_end + 1) as f64) as i64;
        }
        let x_length = (i_end - i_start) as f64;
        let mid0 = -0.5 * x_length;
        let mid_end = i_end as f64 + mid0;
        let (a, b) = (i_start as usize, i_end as usize);
        // Points intérieurs a+1 ..= b-1, de poids (mid0 + j - a)
        let (t0, t1) = if b > a + 1 {
            {
                let (hi, lo) = (self.sums[b], self.sums[a + 1]);
                (hi.0 - lo.0, hi.1 - lo.1)
            }
        } else {
            (0.0, 0.0)
        };
        let mut sum_y = 0.5 * (z[a] + z[b]) + t0;
        let mut scaled = 0.5 * (z[a] - z[b]) * mid0 + (mid0 - a as f64) * t0 + t1;
        sum_y /= x_length;
        scaled = scaled * 12.0 / ((x_length * x_length + 2.0) * x_length);
        (
            sum_y - scaled * mid_end,
            sum_y + scaled * (np as f64 - mid_end),
        )
    }

    #[inline]
    fn hull_push(&mut self, i: usize) {
        let x = i as f64 * self.xi;
        let y = self.z[i] - self.qc_ref * x * x;
        while self.hull.len() >= 2 {
            let n = self.hull.len();
            let (xa, ya) = (self.hull[n - 2] as f64 * self.xi, self.hull_y[n - 2]);
            let (xb, yb) = (self.hull[n - 1] as f64 * self.xi, self.hull_y[n - 1]);
            // b sous (ou sur) la droite a → i : b n'est plus sur l'enveloppe supérieure.
            if (xb - xa) * (y - ya) - (yb - ya) * (x - xa) >= 0.0 {
                self.hull.pop();
                self.hull_y.pop();
            } else {
                break;
            }
        }
        self.hull.push(i as u32);
        self.hull_y.push(y);
    }

    /// Met l'enveloppe à jour pour les points intérieurs `1..np`, à la courbure `qc`.
    fn advance(&mut self, np: usize, qc: f64) {
        let drift = (qc - self.qc_ref).abs() > QC_REBUILD_TOL * qc;
        if drift || np < self.added || self.qc_ref.is_nan() {
            if !self.qc_ref.is_nan() {
                self.rebuilds += 1;
            }
            self.qc_ref = qc;
            self.hull.clear();
            self.hull_y.clear();
            self.added = 1;
        }
        while self.added < np {
            self.hull_push(self.added);
            self.added += 1;
        }
    }

    /// Horizons (angles, distances) du sous-profil `[0..=np]` pour le rayon effectif `a_e` ;
    /// même convention que [`find_horizons`].
    fn horizons(&mut self, np: usize, a_e: f64) -> ([f64; 2], [f64; 2]) {
        let xi = self.xi;
        let h = [self.p.h_tx_m, self.p.h_rx_m];
        let d = np as f64 * xi;
        let z_tx = self.z[0] + h[0];
        let z_rx = self.z[np] + h[1];
        let mut theta = [
            (z_rx - z_tx) / d - d / (2.0 * a_e),
            -(z_rx - z_tx) / d - d / (2.0 * a_e),
        ];
        let mut d_hzn = [d, d];
        if np < 2 {
            return (theta, d_hzn);
        }
        self.advance(np, 0.5 / a_e);
        let z = &self.z;
        let n = self.hull.len();

        // L'angle est unimodal le long de l'enveloppe et l'horizon bouge peu d'un point au
        // suivant : montée locale depuis l'horizon précédent.
        let t_tx = |i: usize| (z[i] - z_tx) / self.d_tx[i] - self.d_tx[i] / (2.0 * a_e);
        let m = climb(&self.hull, self.tangent[0].min(n - 1), t_tx);
        self.tangent[0] = m;
        let i = self.hull[m] as usize;
        let t = t_tx(i);
        if t > theta[0] {
            theta[0] = t;
            d_hzn[0] = self.d_tx[i];
        }
        // Choix du point avec la distance directe ; angle et distance recalculés avec la distance
        // accumulée exactement comme la référence, car un écart d'arrondi change les indices
        // tronqués des régressions.
        let t_rx = |i: usize, dr: f64| -(z_rx - z[i]) / dr - dr / (2.0 * a_e);
        let m = climb(&self.hull, self.tangent[1].min(n - 1), |i| {
            t_rx(i, (np - i) as f64 * xi)
        });
        self.tangent[1] = m;
        let i = self.hull[m] as usize;
        let dr = repeated_sub(d, xi, i);
        let t = t_rx(i, dr);
        if t > theta[1] {
            theta[1] = t;
            d_hzn[1] = dr;
        }
        (theta, d_hzn)
    }

    /// Δh à toutes les ancres de la radiale, pour [`Self::set_anchors`].
    pub fn anchors(mut self) -> Vec<f64> {
        let last = self.z.len() - 1;
        // Radiale plus courte que le pas : Δh y est exact partout, aucune ancre ne sert.
        if last > self.stride {
            for i in 1..=last.div_ceil(self.stride) {
                self.anchor((i * self.stride).min(last));
            }
        }
        self.anchors
    }

    /// Ancres reprises de deux radiales voisines de même longueur et de même pas, `w` ∈ [0, 1]
    /// étant la position entre `a` et `b`. Δh varie bien moins d'une radiale à la suivante
    /// qu'entre deux ancres. Une ancre absente ou NaN est calculée sur la radiale même.
    pub fn set_anchors(&mut self, a: &[f64], b: &[f64], w: f64) {
        for (v, (a, b)) in self.anchors.iter_mut().zip(a.iter().zip(b)) {
            *v = a + (b - a) * w;
        }
    }

    /// Δh du sous-profil `[0..=m]` (ancre). Les horizons n'y servent qu'à écarter les abords des
    /// antennes : au plus 15 hauteurs d'antenne ou 10 % de la distance d'horizon. Celui de
    /// l'émetteur est suivi d'une ancre à l'autre ; côté récepteur, 10 % de la distance totale.
    fn anchor(&mut self, m: usize) -> f64 {
        let slot = m / self.stride + usize::from(!m.is_multiple_of(self.stride));
        if let Some(v) = self.anchors.get(slot).filter(|v| !v.is_nan()) {
            return *v;
        }
        let raised = std::mem::replace(&mut self.z[m], self.ground[m]);
        let z = &self.z[..=m];
        let h = [self.p.h_tx_m, self.p.h_rx_m];
        let (gamma_e, _) = refractivity(self.p.n0, self.h_sys(m));
        let d = m as f64 * self.xi;
        let z_tx = z[0] + h[0];
        let qc = 0.5 * gamma_e;
        let (mut theta, mut d_tx, seen) = if m >= self.anchor_hzn.2 {
            self.anchor_hzn
        } else {
            NO_HORIZON
        };
        #[allow(clippy::needless_range_loop)]
        for i in seen..m {
            let di = self.d_tx[i];
            let rise = z[i] - z_tx - di * di * qc;
            if rise > theta * di {
                (theta, d_tx) = (rise / di, di);
            }
        }
        self.anchor_hzn = (theta, d_tx, m);
        if (z[m] + h[1] - z_tx) / d - d * qc >= theta {
            d_tx = d;
        }
        let d_start = (15.0 * h[0]).min(0.1 * d_tx);
        let d_end = d - (15.0 * h[1]).min(0.1 * d);
        let v = self
            .delta_h
            .compute(z, self.xi, (d_start, d_end), &mut self.anchor_hint);
        self.z[m] = raised;
        if let Some(s) = self.anchors.get_mut(slot) {
            *s = v;
        }
        v
    }

    /// Affaiblissement ITM du sous-profil `[0..=k]` (récepteur au point k, k ≥ 1).
    pub fn loss(&mut self, k: usize) -> Result<P2pResult, ItmError> {
        let (qp, gamma_e, n_s) = self.profile::<true>(k)?;
        finish(&self.consts, self.w0, gamma_e, n_s, &qp, self.xi)
    }

    /// Affaiblissement aux points `ks` (croissants) : appelle `f(k, perte en dB, angle
    /// d'horizon de l'émetteur)`, perte NaN si ITM échoue ; l'ordre des appels n'est pas
    /// garanti. Bien plus rapide que [`Self::loss`] point par point : la fin du calcul se fait
    /// par paquets, en `f32` (voir `batch.rs`), et pour `stride` ≥ 2 l'analyse du relief est
    /// approchée (voir `walk.rs`).
    pub fn losses(&mut self, ks: impl Iterator<Item = usize>, mut f: impl FnMut(usize, f32, f64)) {
        let consts = batch::Consts::new(&self.consts);
        let mut out = [0.0f32; BATCH];
        let mut flush = |q: &mut Queue| {
            q.batch.loss(q.kind, &consts, &mut out);
            for (&(k, theta), &v) in q.at.iter().zip(&out).take(q.batch.len()) {
                f(k, v, theta);
            }
            q.batch.clear();
        };
        // Trois variables et non un tableau : 7 Ko chacune, à ne pas déplacer à chaque radiale.
        let mut ready = Queue::new(Kind::Ready);
        let mut blocked = Queue::new(Kind::Blocked);
        let mut clear = Queue::new(Kind::Clear);
        let mut walker = Walker::new(self.p.n0, self.xi, self.consts.h);
        // Ancres de Δh qui encadrent k : (début, fin, Δh au début, pente par pas)
        let mut span = (0, 0, 0.0, 0.0);
        for k in ks {
            let q = if self.stride > 1 && k > self.stride && k < self.z.len() {
                if k > span.1 {
                    span = self.anchor_span(k);
                }
                let relief = Relief {
                    ground: self.ground,
                    z: &self.z,
                    sums: &self.sums,
                };
                let delta_h = span.2 + span.3 * (k - span.0) as f64;
                let t = walker.terrain(relief, k, delta_h);
                let q = if t.blocked { &mut blocked } else { &mut clear };
                q.at[q.batch.len()] = (k, t.tx_theta);
                q.batch.push_terrain(&t);
                q
            } else {
                let Ok((qp, gamma_e, n_s)) = self.profile::<false>(k) else {
                    continue;
                };
                ready.at[ready.batch.len()] = (k, qp.terrain_theta_hzn[0]);
                ready.batch.push(&qp, 1.0 / gamma_e, n_s);
                &mut ready
            };
            if q.batch.len() == BATCH {
                flush(q);
            }
        }
        for q in [&mut ready, &mut blocked, &mut clear] {
            flush(q);
        }
    }

    /// Ancres (a, b] qui encadrent `k` > `stride` : (a, b, Δh en a, pente par pas).
    fn anchor_span(&mut self, k: usize) -> (usize, usize, f64, f64) {
        let a = (k - 1) / self.stride * self.stride;
        let b = (a + self.stride).min(self.z.len() - 1);
        let (va, vb) = (self.anchor(a), self.anchor(b));
        (a, b, va, (vb - va) / (b - a) as f64)
    }

    /// Analyse du sous-profil `[0..=k]` : (paramètres du profil, γe, Ns). `REFERENCE` : Δh en
    /// `f64`, là où il n'est pas interpolé, au lieu de sa version vectorisée.
    fn profile<const REFERENCE: bool>(
        &mut self,
        k: usize,
    ) -> Result<(QuickPflOut, f64, f64), ItmError> {
        if k == 0 || k >= self.z.len() {
            return Err(ItmError::PathDistance);
        }
        // Avant d'ôter le sursol du point k, qui est intérieur au trajet de l'ancre suivante.
        let anchored = self.anchored_delta_h(k);
        let raised = std::mem::replace(&mut self.z[k], self.ground[k]);
        let r = self.profile_at::<REFERENCE>(k, anchored);
        self.z[k] = raised;
        Ok(r)
    }

    /// Δh interpolé entre les ancres qui encadrent `np` ; `None` : à calculer exactement.
    fn anchored_delta_h(&mut self, np: usize) -> Option<f64> {
        let s = self.stride;
        if s <= 1 || np <= s {
            return None;
        }
        let a = np / s * s;
        let va = self.anchor(a);
        if a == np {
            return Some(va);
        }
        let b = (a + s).min(self.z.len() - 1);
        let vb = self.anchor(b);
        Some(va + (vb - va) * (np - a) as f64 / (b - a) as f64)
    }

    fn profile_at<const REFERENCE: bool>(
        &mut self,
        np: usize,
        anchored: Option<f64>,
    ) -> (QuickPflOut, f64, f64) {
        let p = self.p;
        let xi = self.xi;
        let h = [p.h_tx_m, p.h_rx_m];
        let (gamma_e, n_s) = refractivity(p.n0, self.h_sys(np));
        let a_e = 1.0 / gamma_e;
        let d = np as f64 * xi;
        let (theta, d_hzn) = self.horizons(np, a_e);
        let d_start = (15.0 * h[0]).min(0.1 * d_hzn[0]);
        let d_end = d - (15.0 * h[1]).min(0.1 * d_hzn[1]);

        let delta_h = match anchored {
            Some(v) => v,
            None if REFERENCE => {
                let hint = Some(&mut self.ref_hint);
                compute_delta_h_hinted(&self.z[..=np], xi, d_start, d_end, hint)
            }
            None => self
                .delta_h
                .compute(&self.z[..=np], xi, (d_start, d_end), &mut self.hint),
        };

        let qp: QuickPflOut = quick_pfl_finish(
            [self.z[0], self.z[np]],
            d,
            a_e,
            h,
            (theta, d_hzn),
            delta_h,
            (d_start, d_end),
            |a, b| self.lls(np, a, b),
        );
        (qp, gamma_e, n_s)
    }
}

/// Points en attente d'un calcul par paquet : (k, angle d'horizon de l'émetteur) de chacun.
struct Queue {
    kind: Kind,
    batch: Batch,
    at: [(usize, f64); BATCH],
}

impl Queue {
    #[inline(always)]
    fn new(kind: Kind) -> Self {
        Self {
            kind,
            batch: Batch::new(),
            at: [(0, 0.0); BATCH],
        }
    }
}

/// `x` après `n` soustractions flottantes successives `x -= y` (x > 0, y > 0), en
/// O(nombre de binades) : dans une binade, `x` est un multiple de l'ulp `u` et chaque
/// soustraction retire exactement `y` arrondi à la grille de `u` (progression arithmétique
/// exacte), tant que le résultat reste dans la binade. Cas d'égalité d'arrondi (`y/u` en
/// demi-entier, dépendant de la parité) et sortie de binade : pas à pas.
fn repeated_sub(mut x: f64, y: f64, mut n: usize) -> f64 {
    while n > 0 {
        if !(x.is_normal() && x > 0.0) {
            x -= y;
            n -= 1;
            continue;
        }
        let lo = f64::from_bits(x.to_bits() & 0xfff0_0000_0000_0000);
        let u = lo * f64::EPSILON;
        let q = y / u;
        // Conversions entières plutôt que `floor`/`round`, qui sont des appels de fonction sans
        // SSE4.1 ; q est positif et tient dans un i64 (sinon delta > x : pas à pas).
        let whole = q as i64 as f64;
        let frac = q - whole;
        let delta = (whole + f64::from(u8::from(frac > 0.5))) * u;
        let fit = if delta > 0.0 && frac != 0.5 {
            ((x - lo) / delta) as usize
        } else {
            0
        };
        // Garde-fou : ne garder que des pas qui restent dans la binade.
        let mut m = fit.min(n);
        while m > 0 && x - m as f64 * delta < lo {
            m -= 1;
        }
        if m == 0 {
            x -= y;
            n -= 1;
        } else {
            x -= m as f64 * delta;
            n -= m;
        }
    }
    x
}

/// Monte le long de l'enveloppe depuis le sommet `m` tant que l'angle `f` augmente ; égalité :
/// l'indice le plus petit, comme la référence. Renvoie la position sur l'enveloppe.
#[inline]
fn climb<F: Fn(usize) -> f64>(hull: &[u32], mut m: usize, f: F) -> usize {
    let mut best = f(hull[m] as usize);
    while m + 1 < hull.len() {
        let v = f(hull[m + 1] as usize);
        if v <= best {
            break;
        }
        best = v;
        m += 1;
    }
    while m > 0 {
        let v = f(hull[m - 1] as usize);
        if v < best {
            break;
        }
        best = v;
        m -= 1;
    }
    m
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::find_horizons;
    use crate::{p2p, P2pParams};

    fn rng(state: &mut u64) -> f64 {
        *state ^= *state << 13;
        *state ^= *state >> 7;
        *state ^= *state << 17;
        (*state >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Profils variés : montagne, plaine, mer (0 m), marches.
    fn profiles() -> Vec<Vec<f64>> {
        let mut st = 0x9e3779b97f4a7c15u64;
        let mut out = Vec::new();
        for kind in 0..6 {
            let n = 600 + 200 * kind;
            let ph = rng(&mut st) * 6.0;
            let v: Vec<f64> = (0..=n)
                .map(|i| {
                    let x = i as f64;
                    match kind {
                        0 => 0.0,
                        1 => 200.0 + 5.0 * rng(&mut st),
                        2 => {
                            if (i / 97) % 2 == 0 {
                                300.0
                            } else {
                                900.0
                            }
                        }
                        _ => {
                            1000.0
                                + 700.0 * (x * 0.011 + ph).sin()
                                + 300.0 * (x * 0.047).sin()
                                + 60.0 * rng(&mut st)
                        }
                    }
                })
                .collect();
            out.push(v);
        }
        out
    }

    fn params() -> P2pParams {
        P2pParams {
            h_tx_m: 30.0,
            h_rx_m: 2.0,
            f_mhz: 145.0,
            ..Default::default()
        }
    }

    #[test]
    fn repeated_sub_matches_loop() {
        let mut st = 12345u64;
        for _ in 0..2000 {
            let y = 10.0 + 200.0 * rng(&mut st);
            let np = 2 + (3000.0 * rng(&mut st)) as usize;
            let x0 = np as f64 * y;
            let mut x = x0;
            for n in 0..np {
                assert_eq!(
                    repeated_sub(x0, y, n).to_bits(),
                    x.to_bits(),
                    "y={y} np={np} n={n}"
                );
                x -= y;
            }
        }
        // Valeurs réelles : pas GLO-90
        let y = 92.66;
        let x0 = 1700.0 * y;
        let mut x = x0;
        for n in 0..1700 {
            assert_eq!(repeated_sub(x0, y, n).to_bits(), x.to_bits());
            x -= y;
        }
    }

    #[test]
    fn horizons_match_reference() {
        let p = params();
        let xi = 92.66;
        for z in profiles() {
            let mut fr = FastRadial::new(&p, &z, xi, 1, 0.0).unwrap();
            for k in 2..z.len() {
                let (gamma_e, _) = refractivity(p.n0, fr.h_sys(k));
                let a_e = 1.0 / gamma_e;
                let (tf, df) = fr.horizons(k, a_e);
                let (tr, dr) = find_horizons(&z[..=k], xi, a_e, [p.h_tx_m, p.h_rx_m]);
                for i in 0..2 {
                    assert!(
                        (tf[i] - tr[i]).abs() < 1e-9,
                        "k={k} θ{i} {} {}",
                        tf[i],
                        tr[i]
                    );
                    assert_eq!(
                        df[i].to_bits(),
                        dr[i].to_bits(),
                        "k={k} d{i} {} {}",
                        df[i],
                        dr[i]
                    );
                }
            }
        }
    }

    #[test]
    fn stride_1_close_to_exact() {
        let p = params();
        let xi = 92.66;
        for (z, clutter) in profiles()
            .into_iter()
            .flat_map(|z| [(z.clone(), 0.0), (z, 15.0)])
        {
            let mut fr = FastRadial::new(&p, &z, xi, 1, clutter).unwrap();
            for k in 2..z.len() {
                let ra = fr.loss(k).unwrap();
                let mut raised = raise_clutter(&z[..=k], clutter);
                raised[k] = z[k];
                let rb = p2p(&p, &raised, xi).unwrap();
                let (a, b) = (ra.loss_db, rb.loss_db);
                assert!(
                    (a - b).abs() < 1e-6,
                    "k={k}: {a} vs {b}\n{:?}\n{:?}\n{:?}",
                    ra.intermediate,
                    rb.intermediate,
                    &z[..4]
                );
            }
        }
    }

    /// Le calcul par paquets (`f32`) suit la référence, dans tous les modes de variabilité et
    /// aussi là où la terre lisse sort de son domaine (20 MHz sur sol très conducteur). Avec
    /// N = 1, le relief est analysé comme dans la référence ; avec N = 50, il l'est de façon
    /// approchée et quelques points s'en écartent.
    #[test]
    fn losses_match_loss() {
        let xi = 92.66;
        let runs = [1, 50].map(|stride| (0..48).map(move |i| (stride, i)));
        let profiles = profiles();
        let (mut n, mut off) = (0usize, 0usize);
        for (stride, i) in runs.into_iter().flatten() {
            let z = &profiles[i % profiles.len()];
            let p = P2pParams {
                f_mhz: [20.4, 145.0, 868.0, 5800.0][i % 4],
                sigma: [0.005, 3.6][i / 4 % 2],
                mdvar: (i % 4 + i / 4 % 4 * 10) as i32,
                time: [10.0, 50.0, 99.0][i % 3],
                location: [30.0, 80.0][i % 2],
                situation: [50.0, 95.0][i / 2 % 2],
                climate: crate::Climate::from_i32(1 + (i % 7) as i32).unwrap(),
                ..params()
            };
            let mut reference = FastRadial::new(&p, z, xi, stride, 0.0).unwrap();
            let mut seen = 0;
            let mut fr = FastRadial::new(&p, z, xi, stride, 0.0).unwrap();
            fr.losses(2..z.len(), |k, loss, theta| {
                let r = reference.loss(k).unwrap();
                let e = (f64::from(loss) - r.loss_db).abs();
                let theta_ref = r.intermediate.terrain_theta_hzn[0];
                if stride == 1 {
                    assert!(e < 0.01, "k={k} {p:?}: {loss} vs {}", r.loss_db);
                    assert_eq!(theta, theta_ref);
                } else {
                    n += 1;
                    off += usize::from(e > 0.5 || e.is_nan());
                    assert!((theta - theta_ref).abs() < 1e-4);
                }
                seen += 1;
            });
            assert_eq!(seen, z.len() - 2);
        }
        assert!((off as f64) < 0.01 * n as f64, "{off}/{n}");
    }

    /// Même comparaison à N = 1, sur des paramètres tirés au hasard dans tout le domaine d'ITM.
    #[test]
    fn losses_match_loss_random() {
        let mut st = 0xabcdef12345u64;
        let profiles = profiles();
        for i in 0..60 {
            let mut lin = |a: f64, b: f64| a + (b - a) * rng(&mut st);
            let mut log = |a: f64, b: f64| lin(a.ln(), b.ln()).exp();
            let p = P2pParams {
                h_tx_m: log(0.5, 300.0),
                h_rx_m: log(0.5, 100.0),
                f_mhz: log(20.0, 20e3),
                epsilon: log(4.0, 81.0),
                sigma: log(0.001, 5.0),
                n0: lin(250.0, 400.0),
                time: lin(1.0, 99.0),
                location: lin(1.0, 99.0),
                situation: lin(1.0, 99.0),
                climate: crate::Climate::from_i32(lin(1.0, 8.0) as i32).unwrap(),
                mdvar: lin(0.0, 4.0) as i32 + 10 * lin(0.0, 4.0) as i32,
                ..params()
            };
            let z = &profiles[i % profiles.len()];
            let mut reference = FastRadial::new(&p, z, 92.66, 1, 0.0).unwrap();
            let mut fr = FastRadial::new(&p, z, 92.66, 1, 0.0).unwrap();
            fr.losses(2..z.len(), |k, loss, _| {
                let want = reference.loss(k).unwrap().loss_db;
                let e = (f64::from(loss) - want).abs();
                assert!(e < 0.01, "k={k} {p:?}: {loss} vs {want}");
            });
        }
    }

    /// Reprendre ses propres ancres ne change rien ; des ancres absentes sont recalculées.
    #[test]
    fn set_anchors_keeps_own_values() {
        let xi = 92.66;
        for z in profiles() {
            let new = || FastRadial::new(&params(), &z, xi, 20, 15.0).unwrap();
            let run = |mut fr: FastRadial| {
                let mut v = Vec::new();
                fr.losses(2..z.len(), |_, loss, _| v.push(loss));
                v
            };
            let own = new().anchors();
            let used = (z.len() - 1).div_ceil(20);
            assert!(own[1..=used].iter().all(|v| v.is_finite()));
            let mut shared = new();
            shared.set_anchors(&own, &own, 0.3);
            let mut missing = new();
            missing.set_anchors(&[], &own, 0.3);
            let want = run(new());
            for got in [run(shared), run(missing)] {
                for (a, b) in got.iter().zip(&want) {
                    assert!((a - b).abs() < 1e-3, "{a} vs {b}");
                }
            }
        }
    }

    #[test]
    fn clutter_skips_water() {
        let ground = [300.0, 310.0, 230.5, 230.5, 230.5, 240.0, 241.0];
        let want = [300.0, 325.0, 230.5, 230.5, 230.5, 255.0, 256.0];
        assert_eq!(raise_clutter(&ground, 15.0), want);
    }

    #[test]
    fn stride_50_bounded_error() {
        let p = params();
        let xi = 92.66;
        let (mut n, mut within) = (0usize, 0usize);
        for z in profiles() {
            let mut fr = FastRadial::new(&p, &z, xi, 50, 0.0).unwrap();
            // Pas irréguliers, comme en mode « nearest » (points sautés).
            let mut k = 2;
            while k < z.len() {
                let a = fr.loss(k).unwrap().loss_db;
                let b = p2p(&p, &z[..=k], xi).unwrap().loss_db;
                n += 1;
                within += ((a - b).abs() <= 3.0) as usize;
                k += 1 + k % 3;
            }
        }
        assert!(within as f64 >= 0.99 * n as f64, "{within}/{n}");
    }
}
