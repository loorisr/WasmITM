//! Analyse approchée du relief le long d'une radiale, pour le mode rapide à Δh interpolé
//! (`stride` ≥ 2) : horizons et régressions de `QuickPfl` pour des sous-profils `[0..=k]`
//! croissants.
//!
//! Écarts assumés avec la référence, négligeables devant celui de Δh :
//! - l'horizon du récepteur est cherché avec la courbure de l'enveloppe convexe, à 2 % près ;
//!   son angle est ensuite calculé avec la vraie courbure ;
//! - les bornes des régressions sont des indices entiers, sans l'arrondi flottant de la
//!   référence, qui les décale parfois d'un point ;
//! - Ns et γe ne sont recalculés que quand la hauteur moyenne bouge de 20 m.
//!
//! Tout est compté en pas de la radiale. Les divisions, racines et exponentielles sont laissées
//! au calcul par paquets (`batch.rs`).

use crate::batch::{Fit, Terrain};
use crate::refractivity;

/// Écart relatif de courbure au-delà duquel l'enveloppe convexe est reconstruite.
const Q_REBUILD_TOL: f64 = 2e-2;

/// Écart de hauteur moyenne (m) au-delà duquel Ns et γe sont recalculés.
const H_SYS_TOL_M: f64 = 20.0;

/// Sommes préfixées : (Σ z[j], Σ j·z[j]) pour j < i.
pub(crate) type Sums = [(f64, f64)];

/// Profil d'une radiale : sol nu, sol avec sursol et ses sommes préfixées.
#[derive(Clone, Copy)]
pub(crate) struct Relief<'a> {
    pub ground: &'a [f64],
    pub z: &'a [f64],
    pub sums: &'a Sums,
}

pub(crate) struct Walker {
    n0: f64,
    xi: f64,
    h: [f64; 2],
    /// 15 hauteurs d'antenne, en pas : abords des antennes écartés des régressions
    near: [usize; 2],
    /// Réfractivité courante : (hauteur moyenne, γe, Ns)
    refr: (f64, f64, f64),
    /// Courbure `xi²/2a` par pas² : celle du trajet, et celle de l'enveloppe
    q: f64,
    q_hull: f64,
    /// Enveloppe convexe supérieure des points `1..added` : (i, z − q_hull·i²)
    hull: Vec<(f64, f64)>,
    added: usize,
    /// Horizon de l'émetteur parmi `1..added` : pente (m par pas) et position
    tx: (f64, f64),
}

impl Walker {
    pub(crate) fn new(n0: f64, xi: f64, h: [f64; 2]) -> Self {
        Self {
            n0,
            xi,
            h,
            near: h.map(|h| (15.0 * h / xi) as usize),
            refr: (f64::NAN, 0.0, 0.0),
            q: 0.0,
            q_hull: f64::NAN,
            hull: Vec::with_capacity(64),
            added: 1,
            tx: (f64::NEG_INFINITY, 0.0),
        }
    }

    /// Relief vu du récepteur au point `k` ≥ 2, `k` croissant. `delta_h` : Δh du sous-profil.
    #[inline]
    pub(crate) fn terrain(&mut self, r: Relief, k: usize, delta_h: f64) -> Terrain {
        self.update_refractivity(r, k);
        while self.added < k {
            self.push(r.z, self.added);
            self.added += 1;
        }

        let x = k as f64;
        let (z_tx, z_rx) = (r.z[0] + self.h[0], r.ground[k] + self.h[1]);
        // Un point intérieur dépasse-t-il la droite émetteur-récepteur ?
        let direct = z_rx - z_tx - self.q * x * x;
        let blocked = self.tx.0 * x > direct;
        let tx_slope = if blocked { self.tx.0 } else { direct / x };

        let ends = [r.z[0], r.ground[k]];
        let (tx_steps, rx_steps, rx_rise, fits) = if blocked {
            let (x_rx, rise) = self.rx_horizon(z_rx, x);
            let (i, j) = (self.tx.1 as usize, k - x_rx as usize);
            // Du pied de l'antenne à 90 % de la distance d'horizon.
            let a = fit(r, ends, k, self.near[0].min(i / 10), i - i / 10);
            let b = fit(r, ends, k, k - j + j / 10, k - self.near[1].min(j / 10));
            (self.tx.1, x - x_rx, rise, [a[0], b[1]])
        } else {
            let (a, b) = (self.near[0].min(k / 10), k - self.near[1].min(k / 10));
            (x, x, 0.0, fit(r, ends, k, a, b))
        };
        Terrain {
            blocked,
            d: x * self.xi,
            a_e: 1.0 / self.refr.1,
            n_s: self.refr.2,
            delta_h,
            tx_theta: tx_slope / self.xi,
            tx_dist: tx_steps * self.xi,
            rx_dist: rx_steps * self.xi,
            rx_rise,
            fits,
        }
    }

    fn update_refractivity(&mut self, r: Relief, k: usize) {
        // Hauteur moyenne, 10 % ignorés à chaque bout ; comparée sans diviser.
        let p10 = k / 10;
        let top = if p10 == 0 {
            r.sums[k].0 + r.ground[k]
        } else {
            r.sums[k - p10 + 1].0
        };
        let (sum, n) = (top - r.sums[p10].0, (k - 2 * p10 + 1) as f64);
        if (sum - self.refr.0 * n).abs() < H_SYS_TOL_M * n {
            return;
        }
        let h_sys = sum / n;
        let (gamma_e, n_s) = refractivity(self.n0, h_sys);
        self.refr = (h_sys, gamma_e, n_s);
        self.q = 0.5 * gamma_e * self.xi * self.xi;
        let keep = (self.q - self.q_hull).abs() <= Q_REBUILD_TOL * self.q;
        if keep && !self.hull.is_empty() {
            self.refresh_tx(r.z);
        } else {
            self.q_hull = self.q;
            self.hull.clear();
            self.added = 1;
            self.tx = (f64::NEG_INFINITY, 0.0);
        }
    }

    /// Horizon de l'émetteur après un changement de courbure : montée le long de l'enveloppe
    /// depuis l'horizon courant.
    fn refresh_tx(&mut self, z: &[f64]) {
        let z_tx = z[0] + self.h[0];
        let slope = |m: usize| {
            let x = self.hull[m].0;
            (z[x as usize] - z_tx) / x - self.q * x
        };
        let last = self.hull.len() - 1;
        let mut m = self.hull.partition_point(|p| p.0 < self.tx.1).min(last);
        let mut best = slope(m);
        for up in [true, false] {
            while if up { m < last } else { m > 0 } {
                let next = if up { m + 1 } else { m - 1 };
                let v = slope(next);
                if v <= best {
                    break;
                }
                (m, best) = (next, v);
            }
        }
        self.tx = (best, self.hull[m].0);
    }

    /// Ajoute le point intérieur `i` : horizon de l'émetteur et enveloppe convexe.
    #[inline]
    fn push(&mut self, z: &[f64], i: usize) {
        let x = i as f64;
        let rise = z[i] - z[0] - self.h[0] - self.q * x * x;
        if rise > self.tx.0 * x {
            self.tx = (rise / x, x);
        }
        let y = z[i] - self.q_hull * x * x;
        while let [.., (xa, ya), (xb, yb)] = self.hull[..] {
            // b sous (ou sur) la droite a → i : b n'est plus sur l'enveloppe supérieure.
            if (xb - xa) * (y - ya) < (yb - ya) * (x - xa) {
                break;
            }
            self.hull.pop();
        }
        self.hull.push((x, y));
    }

    /// Horizon du récepteur (altitude `z_rx`, au pas `x`) : position et hauteur de l'obstacle
    /// au-dessus du récepteur (m), courbure du trajet comprise. L'horizon est presque toujours
    /// parmi les derniers sommets de l'enveloppe.
    #[inline]
    fn rx_horizon(&self, z_rx: f64, x: f64) -> (f64, f64) {
        let y = z_rx - self.q_hull * x * x;
        let mut hull = self.hull.iter().rev();
        let Some(&(mut xm, mut ym)) = hull.next() else {
            return (0.0, 0.0);
        };
        for &(xp, yp) in hull {
            if (yp - y) * (x - xm) <= (ym - y) * (x - xp) {
                break;
            }
            (xm, ym) = (xp, yp);
        }
        let dr = x - xm;
        let rise = ym + self.q_hull * xm * xm - z_rx - self.q * dr * dr;
        (xm, rise)
    }
}

/// Régression linéaire (`LinearLeastSquaresFit`) du sous-profil `[0..=k]` entre les points `a`
/// et `b`, pour la hauteur de chaque extrémité au-dessus de la droite. `ends` : altitudes des
/// deux bouts, le récepteur étant sur le sol nu.
#[inline]
fn fit(r: Relief, ends: [f64; 2], k: usize, a: usize, b: usize) -> [Fit; 2] {
    let (za, zb) = (r.z[a], if b == k { ends[1] } else { r.z[b] });
    // Points intérieurs a+1 ..= b-1, de poids (j − milieu)
    let (lo, hi) = (r.sums[a + 1], r.sums[b.max(a + 1)]);
    let (t0, t1) = (hi.0 - lo.0, hi.1 - lo.1);
    let len = (b - a) as f64;
    let mid = 0.5 * (a + b) as f64;
    let sum = 0.5 * (za + zb) + t0;
    let scaled = 12.0 * (0.25 * (zb - za) * len + t1 - mid * t0);
    [(ends[0], mid), (ends[1], mid - k as f64)].map(|(z, lever)| Fit {
        len: len as f32,
        above: (z * len - sum) as f32,
        tilt: (scaled * lever) as f32,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{find_horizons, linear_least_squares_fit};

    /// Horizons et hauteurs au-dessus des régressions, comparés à la référence.
    #[test]
    fn terrain_close_to_reference() {
        let (xi, h) = (92.66, [30.0, 2.0]);
        let z: Vec<f64> = (0..900)
            .map(|i| {
                let x = f64::from(i);
                800.0 + 500.0 * (x * 0.013).sin() + 90.0 * (x * 0.17).sin() + 20.0 * (x * 1.9).sin()
            })
            .collect();
        let mut sums = vec![(0.0, 0.0)];
        for (j, v) in z.iter().enumerate() {
            let (a, b) = sums[j];
            sums.push((a + v, b + j as f64 * v));
        }
        let r = Relief {
            ground: &z,
            z: &z,
            sums: &sums,
        };
        let mut w = Walker::new(301.0, xi, h);
        let (mut n, mut same) = (0, 0);
        for k in 2..z.len() {
            let t = w.terrain(r, k, 100.0);
            let (theta, d) = find_horizons(&z[..=k], xi, t.a_e, h);
            assert!((t.tx_theta - theta[0]).abs() < 1e-9, "k={k}");
            if t.blocked {
                assert!((t.rx_rise / t.rx_dist - theta[1]).abs() < 1e-5, "k={k}");
            }
            assert!((t.tx_dist - d[0]).abs() < 1e-6, "k={k}");
            n += 1;
            same += usize::from((t.rx_dist - d[1]).abs() < 1e-6);

            // Mêmes bornes, sauf arrondi de la référence : régression comparée directement.
            let len = f64::from(t.fits[0].len);
            let (a, b) = if t.blocked {
                let i = (t.tx_dist / xi).round() as usize;
                (w.near[0].min(i / 10), i - i / 10)
            } else {
                (w.near[0].min(k / 10), k - w.near[1].min(k / 10))
            };
            assert_eq!(b - a, len as usize);
            let (tx, _) =
                linear_least_squares_fit(&z[..=k], xi, a as f64 * xi + 1e-6, b as f64 * xi - 1e-6);
            let f = t.fits[0];
            let above = f64::from((f.above + f.tilt / (f.len * f.len + 2.0)) / f.len);
            assert!(
                (above - (z[0] - tx)).abs() < 1e-2,
                "k={k} {above} {}",
                z[0] - tx
            );
        }
        assert!(same as f64 > 0.99 * n as f64, "{same}/{n}");
    }
}
