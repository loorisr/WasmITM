//! Fin du calcul ITM (Longley-Rice, variabilité, espace libre) par paquets de points, pour le
//! mode rapide des cartes.
//!
//! Même modèle que [`crate::finish`], mais en `f32` et sans branche : le compilateur vectorise
//! les boucles (8 points à la fois avec AVX2, choisi à l'exécution). Les formules portent les
//! mêmes noms que dans `core.rs` et `variability.rs`, qui restent la référence ; l'écart est
//! vérifié dans les tests. Pas d'avertissements ni de valeurs intermédiaires.
// Les `if` portent sur des valeurs déjà calculées : ce sont des sélections, pas des branches.

use crate::core::QuickPflOut;
use crate::LinkConsts;

/// Points par paquet.
pub(crate) const BATCH: usize = 64;

const THIRD: f32 = 1.0 / 3.0;
const LOG10_E: f32 = std::f32::consts::LOG10_E;
const PI: f32 = std::f32::consts::PI;
const SQRT2: f32 = std::f32::consts::SQRT_2;

// `f32::max`/`min` traitent les NaN à part ; ceux-ci deviennent une seule instruction.
// Si `a` est NaN, le résultat est `b` (comme `f64::max`) ; l'inverse n'est pas vrai.
#[inline(always)]
fn max(a: f32, b: f32) -> f32 {
    if a > b {
        a
    } else {
        b
    }
}
#[inline(always)]
fn min(a: f32, b: f32) -> f32 {
    if a < b {
        a
    } else {
        b
    }
}
#[inline(always)]
fn sq(x: f32) -> f32 {
    x * x
}

/// ln(x) (polynôme de Cephes `logf`, erreur relative ~1e-7) ; NaN si x < 0, comme `f64::ln` :
/// la référence s'appuie dessus quand la terre lisse sort de son domaine (a_ref NaN → 0).
#[inline(always)]
fn ln(x: f32) -> f32 {
    const SQRT_HALF: i32 = 0x3f35_04f3;
    let ix = (x.to_bits() as i32).wrapping_sub(SQRT_HALF);
    let e = (ix >> 23) as f32;
    let f = f32::from_bits(((ix & 0x007f_ffff) + SQRT_HALF) as u32) - 1.0;
    let z = f * f;
    let p = 7.037_683_6e-2;
    let p = p * f - 1.151_461e-1;
    let p = p * f + 1.167_699_9e-1;
    let p = p * f - 1.242_014_1e-1;
    let p = p * f + 1.424_932_3e-1;
    let p = p * f - 1.666_805_7e-1;
    let p = p * f + 2.000_071_5e-1;
    let p = p * f - 2.499_999_4e-1;
    let p = p * f + 3.333_333e-1;
    let y = p * f * z - 2.121_944_4e-4 * e - 0.5 * z;
    let r = f + y + 0.693_359_4 * e;
    let r = if x > 0.0 { r } else { f32::NEG_INFINITY };
    if x >= 0.0 {
        r
    } else {
        f32::NAN
    }
}

#[inline(always)]
fn log10(x: f32) -> f32 {
    ln(x) * LOG10_E
}

/// exp(x), borné à ±87 (polynôme de Cephes `expf`) ; NaN → NaN.
#[inline(always)]
fn exp(x: f32) -> f32 {
    const ROUND: f32 = 12_582_912.0; // 1,5 · 2²³ : arrondit à l'entier par addition
    let x = if x < -87.0 { -87.0 } else { x };
    let x = if x > 87.0 { 87.0 } else { x };
    let t = x * std::f32::consts::LOG2_E + ROUND;
    let n = t - ROUND;
    let r = x - n * 0.693_359_4 + n * 2.121_944_4e-4;
    let p = 1.987_569_1e-4;
    let p = p * r + 1.398_199_9e-3;
    let p = p * r + 8.333_452e-3;
    let p = p * r + 4.166_579_6e-2;
    let p = p * r + 1.666_666_5e-1;
    let p = p * r + 5e-1;
    let p = p * r * r + r + 1.0;
    let scale = (t.to_bits() as i32).wrapping_sub(ROUND.to_bits() as i32 - 127) << 23;
    p * f32::from_bits(scale as u32)
}

#[inline(always)]
fn cbrt(x: f32) -> f32 {
    exp(ln(x) * THIRD)
}

/// (sin x, cos x) pour x dans [0, π].
#[inline(always)]
fn sin_cos(x: f32) -> (f32, f32) {
    let y = x - PI / 2.0;
    let z = y * y;
    let s = -2.505_210_8e-8;
    let s = s * z + 2.755_731_9e-6;
    let s = s * z - 1.984_127e-4;
    let s = s * z + 8.333_333e-3;
    let s = s * z - 1.666_666_7e-1;
    let s = s * z * y + y;
    let c = 2.087_675_7e-9;
    let c = c * z - 2.755_732e-7;
    let c = c * z + 2.480_158_7e-5;
    let c = c * z - 1.388_888_9e-3;
    let c = c * z + 4.166_666_7e-2;
    let c = c * z - 0.5;
    (c * z + 1.0, -s)
}

/// Constantes de la carte, en `f32`.
pub(crate) struct Consts {
    h_prod: f32,
    f_mhz: f32,
    wn: f32,
    z_re: f32,
    z_im: f32,
    /// 0,017778 · f^(-1/3) / |Zg|
    k_f: f32,
    f_cbrt: f32,
    ln_f: f32,
    fs_base: f32,
    var: crate::variability::VarConstsF32,
    ground_ok: bool,
}

impl Consts {
    pub(crate) fn new(c: &LinkConsts) -> Self {
        let r = &c.radio;
        Self {
            h_prod: (c.h[0] * c.h[1]) as f32,
            f_mhz: r.f_mhz as f32,
            wn: (r.f_mhz / 47.7) as f32,
            z_re: r.z_g.re as f32,
            z_im: r.z_g.im as f32,
            k_f: (0.017778 * r.f_mhz.powf(-1.0 / 3.0) / r.z_g.norm()) as f32,
            f_cbrt: r.f_mhz.cbrt() as f32,
            ln_f: r.f_mhz.ln() as f32,
            fs_base: r.free_space_loss(1000.0) as f32,
            var: c.var.to_f32(),
            ground_ok: r.z_g.re > r.z_g.im.abs(),
        }
    }
}

macro_rules! batch {
    ($($f:ident),+) => {
        /// Un point : profil analysé (`QuickPflOut`), puis résultats du tronc commun.
        #[derive(Clone, Copy, Default)]
        struct Pt { $($f: f32),+ }

        /// Paquet de points, un tableau par champ.
        pub(crate) struct Batch {
            $($f: [f32; BATCH]),+,
            len: usize,
        }

        impl Batch {
            pub(crate) fn new() -> Self {
                Self { $($f: [0.0; BATCH]),+, len: 0 }
            }
            #[inline(always)]
            fn get(&self, i: usize) -> Pt {
                Pt { $($f: self.$f[i]),+ }
            }
            #[inline(always)]
            fn set(&mut self, i: usize, p: Pt) {
                $(self.$f[i] = p.$f;)+
            }
        }
    };
}
batch!(d, a_e, n_s, delta_h, th0, th1, dh0, dh1, he0, he1, d_sml, theta_los, m_d, a_d0, scale);

impl Batch {
    pub(crate) fn len(&self) -> usize {
        self.len
    }
    pub(crate) fn clear(&mut self) {
        self.len = 0;
    }
    pub(crate) fn push(&mut self, q: &QuickPflOut, a_e: f64, n_s: f64) {
        self.push_pt(Pt {
            d: q.d_m as f32,
            a_e: a_e as f32,
            n_s: n_s as f32,
            delta_h: q.delta_h_m as f32,
            th0: q.theta_hzn[0] as f32,
            th1: q.theta_hzn[1] as f32,
            dh0: q.d_hzn_m[0] as f32,
            dh1: q.d_hzn_m[1] as f32,
            he0: q.h_e_m[0] as f32,
            he1: q.h_e_m[1] as f32,
            ..Default::default()
        });
    }
    #[inline(always)]
    fn push_pt(&mut self, p: Pt) {
        self.set(self.len, p);
        self.len += 1;
    }

    /// Affaiblissement de chaque point du paquet (dB) ; NaN = erreur ITM.
    pub(crate) fn loss(&mut self, c: &Consts, out: &mut [f32; BATCH]) {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY : AVX2 vient d'être détecté.
            return unsafe { loss_avx2(self, c, out) };
        }
        loss_impl(self, c, out)
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn loss_avx2(b: &mut Batch, c: &Consts, out: &mut [f32; BATCH]) {
    loss_impl(b, c, out)
}

#[inline(always)]
fn loss_impl(b: &mut Batch, c: &Consts, out: &mut [f32; BATCH]) {
    let n = b.len.min(BATCH);
    for i in 0..n {
        let p = common(c, b.get(i));
        b.d_sml[i] = p.d_sml;
        b.theta_los[i] = p.theta_los;
        b.m_d[i] = p.m_d;
        b.a_d0[i] = p.a_d0;
        b.scale[i] = p.scale;
    }

    // Tri par régime : vue directe, diffraction seule, diffusion troposphérique possible.
    let (mut los, mut tropo) = (Batch::new(), Batch::new());
    let (mut i_los, mut i_tropo) = ([0u8; BATCH], [0u8; BATCH]);
    let mut a_ref = [0.0f32; BATCH];
    for (i, a) in a_ref.iter_mut().enumerate().take(n) {
        let p = b.get(i);
        if p.d < p.d_sml {
            i_los[los.len] = i as u8;
            los.push_pt(p);
        } else if p.d <= p.dh0 + p.dh1 + 1.088 * p.scale * c.ln_f {
            *a = p.m_d * p.d + p.a_d0;
        } else {
            i_tropo[tropo.len] = i as u8;
            tropo.push_pt(p);
        }
    }
    let mut tmp = [0.0f32; BATCH];
    for (i, t) in tmp.iter_mut().enumerate().take(los.len.min(BATCH)) {
        *t = line_of_sight(c, los.get(i));
    }
    for (t, &i) in tmp.iter().zip(&i_los[..los.len]) {
        a_ref[i as usize] = *t;
    }
    for (i, t) in tmp.iter_mut().enumerate().take(tropo.len.min(BATCH)) {
        *t = troposcatter(c, tropo.get(i));
    }
    for (t, &i) in tmp.iter().zip(&i_tropo[..tropo.len]) {
        a_ref[i as usize] = *t;
    }

    for i in 0..n {
        let p = b.get(i);
        let v = variability(c, &p, max(a_ref[i], 0.0)) + c.fs_base + 20.0 * log10(p.d * 1e-3);
        // `&` et non `&&` : pas de branche.
        let ok = c.ground_ok
            & (p.n_s >= 150.0)
            & (p.n_s <= 400.0)
            & (p.a_e >= 4_000_000.0)
            & (p.a_e <= 13_333_333.0);
        out[i] = if ok { v } else { f32::NAN };
    }
}

#[inline(always)]
fn terrain_roughness(d: f32, delta_h: f32) -> f32 {
    delta_h * (1.0 - 0.8 * exp(-d / 50e3))
}

#[inline(always)]
fn sigma_h(delta_h: f32) -> f32 {
    0.78 * delta_h * exp(-0.5 * delta_h.sqrt().sqrt())
}

#[inline(always)]
fn fresnel_integral(v2: f32) -> f32 {
    let near = 6.02 + 9.11 * v2.sqrt() - 1.27 * v2;
    let far = 12.953 + 10.0 * log10(v2);
    if v2 < 5.76 {
        near
    } else {
        far
    }
}

#[inline(always)]
fn height_function(x: f32, k: f32) -> f32 {
    let (lx, w) = (ln(x), -ln(k));
    let log_term = 17.372 * lx;
    let a = -117.0 + if x > 1.0 { log_term } else { 0.0 };
    let b = 2.5e-5 * x * x / k - 8.686 * w - 15.0;
    let near = if (k < 1e-5) | (x * w * w * w > 5495.0) {
        a
    } else {
        b
    };
    let r = 0.05751 * x - 4.343 * lx;
    let w = 0.0134 * x * exp(-0.005 * x);
    let mid = (1.0 - w) * r + w * (log_term - 117.0);
    let far = if x < 2000.0 { mid } else { r };
    if x < 200.0 {
        near
    } else {
        far
    }
}

/// (C0²·B0·f^(1/3), K) pour un rayon de courbure `a`.
#[inline(always)]
fn curvature(c: &Consts, a: f32) -> (f32, f32) {
    let c0 = cbrt((4.0 / 3.0) * 6370e3 / a);
    let k = c.k_f * c0;
    ((1.607 - k) * c0 * c0 * c.f_cbrt, k)
}

/// Terme de terre lisse d'une extrémité : (x, F(x)).
#[inline(always)]
fn horizon_term(c: &Consts, dh: f32, he: f32) -> (f32, f32) {
    let (bc, k) = curvature(c, 0.5 * dh * dh / he);
    let x = bc * (dh * 1e-3);
    (x, height_function(x, k))
}

/// Termes de diffraction indépendants de la distance (voir `core::Diffraction`).
struct DiffractionTerms {
    x1: f32,
    x2: f32,
    f1: f32,
    f2: f32,
    a_fo: f32,
    term1: f32,
}

#[inline(always)]
fn diffraction_loss(c: &Consts, p: &Pt, t: &DiffractionTerms, d: f32) -> f32 {
    let d_ml = p.dh0 + p.dh1;

    let theta_nlos = d / p.a_e - p.theta_los;
    let d_nlos = d - d_ml;
    let k = 0.0795775 * c.wn * theta_nlos * theta_nlos;
    let a_k = fresnel_integral(k * p.dh0 * d_nlos / (d_nlos + p.dh0))
        + fresnel_integral(k * p.dh1 * d_nlos / (d_nlos + p.dh1));
    let (bc, _) = curvature(c, d_nlos / theta_nlos);
    let x0 = bc * (d_nlos * 1e-3) + t.x1 + t.x2;
    let a_se = 0.05751 * x0 - 10.0 * log10(x0) - t.f1 - t.f2 - 20.0;
    let q = (t.term1 + (-p.theta_los * p.a_e + d_ml) / d)
        * min(terrain_roughness(d, p.delta_h) * c.wn, 6283.2);
    let w = 25.1 / (25.1 + q.sqrt());
    w * a_se + (1.0 - w) * a_k + t.a_fo
}

/// Tronc commun de `longley_rice` : droite de diffraction (pente `m_d`, ordonnée `a_d0`).
#[inline(always)]
fn common(c: &Consts, mut p: Pt) -> Pt {
    let d_ml = p.dh0 + p.dh1;
    p.d_sml = (2.0 * p.he0 * p.a_e).sqrt() + (2.0 * p.he1 * p.a_e).sqrt();
    p.theta_los = -max(p.th0 + p.th1, -d_ml / p.a_e);
    p.scale = cbrt(p.a_e / c.f_mhz * p.a_e);

    let ((x1, f1), (x2, f2)) = (horizon_term(c, p.dh0, p.he0), horizon_term(c, p.dh1, p.he1));
    let sig = sigma_h(terrain_roughness(p.d_sml, p.delta_h));
    let a_fo = min(5.0 * log10(1.0 + 1e-5 * c.h_prod * c.f_mhz * sig), 15.0);
    let term1 = (1.0 + (p.he0 * p.he1 - c.h_prod) / (c.h_prod + 10.0)).sqrt();

    let t = DiffractionTerms {
        x1,
        x2,
        f1,
        f2,
        a_fo,
        term1,
    };
    let d3 = max(p.d_sml, d_ml + 5.0 * p.scale);
    let d4 = d3 + 10.0 * p.scale;
    let (a3, a4) = (
        diffraction_loss(c, &p, &t, d3),
        diffraction_loss(c, &p, &t, d4),
    );
    p.m_d = (a4 - a3) / (d4 - d3);
    p.a_d0 = a3 - p.m_d * d3;
    p
}

#[inline(always)]
fn line_of_sight_loss(c: &Consts, p: &Pt, d: f32) -> f32 {
    let hs = p.he0 + p.he1;
    let wd = 1.0 / (1.0 + c.f_mhz * p.delta_h / max(p.d_sml, 10e3));

    let sig = sigma_h(terrain_roughness(d, p.delta_h));
    let sin_psi = hs / (d * d + hs * hs).sqrt();
    // (sin ψ − Zg) / (sin ψ + Zg)
    let (nr, ni, dr, di) = (sin_psi - c.z_re, -c.z_im, sin_psi + c.z_re, c.z_im);
    let att = exp(-min(c.wn * sig * sin_psi, 10.0)) / (dr * dr + di * di);
    let (re, im) = ((nr * dr + ni * di) * att, (ni * dr - nr * di) * att);
    let q = re * re + im * im;
    let boost = (sin_psi / q).sqrt();
    let g = if (q < 0.25) | (q < sin_psi) {
        boost
    } else {
        1.0
    };
    let dphi = c.wn * 2.0 * p.he0 * p.he1 / d;
    let wrapped = PI - sq(PI / 2.0) / dphi;
    let (s, co) = sin_cos(if dphi > PI / 2.0 { wrapped } else { dphi });
    let a_t = -10.0 * log10(sq(co + re * g) + sq(im * g - s));
    wd * a_t + (1.0 - wd) * (p.m_d * d + p.a_d0)
}

#[inline(always)]
fn line_of_sight(c: &Consts, p: Pt) -> f32 {
    let d_ml = p.dh0 + p.dh1;
    let a_sml = p.d_sml * p.m_d + p.a_d0;
    let d0 = 0.04 * c.f_mhz * p.he0 * p.he1;
    let pos = p.a_d0 >= 0.0;
    let d0 = if pos { min(d0, 0.5 * d_ml) } else { d0 };
    let d1 = if pos {
        d0 + 0.25 * (d_ml - d0)
    } else {
        max(-p.a_d0 / p.m_d, 0.25 * d_ml)
    };
    let (a0, a1) = (line_of_sight_loss(c, &p, d0), line_of_sight_loss(c, &p, d1));
    let q = ln(p.d_sml / d0);
    let (e0, e1) = (p.d_sml - d0, d1 - d0);
    let k2 = (e0 * (a1 - a0) - e1 * (a_sml - a0)) / (e0 * ln(d1 / d0) - e1 * q);
    let k2 = max(k2, 0.0);
    let k1 = (a_sml - a0 - k2 * q) / e0;
    // Pente négative : k1 = 0, sauf si k2 s'annule aussi.
    let k2_neg = max(a_sml - a0, 0.0) / q;
    let k1_neg = if k2_neg == 0.0 { p.m_d } else { 0.0 };
    let neg = k1 < 0.0;
    let (k1, k2n) = (if neg { k1_neg } else { k1 }, if neg { k2_neg } else { k2 });
    // Sans ajustement à deux termes : droite passant par a1.
    let k1_line = max(a_sml - a1, 0.0) / (p.d_sml - d1);
    let k1_line = if k1_line == 0.0 { p.m_d } else { k1_line };
    let two = (d0 < d1) & ((p.a_d0 > 0.0) | (k2 > 0.0));
    let k1 = if two { k1 } else { k1_line };
    let k2 = if two { k2n } else { 0.0 };
    a_sml + k1 * (p.d - p.d_sml) + k2 * ln(p.d / p.d_sml)
}

/// `v[j - 1]` pour j entier de 1 à 5 (au-delà : `v[4]`), par sélections.
#[inline(always)]
fn pick(v: [f32; 5], j: f32) -> f32 {
    let x = if j < 2.0 { v[0] } else { v[1] };
    let x = if j < 3.0 { x } else { v[2] };
    let x = if j < 4.0 { x } else { v[3] };
    if j < 5.0 {
        x
    } else {
        v[4]
    }
}

#[inline(always)]
fn h0_curve(j: f32, r: f32) -> f32 {
    const A: [f32; 5] = [25.0, 80.0, 177.0, 395.0, 705.0];
    const B: [f32; 5] = [24.0, 45.0, 68.0, 80.0, 105.0];
    let r2 = 1.0 / (r * r);
    10.0 * log10(1.0 + pick(A, j) * r2 * r2 + pick(B, j) * r2)
}

/// Moyenne pondérée des deux courbes H0 qui encadrent `eta` (1 à 5).
#[inline(always)]
fn h0_function(r: f32, eta: f32) -> f32 {
    let eta = min(max(eta, 1.0), 5.0);
    // Partie entière par comparaisons : 1 à 5.
    let i = pick([1.0, 2.0, 3.0, 4.0, 5.0], eta);
    let q = eta - i;
    (1.0 - q) * h0_curve(i, r) + q * h0_curve(i + 1.0, r)
}

/// (perte, H0) ; `h0` : valeur du premier appel, −1 au départ.
#[inline(always)]
fn troposcatter_loss(c: &Consts, p: &Pt, d: f32, h0: f32) -> (f32, f32) {
    let ad = p.dh0 - p.dh1;
    let rr = if ad < 0.0 {
        p.he0 / p.he1
    } else {
        p.he1 / p.he0
    };
    let ad = ad.abs();

    let theta = p.th0 + p.th1 + d / p.a_e;
    let (r1, r2) = (2.0 * c.wn * theta * p.he0, 2.0 * c.wn * theta * p.he1);
    let none = (r1 < 0.2) & (r2 < 0.2);
    let s = (d - ad) / (d + ad);
    let q = min(max(rr / s, 0.1), 10.0);
    let s = max(s, 0.1);
    let h_0_m = (d - ad) * (d + ad) * theta * 0.25 / d;
    let u = min(h_0_m / 8.0e3, 1.7);
    let u3 = u * u * u;
    let eta = (h_0_m / 1.7556e3)
        * (1.0 + (0.031 - p.n_s * 2.32e-3 + p.n_s * p.n_s * 5.67e-6) * exp(-u3 * u3));
    let h_00 = (h0_function(r1, eta) + h0_function(r2, eta)) / 2.0;
    let dh0 = min(
        h_00,
        6.0 * (0.6 - log10(max(eta, 1.0))) * log10(s) * log10(q),
    );
    let hh = max(h_00 + dh0, 0.0);
    let low = eta * hh
        + (1.0 - eta)
            * 10.0
            * log10(
                sq((1.0 + SQRT2 / r1) * (1.0 + SQRT2 / r2)) * (r1 + r2) / (r1 + r2 + 2.0 * SQRT2),
            );
    let hh = if eta < 1.0 { low } else { hh };
    let hh = if (hh > 15.0) & (h0 >= 0.0) { h0 } else { hh };
    let reuse = h0 > 15.0;
    let h_0 = if reuse { h0 } else { hh };

    let th = d / p.a_e - p.theta_los;
    let td = th * d;
    let (fa, fb, fc) = (
        if td <= 70e3 { 104.6 } else { 71.8 },
        if td <= 70e3 { 0.212e-3 } else { 0.157e-3 },
        if td <= 70e3 { -2.5 } else { 5.0 },
    );
    let near = td <= 10e3;
    let fa = if near { 133.4 } else { fa };
    let fb = if near { 0.332e-3 } else { fb };
    let fc = if near { -10.0 } else { fc };
    let v = fa + fb * td + fc * log10(td) + 10.0 * log10(c.f_mhz * sq(th * th))
        - 0.1 * (p.n_s - 301.0) * exp(-td / 40e3)
        + h_0;
    let none = none & !reuse;
    (if none { 1001.0 } else { v }, if none { h0 } else { h_0 })
}

#[inline(always)]
fn troposcatter(c: &Consts, p: Pt) -> f32 {
    let d_ml = p.dh0 + p.dh1;
    let (d5, d6) = (d_ml + 200e3, d_ml + 400e3);
    let (a6, h0) = troposcatter_loss(c, &p, d6, -1.0);
    let (a5, _) = troposcatter_loss(c, &p, d5, h0);
    let m_s = (a6 - a5) / 200e3;
    let d_x = max(
        (a5 - p.a_d0 - m_s * d5) / (p.m_d - m_s),
        max(p.d_sml, d_ml + 1.088 * p.scale * c.ln_f),
    );
    let scatter = m_s * (p.d - d_x) + p.m_d * d_x + p.a_d0;
    let diffraction = p.m_d * p.d + p.a_d0;
    if (a5 < 1000.0) & (p.d > d_x) {
        scatter
    } else {
        diffraction
    }
}

#[inline(always)]
fn curve(d_e: f32, k: &[f32; 5]) -> f32 {
    let x = sq(d_e / k[2]);
    (k[0] + k[1] / (1.0 + sq((d_e - k[3]) / k[4]))) * x / (1.0 + x)
}

#[inline(always)]
fn variability(c: &Consts, p: &Pt, a_ref: f32) -> f32 {
    let v = &c.var;
    let d_ex = (18000e3 * p.he0).sqrt() + (18000e3 * p.he1).sqrt() + v.d_ex_f;
    let near = 130e3 * p.d / d_ex;
    let d_e = if p.d < d_ex { near } else { 130e3 + p.d - d_ex };
    let sigma_s = v.sigma_s_on * (5.0 + 3.0 * exp(-d_e / 100e3));
    let dhd = c.wn * terrain_roughness(p.d, p.delta_h);
    let sigma_l = v.sigma_l_on * 10.0 * dhd / (dhd + 13.0);
    // σt = facteur · courbe (la branche selon z_t est choisie une fois par carte)
    let sigma_t = v.sigma_t_f * curve(d_e, &v.sigma_t);
    let (t2, l2) = (sq(sigma_t), sq(sigma_l));
    let y_s2 = sq(sigma_s) + t2 * v.yt2_f + l2 * v.yl2_f;
    let y_r = v.yr_t * sigma_t + v.yr_l * sigma_l + v.yr_tl * (t2 + l2).sqrt();
    let y_s = (y_s2 + v.ys_t2 * t2 + v.ys_l2 * l2).sqrt() * v.z_s;
    let r = a_ref - curve(d_e, &v.v_med) - y_r - y_s;
    if r < 0.0 {
        r * (29.0 - r) / (29.0 - 10.0 * r)
    } else {
        r
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::P2pParams;

    /// Le code AVX2 et le code générique donnent le même résultat au bit près.
    #[test]
    fn avx2_matches_generic() {
        let c = Consts::new(&LinkConsts::new(&P2pParams::default()));
        let mut b = Batch::new();
        for i in 0..BATCH - 3 {
            let x = i as f32;
            b.push_pt(Pt {
                d: 500.0 + 4000.0 * x,
                a_e: 8.5e6,
                n_s: 290.0,
                delta_h: 7.0 * x,
                th0: 0.0004 * x - 0.005,
                th1: 0.02 - 0.0005 * x,
                dh0: 300.0 + 900.0 * x,
                dh1: 20e3 - 250.0 * x,
                he0: 10.0 + 3.0 * x,
                he1: 2.0 + x,
                ..Default::default()
            });
        }
        let (mut a, mut g) = ([0.0; BATCH], [0.0; BATCH]);
        b.loss(&c, &mut a);
        loss_impl(&mut b, &c, &mut g);
        assert_eq!(a.map(f32::to_bits), g.map(f32::to_bits));
        assert!(a[..b.len()].iter().all(|v| v.is_finite() && *v > 0.0));
    }
}
