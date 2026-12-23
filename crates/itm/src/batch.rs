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

/// Points par paquet, multiple de [`LANES`].
pub(crate) const BATCH: usize = 64;

/// Points par vecteur (AVX2). Les boucles portent toujours sur un multiple de `LANES` : le
/// reste, calculé point par point, coûterait autant qu'un vecteur entier par point.
const LANES: usize = 8;

/// Régimes de l'affaiblissement de référence.
const DIFFRACTION: f32 = 0.0;
const LOS: f32 = 1.0;
const SCATTER: f32 = 2.0;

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

/// ln(x) pour x > 0, erreur relative ~4e-7 (sans objet pour x ≤ 0).
#[inline(always)]
fn ln_pos(x: f32) -> f32 {
    const SQRT_HALF: i32 = 0x3f35_04f3;
    let ix = (x.to_bits() as i32).wrapping_sub(SQRT_HALF);
    let e = (ix >> 23) as f32;
    let f = f32::from_bits(((ix & 0x007f_ffff) + SQRT_HALF) as u32) - 1.0;
    let p = 1.170_813_3e-1;
    let p = p * f - 1.849_690_5e-1;
    let p = p * f + 2.049_378_8e-1;
    let p = p * f - 2.493_686_8e-1;
    let p = p * f + 3.331_743_2e-1;
    (p * f - 0.5) * (f * f) + f + e * std::f32::consts::LN_2
}

/// ln(x) ; NaN si x < 0, comme `f64::ln` : la référence s'appuie dessus quand la terre lisse
/// sort de son domaine (a_ref NaN → 0).
#[inline(always)]
fn ln(x: f32) -> f32 {
    let r = ln_pos(x);
    let r = if x > 0.0 { r } else { f32::NEG_INFINITY };
    if x >= 0.0 {
        r
    } else {
        f32::NAN
    }
}

/// 10·log10(x) pour x > 0.
#[inline(always)]
fn db(x: f32) -> f32 {
    ln_pos(x) * (10.0 * LOG10_E)
}

/// exp(x), borné à ±87, erreur relative ~2e-7 ; NaN → NaN.
#[inline(always)]
fn exp(x: f32) -> f32 {
    const ROUND: f32 = 12_582_912.0; // 1,5 · 2²³ : arrondit à l'entier par addition
    let x = if x < -87.0 { -87.0 } else { x };
    let x = if x > 87.0 { 87.0 } else { x };
    let t = x * std::f32::consts::LOG2_E + ROUND;
    let r = x - (t - ROUND) * std::f32::consts::LN_2;
    let p = 8.312_525e-3;
    let p = p * r + 4.189_011_5e-2;
    let p = p * r + 1.666_711_4e-1;
    let p = p * r + 4.999_923e-1;
    let p = p * r * r + r + 1.0;
    let scale = (t.to_bits() as i32).wrapping_sub(ROUND.to_bits() as i32 - 127) << 23;
    p * f32::from_bits(scale as u32)
}

/// x^(1/3) pour x > 0, erreur relative ~3e-7 : racine inverse par trois itérations de Newton,
/// sans division. Deux n'en donnent que 1e-5, soit 0,1 dB de diffraction à 6 GHz.
#[inline(always)]
fn cbrt(x: f32) -> f32 {
    let third = (x.to_bits() as i32 as f32 * THIRD) as i32;
    let y = f32::from_bits(0x54a2_0000i32.wrapping_sub(third) as u32);
    let x3 = x * THIRD;
    let y = y * (4.0 / 3.0 - x3 * (y * y * y));
    let y = y * (4.0 / 3.0 - x3 * (y * y * y));
    let y = y * (4.0 / 3.0 - x3 * (y * y * y));
    x * (y * y)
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
    h0: f32,
    h1: f32,
    h_prod: f32,
    f_mhz: f32,
    inv_f: f32,
    /// 1 / (h_prod + 10)
    inv_h: f32,
    wn: f32,
    z_re: f32,
    z_im: f32,
    /// 0,017778 · f^(-1/3) / |Zg|, et son logarithme
    k_f: f32,
    ln_k_f: f32,
    f_cbrt: f32,
    ln_f: f32,
    fs_base: f32,
    var: crate::variability::VarConstsF32,
    /// Temps, lieux et situations à 50 % : la variabilité se réduit à sa médiane
    median: bool,
    ground_ok: bool,
}

impl Consts {
    pub(crate) fn new(c: &LinkConsts) -> Self {
        let r = &c.radio;
        let k_f = 0.017778 * r.f_mhz.powf(-1.0 / 3.0) / r.z_g.norm();
        Self {
            h0: c.h[0] as f32,
            h1: c.h[1] as f32,
            h_prod: (c.h[0] * c.h[1]) as f32,
            f_mhz: r.f_mhz as f32,
            inv_f: (1.0 / r.f_mhz) as f32,
            inv_h: (1.0 / (c.h[0] * c.h[1] + 10.0)) as f32,
            wn: (r.f_mhz / 47.7) as f32,
            z_re: r.z_g.re as f32,
            z_im: r.z_g.im as f32,
            k_f: k_f as f32,
            ln_k_f: k_f.ln() as f32,
            f_cbrt: r.f_mhz.cbrt() as f32,
            ln_f: r.f_mhz.ln() as f32,
            // Distance en m : −60 dB
            fs_base: (r.free_space_loss(1000.0) - 60.0) as f32,
            var: c.var.to_f32(),
            median: c.var.is_median(),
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
            #[inline(always)]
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
batch!(
    d, a_e, n_s, delta_h, th0, th1, dh0, dh1, he0, he1, d_sml, theta_los, m_d, a_d0, d_min, v5, v6,
    regime, rise, len0, above0, tilt0, len1, above1, tilt1
);

/// Hauteur d'une extrémité au-dessus d'une régression linéaire de `len` pas, divisions restant à
/// faire : `(above + tilt / (len² + 2)) / len`.
#[derive(Clone, Copy)]
pub(crate) struct Fit {
    pub len: f32,
    pub above: f32,
    pub tilt: f32,
}

/// Relief d'un trajet avant les calculs de `QuickPfl` faits par paquets (voir `walk.rs`).
pub(crate) struct Terrain {
    /// Un obstacle au moins dépasse la droite émetteur-récepteur
    pub blocked: bool,
    pub d: f64,
    pub a_e: f64,
    pub n_s: f64,
    pub delta_h: f64,
    /// Angle (rad) et distance (m) d'horizon de l'émetteur
    pub tx_theta: f64,
    pub tx_dist: f64,
    /// Distance d'horizon du récepteur, et hauteur de l'obstacle au-dessus de lui (m), nulle si
    /// le trajet est dégagé : ITM y recalcule les horizons sur terre lisse
    pub rx_dist: f64,
    pub rx_rise: f64,
    pub fits: [Fit; 2],
}

/// Contenu d'un paquet, qui n'en mélange pas.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Kind {
    /// Profils complets ([`Batch::push`])
    Ready,
    /// Relief brut ([`Batch::push_terrain`]), trajets masqués ou dégagés
    Blocked,
    Clear,
}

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
    pub(crate) fn push_terrain(&mut self, t: &Terrain) {
        self.push_pt(Pt {
            d: t.d as f32,
            a_e: t.a_e as f32,
            n_s: t.n_s as f32,
            delta_h: t.delta_h as f32,
            th0: t.tx_theta as f32,
            dh0: t.tx_dist as f32,
            dh1: t.rx_dist as f32,
            rise: t.rx_rise as f32,
            len0: t.fits[0].len,
            above0: t.fits[0].above,
            tilt0: t.fits[0].tilt,
            len1: t.fits[1].len,
            above1: t.fits[1].above,
            tilt1: t.fits[1].tilt,
            ..Default::default()
        });
    }
    #[inline(always)]
    fn push_pt(&mut self, p: Pt) {
        self.set(self.len, p);
        self.len += 1;
    }

    /// Affaiblissement de chaque point du paquet (dB) ; NaN = erreur ITM.
    pub(crate) fn loss(&mut self, kind: Kind, c: &Consts, out: &mut [f32; BATCH]) {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY : AVX2 vient d'être détecté.
            return unsafe { loss_avx2(self, kind, c, out) };
        }
        loss_impl(self, kind, c, out)
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn loss_avx2(b: &mut Batch, kind: Kind, c: &Consts, out: &mut [f32; BATCH]) {
    loss_impl(b, kind, c, out)
}

// Indices explicites : c'est la forme que le compilateur vectorise (voir plus bas).
#[allow(clippy::needless_range_loop)]
#[inline(always)]
fn loss_impl(b: &mut Batch, kind: Kind, c: &Consts, out: &mut [f32; BATCH]) {
    if b.len == 0 {
        return;
    }
    let n = b.len.next_multiple_of(LANES).min(BATCH);
    let last = b.get(b.len - 1);
    for i in b.len..n {
        b.set(i, last);
    }

    match kind {
        Kind::Ready => {}
        Kind::Blocked => {
            for i in 0..n {
                let p = blocked_path(c, b.get(i));
                (b.th1[i], b.he0[i], b.he1[i]) = (p.th1, p.he0, p.he1);
            }
        }
        Kind::Clear => {
            for i in 0..n {
                let p = clear_path(c, b.get(i));
                (b.th0[i], b.th1[i]) = (p.th0, p.th1);
                (b.dh0[i], b.dh1[i]) = (p.dh0, p.dh1);
                (b.he0[i], b.he1[i]) = (p.he0, p.he1);
            }
        }
    }

    let mut a_ref = [0.0f32; BATCH];
    for i in 0..n {
        let p = common(c, b.get(i));
        b.d_sml[i] = p.d_sml;
        b.theta_los[i] = p.theta_los;
        b.m_d[i] = p.m_d;
        b.a_d0[i] = p.a_d0;
        b.d_min[i] = p.d_min;
        b.v5[i] = p.v5;
        b.v6[i] = p.v6;
        b.regime[i] = p.regime;
        a_ref[i] = p.m_d * p.d + p.a_d0;
    }
    // Les régimes forment des plages le long de la radiale : seuls les vecteurs qui en
    // contiennent au moins un point sont calculés, sans déplacer les données.
    // Forme des boucles de cette fonction : pas de fermeture (compilée sans AVX2) ni d'adaptateur
    // comme `take` ou `skip` (seconde condition de sortie : pas de vectorisation, ou un dernier
    // vecteur calculé point par point).
    let mut g = 0;
    while let Some((from, to)) = next_groups(&b.regime, g, n, LOS) {
        for i in from..to.min(BATCH) {
            let v = line_of_sight(c, b.get(i));
            a_ref[i] = if b.regime[i] == LOS { v } else { a_ref[i] };
        }
        g = to;
    }
    let mut g = 0;
    while let Some((from, to)) = next_groups(&b.regime, g, n, SCATTER) {
        for i in from..to.min(BATCH) {
            let v = troposcatter(c, b.get(i));
            a_ref[i] = if b.regime[i] == SCATTER { v } else { a_ref[i] };
        }
        g = to;
    }

    if c.median {
        finish::<true>(b, c, &a_ref, n, out);
    } else {
        finish::<false>(b, c, &a_ref, n, out);
    }
}

/// Prochaine suite `(début, fin)`, à partir de `g`, de groupes de [`LANES`] points dont l'un au
/// moins est du régime `r`.
#[inline(always)]
fn next_groups(regime: &[f32; BATCH], g: usize, n: usize, r: f32) -> Option<(usize, usize)> {
    let mut groups = regime[g..n].as_chunks::<LANES>().0.iter();
    let from = g + LANES * groups.position(|v| v.contains(&r))?;
    let len = groups.take_while(|v| v.contains(&r)).count() + 1;
    Some((from, from + LANES * len))
}

#[inline(always)]
fn finish<const MEDIAN: bool>(
    b: &Batch,
    c: &Consts,
    a_ref: &[f32; BATCH],
    n: usize,
    out: &mut [f32; BATCH],
) {
    for i in 0..n {
        let p = b.get(i);
        let v = variability::<MEDIAN>(c, &p, max(a_ref[i], 0.0)) + c.fs_base + 2.0 * db(p.d);
        // `&` et non `&&` : pas de branche.
        let ok = c.ground_ok
            & (p.n_s >= 150.0)
            & (p.n_s <= 400.0)
            & (p.a_e >= 4_000_000.0)
            & (p.a_e <= 13_333_333.0);
        out[i] = if ok { v } else { f32::NAN };
    }
}

/// Fin de `QuickPfl` : hauteurs effectives (antenne, plus ce qui dépasse de la régression).
#[inline(always)]
fn effective_heights(c: &Consts, mut p: Pt) -> Pt {
    let above = |len: f32, above: f32, tilt: f32| {
        let s = len * len + 2.0;
        max((above * s + tilt) / (len * s), 0.0)
    };
    p.he0 = c.h0 + above(p.len0, p.above0, p.tilt0);
    p.he1 = c.h1 + above(p.len1, p.above1, p.tilt1);
    p
}

/// Trajet masqué : horizons du terrain.
#[inline(always)]
fn blocked_path(c: &Consts, p: Pt) -> Pt {
    let mut p = effective_heights(c, p);
    p.th1 = p.rise / p.dh1;
    p
}

/// Trajet dégagé : horizons de terre lisse.
#[inline(always)]
fn clear_path(c: &Consts, p: Pt) -> Pt {
    let mut p = effective_heights(c, p);
    // Horizon de terre lisse : √(2·he·a) réduit par l'irrégularité
    let shrink = |he: f32| exp(-0.07 * (p.delta_h / max(he, 5.0)).sqrt());
    let (s0, s1) = ((2.0 * p.he0 * p.a_e).sqrt(), (2.0 * p.he1 * p.a_e).sqrt());
    let combined = s0 * shrink(p.he0) + s1 * shrink(p.he1);
    // Portée insuffisante : hauteurs relevées
    let q = max(p.d / combined, 1.0);
    (p.he0, p.he1) = (p.he0 * q * q, p.he1 * q * q);
    let (s0, s1) = (s0 * q, s1 * q);
    let (r0, r1) = (shrink(p.he0), shrink(p.he1));
    (p.dh0, p.dh1) = (s0 * r0, s1 * r1);
    let theta = |he: f32, s: f32, r: f32| (0.65 * p.delta_h * (1.0 - r) / r - 2.0 * he) / s;
    (p.th0, p.th1) = (theta(p.he0, s0, r0), theta(p.he1, s1, r1));
    p
}

/// Irrégularité à la distance d, `decay` = exp(−d / 50 km).
#[inline(always)]
fn terrain_roughness(decay: f32, delta_h: f32) -> f32 {
    delta_h * (1.0 - 0.8 * decay)
}

#[inline(always)]
fn decay(d: f32) -> f32 {
    exp(d * (-1.0 / 50e3))
}

#[inline(always)]
fn sigma_h(delta_h: f32) -> f32 {
    0.78 * delta_h * exp(-0.5 * delta_h.sqrt().sqrt())
}

/// F(x) ; `lx` = ln x, `w` = −ln k.
#[inline(always)]
fn height_function(x: f32, lx: f32, k: f32, w: f32) -> f32 {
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

/// 4/3 · 6370 km : rayon de référence de la courbure C0.
const A_43: f32 = (4.0 / 3.0) * 6370e3;

/// Terme de terre lisse d'une extrémité : (x, F(x)).
#[inline(always)]
fn horizon_term(c: &Consts, dh: f32, he: f32) -> (f32, f32) {
    // C0³ = A_43 / a, avec a = dh² / 2he
    let ln_c0 = THIRD * ln_pos(2.0 * A_43 * he / (dh * dh));
    let c0 = exp(ln_c0);
    let k = c.k_f * c0;
    let x = (1.607 - k) * c0 * c0 * c.f_cbrt * (dh * 1e-3);
    (x, height_function(x, ln(x), k, -(c.ln_k_f + ln_c0)))
}

/// Termes de diffraction indépendants de la distance (voir `core::Diffraction`).
struct DiffractionTerms {
    d_ml: f32,
    inv_a_e: f32,
    /// x1 + x2 et F(x1) + F(x2) + 20
    x12: f32,
    f12: f32,
    a_fo: f32,
    term1: f32,
}

/// `decay` : voir [`terrain_roughness`].
#[inline(always)]
fn diffraction_loss(c: &Consts, p: &Pt, t: &DiffractionTerms, d: f32, decay: f32) -> f32 {
    let theta_nlos = d * t.inv_a_e - p.theta_los;
    let dn = d - t.d_ml;
    // Fresnel sur chaque horizon : v² = k·dh·dn / (dn + dh), dénominateurs réunis ; les deux
    // logarithmes de la branche lointaine le sont aussi.
    let (s0, s1) = (dn + p.dh0, dn + p.dh1);
    let k = 0.0795775 * c.wn * theta_nlos * theta_nlos * dn / (s0 * s1);
    let (v0, v1) = (k * p.dh0 * s1, k * p.dh1 * s0);
    let fresnel = |v: f32| {
        let near = 6.02 + 9.11 * v.sqrt() - 1.27 * v;
        let is_near = v < 5.76;
        (
            if is_near { near } else { 12.953 },
            if is_near { 1.0 } else { v },
        )
    };
    let ((e0, l0), (e1, l1)) = (fresnel(v0), fresnel(v1));
    let a_k = e0 + e1 + db(l0 * l1);

    let c0 = cbrt(A_43 * theta_nlos / dn);
    let bc = (1.607 - c.k_f * c0) * c0 * c0 * c.f_cbrt;
    let x0 = bc * (dn * 1e-3) + t.x12;
    let a_se = 0.05751 * x0 - ln(x0) * (10.0 * LOG10_E) - t.f12;
    let q = (t.term1 + (t.d_ml - p.theta_los * p.a_e) / d)
        * min(terrain_roughness(decay, p.delta_h) * c.wn, 6283.2);
    let w = 25.1 / (25.1 + q.sqrt());
    w * a_se + (1.0 - w) * a_k + t.a_fo
}

/// Perte par diffusion troposphérique à la distance d, sans H0 ni terme de réfractivité (tous
/// deux dans [`troposcatter`]) : (perte, θ·d).
#[inline(always)]
fn scatter_base(c: &Consts, th: f32, d: f32) -> (f32, f32) {
    let td = th * d;
    let (fa, fb, fc) = (
        if td <= 70e3 { 104.6 } else { 71.8 },
        if td <= 70e3 { 0.212e-3 } else { 0.157e-3 },
        if td <= 70e3 { -0.25 } else { 0.5 },
    );
    let near = td <= 10e3;
    let fa = if near { 133.4 } else { fa };
    let fb = if near { 0.332e-3 } else { fb };
    let fc = if near { -1.0 } else { fc };
    let v = fa + fb * td + (fc * ln_pos(td) + c.ln_f + 4.0 * ln_pos(th)) * (10.0 * LOG10_E);
    (v, td)
}

/// Tronc commun de `longley_rice` : droite de diffraction (pente `m_d`, ordonnée `a_d0`) et
/// régime du point.
#[inline(always)]
fn common(c: &Consts, mut p: Pt) -> Pt {
    let d_ml = p.dh0 + p.dh1;
    let inv_a_e = 1.0 / p.a_e;
    p.d_sml = (2.0 * p.he0 * p.a_e).sqrt() + (2.0 * p.he1 * p.a_e).sqrt();
    p.theta_los = -max(p.th0 + p.th1, -d_ml * inv_a_e);
    let scale = cbrt(p.a_e * c.inv_f * p.a_e);

    let ((x1, f1), (x2, f2)) = (horizon_term(c, p.dh0, p.he0), horizon_term(c, p.dh1, p.he1));
    let sig = sigma_h(terrain_roughness(decay(p.d_sml), p.delta_h));
    let a_fo = min(0.5 * db(1.0 + 1e-5 * c.h_prod * c.f_mhz * sig), 15.0);

    let t = DiffractionTerms {
        d_ml,
        inv_a_e,
        x12: x1 + x2,
        f12: f1 + f2 + 20.0,
        a_fo,
        term1: (1.0 + (p.he0 * p.he1 - c.h_prod) * c.inv_h).sqrt(),
    };
    let d3 = max(p.d_sml, d_ml + 5.0 * scale);
    let step = 10.0 * scale;
    let d4 = d3 + step;
    let (e3, e_step) = (decay(d3), decay(step));
    let (a3, a4) = (
        diffraction_loss(c, &p, &t, d3, e3),
        diffraction_loss(c, &p, &t, d4, e3 * e_step),
    );
    p.m_d = (a4 - a3) / step;
    p.a_d0 = a3 - p.m_d * d3;
    let a_d = p.m_d * p.d + p.a_d0;

    // La diffusion troposphérique ne remplace la diffraction qu'au-delà du croisement des deux
    // droites. H0 ≥ 0 décroît avec la distance : sans lui, la droite de diffusion est minorée,
    // ce qui écarte d'emblée la plupart des points.
    p.d_min = max(p.d_sml, d_ml + 1.088 * scale * c.ln_f);
    let (d5, d6) = (d_ml + 200e3, d_ml + 400e3);
    let (v5, td5) = scatter_base(c, d5 * inv_a_e - p.theta_los, d5);
    let (v6, _) = scatter_base(c, d6 * inv_a_e - p.theta_los, d6);
    let u = (d5 - p.d) * (1.0 / 200e3);
    let r = 0.1 * (301.0 - p.n_s);
    let r = max(r, 0.0) * max(1.0 - td5 * (1.0 / 40e3), 0.0) + 2.0 * min(r, 0.0);
    let below = (a_d < v5 + (v5 - v6) * u + r) & (p.m_d * 200e3 > v6 - v5);
    (p.v5, p.v6) = (v5, v6);

    let far = if (p.d > p.d_min) & !below {
        SCATTER
    } else {
        DIFFRACTION
    };
    p.regime = if p.d < p.d_sml { LOS } else { far };
    p
}

/// Termes de vue directe indépendants de la distance.
struct LosTerms {
    hs: f32,
    /// 4π·he0·he1 / λ, et son inverse
    phase: f32,
    inv_phase: f32,
    wd: f32,
}

#[inline(always)]
fn line_of_sight_loss(c: &Consts, p: &Pt, t: &LosTerms, d: f32) -> f32 {
    let sig = sigma_h(terrain_roughness(decay(d), p.delta_h));
    let sin_psi = t.hs / (d * d + t.hs * t.hs).sqrt();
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
    let dphi = t.phase / d;
    let wrapped = PI - sq(PI / 2.0) * t.inv_phase * d;
    let (s, co) = sin_cos(if dphi > PI / 2.0 { wrapped } else { dphi });
    let a_t = -db(sq(co + re * g) + sq(im * g - s));
    t.wd * a_t + (1.0 - t.wd) * (p.m_d * d + p.a_d0)
}

#[inline(always)]
fn line_of_sight(c: &Consts, p: Pt) -> f32 {
    let d_ml = p.dh0 + p.dh1;
    let a_sml = p.d_sml * p.m_d + p.a_d0;
    let phase = 2.0 * c.wn * p.he0 * p.he1;
    let t = LosTerms {
        hs: p.he0 + p.he1,
        phase,
        inv_phase: 1.0 / phase,
        wd: 1.0 / (1.0 + c.f_mhz * p.delta_h / max(p.d_sml, 10e3)),
    };
    let d0 = 0.04 * c.f_mhz * p.he0 * p.he1;
    let pos = p.a_d0 >= 0.0;
    let d0 = if pos { min(d0, 0.5 * d_ml) } else { d0 };
    let d1 = if pos {
        d0 + 0.25 * (d_ml - d0)
    } else {
        max(-p.a_d0 / p.m_d, 0.25 * d_ml)
    };
    let (a0, a1) = (
        line_of_sight_loss(c, &p, &t, d0),
        line_of_sight_loss(c, &p, &t, d1),
    );
    let inv_d0 = 1.0 / d0;
    let q = ln_pos(p.d_sml * inv_d0);
    let (e0, e1) = (p.d_sml - d0, d1 - d0);
    let k2 = (e0 * (a1 - a0) - e1 * (a_sml - a0)) / (e0 * ln_pos(d1 * inv_d0) - e1 * q);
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
    a_sml + k1 * (p.d - p.d_sml) + k2 * ln_pos(p.d / p.d_sml)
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
fn h0_curve(j: f32, r2: f32) -> f32 {
    const A: [f32; 5] = [25.0, 80.0, 177.0, 395.0, 705.0];
    const B: [f32; 5] = [24.0, 45.0, 68.0, 80.0, 105.0];
    db(1.0 + pick(A, j) * r2 * r2 + pick(B, j) * r2)
}

/// Moyenne pondérée des deux courbes H0 qui encadrent `eta` (1 à 5).
#[inline(always)]
fn h0_function(r: f32, eta: f32) -> f32 {
    let eta = min(max(eta, 1.0), 5.0);
    // Partie entière par comparaisons : 1 à 5.
    let i = pick([1.0, 2.0, 3.0, 4.0, 5.0], eta);
    let q = eta - i;
    let r2 = 1.0 / (r * r);
    (1.0 - q) * h0_curve(i, r2) + q * h0_curve(i + 1.0, r2)
}

/// (perte, H0) ; `base` : [`scatter_base`] à la même distance ; `h0` : valeur du premier
/// appel, −1 au départ.
#[inline(always)]
fn troposcatter_loss(c: &Consts, p: &Pt, d: f32, base: f32, h0: f32) -> (f32, f32) {
    let ad = p.dh0 - p.dh1;
    let rr = if ad < 0.0 {
        p.he0 / p.he1
    } else {
        p.he1 / p.he0
    };
    let ad = ad.abs();

    let d_ae = d / p.a_e;
    let theta = p.th0 + p.th1 + d_ae;
    let (r1, r2) = (2.0 * c.wn * theta * p.he0, 2.0 * c.wn * theta * p.he1);
    let none = (r1 < 0.2) & (r2 < 0.2);
    let s = (d - ad) / (d + ad);
    let q = min(max(rr / s, 0.1), 10.0);
    let s = max(s, 0.1);
    let h_0_m = (d - ad) * (d + ad) * theta * 0.25 / d;
    let u = min(h_0_m * (1.0 / 8.0e3), 1.7);
    let u3 = u * u * u;
    let eta = (h_0_m * (1.0 / 1.7556e3))
        * (1.0 + (0.031 - p.n_s * 2.32e-3 + p.n_s * p.n_s * 5.67e-6) * exp(-u3 * u3));
    let h_00 = (h0_function(r1, eta) + h0_function(r2, eta)) * 0.5;
    let dh0 = min(
        h_00,
        6.0 * (0.6 - 0.1 * db(max(eta, 1.0))) * (0.1 * db(s)) * (0.1 * db(q)),
    );
    let hh = max(h_00 + dh0, 0.0);
    let low = eta * hh
        + (1.0 - eta)
            * db(sq((1.0 + SQRT2 / r1) * (1.0 + SQRT2 / r2)) * (r1 + r2) / (r1 + r2 + 2.0 * SQRT2));
    let hh = if eta < 1.0 { low } else { hh };
    let hh = if (hh > 15.0) & (h0 >= 0.0) { h0 } else { hh };
    let reuse = h0 > 15.0;
    let h_0 = if reuse { h0 } else { hh };

    let td = (d_ae - p.theta_los) * d;
    let v = base - 0.1 * (p.n_s - 301.0) * exp(td * (-1.0 / 40e3)) + h_0;
    let none = none & !reuse;
    (if none { 1001.0 } else { v }, if none { h0 } else { h_0 })
}

#[inline(always)]
fn troposcatter(c: &Consts, p: Pt) -> f32 {
    let d_ml = p.dh0 + p.dh1;
    let (d5, d6) = (d_ml + 200e3, d_ml + 400e3);
    let (a6, h0) = troposcatter_loss(c, &p, d6, p.v6, -1.0);
    let (a5, _) = troposcatter_loss(c, &p, d5, p.v5, h0);
    let m_s = (a6 - a5) * (1.0 / 200e3);
    let d_x = max((a5 - p.a_d0 - m_s * d5) / (p.m_d - m_s), p.d_min);
    let scatter = m_s * (p.d - d_x) + p.m_d * d_x + p.a_d0;
    let diffraction = p.m_d * p.d + p.a_d0;
    if (a5 < 1000.0) & (p.d > d_x) {
        scatter
    } else {
        diffraction
    }
}

/// Courbe `[c1, c2, 1/x1, x2, 1/x3]`, les deux divisions réunies.
#[inline(always)]
fn curve(d_e: f32, k: &[f32; 5]) -> f32 {
    let x = sq(d_e * k[2]);
    let s = 1.0 + sq((d_e - k[3]) * k[4]);
    (k[0] * s + k[1]) * x / (s * (1.0 + x))
}

/// `MEDIAN` : quantiles nuls, les écarts-types ne servent pas.
#[inline(always)]
fn variability<const MEDIAN: bool>(c: &Consts, p: &Pt, a_ref: f32) -> f32 {
    let v = &c.var;
    // √(2·9000 km·he) à partir de d_sml = Σ √(2·a_e·he)
    let d_ex = p.d_sml * (9000e3 / p.a_e).sqrt() + v.d_ex_f;
    let near = 130e3 * p.d / d_ex;
    let d_e = if p.d < d_ex { near } else { 130e3 + p.d - d_ex };
    let r = a_ref - curve(d_e, &v.v_med);
    let r = if MEDIAN {
        r
    } else {
        let sigma_s = v.sigma_s_on * (5.0 + 3.0 * exp(d_e * (-1.0 / 100e3)));
        let dhd = c.wn * terrain_roughness(decay(p.d), p.delta_h);
        let sigma_l = v.sigma_l_on * 10.0 * dhd / (dhd + 13.0);
        // σt = facteur · courbe (la branche selon z_t est choisie une fois par carte)
        let sigma_t = v.sigma_t_f * curve(d_e, &v.sigma_t);
        let (t2, l2) = (sq(sigma_t), sq(sigma_l));
        let y_s2 = sq(sigma_s) + t2 * v.yt2_f + l2 * v.yl2_f;
        let y_r = v.yr_t * sigma_t + v.yr_l * sigma_l + v.yr_tl * (t2 + l2).sqrt();
        let y_s = (y_s2 + v.ys_t2 * t2 + v.ys_l2 * l2).sqrt() * v.z_s;
        r - y_r - y_s
    };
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
        b.loss(Kind::Ready, &c, &mut a);
        loss_impl(&mut b, Kind::Ready, &c, &mut g);
        assert_eq!(a.map(f32::to_bits), g.map(f32::to_bits));
        assert!(a[..b.len()].iter().all(|v| v.is_finite() && *v > 0.0));
    }
}
