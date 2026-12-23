//! Variabilité temps/lieux/situations (`Variability.cpp`).

use crate::{P2pParams, Warnings};

const A_9000_M: f64 = 9000e3;
const THIRD: f64 = 1.0 / 3.0;

const ALL_YEAR: [[f64; 7]; 5] = [
    [-9.67, -0.62, 1.26, -9.21, -0.62, -0.39, 3.15],
    [12.7, 9.19, 15.5, 9.05, 9.19, 2.86, 857.9],
    [
        144.9e3, 228.9e3, 262.6e3, 84.1e3, 228.9e3, 141.7e3, 2222.0e3,
    ],
    [
        190.3e3, 205.2e3, 185.2e3, 101.1e3, 205.2e3, 315.9e3, 164.8e3,
    ],
    [133.8e3, 143.6e3, 99.8e3, 98.6e3, 143.6e3, 167.4e3, 116.3e3],
];
const BSM1: [f64; 7] = [2.13, 2.66, 6.11, 1.98, 2.68, 6.86, 8.51];
const BSM2: [f64; 7] = [159.5, 7.67, 6.65, 13.11, 7.16, 10.38, 169.8];
const XSM1: [f64; 7] = [762.2e3, 100.4e3, 138.2e3, 139.1e3, 93.7e3, 187.8e3, 609.8e3];
const XSM2: [f64; 7] = [
    123.6e3, 172.5e3, 242.2e3, 132.7e3, 186.8e3, 169.6e3, 119.9e3,
];
const XSM3: [f64; 7] = [94.5e3, 136.4e3, 178.6e3, 193.5e3, 133.5e3, 108.9e3, 106.6e3];
const BSP1: [f64; 7] = [2.11, 6.87, 10.08, 3.68, 4.75, 8.58, 8.43];
const BSP2: [f64; 7] = [102.3, 15.53, 9.60, 159.3, 8.12, 13.97, 8.19];
const XSP1: [f64; 7] = [636.9e3, 138.7e3, 165.3e3, 464.4e3, 93.2e3, 216.0e3, 136.2e3];
const XSP2: [f64; 7] = [134.8e3, 143.7e3, 225.7e3, 93.1e3, 135.9e3, 152.0e3, 188.5e3];
const XSP3: [f64; 7] = [95.6e3, 98.6e3, 129.7e3, 94.2e3, 113.4e3, 122.7e3, 122.9e3];
const C_D: [f64; 7] = [1.224, 0.801, 1.380, 1.000, 1.224, 1.518, 1.518];
const Z_D: [f64; 7] = [1.282, 2.161, 1.282, 20.0, 1.282, 1.282, 1.282];
const BFM1: [f64; 7] = [1.0, 1.0, 1.0, 1.0, 0.92, 1.0, 1.0];
const BFM2: [f64; 7] = [0.0, 0.0, 0.0, 0.0, 0.25, 0.0, 0.0];
const BFM3: [f64; 7] = [0.0, 0.0, 0.0, 0.0, 1.77, 0.0, 0.0];
const BFP1: [f64; 7] = [1.0, 0.93, 1.0, 0.93, 0.93, 1.0, 1.0];
const BFP2: [f64; 7] = [0.0, 0.31, 0.0, 0.19, 0.31, 0.0, 0.0];
const BFP3: [f64; 7] = [0.0, 2.00, 0.0, 1.79, 2.00, 0.0, 0.0];

const SINGLE_MESSAGE: i32 = 0;
const ACCIDENTAL: i32 = 1;
const MOBILE: i32 = 2;

/// Inverse de la fonction de répartition complémentaire de la loi normale (approximation NTIA).
pub fn inverse_ccdf(q: f64) -> f64 {
    const C0: f64 = 2.515516;
    const C1: f64 = 0.802853;
    const C2: f64 = 0.010328;
    const D1: f64 = 1.432788;
    const D2: f64 = 0.189269;
    const D3: f64 = 0.001308;
    let x = if q > 0.5 { 1.0 - q } else { q };
    let t = (-2.0 * x.ln()).sqrt();
    let zeta = ((C2 * t + C1) * t + C0) / (((D3 * t + D2) * t + D1) * t + 1.0);
    let v = t - zeta;
    if q > 0.5 {
        -v
    } else {
        v
    }
}

fn curve(c1: f64, c2: f64, x1: f64, x2: f64, x3: f64, d_e: f64) -> f64 {
    (c1 + c2 / (1.0 + ((d_e - x2) / x3).powi(2))) * (d_e / x1).powi(2) / (1.0 + (d_e / x1).powi(2))
}

/// Valeurs qui ne dépendent que des paramètres de la liaison, calculées une fois par carte.
#[derive(Debug, Clone, Copy)]
pub struct VarConsts {
    /// Indice du climat dans les tables
    c: usize,
    /// Mode de variabilité sans ses options +10 / +20
    mode: i32,
    plus10: bool,
    plus20: bool,
    z_t: f64,
    z_l: f64,
    z_s: f64,
    wn: f64,
    d_ex_f: f64,
    g_minus: f64,
    g_plus: f64,
}

impl VarConsts {
    pub fn new(p: &P2pParams) -> Self {
        let mut z_t = inverse_ccdf(p.time / 100.0);
        let mut z_l = inverse_ccdf(p.location / 100.0);
        let z_s = inverse_ccdf(p.situation / 100.0);
        let c = (p.climate as i32 - 1) as usize;
        let wn = p.f_mhz / 47.7;
        let mut mode = p.mdvar;
        let plus20 = mode >= 20;
        if plus20 {
            mode -= 20;
        }
        let plus10 = mode >= 10;
        if plus10 {
            mode -= 10;
        }
        if mode == SINGLE_MESSAGE {
            z_t = z_s;
            z_l = z_s;
        } else if mode == ACCIDENTAL {
            z_l = z_s;
        } else if mode == MOBILE {
            z_l = z_t;
        }
        let q = (0.133 * wn).ln();
        Self {
            c,
            mode,
            plus10,
            plus20,
            z_t,
            z_l,
            z_s,
            wn,
            d_ex_f: (575.7e12 / wn).powf(THIRD),
            g_minus: BFM1[c] + BFM2[c] / ((BFM3[c] * q).powi(2) + 1.0),
            g_plus: BFP1[c] + BFP2[c] / ((BFP3[c] * q).powi(2) + 1.0),
        }
    }
}

/// [`VarConsts`] en `f32`, branches déjà résolues : chaque terme a un facteur, nul s'il ne
/// s'applique pas. Une courbe est `[c1, c2, 1/x1, x2, 1/x3]`.
pub(crate) struct VarConstsF32 {
    pub d_ex_f: f32,
    pub sigma_s_on: f32,
    pub sigma_l_on: f32,
    pub v_med: [f32; 5],
    pub sigma_t: [f32; 5],
    pub sigma_t_f: f32,
    pub yt2_f: f32,
    pub yl2_f: f32,
    pub yr_t: f32,
    pub yr_l: f32,
    pub yr_tl: f32,
    pub ys_t2: f32,
    pub ys_l2: f32,
    pub z_s: f32,
}

impl VarConsts {
    /// Quantiles négligeables (50 % de temps, de lieux et de situations) : moins de 0,001 dB.
    pub(crate) fn is_median(&self) -> bool {
        [self.z_t, self.z_l, self.z_s]
            .iter()
            .all(|z| z.abs() < 2e-5)
    }

    pub(crate) fn to_f32(self) -> VarConstsF32 {
        let (c, m, z_t, z_l, z_s) = (self.c, self.mode, self.z_t, self.z_l, self.z_s);
        let on = |b: bool| f32::from(u8::from(b));
        let when = |b: bool, v: f64| if b { v as f32 } else { 0.0 };
        let curve =
            |[c1, c2, x1, x2, x3]: [f64; 5]| [c1, c2, 1.0 / x1, x2, 1.0 / x3].map(|v| v as f32);
        let minus = z_t < 0.0;
        let f = if minus {
            self.g_minus
        } else if z_t <= Z_D[c] {
            self.g_plus
        } else {
            self.g_plus * (C_D[c] + (1.0 - C_D[c]) * Z_D[c] / z_t)
        };
        let single = m == SINGLE_MESSAGE;
        let accidental = m == ACCIDENTAL;
        let mobile = m == MOBILE;
        let broadcast = !(single || accidental || mobile);
        let zs2 = z_s * z_s;
        VarConstsF32 {
            d_ex_f: self.d_ex_f as f32,
            sigma_s_on: on(!self.plus20),
            sigma_l_on: on(!self.plus10),
            v_med: curve(ALL_YEAR.map(|row| row[c])),
            sigma_t: curve(
                if minus {
                    [BSM1, BSM2, XSM1, XSM2, XSM3]
                } else {
                    [BSP1, BSP2, XSP1, XSP2, XSP3]
                }
                .map(|row| row[c]),
            ),
            sigma_t_f: f as f32,
            yt2_f: (z_t * z_t / (7.8 + zs2)) as f32,
            yl2_f: (z_l * z_l / (24.0 + zs2)) as f32,
            yr_t: when(accidental || broadcast, z_t),
            yr_l: when(broadcast, z_l),
            yr_tl: when(mobile, z_t),
            ys_t2: on(single),
            ys_l2: on(single || accidental),
            z_s: z_s as f32,
        }
    }
}

pub fn variability(
    vc: &VarConsts,
    h_e: [f64; 2],
    delta_h: f64,
    d: f64,
    a_ref: f64,
    w: &mut Warnings,
) -> f64 {
    let VarConsts {
        c,
        mode: m,
        plus10,
        plus20,
        z_t,
        z_l,
        z_s,
        wn,
        d_ex_f,
        g_minus,
        g_plus,
    } = *vc;

    let d_ex = (2.0 * A_9000_M * h_e[0]).sqrt() + (2.0 * A_9000_M * h_e[1]).sqrt() + d_ex_f;
    let d_e = if d < d_ex {
        130e3 * d / d_ex
    } else {
        130e3 + d - d_ex
    };

    let sigma_s = if plus20 {
        0.0
    } else {
        5.0 + 3.0 * (-d_e / 100e3).exp()
    };

    let v_med = curve(
        ALL_YEAR[0][c],
        ALL_YEAR[1][c],
        ALL_YEAR[2][c],
        ALL_YEAR[3][c],
        ALL_YEAR[4][c],
        d_e,
    );

    if z_t.abs() > 3.10 || z_l.abs() > 3.10 || z_s.abs() > 3.10 {
        w.set(Warnings::EXTREME_VARIABILITIES);
    }

    let sigma_l = if plus10 {
        0.0
    } else {
        let dhd = delta_h * (1.0 - 0.8 * (-d / 50e3).exp());
        10.0 * wn * dhd / (wn * dhd + 13.0)
    };
    let y_l = sigma_l * z_l;

    let sigma_t_minus = curve(BSM1[c], BSM2[c], XSM1[c], XSM2[c], XSM3[c], d_e) * g_minus;
    let sigma_t_plus = curve(BSP1[c], BSP2[c], XSP1[c], XSP2[c], XSP3[c], d_e) * g_plus;
    let sigma_td = C_D[c] * sigma_t_plus;
    let tgtd = (sigma_t_plus - sigma_td) * Z_D[c];

    let sigma_t = if z_t < 0.0 {
        sigma_t_minus
    } else if z_t <= Z_D[c] {
        sigma_t_plus
    } else {
        sigma_td + tgtd / z_t
    };
    let y_t = sigma_t * z_t;
    let y_s_temp =
        sigma_s.powi(2) + y_t.powi(2) / (7.8 + z_s.powi(2)) + y_l.powi(2) / (24.0 + z_s.powi(2));

    let (y_r, y_s) = if m == SINGLE_MESSAGE {
        (
            0.0,
            (sigma_t.powi(2) + sigma_l.powi(2) + y_s_temp).sqrt() * z_s,
        )
    } else if m == ACCIDENTAL {
        (y_t, (sigma_l.powi(2) + y_s_temp).sqrt() * z_s)
    } else if m == MOBILE {
        (
            (sigma_t.powi(2) + sigma_l.powi(2)).sqrt() * z_t,
            y_s_temp.sqrt() * z_s,
        )
    } else {
        (y_t + y_l, y_s_temp.sqrt() * z_s)
    };

    let mut r = a_ref - v_med - y_r - y_s;
    if r < 0.0 {
        r = r * (29.0 - r) / (29.0 - 10.0 * r);
    }
    r
}
