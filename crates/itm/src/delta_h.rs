//! Δh (irrégularité du terrain, `ComputeDeltaH`) en `f32` et vectorisé, pour le mode rapide.
//!
//! Mêmes étapes que [`crate::core::compute_delta_h`], qui reste la référence : profil
//! rééchantillonné en 35 à 245 points, redressé par régression linéaire, puis écart entre ses
//! quantiles 10 % et 90 %. Les quantiles sont ceux de la référence, à l'arrondi `f32` des
//! altitudes et des positions près (moins de 2 cm, vérifié dans les tests).
//!
//! Boucles simples sur des tableaux de taille multiple de [`LANES`] : c'est la forme que le
//! compilateur vectorise (voir `batch.rs`).

const LANES: usize = 8;

/// Points au plus après rééchantillonnage (245), arrondi à un multiple de [`LANES`].
const MAX: usize = 248;

/// 0, 1, 2…
static INDEX: [f32; MAX] = {
    let mut a = [0.0; MAX];
    let mut i = 0;
    while i < MAX {
        a[i] = i as f32;
        i += 1;
    }
    a
};

/// Valeurs gardées au plus autour de chaque quantile.
const BAND_MAX: usize = 16;

/// Demi-largeur minimale des bandes (m). Sur terrain plat, où toutes les valeurs y tombent, le
/// quantile précédent est gardé : il est juste à cette tolérance près.
const WIDTH_MIN: f32 = 5e-4;

/// Au-delà de ce nombre de valeurs dans une bande, elle est resserrée.
const SHRINK: usize = 8;

/// Essais avant la sélection complète.
const PASSES: usize = 5;

/// Bande où chercher un quantile : le précédent (ils varient peu d'un point au suivant de la
/// radiale), à `width` près. Le résultat n'en dépend pas, seule la vitesse.
#[derive(Clone, Copy)]
struct Band {
    q: f32,
    width: f32,
}

/// Bandes des deux quantiles, d'un appel au suivant.
#[derive(Clone, Copy)]
pub(crate) struct Hint([Band; 2]);

impl Default for Hint {
    fn default() -> Self {
        let unknown = Band {
            q: 0.0,
            width: f32::INFINITY,
        };
        Self([unknown; 2])
    }
}

/// Profil d'une radiale, sous la forme lue par le rééchantillonnage, et tampons de calcul.
pub(crate) struct DeltaH {
    /// (z[i] − z[0], z[i+1] − z[i]), rempli au fil des appels
    cells: Vec<[f32; 2]>,
    at: [i32; MAX],
    frac: [f32; MAX],
    s: [f32; MAX],
    /// Sommes de la régression : en mémoire, sinon le compilateur les calcule une à une
    sums: [[f32; LANES]; 2],
}

impl DeltaH {
    pub(crate) fn new(n: usize) -> Self {
        Self {
            cells: Vec::with_capacity(n),
            at: [0; MAX],
            frac: [0.0; MAX],
            s: [0.0; MAX],
            sums: [[0.0; LANES]; 2],
        }
    }

    /// Δh de `z[0..=np]` entre `d_start` et `d_end` (m). `z` est le même à chaque appel, sauf
    /// `z[np]` : le récepteur est au sol, sans sursol.
    pub(crate) fn compute(
        &mut self,
        z: &[f64],
        xi: f64,
        (d_start, d_end): (f64, f64),
        hint: &mut Hint,
    ) -> f64 {
        let (x0, x1) = (d_start / xi, d_end / xi);
        let len = x1 - x0;
        if len < 2.0 {
            return 0.0;
        }
        let p10 = ((0.1 * (len + 8.0)) as usize).clamp(4, 25);
        let n = 10 * p10 - 5;

        let last = z.len() - 2;
        let cell = |i: usize| [(z[i] - z[0]) as f32, (z[i + 1] - z[i]) as f32];
        while self.cells.len() < last {
            self.cells.push(cell(self.cells.len()));
        }
        // Le dernier intervalle dépend du récepteur : remplacé le temps du calcul.
        let kept = self.cells.get(last).copied();
        match self.cells.get_mut(last) {
            Some(c) => *c = cell(last),
            None => self.cells.push(cell(last)),
        }
        let job = Job {
            x0: x0 as f32,
            dx: (len / (n - 1) as f64) as f32,
            n,
            ranks: [p10 - 1, n - p10],
            last,
        };
        let range = self.range(&job, hint);
        match kept {
            Some(c) => self.cells[last] = c,
            None => self.cells.truncate(last),
        }
        f64::from(range) / (1.0 - 0.8 * (-(d_end - d_start) / 50e3).exp())
    }

    fn range(&mut self, job: &Job, hint: &mut Hint) -> f32 {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2")
            && std::arch::is_x86_feature_detected!("popcnt")
        {
            // SAFETY : AVX2 et POPCNT viennent d'être détectés.
            return unsafe { range_avx2(self, job, hint) };
        }
        range_impl(self, job, hint)
    }
}

/// Points `x0 + j·dx` (en pas du profil), `j < n`, et rangs décroissants des deux quantiles.
struct Job {
    x0: f32,
    dx: f32,
    n: usize,
    ranks: [usize; 2],
    /// Dernier intervalle du profil
    last: usize,
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,popcnt")]
unsafe fn range_avx2(w: &mut DeltaH, job: &Job, hint: &mut Hint) -> f32 {
    range_impl(w, job, hint)
}

/// Écart entre les deux quantiles du profil rééchantillonné et redressé.
#[allow(clippy::needless_range_loop)]
#[inline(always)]
fn range_impl(w: &mut DeltaH, job: &Job, hint: &mut Hint) -> f32 {
    let n = job.n;
    let m = n.next_multiple_of(LANES);
    let cells = &w.cells[..=job.last];
    let (at, frac, s) = (&mut w.at[..m], &mut w.frac[..m], &mut w.s[..m]);
    let index = &INDEX[..m];

    // Partie entière par arrondi de x − 1/2 : `x as i32` traite les NaN à part et ne se vectorise
    // pas. Sur un point du profil, les deux intervalles qui s'y touchent donnent la même valeur.
    const ROUND: f32 = 12_582_912.0; // 1,5 · 2²³
    let last = job.last as i32;
    for j in 0..m {
        let x = job.x0 + index[j] * job.dx;
        let i = ((x - 0.5 + ROUND).to_bits() as i32) - ROUND.to_bits() as i32;
        let i = if i < last { i } else { last };
        at[j] = i;
        frac[j] = x - i as f32;
    }
    let groups = at.as_chunks::<4>().0.iter().zip(frac.as_chunks::<4>().0);
    for (s, (at, frac)) in s.as_chunks_mut::<4>().0.iter_mut().zip(groups) {
        *s = interpolate(cells, at, frac);
    }
    s[n..].fill(0.0);

    // Régression (`LinearLeastSquaresFit`) : poids 1/2 aux deux bouts.
    let len = (n - 1) as f32;
    let mid = 0.5 * len;
    let [sum, scaled] = &mut w.sums;
    (*sum, *scaled) = ([0.0; LANES], [0.0; LANES]);
    let groups = s.as_chunks::<LANES>().0.iter();
    for (s, x) in groups.zip(index.as_chunks::<LANES>().0) {
        for l in 0..LANES {
            sum[l] += s[l];
        }
        for l in 0..LANES {
            scaled[l] += s[l] * (x[l] - mid);
        }
    }
    let ends = (s[0], s[n - 1]);
    let sum = sum.iter().sum::<f32>() - 0.5 * (ends.0 + ends.1);
    let scaled = scaled.iter().sum::<f32>() - 0.5 * mid * (ends.1 - ends.0);
    let slope = scaled * 12.0 / ((len * len + 2.0) * len);
    let start = sum / len - slope * mid;
    for j in 0..m {
        s[j] -= start + slope * index[j];
    }
    s[n..].fill(f32::NEG_INFINITY);

    let [a, b] = &mut hint.0;
    nth(s, n, job.ranks[0], a) - nth(s, n, job.ranks[1], b)
}

/// Valeur de rang décroissant `r` parmi les `n` premières de `s` (les autres valent −∞).
///
/// Si `above` valeurs sont au-dessus de la bande et que le rang y tombe, c'est la valeur de rang
/// `r − above` dans la bande. Sinon la bande est déplacée : le rang manqué dit de combien.
#[inline(always)]
fn nth(s: &[f32], n: usize, r: usize, band: &mut Band) -> f32 {
    let Band { mut q, mut width } = *band;
    for _ in 0..PASSES {
        if width.is_infinite() {
            break;
        }
        let (lo, hi) = (q - width, q + width);
        let mut above = [0i32; LANES];
        let mut bits = [0u64; MAX.div_ceil(64)];
        for (bits, s) in bits.iter_mut().zip(s.chunks(64)) {
            for (g, v) in s.as_chunks::<LANES>().0.iter().enumerate() {
                for l in 0..LANES {
                    above[l] += i32::from(v[l] > hi);
                }
                *bits |= u64::from(within(v, lo, hi)) << (8 * g);
            }
        }
        let above = above.iter().sum::<i32>() as usize;
        let inside = bits.iter().map(|b| b.count_ones()).sum::<u32>() as usize;
        if r >= above && r < above + inside {
            if inside <= BAND_MAX {
                let v = nth_marked(s, &bits, r - above);
                if inside > SHRINK {
                    width = (width * 0.8).max(WIDTH_MIN);
                }
                *band = Band { q: v, width };
                return v;
            }
            if width <= WIDTH_MIN {
                return q;
            }
        }
        // Écart moyen entre deux valeurs de la bande, et rangs qui la séparent de `r`.
        let gap = 2.0 * width / inside.max(1) as f32;
        q += gap * ((2 * above + inside) as f32 * 0.5 - r as f32 - 0.5);
        width = if inside > BAND_MAX {
            (gap * 0.5 * SHRINK as f32).max(WIDTH_MIN)
        } else {
            width * 1.5
        };
    }
    let mut all = [0.0f32; MAX];
    all[..n].copy_from_slice(&s[..n]);
    let desc = |a: &f32, b: &f32| b.total_cmp(a);
    let (up, v, down) = all[..n].select_nth_unstable_by(r, desc);
    // Bande des quelques rangs voisins.
    let near = 3;
    let hi = *up.select_nth_unstable_by(up.len() - near, desc).1;
    let lo = *down.select_nth_unstable_by(near - 1, desc).1;
    *band = Band {
        q: *v,
        width: (0.5 * (hi - lo)).max(WIDTH_MIN),
    };
    *v
}

/// Hauteurs aux positions `at + frac` : `a + pente · frac` pour chaque intervalle [a, pente].
#[inline(always)]
fn interpolate(cells: &[[f32; 2]], at: &[i32; 4], frac: &[f32; 4]) -> [f32; 4] {
    let c = at.map(|i| cells[i as usize]);
    #[cfg(target_arch = "x86_64")]
    {
        use std::arch::x86_64::*;
        // SAFETY : SSE est toujours présent en x86-64 ; lectures et écriture dans `c`, `frac` et
        // `out`, de 32, 16 et 16 octets.
        unsafe {
            let c = c.as_flattened().as_ptr();
            let (lo, hi) = (_mm_loadu_ps(c), _mm_loadu_ps(c.add(4)));
            let a = _mm_shuffle_ps::<0b10_00_10_00>(lo, hi);
            let slope = _mm_shuffle_ps::<0b11_01_11_01>(lo, hi);
            let mut out = [0.0; 4];
            let v = _mm_add_ps(a, _mm_mul_ps(slope, _mm_loadu_ps(frac.as_ptr())));
            _mm_storeu_ps(out.as_mut_ptr(), v);
            out
        }
    }
    #[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
    {
        use std::arch::wasm32::*;
        // SAFETY : lectures et écriture dans `c`, `frac` et `out`, de 32, 16 et 16 octets.
        unsafe {
            let c = c.as_flattened().as_ptr();
            let (lo, hi) = (v128_load(c.cast()), v128_load(c.add(4).cast()));
            let a = i32x4_shuffle::<0, 2, 4, 6>(lo, hi);
            let slope = i32x4_shuffle::<1, 3, 5, 7>(lo, hi);
            let mut out = [0.0f32; 4];
            let v = f32x4_add(a, f32x4_mul(slope, v128_load(frac.as_ptr().cast())));
            v128_store(out.as_mut_ptr().cast(), v);
            out
        }
    }
    #[cfg(not(any(
        target_arch = "x86_64",
        all(target_arch = "wasm32", target_feature = "simd128")
    )))]
    std::array::from_fn(|l| c[l][0] + c[l][1] * frac[l])
}

/// Masque des valeurs entre `lo` et `hi` compris (bit l pour `v[l]`).
#[inline(always)]
fn within(v: &[f32; LANES], lo: f32, hi: f32) -> u8 {
    #[cfg(target_arch = "x86_64")]
    {
        use std::arch::x86_64::*;
        // SAFETY : SSE est toujours présent en x86-64 ; `v` fait 32 octets.
        unsafe {
            let (lo, hi) = (_mm_set1_ps(lo), _mm_set1_ps(hi));
            let (a, b) = (_mm_loadu_ps(v.as_ptr()), _mm_loadu_ps(v.as_ptr().add(4)));
            let a = _mm_and_ps(_mm_cmpge_ps(a, lo), _mm_cmple_ps(a, hi));
            let b = _mm_and_ps(_mm_cmpge_ps(b, lo), _mm_cmple_ps(b, hi));
            (_mm_movemask_ps(a) | _mm_movemask_ps(b) << 4) as u8
        }
    }
    #[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
    {
        use std::arch::wasm32::*;
        // SAFETY : `v` fait 32 octets.
        let (a, b) = unsafe {
            let v = v.as_ptr();
            (v128_load(v.cast()), v128_load(v.add(4).cast()))
        };
        let (lo, hi) = (f32x4_splat(lo), f32x4_splat(hi));
        let a = v128_and(f32x4_ge(a, lo), f32x4_le(a, hi));
        let b = v128_and(f32x4_ge(b, lo), f32x4_le(b, hi));
        i32x4_bitmask(a) | i32x4_bitmask(b) << 4
    }
    #[cfg(not(any(
        target_arch = "x86_64",
        all(target_arch = "wasm32", target_feature = "simd128")
    )))]
    (0..LANES).fold(0, |m, l| m | u8::from((v[l] >= lo) & (v[l] <= hi)) << l)
}

/// Valeur de rang décroissant `r` parmi celles de `s` marquées dans `bits` ([`BAND_MAX`] au
/// plus) : la plus petite de celles qui en ont au plus `r` au-dessus d'elles.
#[allow(clippy::needless_range_loop)]
#[inline(always)]
fn nth_marked(s: &[f32], bits: &[u64], r: usize) -> f32 {
    let mut band = [f32::INFINITY; BAND_MAX];
    let mut above = [0i32; BAND_MAX];
    let mut n = 0;
    for (i, &b) in bits.iter().enumerate() {
        let mut m = b;
        while m != 0 {
            band[n % BAND_MAX] = s[64 * i + m.trailing_zeros() as usize];
            n += 1;
            m &= m - 1;
        }
    }
    for i in 0..n.min(BAND_MAX) {
        let x = band[i];
        for l in 0..BAND_MAX {
            above[l] += i32::from(x > band[l]);
        }
    }
    let mut v = f32::INFINITY;
    for l in 0..BAND_MAX {
        let x = if above[l] <= r as i32 {
            band[l]
        } else {
            f32::INFINITY
        };
        v = if x < v { x } else { v };
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::compute_delta_h;

    fn rng(state: &mut u64) -> f64 {
        *state ^= *state << 13;
        *state ^= *state >> 7;
        *state ^= *state << 17;
        (*state >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Montagne, plaine, mer, marches (beaucoup d'égalités), bruit, marche aléatoire.
    fn profiles(n: usize) -> Vec<Vec<f64>> {
        let mut st = 0x9e37_79b9_7f4a_7c15u64;
        let mut walk = 500.0;
        let mut shape = |kind: usize, i: usize| {
            let x = i as f64;
            match kind {
                0 => 1800.0 + 900.0 * (x * 0.013).sin() + 80.0 * (x * 0.31).cos(),
                1 => 130.0 + 4.0 * rng(&mut st),
                2 => 0.0,
                3 => ((i / 37) % 5) as f64 * 50.0,
                4 => 1500.0 + 100.0 * rng(&mut st),
                _ => {
                    walk += 40.0 * (rng(&mut st) - 0.5);
                    walk
                }
            }
        };
        (0..6)
            .map(|kind| (0..=n).map(|i| shape(kind, i)).collect())
            .collect()
    }

    /// Même Δh que la référence à l'arrondi `f32` près, que l'indice soit bon, périmé ou absent,
    /// que les distances croissent ou non, et avec un récepteur sous le sursol.
    #[test]
    fn close_to_reference() {
        let n = 1500;
        let mut shared = Hint::default();
        for (kind, raised) in profiles(n).iter().enumerate() {
            for xi in [30.0, 92.66, 250.0] {
                let mut dh = DeltaH::new(n);
                let mut hint = Hint::default();
                let mut z = raised.clone();
                for i in 2..=n {
                    let k = if i % 50 == 0 { i / 2 } else { i };
                    z[k] = raised[k] - 15.0;
                    let d = k as f64 * xi;
                    let ends = ((450.0f64).min(0.1 * d), d - (30.0f64).min(0.1 * d));
                    let want = compute_delta_h(&z[..=k], xi, ends.0, ends.1);
                    for hint in [&mut hint, &mut shared, &mut Hint::default()] {
                        let got = dh.compute(&z[..=k], xi, ends, hint);
                        assert!(
                            (got - want).abs() < 0.02,
                            "profil {kind} xi={xi} k={k} : {got} au lieu de {want}"
                        );
                    }
                    z[k] = raised[k];
                }
            }
        }
    }

    #[test]
    fn avx2_matches_generic() {
        for z in profiles(700) {
            let (mut a, mut g) = (DeltaH::new(700), DeltaH::new(700));
            let (mut ha, mut hg) = (Hint::default(), Hint::default());
            for k in 200..=700 {
                let n = 10 * ((k + 7) / 10).min(25) - 5;
                a.compute(&z[..=k], 1.0, (1.0, k as f64 - 1.0), &mut ha);
                g.compute(&z[..=k], 1.0, (1.0, k as f64 - 1.0), &mut hg);
                let job = Job {
                    x0: 1.3,
                    dx: (k - 2) as f32 / (n - 1) as f32,
                    n,
                    ranks: [n / 10, n - n / 10 - 1],
                    last: k - 2,
                };
                let (ra, rg) = (a.range(&job, &mut ha), range_impl(&mut g, &job, &mut hg));
                assert_eq!(ra.to_bits(), rg.to_bits(), "k={k}");
            }
        }
    }
}
