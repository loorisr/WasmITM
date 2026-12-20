//! Paramètres radio communs aux requêtes et conversions de grandeurs.

use serde::{Deserialize, Serialize};

use crate::error::AppError;

#[derive(Debug, Clone, Copy, Deserialize, Serialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum ClimateName {
    Equatorial,
    ContinentalSubtropical,
    MaritimeSubtropical,
    Desert,
    ContinentalTemperate,
    MaritimeTemperateOverLand,
    MaritimeTemperateOverSea,
}

/// Climat donné par son nom ou son code ITM (1..7).
#[derive(Debug, Clone, Copy, Deserialize, Serialize)]
#[serde(untagged)]
pub enum ClimateInput {
    Code(i32),
    Name(ClimateName),
}

impl ClimateInput {
    fn to_itm(self) -> Option<itm::Climate> {
        use itm::Climate as C;
        match self {
            ClimateInput::Code(c) => C::from_i32(c),
            ClimateInput::Name(n) => Some(match n {
                ClimateName::Equatorial => C::Equatorial,
                ClimateName::ContinentalSubtropical => C::ContinentalSubtropical,
                ClimateName::MaritimeSubtropical => C::MaritimeSubtropical,
                ClimateName::Desert => C::Desert,
                ClimateName::ContinentalTemperate => C::ContinentalTemperate,
                ClimateName::MaritimeTemperateOverLand => C::MaritimeTemperateOverLand,
                ClimateName::MaritimeTemperateOverSea => C::MaritimeTemperateOverSea,
            }),
        }
    }
}

#[derive(Debug, Clone, Copy, Deserialize, Serialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum PolarizationInput {
    Horizontal,
    Vertical,
}

fn d_climate() -> ClimateInput {
    ClimateInput::Name(ClimateName::ContinentalTemperate)
}
fn d_pol() -> PolarizationInput {
    PolarizationInput::Vertical
}
fn d_n0() -> f64 {
    301.0
}
fn d_eps() -> f64 {
    15.0
}
fn d_sigma() -> f64 {
    0.005
}
fn d_mdvar() -> i32 {
    12
}
fn d_50() -> f64 {
    50.0
}

/// Paramètres ITM (hors géométrie). Valeurs par défaut : sol moyen, climat continental tempéré.
#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct ItmInput {
    pub frequency_mhz: f64,
    #[serde(default = "d_pol")]
    pub polarization: PolarizationInput,
    #[serde(default = "d_climate")]
    pub climate: ClimateInput,
    /// Réfractivité de surface N0 (N-units)
    #[serde(default = "d_n0")]
    pub n0: f64,
    /// Permittivité relative du sol
    #[serde(default = "d_eps")]
    pub epsilon: f64,
    /// Conductivité du sol (S/m)
    #[serde(default = "d_sigma")]
    pub sigma: f64,
    #[serde(default = "d_mdvar")]
    pub mdvar: i32,
    #[serde(default = "d_50")]
    pub time: f64,
    #[serde(default = "d_50")]
    pub location: f64,
    #[serde(default = "d_50")]
    pub situation: f64,
    /// Sursol uniforme (m) ajouté au terrain entre les deux antennes
    #[serde(default)]
    pub clutter_height_m: f64,
}

impl ItmInput {
    pub fn to_params(&self, h_tx: f64, h_rx: f64) -> Result<itm::P2pParams, AppError> {
        if !(0.0..=100.0).contains(&self.clutter_height_m) {
            return Err(AppError::bad_request(
                "clutter_height_m must be between 0 and 100 m",
            ));
        }
        let climate = self
            .climate
            .to_itm()
            .ok_or_else(|| AppError::bad_request("invalid climate (1..7 or name)"))?;
        let p = itm::P2pParams {
            h_tx_m: h_tx,
            h_rx_m: h_rx,
            climate,
            n0: self.n0,
            f_mhz: self.frequency_mhz,
            polarization: match self.polarization {
                PolarizationInput::Horizontal => itm::Polarization::Horizontal,
                PolarizationInput::Vertical => itm::Polarization::Vertical,
            },
            epsilon: self.epsilon,
            sigma: self.sigma,
            mdvar: self.mdvar,
            time: self.time,
            location: self.location,
            situation: self.situation,
        };
        // Validation anticipée pour renvoyer une erreur 400 claire avant tout calcul.
        let mut w = itm::Warnings::default();
        itm::validate(&p, &mut w).map_err(AppError::from)?;
        Ok(p)
    }
}

fn d_beamwidth() -> f64 {
    65.0
}
fn d_front_back() -> f64 {
    30.0
}

/// Forme du diagramme en azimut.
#[derive(Debug, Clone, Copy, Default, Deserialize, Serialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum AntennaPattern {
    /// Un lobe (Yagi, panneau, parabole)
    #[default]
    Directional,
    /// Deux lobes opposés égaux (dipôle horizontal)
    Bidirectional,
    /// Tous les azimuts ; seule l'ouverture verticale compte (antenne verticale)
    Omni,
}

/// Antenne d'émission directive : diagramme paramétrique 3GPP TR 38.901.
#[derive(Debug, Clone, Copy, Deserialize, Serialize)]
pub struct TxAntenna {
    /// Azimut de l'axe principal (degrés depuis le nord)
    pub azimuth_deg: f64,
    #[serde(default)]
    pub pattern: AntennaPattern,
    /// Ouvertures à −3 dB (degrés)
    #[serde(default = "d_beamwidth")]
    pub h_beamwidth_deg: f64,
    #[serde(default = "d_beamwidth")]
    pub v_beamwidth_deg: f64,
    /// Rapport avant/arrière : atténuation maximale (dB)
    #[serde(default = "d_front_back")]
    pub front_back_db: f64,
    /// Inclinaison, positive vers le bas (degrés)
    #[serde(default)]
    pub downtilt_deg: f64,
}

impl TxAntenna {
    pub fn validate(&self) -> Result<(), AppError> {
        for (name, v, lo, hi) in [
            ("azimuth_deg", self.azimuth_deg, 0.0, 360.0),
            ("h_beamwidth_deg", self.h_beamwidth_deg, 1.0, 180.0),
            ("v_beamwidth_deg", self.v_beamwidth_deg, 1.0, 180.0),
            ("front_back_db", self.front_back_db, 0.0, 60.0),
            ("downtilt_deg", self.downtilt_deg, -90.0, 90.0),
        ] {
            if !(lo..=hi).contains(&v) {
                return Err(AppError::bad_request(format!(
                    "tx_antenna.{name} must be between {lo} and {hi}"
                )));
            }
        }
        Ok(())
    }

    /// Atténuation (dB, ≥ 0) par rapport à l'axe principal, pour un azimut et une élévation de
    /// départ en radians.
    pub fn attenuation_db(&self, azimuth: f64, elevation: f64) -> f64 {
        let fb = self.front_back_db;
        let mut daz = (azimuth.to_degrees() - self.azimuth_deg + 180.0).rem_euclid(360.0) - 180.0;
        let mut tilt = self.downtilt_deg;
        match self.pattern {
            AntennaPattern::Directional => {}
            // Le lobe arrière est l'opposé du lobe avant : il monte quand l'autre descend.
            AntennaPattern::Bidirectional if daz.abs() > 90.0 => {
                daz = 180.0 - daz.abs();
                tilt = -tilt;
            }
            AntennaPattern::Bidirectional => {}
            AntennaPattern::Omni => daz = 0.0,
        }
        let del = elevation.to_degrees() + tilt;
        let a = |delta: f64, width: f64| (12.0 * (delta / width).powi(2)).min(fb);
        (a(daz, self.h_beamwidth_deg) + a(del, self.v_beamwidth_deg)).min(fb)
    }
}

/// Bilan de liaison optionnel.
#[derive(Debug, Clone, Copy, Default, Deserialize, Serialize)]
pub struct LinkBudget {
    /// PIRE de l'émetteur (dBm), dans l'axe si l'antenne est directive
    pub eirp_dbm: Option<f64>,
    /// Gain de l'antenne de réception (dBi), 0 par défaut
    #[serde(default)]
    pub rx_gain_dbi: f64,
    /// Antenne d'émission directive ; absente = omnidirectionnelle
    pub tx_antenna: Option<TxAntenna>,
}

/// Puissance reçue (dBm).
pub fn rx_power_dbm(eirp_dbm: f64, rx_gain_dbi: f64, loss_db: f64) -> f64 {
    eirp_dbm + rx_gain_dbi - loss_db
}

/// Champ électrique (dBµV/m) à partir de la PIRE et de l'affaiblissement de base.
/// E = PIRE(dBm) − Lb + 20·log10(f MHz) + 77.2  (UIT-R P.525)
pub fn field_strength_dbuvm(eirp_dbm: f64, loss_db: f64, f_mhz: f64) -> f64 {
    eirp_dbm - loss_db + 20.0 * f_mhz.log10() + 77.2
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn antenna_pattern() {
        let a = TxAntenna {
            azimuth_deg: 350.0,
            pattern: AntennaPattern::Directional,
            h_beamwidth_deg: 60.0,
            v_beamwidth_deg: 20.0,
            front_back_db: 25.0,
            downtilt_deg: 5.0,
        };
        let att = |az: f64, el: f64| a.attenuation_db(az.to_radians(), el.to_radians());
        for (az, el, want) in [
            (350.0, -5.0, 0.0),
            (20.0, -5.0, 3.0), // demi-ouverture, à travers le nord
            (320.0, -5.0, 3.0),
            (350.0, 5.0, 3.0), // demi-ouverture verticale au-dessus de l'axe
            (20.0, 5.0, 6.0),
            (170.0, -5.0, 25.0),
            (170.0, 80.0, 25.0),
        ] {
            assert!(
                (att(az, el) - want).abs() < 1e-9,
                "{az} {el} {}",
                att(az, el)
            );
        }
        let with = |pattern, az: f64, el: f64| {
            TxAntenna { pattern, ..a }.attenuation_db(az.to_radians(), el.to_radians())
        };
        use AntennaPattern::{Bidirectional, Omni};
        for (pattern, az, el, want) in [
            (Bidirectional, 350.0, -5.0, 0.0),
            (Bidirectional, 170.0, 5.0, 0.0),
            (Bidirectional, 200.0, 5.0, 3.0),
            (Bidirectional, 80.0, -5.0, 25.0), // creux sur le côté
            (Omni, 170.0, -5.0, 0.0),
            (Omni, 80.0, 5.0, 3.0),
        ] {
            let got = with(pattern, az, el);
            assert!((got - want).abs() < 1e-9, "{pattern:?} {az} {el} {got}");
        }
        assert!(a.validate().is_ok());
        for bad in [f64::NAN, 0.0, 181.0] {
            assert!(TxAntenna {
                h_beamwidth_deg: bad,
                ..a
            }
            .validate()
            .is_err());
        }
    }

    #[test]
    fn field_strength_1kw_1km_free_space() {
        // 1 kW PIRE à 1 km en espace libre : E = sqrt(30 P)/d = 104.77 dBµV/m
        let lb = itm::free_space_loss(1000.0, 100.0);
        let e = field_strength_dbuvm(60.0, lb, 100.0);
        assert!((e - 104.77).abs() < 0.05, "{e}");
    }
}
