// SPDX-License-Identifier: MIT OR Apache-2.0
//! Transverse Mercator by the Krüger series (Karney 2011, eqs. 35–36 and 44–45), truncated at
//! sixth order in the third flattening n.

use crate::ellipsoid::Ellipsoid;
use crate::error::{finite, CrsError};

/// Longitude distance from the central meridian beyond which the series is not used, radians (40°).
const MAX_DLON: f64 = 40.0 * core::f64::consts::PI / 180.0;
const HALF_PI: f64 = core::f64::consts::FRAC_PI_2;

/// A Transverse Mercator projection with its constants precomputed.
#[derive(Debug, Clone, Copy)]
pub struct TransverseMercator {
    lon0: f64,
    e0: f64,
    n0: f64,
    /// Rectifying radius times k0.
    ka: f64,
    n: f64,
    alpha: [f64; 6],
    beta: [f64; 6],
    delta: [f64; 6],
}

impl TransverseMercator {
    /// `lon0` central meridian in radians, `k0` scale on it, false easting and northing in metres.
    pub fn new(ell: &Ellipsoid, lon0: f64, k0: f64, e0: f64, n0: f64) -> Result<Self, CrsError> {
        let lon0 = finite("central meridian", lon0)?;
        let k0 = finite("scale factor", k0)?;
        let e0 = finite("false easting", e0)?;
        let n0 = finite("false northing", n0)?;
        if !(k0 > 0.0 && k0 <= 1.5) {
            return Err(CrsError::NotFinite {
                name: "scale factor (must be in (0, 1.5])",
            });
        }
        let n = ell.n();
        let (n2, n3, n4, n5, n6) = (n * n, n.powi(3), n.powi(4), n.powi(5), n.powi(6));
        let a_rect = ell.a / (1.0 + n) * (1.0 + n2 / 4.0 + n4 / 64.0 + n6 / 256.0);
        let alpha = [
            n / 2.0 - 2.0 * n2 / 3.0 + 5.0 * n3 / 16.0 + 41.0 * n4 / 180.0 - 127.0 * n5 / 288.0
                + 7_891.0 * n6 / 37_800.0,
            13.0 * n2 / 48.0 - 3.0 * n3 / 5.0 + 557.0 * n4 / 1440.0 + 281.0 * n5 / 630.0
                - 1_983_433.0 * n6 / 1_935_360.0,
            61.0 * n3 / 240.0 - 103.0 * n4 / 140.0
                + 15_061.0 * n5 / 26_880.0
                + 167_603.0 * n6 / 181_440.0,
            49_561.0 * n4 / 161_280.0 - 179.0 * n5 / 168.0 + 6_601_661.0 * n6 / 7_257_600.0,
            34_729.0 * n5 / 80_640.0 - 3_418_889.0 * n6 / 1_995_840.0,
            212_378_941.0 * n6 / 319_334_400.0,
        ];
        let beta = [
            n / 2.0 - 2.0 * n2 / 3.0 + 37.0 * n3 / 96.0 - n4 / 360.0 - 81.0 * n5 / 512.0
                + 96_199.0 * n6 / 604_800.0,
            n2 / 48.0 + n3 / 15.0 - 437.0 * n4 / 1440.0 + 46.0 * n5 / 105.0
                - 1_118_711.0 * n6 / 3_870_720.0,
            17.0 * n3 / 480.0 - 37.0 * n4 / 840.0 - 209.0 * n5 / 4480.0 + 5_569.0 * n6 / 90_720.0,
            4_397.0 * n4 / 161_280.0 - 11.0 * n5 / 504.0 - 830_251.0 * n6 / 7_257_600.0,
            4_583.0 * n5 / 161_280.0 - 108_847.0 * n6 / 3_991_680.0,
            20_648_693.0 * n6 / 638_668_800.0,
        ];
        let delta = [
            2.0 * n - 2.0 * n2 / 3.0 - 2.0 * n3 + 116.0 * n4 / 45.0 + 26.0 * n5 / 45.0
                - 2_854.0 * n6 / 675.0,
            7.0 * n2 / 3.0 - 8.0 * n3 / 5.0 - 227.0 * n4 / 45.0
                + 2_704.0 * n5 / 315.0
                + 2_323.0 * n6 / 945.0,
            56.0 * n3 / 15.0 - 136.0 * n4 / 35.0 - 1_262.0 * n5 / 105.0 + 73_814.0 * n6 / 2_835.0,
            4_279.0 * n4 / 630.0 - 332.0 * n5 / 35.0 - 399_572.0 * n6 / 14_175.0,
            4_174.0 * n5 / 315.0 - 144_838.0 * n6 / 6_237.0,
            601_676.0 * n6 / 22_275.0,
        ];
        Ok(Self {
            lon0,
            e0,
            n0,
            ka: k0 * a_rect,
            n,
            alpha,
            beta,
            delta,
        })
    }

    /// (lat, lon) radians → (easting, northing) metres.
    pub fn forward(&self, lat: f64, lon: f64) -> Result<(f64, f64), CrsError> {
        let lat = finite("latitude", lat)?;
        let lon = finite("longitude", lon)?;
        if lat.abs() > HALF_PI + 1e-12 {
            return Err(CrsError::LatitudeOutOfRange { lat, max: HALF_PI });
        }
        let dlon = wrap(lon - self.lon0);
        if dlon.abs() > MAX_DLON {
            return Err(CrsError::OutsideProjectionDomain {
                dlon,
                max: MAX_DLON,
            });
        }
        let lat = lat.clamp(-HALF_PI, HALF_PI);
        let c = 2.0 * self.n.sqrt() / (1.0 + self.n);
        let s = lat.sin();
        // atanh(sin φ) = asinh(tan φ): exact to the pole, where sin φ rounds to 1.
        let t = (lat.tan().asinh() - c * (c * s).atanh()).sinh();
        let xi0 = t.atan2(dlon.cos());
        let eta0 = (dlon.sin() / t.hypot(1.0))
            .clamp(-1.0 + 1e-16, 1.0 - 1e-16)
            .atanh();
        let (mut xi, mut eta) = (xi0, eta0);
        for (j, a) in self.alpha.iter().enumerate() {
            let m = 2.0 * (j as f64 + 1.0);
            xi += a * (m * xi0).sin() * (m * eta0).cosh();
            eta += a * (m * xi0).cos() * (m * eta0).sinh();
        }
        Ok((self.e0 + self.ka * eta, self.n0 + self.ka * xi))
    }

    /// (easting, northing) metres → (lat, lon) radians.
    pub fn inverse(&self, easting: f64, northing: f64) -> Result<(f64, f64), CrsError> {
        let e = finite("easting", easting)?;
        let n = finite("northing", northing)?;
        let eta = (e - self.e0) / self.ka;
        let xi = (n - self.n0) / self.ka;
        // |η| beyond ~ 1.4 is already far outside the 40° domain and cosh would overflow later.
        if eta.abs() > 1.4 || xi.abs() > 2.0 {
            return Err(CrsError::ProjectedOutOfRange { easting, northing });
        }
        let (mut xi1, mut eta1) = (xi, eta);
        for (j, b) in self.beta.iter().enumerate() {
            let m = 2.0 * (j as f64 + 1.0);
            xi1 -= b * (m * xi).sin() * (m * eta).cosh();
            eta1 -= b * (m * xi).cos() * (m * eta).sinh();
        }
        let chi = (xi1.sin() / eta1.cosh()).clamp(-1.0, 1.0).asin();
        let mut lat = chi;
        for (j, d) in self.delta.iter().enumerate() {
            lat += d * (2.0 * (j as f64 + 1.0) * chi).sin();
        }
        let dlon = eta1.sinh().atan2(xi1.cos());
        if dlon.abs() > MAX_DLON {
            return Err(CrsError::OutsideProjectionDomain {
                dlon,
                max: MAX_DLON,
            });
        }
        Ok((lat, wrap(self.lon0 + dlon)))
    }
}

fn wrap(a: f64) -> f64 {
    let tau = core::f64::consts::TAU;
    let r = a.rem_euclid(tau);
    if r > core::f64::consts::PI {
        r - tau
    } else {
        r
    }
}

/// A UTM coordinate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Utm {
    pub zone: u8,
    pub north: bool,
    pub easting: f64,
    pub northing: f64,
}

/// The standard zone for a longitude in degrees (1..=60). The Norway and Svalbard exceptions are
/// **not** applied: callers that need them must pick the zone themselves.
pub fn utm_zone_for(lon_deg: f64) -> Result<u8, CrsError> {
    let lon = finite("longitude", lon_deg)?;
    let z = (((lon + 180.0).rem_euclid(360.0)) / 6.0).floor() as i64 + 1;
    Ok(z.clamp(1, 60) as u8)
}

impl Utm {
    fn projection(ell: &Ellipsoid, zone: u8, north: bool) -> Result<TransverseMercator, CrsError> {
        if !(1..=60).contains(&zone) {
            return Err(CrsError::BadZone { zone });
        }
        let lon0 = (f64::from(zone) * 6.0 - 183.0).to_radians();
        TransverseMercator::new(
            ell,
            lon0,
            0.9996,
            500_000.0,
            if north { 0.0 } else { 10_000_000.0 },
        )
    }

    /// Geodetic (radians) → UTM in the given zone, or in the standard zone when `zone` is `None`.
    pub fn from_geodetic(
        ell: &Ellipsoid,
        lat: f64,
        lon: f64,
        zone: Option<u8>,
    ) -> Result<Utm, CrsError> {
        let lat = finite("latitude", lat)?;
        let lon = finite("longitude", lon)?;
        let zone = match zone {
            Some(z) => z,
            None => utm_zone_for(lon.to_degrees())?,
        };
        let north = lat >= 0.0;
        let (easting, northing) = Self::projection(ell, zone, north)?.forward(lat, lon)?;
        Ok(Utm {
            zone,
            north,
            easting,
            northing,
        })
    }

    /// UTM → geodetic (lat, lon) in radians.
    pub fn to_geodetic(&self, ell: &Ellipsoid) -> Result<(f64, f64), CrsError> {
        Self::projection(ell, self.zone, self.north)?.inverse(self.easting, self.northing)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const W: Ellipsoid = Ellipsoid::WGS84;

    fn tm() -> TransverseMercator {
        TransverseMercator::new(&W, 0.0, 0.9996, 500_000.0, 0.0).unwrap()
    }

    #[test]
    fn central_meridian_and_equator_have_the_defining_values() {
        let (e, n) = tm().forward(0.0, 0.0).unwrap();
        assert!((e - 500_000.0).abs() < 1e-9 && n.abs() < 1e-9);
    }

    /// Pole northing on the central meridian is k0 times the quarter meridian. The WGS 84 quarter
    /// meridian is 10 001 965.729 m (the standard published value, 3 decimals).
    #[test]
    fn pole_northing_equals_k0_times_the_quarter_meridian() {
        let (e, n) = tm().forward(HALF_PI, 0.0).unwrap();
        assert!((e - 500_000.0).abs() < 1e-6, "{e}");
        assert!((n - 0.9996 * 10_001_965.729).abs() < 2e-3, "{n}");
    }

    /// A parallel's arc on the central meridian: 1° of latitude at the equator is 110 574.3 m
    /// on WGS 84 (meridian arc, 1 decimal), scaled by k0.
    #[test]
    fn one_degree_at_the_equator() {
        let (_, n) = tm().forward(1f64.to_radians(), 0.0).unwrap();
        assert!((n / 0.9996 - 110_574.3).abs() < 0.1, "{}", n / 0.9996);
    }

    #[test]
    fn round_trip_inside_a_utm_zone_is_nanometre_level() {
        let mut worst = 0.0f64;
        for lat_d in (-80..=84).step_by(4) {
            for dlon_d in (-4..=4).map(|k| k as f64 * 1.5) {
                let (lat, lon) = (f64::from(lat_d).to_radians(), dlon_d.to_radians());
                let (e, n) = tm().forward(lat, lon).unwrap();
                let (la, lo) = tm().inverse(e, n).unwrap();
                let err = ((la - lat).abs()).max((lo - lon).abs()) * 6_378_137.0;
                worst = worst.max(err);
            }
        }
        assert!(worst < 1e-8, "worst round-trip error {worst} m");
    }

    #[test]
    fn round_trip_stays_below_a_millimetre_to_the_domain_edge() {
        for lat_d in [-60, -30, 0, 30, 60] {
            let (lat, lon) = (f64::from(lat_d).to_radians(), 39.0f64.to_radians());
            let (e, n) = tm().forward(lat, lon).unwrap();
            let (la, lo) = tm().inverse(e, n).unwrap();
            assert!(
                ((la - lat).abs()).max((lo - lon).abs()) * 6_378_137.0 < 1e-3,
                "lat {lat_d}"
            );
        }
    }

    #[test]
    fn utm_zone_31_origin_and_southern_false_northing() {
        let u = Utm::from_geodetic(&W, 0.0, 3f64.to_radians(), None).unwrap();
        assert_eq!((u.zone, u.north), (31, true));
        assert!((u.easting - 500_000.0).abs() < 1e-9 && u.northing.abs() < 1e-9);
        let s = Utm::from_geodetic(&W, -1f64.to_radians(), 3f64.to_radians(), None).unwrap();
        assert!(!s.north && s.northing > 9_800_000.0 && s.northing < 10_000_000.0);
        let (la, lo) = s.to_geodetic(&W).unwrap();
        assert!((la + 1f64.to_radians()).abs() < 1e-12 && (lo - 3f64.to_radians()).abs() < 1e-12);
    }

    #[test]
    fn zones_follow_the_six_degree_grid() {
        assert_eq!(utm_zone_for(-180.0).unwrap(), 1);
        assert_eq!(utm_zone_for(-3.7).unwrap(), 30);
        assert_eq!(utm_zone_for(179.999).unwrap(), 60);
        assert_eq!(utm_zone_for(180.0).unwrap(), 1);
        assert!(utm_zone_for(f64::NAN).is_err());
    }

    #[test]
    fn hostile_input_is_refused() {
        assert!(matches!(
            Utm {
                zone: 0,
                north: true,
                easting: 5e5,
                northing: 0.0
            }
            .to_geodetic(&W),
            Err(CrsError::BadZone { .. })
        ));
        assert!(tm().forward(f64::NAN, 0.0).is_err());
        assert!(
            tm().forward(0.0, 3.0).is_err(),
            "172° from the meridian must be refused"
        );
        assert!(tm().inverse(1.0e12, 0.0).is_err());
        assert!(tm().inverse(f64::INFINITY, 0.0).is_err());
        assert!(TransverseMercator::new(&W, 0.0, 0.0, 0.0, 0.0).is_err());
        assert!(Ellipsoid::new(-1.0, 298.0).is_err());
    }
}
