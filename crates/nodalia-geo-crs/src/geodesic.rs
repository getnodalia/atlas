// SPDX-License-Identifier: MIT OR Apache-2.0
//! Geodesics on an ellipsoid by Vincenty's iterative formulae (Vincenty, "Direct and inverse
//! solutions of geodesics on the ellipsoid with application of nested equations", Survey Review
//! 23(176), 1975). Accurate to about 0.5 mm where it converges. Near-antipodal pairs make the
//! iteration fail to converge: the call returns [`CrsError::NoConvergence`] instead of a wrong
//! distance. Karney's series, which has no such gap, is on the roadmap.

use crate::ellipsoid::Ellipsoid;
use crate::error::{finite, CrsError};

const MAX_ITER: u32 = 200;
const EPS: f64 = 1e-14;

/// Result of the inverse problem.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Inverse {
    /// Geodesic distance, metres.
    pub distance: f64,
    /// Forward azimuth at the start, radians clockwise from north in [0, 2π).
    pub azimuth1: f64,
    /// Forward azimuth at the end, radians in [0, 2π).
    pub azimuth2: f64,
}

fn check_lat(lat: f64) -> Result<f64, CrsError> {
    let lat = finite("latitude", lat)?;
    let max = core::f64::consts::FRAC_PI_2;
    if lat.abs() > max {
        return Err(CrsError::LatitudeOutOfRange { lat, max });
    }
    Ok(lat)
}

/// Geodesic distance and azimuths between two points (radians).
pub fn inverse(
    e: &Ellipsoid,
    lat1: f64,
    lon1: f64,
    lat2: f64,
    lon2: f64,
) -> Result<Inverse, CrsError> {
    let (lat1, lat2) = (check_lat(lat1)?, check_lat(lat2)?);
    let l = finite("longitude", lon2)? - finite("longitude", lon1)?;
    let f = e.f();
    let b = e.b();
    let u1 = ((1.0 - f) * lat1.tan()).atan();
    let u2 = ((1.0 - f) * lat2.tan()).atan();
    let (su1, cu1) = u1.sin_cos();
    let (su2, cu2) = u2.sin_cos();
    let mut lambda = l;
    let mut iter = 0;
    let (mut ss, mut cs, mut sigma, mut cos2a, mut cos2sm);
    loop {
        let (sl, cl) = lambda.sin_cos();
        ss = ((cu2 * sl).powi(2) + (cu1 * su2 - su1 * cu2 * cl).powi(2)).sqrt();
        if ss == 0.0 {
            return Ok(Inverse {
                distance: 0.0,
                azimuth1: 0.0,
                azimuth2: 0.0,
            }); // coincident points
        }
        cs = su1 * su2 + cu1 * cu2 * cl;
        sigma = ss.atan2(cs);
        let sin_a = cu1 * cu2 * sl / ss;
        cos2a = 1.0 - sin_a * sin_a;
        cos2sm = if cos2a.abs() < 1e-15 {
            0.0
        } else {
            cs - 2.0 * su1 * su2 / cos2a
        };
        let c = f / 16.0 * cos2a * (4.0 + f * (4.0 - 3.0 * cos2a));
        let prev = lambda;
        lambda = l
            + (1.0 - c)
                * f
                * sin_a
                * (sigma + c * ss * (cos2sm + c * cs * (-1.0 + 2.0 * cos2sm * cos2sm)));
        iter += 1;
        if (lambda - prev).abs() < EPS {
            break;
        }
        if iter >= MAX_ITER || lambda.abs() > core::f64::consts::PI * 1.5 {
            return Err(CrsError::NoConvergence { iterations: iter });
        }
    }
    let u_sq = cos2a * (e.a * e.a - b * b) / (b * b);
    let ka = 1.0 + u_sq / 16384.0 * (4096.0 + u_sq * (-768.0 + u_sq * (320.0 - 175.0 * u_sq)));
    let kb = u_sq / 1024.0 * (256.0 + u_sq * (-128.0 + u_sq * (74.0 - 47.0 * u_sq)));
    let d_sigma = kb
        * ss
        * (cos2sm
            + kb / 4.0
                * (cs * (-1.0 + 2.0 * cos2sm * cos2sm)
                    - kb / 6.0 * cos2sm * (-3.0 + 4.0 * ss * ss) * (-3.0 + 4.0 * cos2sm * cos2sm)));
    let distance = b * ka * (sigma - d_sigma);
    let (sl, cl) = lambda.sin_cos();
    let tau = core::f64::consts::TAU;
    let az1 = (cu2 * sl).atan2(cu1 * su2 - su1 * cu2 * cl).rem_euclid(tau);
    let az2 = (cu1 * sl)
        .atan2(-su1 * cu2 + cu1 * su2 * cl)
        .rem_euclid(tau);
    Ok(Inverse {
        distance,
        azimuth1: az1,
        azimuth2: az2,
    })
}

/// Point reached from (`lat1`, `lon1`) after `distance` metres on azimuth `az1` (radians).
/// Returns (lat2, lon2, azimuth at the end).
pub fn direct(
    e: &Ellipsoid,
    lat1: f64,
    lon1: f64,
    az1: f64,
    distance: f64,
) -> Result<(f64, f64, f64), CrsError> {
    let lat1 = check_lat(lat1)?;
    let lon1 = finite("longitude", lon1)?;
    let az1 = finite("azimuth", az1)?;
    let s = finite("distance", distance)?;
    if s.abs() > 2.0e7 {
        return Err(CrsError::ProjectedOutOfRange {
            easting: s,
            northing: 0.0,
        });
    }
    let f = e.f();
    let b = e.b();
    let (sa1, ca1) = az1.sin_cos();
    let tu1 = (1.0 - f) * lat1.tan();
    let cu1 = 1.0 / (1.0 + tu1 * tu1).sqrt();
    let su1 = tu1 * cu1;
    let sigma1 = tu1.atan2(ca1);
    let sin_a = cu1 * sa1;
    let cos2a = 1.0 - sin_a * sin_a;
    let u_sq = cos2a * (e.a * e.a - b * b) / (b * b);
    let ka = 1.0 + u_sq / 16384.0 * (4096.0 + u_sq * (-768.0 + u_sq * (320.0 - 175.0 * u_sq)));
    let kb = u_sq / 1024.0 * (256.0 + u_sq * (-128.0 + u_sq * (74.0 - 47.0 * u_sq)));
    let mut sigma = s / (b * ka);
    let mut iter = 0;
    let (mut cos2sm, mut ss, mut cs);
    loop {
        cos2sm = (2.0 * sigma1 + sigma).cos();
        ss = sigma.sin();
        cs = sigma.cos();
        let d_sigma = kb
            * ss
            * (cos2sm
                + kb / 4.0
                    * (cs * (-1.0 + 2.0 * cos2sm * cos2sm)
                        - kb / 6.0
                            * cos2sm
                            * (-3.0 + 4.0 * ss * ss)
                            * (-3.0 + 4.0 * cos2sm * cos2sm)));
        let prev = sigma;
        sigma = s / (b * ka) + d_sigma;
        iter += 1;
        if (sigma - prev).abs() < EPS {
            break;
        }
        if iter >= MAX_ITER {
            return Err(CrsError::NoConvergence { iterations: iter });
        }
    }
    ss = sigma.sin();
    cs = sigma.cos();
    cos2sm = (2.0 * sigma1 + sigma).cos();
    let x = su1 * ss - cu1 * cs * ca1;
    let lat2 = (su1 * cs + cu1 * ss * ca1).atan2((1.0 - f) * (sin_a * sin_a + x * x).sqrt());
    let lambda = (ss * sa1).atan2(cu1 * cs - su1 * ss * ca1);
    let c = f / 16.0 * cos2a * (4.0 + f * (4.0 - 3.0 * cos2a));
    let l = lambda
        - (1.0 - c)
            * f
            * sin_a
            * (sigma + c * ss * (cos2sm + c * cs * (-1.0 + 2.0 * cos2sm * cos2sm)));
    let az2 = sin_a.atan2(-x).rem_euclid(core::f64::consts::TAU);
    Ok((lat2, lon1 + l, az2))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dms(d: f64, m: f64, s: f64) -> f64 {
        (d.abs() + m / 60.0 + s / 3600.0).copysign(d).to_radians()
    }

    /// Geoscience Australia's published test line, Flinders Peak to Buninyong, on GRS 80:
    /// ellipsoidal distance 54 972.271 m, forward azimuth 306°52′05.37″ (millimetre-level).
    #[test]
    fn flinders_peak_to_buninyong() {
        let g = Ellipsoid::GRS80;
        let r = inverse(
            &g,
            dms(-37.0, 57.0, 3.72030),
            dms(144.0, 25.0, 29.52440),
            dms(-37.0, 39.0, 10.15610),
            dms(143.0, 55.0, 35.38390),
        )
        .unwrap();
        assert!((r.distance - 54_972.271).abs() < 0.001, "{}", r.distance);
        assert!(
            (r.azimuth1 - dms(306.0, 52.0, 5.37)).abs() < 1e-7,
            "{}",
            r.azimuth1.to_degrees()
        );
    }

    #[test]
    fn quarter_meridian_and_the_equator() {
        let w = Ellipsoid::WGS84;
        let h = core::f64::consts::FRAC_PI_2;
        let r = inverse(&w, 0.0, 0.0, h, 0.0).unwrap();
        assert!(
            (r.distance - 10_001_965.729).abs() < 0.001,
            "{}",
            r.distance
        );
        let q = inverse(&w, 0.0, 0.0, 0.0, 1f64.to_radians()).unwrap();
        assert!((q.distance - 111_319.4908).abs() < 1e-3, "{}", q.distance); // a·π/180
    }

    #[test]
    fn direct_inverts_inverse() {
        let w = Ellipsoid::WGS84;
        for (la, lo, az, s) in [
            // (lat°, lon°, azimuth°, metres)
            (40.0, -3.7, 33.0, 1.2e6),
            (-33.0, 151.0, 250.0, 8.0e6),
            (65.0, 20.0, 5.0, 3.3e5),
            (0.0, 0.0, 90.0, 1.0e7),
        ] {
            let (la2, lo2, _) = direct(
                &w,
                f64::to_radians(la),
                f64::to_radians(lo),
                (az as f64).to_radians(),
                s,
            )
            .unwrap();
            let r = inverse(&w, f64::to_radians(la), f64::to_radians(lo), la2, lo2).unwrap();
            assert!(
                (r.distance - s).abs() < 1e-6,
                "{la} {lo}: {}",
                r.distance - s
            );
        }
    }

    #[test]
    fn near_antipodal_is_an_error_not_a_wrong_answer() {
        let w = Ellipsoid::WGS84;
        let r = inverse(&w, 0.0, 0.0, 0.5f64.to_radians(), 179.7f64.to_radians());
        assert!(matches!(r, Err(CrsError::NoConvergence { .. })), "{r:?}");
    }

    #[test]
    fn hostile_input() {
        let w = Ellipsoid::WGS84;
        assert!(inverse(&w, f64::NAN, 0.0, 0.0, 0.0).is_err());
        assert!(inverse(&w, 2.0, 0.0, 0.0, 0.0).is_err());
        assert!(direct(&w, 0.0, 0.0, 0.0, f64::INFINITY).is_err());
        assert!(direct(&w, 0.0, 0.0, 0.0, 1.0e9).is_err());
        assert_eq!(inverse(&w, 0.3, 0.4, 0.3, 0.4).unwrap().distance, 0.0);
    }
}
