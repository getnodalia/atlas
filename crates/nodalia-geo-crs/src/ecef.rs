// SPDX-License-Identifier: MIT OR Apache-2.0
use crate::ellipsoid::Ellipsoid;
use crate::error::{finite, CrsError};

/// Geodetic coordinates: latitude and longitude in radians, ellipsoidal height in metres.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Geodetic {
    pub lat: f64,
    pub lon: f64,
    pub h: f64,
}

/// Earth-centred, Earth-fixed Cartesian coordinates, metres.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ecef {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

const HALF_PI: f64 = core::f64::consts::FRAC_PI_2;
/// Largest height magnitude accepted, metres (far beyond geostationary orbit, still safe in f64).
const MAX_ABS_H: f64 = 1.0e9;

/// Geodetic → ECEF (closed form).
pub fn geodetic_to_ecef(e: &Ellipsoid, g: Geodetic) -> Result<Ecef, CrsError> {
    let lat = finite("latitude", g.lat)?;
    let lon = finite("longitude", g.lon)?;
    let h = finite("height", g.h)?;
    if lat.abs() > HALF_PI + 1e-12 {
        return Err(CrsError::LatitudeOutOfRange { lat, max: HALF_PI });
    }
    if h.abs() > MAX_ABS_H {
        return Err(CrsError::NotFinite {
            name: "height (magnitude beyond 1e9 m)",
        });
    }
    let (sl, cl) = lat.sin_cos();
    let e2 = e.e2();
    let nu = e.a / (1.0 - e2 * sl * sl).sqrt();
    Ok(Ecef {
        x: (nu + h) * cl * lon.cos(),
        y: (nu + h) * cl * lon.sin(),
        z: (nu * (1.0 - e2) + h) * sl,
    })
}

/// ECEF → geodetic by fixed-point iteration on the latitude (Bowring-style start).
///
/// Converges in a few steps everywhere except the exact geocentre, which is refused.
pub fn ecef_to_geodetic(e: &Ellipsoid, p: Ecef) -> Result<Geodetic, CrsError> {
    let x = finite("x", p.x)?;
    let y = finite("y", p.y)?;
    let z = finite("z", p.z)?;
    let rho = x.hypot(y);
    let lon = y.atan2(x);
    let e2 = e.e2();
    if rho < 1e-9 && z.abs() < 1e-9 {
        return Err(CrsError::ProjectedOutOfRange {
            easting: x,
            northing: y,
        });
    }
    // On the polar axis the general formula divides by cos φ.
    if rho < 1e-9 {
        let lat = HALF_PI.copysign(z);
        return Ok(Geodetic {
            lat,
            lon: 0.0,
            h: z.abs() - e.b(),
        });
    }
    let mut lat = z.atan2(rho * (1.0 - e2));
    for _ in 0..32 {
        let sl = lat.sin();
        let nu = e.a / (1.0 - e2 * sl * sl).sqrt();
        let next = (z + e2 * nu * sl).atan2(rho);
        let done = (next - lat).abs() < 1e-15;
        lat = next;
        if done {
            let sl = lat.sin();
            let nu = e.a / (1.0 - e2 * sl * sl).sqrt();
            let cl = lat.cos();
            // Use the numerically stable height formula for either hemisphere of latitude.
            let h = if cl.abs() > 0.5 {
                rho / cl - nu
            } else {
                z / sl - nu * (1.0 - e2)
            };
            return Ok(Geodetic { lat, lon, h });
        }
    }
    Err(CrsError::NoConvergence { iterations: 32 })
}

#[cfg(test)]
mod tests {
    use super::*;

    const W: Ellipsoid = Ellipsoid::WGS84;

    #[test]
    fn equator_and_pole_match_the_ellipsoid_axes() {
        let p = geodetic_to_ecef(
            &W,
            Geodetic {
                lat: 0.0,
                lon: 0.0,
                h: 0.0,
            },
        )
        .unwrap();
        assert!((p.x - 6_378_137.0).abs() < 1e-9 && p.y.abs() < 1e-9 && p.z.abs() < 1e-9);
        let q = geodetic_to_ecef(
            &W,
            Geodetic {
                lat: HALF_PI,
                lon: 0.0,
                h: 0.0,
            },
        )
        .unwrap();
        // b = 6356752.314245179 m for WGS 84 (derived from the defining constants).
        assert!((q.z - 6_356_752.314_245_179).abs() < 1e-6, "{}", q.z);
        assert!(q.x.abs() < 1e-6);
    }

    #[test]
    fn round_trip_over_a_grid_is_sub_micrometre() {
        for lat_d in (-90i32..=90).step_by(15) {
            for lon_d in (-180..=180).step_by(30) {
                for h in [-400.0, 0.0, 8848.0, 35_786_000.0] {
                    let g = Geodetic {
                        lat: (lat_d as f64).to_radians(),
                        lon: (lon_d as f64).to_radians(),
                        h,
                    };
                    let back = ecef_to_geodetic(&W, geodetic_to_ecef(&W, g).unwrap()).unwrap();
                    assert!((back.lat - g.lat).abs() < 1e-12, "lat {lat_d} {lon_d} {h}");
                    assert!(
                        (back.h - g.h).abs() < 1e-6,
                        "h {lat_d} {lon_d} {h}: {}",
                        back.h
                    );
                    if lat_d.abs() != 90 {
                        let dl = (back.lon - g.lon).rem_euclid(core::f64::consts::TAU);
                        assert!(dl < 1e-12 || core::f64::consts::TAU - dl < 1e-12);
                    }
                }
            }
        }
    }

    #[test]
    fn hostile_input_is_refused_not_propagated() {
        assert!(geodetic_to_ecef(
            &W,
            Geodetic {
                lat: f64::NAN,
                lon: 0.0,
                h: 0.0
            }
        )
        .is_err());
        assert!(geodetic_to_ecef(
            &W,
            Geodetic {
                lat: 2.0,
                lon: 0.0,
                h: 0.0
            }
        )
        .is_err());
        assert!(geodetic_to_ecef(
            &W,
            Geodetic {
                lat: 0.0,
                lon: 0.0,
                h: f64::INFINITY
            }
        )
        .is_err());
        assert!(ecef_to_geodetic(
            &W,
            Ecef {
                x: 0.0,
                y: 0.0,
                z: 0.0
            }
        )
        .is_err());
        assert!(ecef_to_geodetic(
            &W,
            Ecef {
                x: f64::NAN,
                y: 1.0,
                z: 1.0
            }
        )
        .is_err());
    }
}
