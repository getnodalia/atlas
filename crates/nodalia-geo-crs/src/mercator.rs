// SPDX-License-Identifier: MIT OR Apache-2.0
use crate::error::{finite, CrsError};

/// Latitude limit of the square Web Mercator map, degrees: atan(sinh(π)).
pub const WEB_MERCATOR_MAX_LAT_DEG: f64 = 85.051_128_779_806_59;

/// Spherical ("Web") Mercator as used by EPSG:3857: WGS 84 coordinates projected on a sphere of
/// radius equal to the WGS 84 semi-major axis. It is not conformal on the ellipsoid and must not
/// be used for measurements.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct WebMercator;

const R: f64 = 6_378_137.0;

impl WebMercator {
    /// (lat, lon) in radians → (x, y) in metres.
    pub fn forward(self, lat: f64, lon: f64) -> Result<(f64, f64), CrsError> {
        let lat = finite("latitude", lat)?;
        let lon = finite("longitude", lon)?;
        let max = WEB_MERCATOR_MAX_LAT_DEG.to_radians();
        if lat.abs() > max + 1e-12 {
            return Err(CrsError::LatitudeOutOfRange { lat, max });
        }
        if lon.abs() > core::f64::consts::PI + 1e-12 {
            return Err(CrsError::OutsideProjectionDomain {
                dlon: lon,
                max: core::f64::consts::PI,
            });
        }
        Ok((
            R * lon,
            R * (core::f64::consts::FRAC_PI_4 + lat / 2.0).tan().ln(),
        ))
    }

    /// (x, y) in metres → (lat, lon) in radians.
    pub fn inverse(self, x: f64, y: f64) -> Result<(f64, f64), CrsError> {
        let x = finite("x", x)?;
        let y = finite("y", y)?;
        let lim = core::f64::consts::PI * R;
        if x.abs() > lim + 1e-6 || y.abs() > lim + 1e-6 {
            return Err(CrsError::ProjectedOutOfRange {
                easting: x,
                northing: y,
            });
        }
        let lat = 2.0 * (y / R).exp().atan() - core::f64::consts::FRAC_PI_2;
        Ok((lat, x / R))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn antimeridian_is_pi_times_radius() {
        let (x, _) = WebMercator.forward(0.0, core::f64::consts::PI).unwrap();
        assert!((x - 20_037_508.342_789_244).abs() < 1e-6, "{x}");
    }

    #[test]
    fn the_map_is_square_at_the_latitude_limit() {
        let (_, y) = WebMercator
            .forward(WEB_MERCATOR_MAX_LAT_DEG.to_radians(), 0.0)
            .unwrap();
        assert!((y - 20_037_508.342_789_244).abs() < 1e-4, "{y}");
    }

    #[test]
    fn round_trip() {
        for lat in [-85.0, -40.0, 0.0, 12.3456, 60.0, 85.0] {
            for lon in [-179.9, -3.7038, 0.0, 77.0, 179.9] {
                let (x, y) = WebMercator
                    .forward(f64::to_radians(lat), f64::to_radians(lon))
                    .unwrap();
                let (la, lo) = WebMercator.inverse(x, y).unwrap();
                assert!(
                    (la - f64::to_radians(lat)).abs() < 1e-12
                        && (lo - f64::to_radians(lon)).abs() < 1e-12
                );
            }
        }
    }

    #[test]
    fn out_of_domain_is_refused() {
        assert!(WebMercator.forward(f64::to_radians(89.0), 0.0).is_err());
        assert!(WebMercator.forward(f64::NAN, 0.0).is_err());
        assert!(WebMercator.inverse(3.0e7, 0.0).is_err());
    }
}
