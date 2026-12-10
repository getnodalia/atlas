// SPDX-License-Identifier: MIT OR Apache-2.0
use core::fmt;

/// Why a coordinate operation was refused. Every variant carries the numbers that caused it.
#[derive(Debug, Clone, PartialEq)]
pub enum CrsError {
    /// An input was NaN or infinite.
    NotFinite { name: &'static str },
    /// Latitude outside the range the operation accepts (radians).
    LatitudeOutOfRange { lat: f64, max: f64 },
    /// Longitude difference from the central meridian is outside the validated domain (radians).
    OutsideProjectionDomain { dlon: f64, max: f64 },
    /// A projected coordinate is too far from the origin for the inverse series to be valid.
    ProjectedOutOfRange { easting: f64, northing: f64 },
    /// Invalid ellipsoid parameters.
    BadEllipsoid { a: f64, inv_f: f64 },
    /// UTM zone not in 1..=60.
    BadZone { zone: u8 },
    /// The iteration did not converge within its cap.
    NoConvergence { iterations: u32 },
}

impl fmt::Display for CrsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite { name } => write!(f, "{name} is not a finite number"),
            Self::LatitudeOutOfRange { lat, max } => {
                write!(f, "latitude {:.6}° is outside ±{:.6}°", lat.to_degrees(), max.to_degrees())
            }
            Self::OutsideProjectionDomain { dlon, max } => write!(
                f,
                "longitude is {:.3}° from the central meridian; the projection is validated to ±{:.0}°",
                dlon.to_degrees(),
                max.to_degrees()
            ),
            Self::ProjectedOutOfRange { easting, northing } => {
                write!(f, "projected point ({easting}, {northing}) is outside the projection's valid range")
            }
            Self::BadEllipsoid { a, inv_f } => {
                write!(f, "invalid ellipsoid: semi-major axis {a}, inverse flattening {inv_f}")
            }
            Self::BadZone { zone } => write!(f, "UTM zone {zone} is not in 1..=60"),
            Self::NoConvergence { iterations } => write!(f, "no convergence after {iterations} iterations"),
        }
    }
}

impl std::error::Error for CrsError {}

pub(crate) fn finite(name: &'static str, v: f64) -> Result<f64, CrsError> {
    if v.is_finite() {
        Ok(v)
    } else {
        Err(CrsError::NotFinite { name })
    }
}
