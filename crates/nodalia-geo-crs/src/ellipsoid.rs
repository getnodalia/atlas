// SPDX-License-Identifier: MIT OR Apache-2.0
use crate::error::CrsError;

/// A reference ellipsoid of revolution.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ellipsoid {
    /// Semi-major axis, metres.
    pub a: f64,
    /// Inverse flattening 1/f (0 would be a sphere and is not accepted here; use `sphere`).
    pub inv_f: f64,
}

impl Ellipsoid {
    /// WGS 84 (NIMA TR8350.2 / EPSG:7030).
    pub const WGS84: Ellipsoid = Ellipsoid {
        a: 6_378_137.0,
        inv_f: 298.257_223_563,
    };
    /// GRS 80 (EPSG:7019), the ellipsoid of ETRS89.
    pub const GRS80: Ellipsoid = Ellipsoid {
        a: 6_378_137.0,
        inv_f: 298.257_222_101,
    };
    /// International 1924 / Hayford 1909 (EPSG:7022), the ellipsoid of ED50.
    pub const INTERNATIONAL_1924: Ellipsoid = Ellipsoid {
        a: 6_378_388.0,
        inv_f: 297.0,
    };

    /// Builds an ellipsoid after checking its parameters.
    pub fn new(a: f64, inv_f: f64) -> Result<Self, CrsError> {
        if a.is_finite() && inv_f.is_finite() && a > 1.0 && inv_f > 1.0 {
            Ok(Ellipsoid { a, inv_f })
        } else {
            Err(CrsError::BadEllipsoid { a, inv_f })
        }
    }

    /// Flattening f.
    pub fn f(&self) -> f64 {
        1.0 / self.inv_f
    }

    /// Semi-minor axis b = a (1 − f).
    pub fn b(&self) -> f64 {
        self.a * (1.0 - self.f())
    }

    /// First eccentricity squared e² = f (2 − f).
    pub fn e2(&self) -> f64 {
        let f = self.f();
        f * (2.0 - f)
    }

    /// Third flattening n = f / (2 − f).
    pub fn n(&self) -> f64 {
        let f = self.f();
        f / (2.0 - f)
    }
}
