// SPDX-License-Identifier: MIT OR Apache-2.0
//! Coordinate reference systems for Nodalia (state: experimental).
//!
//! Ellipsoids, geodetic ↔ Earth-centred coordinates, Transverse Mercator (UTM and any custom
//! central meridian) and spherical Web Mercator. Everything here is pure, allocation-free and
//! returns an error with the offending numbers instead of a plausible wrong answer.
//!
//! Methods come from public sources: Karney, "Transverse Mercator with an accuracy of a few
//! nanometers" (J. Geodesy 85, 2011) for the Krüger series, and the WGS 84 / GRS 80 / International
//! 1924 definitions. No datum shifts or EPSG registry yet: see the repository `ROADMAP.md`.
//!
//! Angles are in **radians** at the API unless a function says degrees; lengths in metres.

#![deny(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::unimplemented,
    clippy::todo,
    clippy::unreachable
)]

mod ecef;
mod ellipsoid;
mod error;
pub mod geodesic;
mod mercator;
mod tm;

pub use ecef::{ecef_to_geodetic, geodetic_to_ecef, Ecef, Geodetic};
pub use ellipsoid::Ellipsoid;
pub use error::CrsError;
pub use mercator::{WebMercator, WEB_MERCATOR_MAX_LAT_DEG};
pub use tm::{utm_zone_for, TransverseMercator, Utm};
