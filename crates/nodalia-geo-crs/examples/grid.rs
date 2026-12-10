// SPDX-License-Identifier: MIT OR Apache-2.0
//! Prints a fixed grid of conversions as CSV for `tools/oracle-proj.py` to compare with PROJ.
//! Columns: kind,lat_deg,lon_deg,h,a,b,c   (utm: zone,easting,northing; web: x,y; ecef: x,y,z).

use nodalia_geo_crs::{geodetic_to_ecef, Ellipsoid, Geodetic, Utm, WebMercator};

fn main() {
    let w = Ellipsoid::WGS84;
    for lat in (-80..=84).step_by(8) {
        for lon in (-177..=177).step_by(23) {
            let (la, lo) = (f64::from(lat).to_radians(), f64::from(lon).to_radians());
            if let Ok(u) = Utm::from_geodetic(&w, la, lo, None) {
                println!(
                    "utm,{lat},{lon},0,{},{:.9},{:.9}",
                    u.zone, u.easting, u.northing
                );
            }
            if let Ok((x, y)) = WebMercator.forward(la, lo) {
                println!("web,{lat},{lon},0,{x:.9},{y:.9},0");
            }
            for h in [0.0, 1500.0, 20_000_000.0] {
                if let Ok(p) = geodetic_to_ecef(
                    &w,
                    Geodetic {
                        lat: la,
                        lon: lo,
                        h,
                    },
                ) {
                    println!("ecef,{lat},{lon},{h},{:.9},{:.9},{:.9}", p.x, p.y, p.z);
                }
            }
        }
    }
}
