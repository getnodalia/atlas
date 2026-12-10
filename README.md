# Atlas

Geographic information for Nodalia: layers, coordinate systems, spatial analysis and maps, in Rust
with engines of its own. Part of the Engineering suite.

**State: planned, with the first engine crate experimental.** There is no application, no CLI and
no release yet. What exists is `nodalia-geo-crs`; everything else is in [ROADMAP.md](ROADMAP.md).
Nothing in this repository is described as working unless a test or a recorded comparison shows it.

## What runs today

`crates/nodalia-geo-crs`: ellipsoids (WGS 84, GRS 80, International 1924), geodetic ↔ ECEF,
Transverse Mercator and UTM by the sixth-order Krüger series, Web Mercator (EPSG:3857), and
geodesic distance and azimuths (Vincenty direct and inverse; near-antipodal pairs return an error). Inputs
are hostile: non-finite numbers, poles, out-of-domain longitudes and absurd projected coordinates
return an error that names the numbers.

Evidence (2026-12-10):

- Unit tests: defining values (central meridian, pole northing = k0 × quarter meridian, 1° of
  latitude at the equator), round trips below 1e-8 m inside a UTM zone and below 1 mm at the 40°
  domain edge, hostile-input refusals.
- Comparison with PROJ 9.8.1 through `tools/oracle-proj.py` on a fixed grid of 336 UTM points,
  336 Web Mercator points and 1008 ECEF points: worst difference 6.1 nm (UTM), 5.6 nm (Web
  Mercator), 0.9 nm (ECEF). Geodesics against PROJ's Karney implementation on 1 134 point pairs:
  worst 0.07 mm, 0 pairs refused; the Geoscience Australia Flinders Peak–Buninyong line agrees to
  1 mm. PROJ is a test oracle only; nothing links or ships it.
- **Not** tested: near-antipodal geodesics (refused, not solved), datum shifts (none implemented), the EPSG registry (none), accuracy beyond the
  grid, the Norway/Svalbard UTM exceptions (not applied; the function says so).

```bash
cargo test
cargo run -q -p nodalia-geo-crs --example grid | python3 tools/oracle-proj.py   # needs pyproj
```

## Licence

`MIT OR Apache-2.0`. Methods are from public sources (Karney 2011 and the WGS 84 definition); no
code from another project was read or copied. Engineering rules for every Nodalia repository:
[getnodalia/foundation](https://github.com/getnodalia/foundation).
