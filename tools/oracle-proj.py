#!/usr/bin/env python3
# SPDX-License-Identifier: MIT OR Apache-2.0
"""Compare nodalia-geo-crs with PROJ (pyproj) on a fixed grid. PROJ is a test oracle only:
nothing here is shipped. Usage:
  python3 -m venv /tmp/v && /tmp/v/bin/pip install pyproj
  cargo run -q -p nodalia-geo-crs --example grid | /tmp/v/bin/python tools/oracle-proj.py
Exits non-zero if any difference exceeds the tolerances below. Geodesics are compared with
pyproj's Geod (Karney's algorithm), which is independent of the Vincenty code under test."""
import sys
from pyproj import Geod, Transformer

TOL = {"utm": 1e-6, "web": 1e-6, "ecef": 1e-6, "geod": 1e-3}  # metres
worst = {k: 0.0 for k in TOL}
count = {k: 0 for k in TOL}
skipped = 0
geod = Geod(ellps="WGS84")
t_web = Transformer.from_crs(4326, 3857, always_xy=True)
t_ecef = Transformer.from_crs("EPSG:4979", "EPSG:4978", always_xy=True)
for line in sys.stdin:
    k, lat, lon, h, a, b, c = line.strip().split(",")
    if k == "skipped":
        skipped = int(lat)
        continue
    lat, lon, h, a, b, c = float(lat), float(lon), float(h), float(a), float(b), float(c)
    if k == "utm":
        epsg = (32600 if lat >= 0 else 32700) + int(a)
        e, n = Transformer.from_crs(4326, epsg, always_xy=True).transform(lon, lat)
        d = max(abs(e - b), abs(n - c))
    elif k == "web":
        x, y = t_web.transform(lon, lat)
        d = max(abs(x - a), abs(y - b))
    elif k == "ecef":
        x, y, z = t_ecef.transform(lon, lat, h)
        d = max(abs(x - a), abs(y - b), abs(z - c))
    else:  # geod: lat1 lon1 lat2(=h) lon2(=a) distance(=b) azimuth1(=c)
        az, _, dist = geod.inv(lon, lat, a, h)
        d = abs(dist - b)
        # The azimuth is compared in arc-seconds-of-position terms: 1e-6 degrees is 0.1 m at 10 000 km.
        daz = abs(((az % 360) - c + 180) % 360 - 180)
        if daz > 1e-6 and dist > 1.0:
            print(f"azimuth differs by {daz:.3e} deg at {lat},{lon} -> {h},{a}")
            d = max(d, 1.0)
    worst[k] = max(worst[k], d)
    count[k] += 1
bad = False
for k in TOL:
    ok = worst[k] <= TOL[k]
    bad |= not ok
    print(f"{k:5s} n={count[k]:4d} worst={worst[k]:.3e} m  tolerance={TOL[k]:.0e}  {'OK' if ok else 'FAIL'}")
print(f"geodesic pairs Vincenty refused (near-antipodal, not compared): {skipped}")
sys.exit(1 if bad else 0)
