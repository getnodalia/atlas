# Atlas roadmap

States use Foundation's scale: planned, experimental, functional, verified, validated,
production-mature ([ecosystem-map](https://github.com/getnodalia/foundation/blob/main/status/ecosystem-map.md)).
The dossier with scope, architecture and acceptance tests is
[status/new-apps/atlas.md](https://github.com/getnodalia/foundation/blob/main/status/new-apps/atlas.md).

| Area | State | Next |
|---|---|---|
| Ellipsoids, geodetic ↔ ECEF, Transverse Mercator/UTM, Web Mercator (`nodalia-geo-crs`) | experimental (own tests and a PROJ comparison on a synthetic grid) | EPSG registry, datum shifts with stated accuracy, Lambert conformal conic, national grids |
| Layers, features, spatial index, operations | planned | `atlas-core` |
| GeoJSON, GeoPackage, Shapefile, GeoTIFF, GPX | planned | `atlas-formats`; first against real files from `nodalia-corpus` |
| Map rendering | planned | `atlas-render` |
| CLI `atlas` and the egui app | planned | after `atlas-core` and `atlas-formats` |
| Geodesic distance and azimuths (Vincenty, in `nodalia-geo-crs`) | experimental | Karney series for near-antipodal pairs, geodesic area for the acceptance tests |

Intensity is low on purpose: the directive allots about 5 % of effort to new apps. No release until
the first milestone in the dossier passes its acceptance list.
