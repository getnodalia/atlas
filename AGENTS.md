# Atlas: instructions for agents

Engineering rules for every Nodalia repository: [getnodalia/foundation](https://github.com/getnodalia/foundation)
([engineering](https://github.com/getnodalia/foundation/blob/main/standards/engineering.md),
[CI](https://github.com/getnodalia/foundation/blob/main/standards/ci.md),
[security](https://github.com/getnodalia/foundation/blob/main/standards/security.md),
[dependencies and licences](https://github.com/getnodalia/foundation/blob/main/standards/dependencies.md),
[release](https://github.com/getnodalia/foundation/blob/main/standards/release.md),
[NDL](https://github.com/getnodalia/foundation/blob/main/standards/ndl.md),
[open-source reuse](https://github.com/getnodalia/foundation/blob/main/standards/oss-reuse.md)).

## What this is

Atlas is Nodalia's geographic information app (Engineering suite). Rust only; the interface will be
egui with `nodalia-theme`. Licence `MIT OR Apache-2.0`. Scope, architecture and acceptance tests:
[status/new-apps/atlas.md](https://github.com/getnodalia/foundation/blob/main/status/new-apps/atlas.md).
`README.md` says what runs today and `ROADMAP.md` what does not exist; planned features are never
described as existing.

## Architecture

| Path | Responsibility |
|---|---|
| `crates/nodalia-geo-crs` | Ellipsoids, geodetic/ECEF, Transverse Mercator, UTM, Web Mercator. Pure, no I/O. Meant to be shared (Forja, Ábaco aerospace) once it has a second consumer |

Planned: `atlas-core`, `atlas-formats`, `atlas-render`, `atlas-cli`, `atlas-app`. Dependencies point
down; engines never use egui, eframe or winit.

## Build and test

```bash
cargo fmt --all -- --check && cargo clippy --workspace --all-targets -- -D warnings && cargo test --workspace
cargo run -q -p nodalia-geo-crs --example grid | python3 tools/oracle-proj.py   # PROJ as oracle, needs pyproj
```

## Rules

- **Never crash:** no `unwrap`, `expect`, `panic!`, `todo!`, `unimplemented!`, `unreachable!` outside
  tests; `unsafe` is forbidden. Every number from a file or a caller is hostile: return an error with
  the offending values, cap sizes, depth and iterations.
- **Numbers are checked, never trusted.** An operation outside its validated domain returns an error;
  it never returns a plausible wrong answer. State the accuracy of every transform.
- **Verified against references.** A numerical feature lands with tests against analytic values or an
  independent tool, with the tolerance stated. Say what was not tested.
- **Oracles, not dependencies.** PROJ, GDAL and GEOS are test oracles only (see oss-reuse). Reuse
  permissive Rust crates behind Atlas's own traits; no feature shells out to another program.
- **Clean room.** Public papers, standards and documentation only; never copy code under an
  incompatible licence. New source files carry `// SPDX-License-Identifier: MIT OR Apache-2.0`.
- **Real files** come from `getnodalia/nodalia-corpus`, never committed here.
- Every user-visible string will go through the shared i18n with its Spanish; assets get a row in
  `ATTRIBUTION.md` in the same change.
- Commits: conventional commits. `main` changes only through pull requests.
