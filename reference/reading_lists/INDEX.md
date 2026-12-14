# Reading Queue

A living queue of non-SIGGRAPH geometry, physics, and topology papers selected to build directly on `libgaudi`'s existing machinery (1 paper/week, refreshed in monthly 4-paper packs).

- **last_refreshed:** `2026-12-14`
- **refresh_interval_days:** `30`
- **min_queued:** `2`
- **packs:**
  - [2026-12.md](2026-12.md) — Knotted solid-angle fields, unified Kirchhoff–Wunderlich ribbons, extrinsic nematic shells, and hyperbolic periodic entanglements

## Queue

| Status | Pack | Week | Paper | Domain | Primary `libgaudi` hook |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `queued` | [2026-12](2026-12.md#week-1--binysh--alexander-2018) | W1 | Binysh & Alexander (2018) — *Maxwell's theory of solid angle and the construction of knotted fields* | Mathematical Physics / Optics | `albers/knot_lightfield_mc.hpp`, `conformal_seifert_energy.hpp` |
| `queued` | [2026-12](2026-12.md#week-2--dias--audoly-2014) | W2 | Dias & Audoly (2014) — *"Wunderlich, meet Kirchhoff": A general and unified description of elastic ribbons and thin rods* | Soft Matter / Elasticity | `asawa::rod`, `hepworth/block/quaternionic_chiral.hpp` |
| `queued` | [2026-12](2026-12.md#week-3--napoli--vergori-2012) | W3 | Napoli & Vergori (2012) — *Extrinsic curvature effects on nematic shells* | Liquid Crystals / Soft Matter | `kusama/direction_field.hpp`, `hepworth/block/quaternionic_frank.hpp` |
| `queued` | [2026-12](2026-12.md#week-4--evans-robins--hyde-2013) | W4 | Evans, Robins & Hyde (2013) — *Periodic entanglement I: networks from hyperbolic reticulations* | Reticular Chemistry / Hyperbolic Geometry | `windychien/braid.hpp`, `asawa::shell`, `braid_planar_demo.hpp` |

## Status key

- `queued` — unread, waiting in the queue
- `reading` — currently reading / asking math questions / prototyping
- `done` — finished (optionally promoted to [`../MANIFEST.md`](../MANIFEST.md) with local PDF)
- `skipped` — passed over (kept in table so future refreshes do not re-suggest it)
