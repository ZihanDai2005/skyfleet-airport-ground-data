# SkyFleet airport ground data

Airport layout data used by the airport ground map in the SkyFleet game, together with the original source data and the scripts that convert it.

The airport layouts are derived from the [X-Plane Scenery Gateway](https://gateway.x-plane.com). Gateway scenery is released under the GNU General Public License, version 2 or later, so the derived layouts in this repository are distributed under the same license (see `LICENSE`). The game downloads these files from its server at run time; they are not bundled in the app.

## Airports

| Airport | Engine key | Gateway scenery | Gateway author | Other sources |
|---|---|---|---|---|
| Daniel K. Inouye Intl (PHNL) | `PHNL` | [107485](https://gateway.x-plane.com/scenery/page/PHNL) | Litjan | FAA airport diagram and FAA ADDS Airport Mapping data (public domain) for pavement |
| Taipei Taoyuan Intl (RCTP) | `RCTP-CHART` | [108973](https://gateway.x-plane.com/scenery/page/RCTP) | ch4dwick | Taxiway centrelines, stand lead-in lines and stand positions traced from the Taiwan CAA eAIP aerodrome chart (RCTP AD 2) |
| Wuhan Tianhe Intl (ZHHH) | `ZHHH` | [107772](https://gateway.x-plane.com/scenery/page/ZHHH) | Half_nothing | Pavement from the scenery pack's DSF; the apron areas missing from the Gateway data (east part of apron 1, west part of cargo apron 5, maintenance apron 6) — pavement, taxi lines and stands — traced from the CAAC AIP aircraft parking chart (ZHHH AD 2 2P-1); areas the chart hatches as under construction are left out |

Thanks to the authors and moderators of the X-Plane Scenery Gateway.

## Contents

- `source/xplane_gateway/<ICAO>/` — the original Gateway `apt.dat` for each airport (ZHHH also includes the full scenery pack zip, whose DSF supplies pavement), plus the Gateway scenery id and author.
- `tools/` — conversion scripts.
- `configs/charts/` — per-airport configuration for the chart-based pipelines (RCTP eAIP chart, PHNL FAA diagram, ZHHH parking chart).
- `configs/patches/` — `build_layout.py` patches (ZHHH: the chart fill produced by `tools/chart_fill.py`).
- `data/` — the files as served to the game:
  - `layout_<key>.json` — runways, taxiways, pavement, stands (with their size and use attributes) and the taxi network, in metres around the airport reference point;
  - `features_<key>.json` — runway and taxiway markings, lights and signs drawn on the map (from `apt.dat`, `tools/build_features.py`);
  - `rules_<key>.json` — runway hold positions used by the ground simulation (from `apt.dat`, `tools/build_features.py`);
  - `prep_<key>.json` — a precomputed cache of the routing preparation; the map engine recomputes it from the layout when it is missing or out of date;
  - `buildings_RCTP.json` — building outlines and roof colours from OpenStreetMap (© OpenStreetMap contributors, ODbL), built by `tools/build_buildings.py`.

The city base map (`osmctx_*`) shown around each airport comes from OpenStreetMap (© OpenStreetMap contributors, [ODbL](https://www.openstreetmap.org/copyright)) and is built by `tools/build_osm_context.py`; it is not part of this repository.

## Rebuilding

Python 3 with numpy; Node.js for the `.mjs` steps.

- Gateway airports: `tools/add_airport.sh <ICAO>` unpacks the scenery pack and runs `tools/build_layout.py <apt.dat> <patch or -> <out.json>`. ZHHH pavement comes from `tools/build_pavement_dsf.py` on the unpacked DSF text; `tools/chart_fill.py` with `configs/charts/ZHHH_fill.json` adds the missing aprons from the vectors of the AIP parking chart (the chart PDF itself is not included; it is published in the CAAC AIP), writing `configs/patches/ZHHH.chart_fill.json`.
- RCTP (eAIP chart): `tools/pdf_vectors.py` extracts the vector paths from the chart PDF, `tools/chart_georef.py` georeferences them against the runway thresholds and the published taxiway centreline points, `tools/chart_net.py` builds the taxi network and stand lines, `tools/chart_pavement.py` and `tools/chart_layout.py` produce `layout_RCTP-CHART.json`. The chart PDF itself is not included; it is published in the Taiwan CAA eAIP.
- PHNL (FAA diagram): `tools/faa_pavement.py` extracts the pavement fill from the FAA airport diagram PDF and `tools/faa_pave_fix.py` applies `configs/charts/PHNL.json`.
- `tools/check_pavement.py` checks that taxi routes stay on pavement.

Paths in the scripts and configs are relative to the original working tree (`tools/`, `charts/`, `input/`, `web/data/`); adjust them to this repository's layout when running.

## License

GNU General Public License, version 2 or (at your option) any later version. See `LICENSE`.
