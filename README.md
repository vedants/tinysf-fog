# tinysf-fog

Fog and low cloud over San Francisco Bay Area neighborhoods, from the latest GOES-18 (GOES-West) satellite scan,
for the TinySF weather app.

Every 15 minutes a GitHub Action runs `fog.py`, which reads NOAA's calibrated ABI-L2-MCMIPC file from the public
[noaa-goes18](https://registry.opendata.aws/noaa-goes/) bucket. It fetches only the few HDF5 chunks over the Bay
Area with HTTP range requests (about 3 seconds), and publishes the result to the `data` branch:

https://raw.githubusercontent.com/vedants/tinysf-fog/data/fog.json

```json
{"scan":"2026-12-14T03:11:18Z","satellite":"GOES-18","product":"ABI-L2-MCMIPC","file":"OR_ABI-…nc",
 "hoods":{"outer-sunset":{"fog":0.0,"how":"night","btd":-0.2,"t11":280.9}, …}}
```

- `fog`: 0 to 1, how sure it is that low cloud or fog covers the neighborhood. `null` at dawn and dusk.
- `how`: `night` (the 11.2 µm minus 3.9 µm brightness-temperature difference, `btd`, in K) or `day` (red visible
  reflectance `refl` and 11.2 µm temperature `t11`, in K: low cloud is bright and warm).
- The `data` branch holds a single commit that is replaced each time, so the history doesn't grow.

## Thresholds need tuning

The numbers in `CONFIG` at the top of `fog.py` are starting points from the literature (Ellrod 1995; the NWS
Fog/Low Stratus product uses a 2–3 K difference at night). They haven't been checked against a foggy morning yet.
Compare `fog.json` with what the coast looks like on a few foggy days and nights, and adjust.

## Run it locally

```
python3.12 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python fog.py
```

Data: NOAA GOES-R series, via the NOAA Open Data Dissemination program. No keys, no accounts.
Note: GitHub pauses scheduled workflows in public repos after 60 days without activity; re-enable it from the Actions tab.
