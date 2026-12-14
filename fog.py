"""Fog and low cloud over each TinySF neighborhood, from the latest GOES-18 (GOES-West) scan.

Reads NOAA's ABI-L2-MCMIPC file (all 16 bands, calibrated, 2 km) from the public noaa-goes18 bucket on AWS.
Only the few HDF5 chunks over the Bay Area are fetched with HTTP range requests, not the whole file.

Night: fog and low stratus look colder at 3.9 um than at 11 um (small water drops emit poorly at 3.9 um),
so BTD = T(B14, 11.2 um) - T(B7, 3.9 um) is large over fog and near zero over clear ground.
Day: low cloud is bright in red visible light (B2) and warm in the infrared (B14); high cloud is bright but cold.

Writes fog.json. Thresholds are in CONFIG; they need tuning against foggy mornings.
"""
import datetime as dt, json, math, sys, time, xml.etree.ElementTree as ET
import fsspec, h5py, numpy as np, requests

CONFIG = {
    # Night (solar zenith angle over 88 deg): fog probability ramps from 0 at
    # BTD_LOW K to 1 at BTD_HIGH K. Ellrod (1995) and the NWS fog product use ~2-3 K over water clouds.
    "night_zenith": 88.0, "btd_low": 1.0, "btd_high": 4.0,
    # Cloud tops colder than this aren't fog (a deep or high cloud also shows a BTD).
    "low_cloud_min_t11": 268.0,
    # Day (zenith < 80): bright = reflectance ramps from REFL_LOW (clear city/hills ~0.10-0.15) to REFL_HIGH.
    "day_zenith": 80.0, "refl_low": 0.20, "refl_high": 0.40,
    # ...and warm: T11 ramps from WARM_LOW to WARM_HIGH K, so cold high cloud doesn't count.
    "warm_low": 265.0, "warm_high": 275.0,
    # Average over the neighborhood's pixel and its neighbors (radius 1 = 3x3 pixels, about 6 km across at SF),
    # so one bright pixel next door doesn't fog a whole neighborhood.
    "radius": 1,
}

BUCKET = "https://noaa-goes18.s3.amazonaws.com"
PRODUCT = "ABI-L2-MCMIPC"
UA = {"User-Agent": "tinysf-fog/1.0 (personal weather app; github.com/vedants/tinysf-fog)"}


def latest_key(now):
    """The newest MCMIPC file, looking back up to two hours."""
    for back in range(3):
        t = now - dt.timedelta(hours=back)
        prefix = f"{PRODUCT}/{t:%Y}/{t.timetuple().tm_yday:03d}/{t:%H}/"
        r = requests.get(BUCKET, params={"list-type": "2", "prefix": prefix}, headers=UA, timeout=20)
        r.raise_for_status()
        ns = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
        keys = [k.text for k in ET.fromstring(r.content).findall(".//s3:Key", ns)]
        if keys:
            return sorted(keys)[-1]
    raise SystemExit("no recent GOES-18 file")


def scan_angles(lat, lon, p):
    """Latitude/longitude to GOES fixed-grid scan angles (x, y) in radians (GOES-R PUG, vol. 4, 7.1.2.8)."""
    req, rpol = p["semi_major_axis"], p["semi_minor_axis"]
    H = p["perspective_point_height"] + req
    lam0 = math.radians(p["longitude_of_projection_origin"])
    phi, lam = math.radians(lat), math.radians(lon)
    phic = math.atan(rpol**2 / req**2 * math.tan(phi))
    e2 = (req**2 - rpol**2) / req**2
    rc = rpol / math.sqrt(1 - e2 * math.cos(phic) ** 2)
    sx = H - rc * math.cos(phic) * math.cos(lam - lam0)
    sy = -rc * math.cos(phic) * math.sin(lam - lam0)
    sz = rc * math.sin(phic)
    return math.asin(-sy / math.sqrt(sx * sx + sy * sy + sz * sz)), math.atan(sz / sx)


def zenith(lat, lon, when):
    """Solar zenith angle in degrees (NOAA's simple formula, good to a fraction of a degree)."""
    d = when.timetuple().tm_yday + (when.hour + when.minute / 60) / 24
    g = 2 * math.pi / 365 * (d - 1)
    decl = 0.006918 - 0.399912 * math.cos(g) + 0.070257 * math.sin(g) - 0.006758 * math.cos(2 * g) + 0.000907 * math.sin(2 * g) - 0.002697 * math.cos(3 * g) + 0.00148 * math.sin(3 * g)
    eqt = 229.18 * (0.000075 + 0.001868 * math.cos(g) - 0.032077 * math.sin(g) - 0.014615 * math.cos(2 * g) - 0.040849 * math.sin(2 * g))
    tst = when.hour * 60 + when.minute + eqt + 4 * lon
    ha = math.radians(tst / 4 - 180)
    c = math.sin(math.radians(lat)) * math.sin(decl) + math.cos(math.radians(lat)) * math.cos(decl) * math.cos(ha)
    return math.degrees(math.acos(max(-1, min(1, c))))


def ramp(v, lo, hi):
    return max(0.0, min(1.0, (v - lo) / (hi - lo)))


def attr(var, k, default):
    v = var.attrs.get(k, default)
    return float(np.ravel(v)[0])


def unpack(var, sl):
    raw = var[sl]; a = raw.astype("float64")
    if "_FillValue" in var.attrs:
        a[raw == attr(var, "_FillValue", 0)] = np.nan
    return a * attr(var, "scale_factor", 1) + attr(var, "add_offset", 0)


def main(out="fog.json"):
    places = json.load(open("places.json"))
    key = latest_key(dt.datetime.now(dt.timezone.utc))
    with fsspec.open(f"{BUCKET}/{key}", "rb", block_size=2**20, headers=UA) as f, h5py.File(f, "r") as h:
        p = {k: float(np.ravel(v)[0]) for k, v in h["goes_imager_projection"].attrs.items() if k in
             ("semi_major_axis", "semi_minor_axis", "perspective_point_height", "longitude_of_projection_origin")}
        xs, ys = unpack(h["x"], slice(None)), unpack(h["y"], slice(None))
        idx = {}
        for pl in places:
            sx, sy = scan_angles(pl["lat"], pl["lon"], p)
            idx[pl["id"]] = (int(np.abs(ys - sy).argmin()), int(np.abs(xs - sx).argmin()))
        r = CONFIG["radius"]
        rows = [i for i, _ in idx.values()]; cols = [j for _, j in idx.values()]
        win = (slice(min(rows) - r, max(rows) + r + 1), slice(min(cols) - r, max(cols) + r + 1))
        b2, b7, b14 = (unpack(h[f"CMI_C{b:02d}"], win) for b in (2, 7, 14))
        start = h.attrs["time_coverage_start"]
        start = start.decode() if isinstance(start, bytes) else str(start)
    when = dt.datetime.fromisoformat(start.replace("Z", "+00:00").split(".")[0] + "+00:00" if "." in start else start.replace("Z", "+00:00"))
    hoods = {}
    for pl in places:
        i, j = idx[pl["id"]]; i -= win[0].start; j -= win[1].start
        box = (slice(i - r, i + r + 1), slice(j - r, j + r + 1))
        t11, t39, refl = np.nanmean(b14[box]), np.nanmean(b7[box]), np.nanmean(b2[box])
        z = zenith(pl["lat"], pl["lon"], when)
        if math.isnan(t11):
            continue
        if z >= CONFIG["night_zenith"]:
            btd = t11 - t39
            fog = ramp(btd, CONFIG["btd_low"], CONFIG["btd_high"]) * (t11 >= CONFIG["low_cloud_min_t11"])
            hoods[pl["id"]] = {"fog": round(fog, 2), "how": "night", "btd": round(float(btd), 1), "t11": round(float(t11), 1)}
        elif z <= CONFIG["day_zenith"]:
            refl = refl / max(0.1, math.cos(math.radians(z)))  # the file's reflectance isn't corrected for a low sun
            fog = ramp(refl, CONFIG["refl_low"], CONFIG["refl_high"]) * ramp(t11, CONFIG["warm_low"], CONFIG["warm_high"])
            hoods[pl["id"]] = {"fog": round(fog, 2), "how": "day", "refl": round(float(refl), 3), "t11": round(float(t11), 1)}
        else:  # dawn and dusk: neither test holds up, so say nothing
            hoods[pl["id"]] = {"fog": None, "how": "twilight", "t11": round(float(t11), 1)}
    doc = {"scan": when.strftime("%Y-%m-%dT%H:%M:%SZ"), "satellite": "GOES-18", "product": PRODUCT, "file": key.rsplit("/", 1)[-1], "hoods": hoods}
    old = None
    try:
        old = json.load(open(out))
    except Exception:
        pass
    if old and old.get("scan") == doc["scan"]:
        print("no new scan"); return False
    json.dump(doc, open(out, "w"), separators=(",", ":"), sort_keys=True)
    print(doc["scan"], key, f"{sum(1 for v in hoods.values() if (v['fog'] or 0) >= 0.5)} foggy of {len(hoods)}")
    return True


if __name__ == "__main__":
    import os
    t = time.time(); changed = main(*sys.argv[1:]); print(f"{time.time() - t:.1f}s")
    if os.environ.get("GITHUB_OUTPUT"):
        with open(os.environ["GITHUB_OUTPUT"], "a") as o: o.write(f"changed={'yes' if changed else 'no'}\n")
