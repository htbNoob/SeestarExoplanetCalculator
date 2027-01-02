#!/usr/bin/env python3
"""Fetch the star catalogues that the web app reads and store them as small JSON files.

Runs in a scheduled GitHub job (.github/workflows/catalogues.yml), because browsers may not query
these services from another site. Standard library only. You can also run it on your own computer:

    python scripts/update_catalogues.py

  planets.json   transiting planets, with current ephemerides and their errors (ExoClock database)
  binaries.json  eclipsing binaries (AAVSO VSX through VizieR, times from the Krakow ephemerides where listed)
  faint.json     fainter eclipsing pairs: the named variable stars (V818 Tau, RR Cae ...) down to magnitude 15.5, and
                 pairs with a white dwarf or hot subdwarf down to 17.5, also those that exchange gas
  special.json   a few eclipsing pairs with a white dwarf or hot subdwarf. Checked by hand, not touched here.
  observatories.json  places with a code of the Minor Planet Center: position, height and time zone
  toi.json       TESS planet candidates (NASA Exoplanet Archive). The archive does not answer GitHub's
                 computers, so this file is only written when you run the script yourself.
"""
import csv
import html
import http.client
import io
import json
import math
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

OUT = Path(__file__).resolve().parent.parent / "docs" / "data"
NASA = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
EXOCLOCK = "https://www.exoclock.space/database/planets_json"
VIZIER = ["https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", "https://vizier.idia.ac.za/viz-bin/asu-tsv", "https://vizier.cds.unistra.fr/viz-bin/asu-tsv"]  # the first that answers
MPC = "https://data.minorplanetcenter.net/api/obscodes"
MPC_PAGE = "https://www.minorplanetcenter.net/iau/lists/ObsCodes.html"
HEIGHTS = "https://api.open-meteo.com/v1/elevation"
KRAKOW = "https://www.as.up.krakow.pl/ephem/allstars-cat.txt"
UA = {"User-Agent": "SeestarExoplanetCalculator (github.com/htbNoob/SeestarExoplanetCalculator)"}
R_EARTH_IN_SUN = 0.009157683


def get(url, params=None, tries=3, timeout=300):
    data = urllib.parse.urlencode(params).encode() if params else None
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=data, headers=UA), timeout=timeout) as r:
                return r.read().decode("utf-8", "replace")
        except (urllib.error.URLError, http.client.HTTPException, OSError) as e:
            print(f"  attempt {i + 1} at {url[:90]} failed: {e}", file=sys.stderr)
            if getattr(e, "code", 0) in (401, 403, 404):
                break  # asking again would not help
            time.sleep(10 * (i + 1))
    raise RuntimeError(f"No answer from {url[:90]}")


def tap(url, adql):
    text = get(url, {"query": adql, "format": "csv"})
    rows = list(csv.DictReader(io.StringIO(text)))
    if not rows:
        raise RuntimeError("Empty answer: " + text[:400])
    return rows


def num(v, digits=None):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(x):
        return None
    return round(x, digits) if digits is not None else x


def before(name):
    try:
        return json.loads((OUT / name).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def write(name, cols, rows, source):
    if len(rows) < 100:
        raise RuntimeError(f"{name}: only {len(rows)} rows, the old file is kept")
    old = before(name)
    if len(rows) < 0.8 * len(old.get("rows", [])):
        raise RuntimeError(f"{name}: only {len(rows)} rows instead of about {len(old['rows'])}, the old file is kept")
    OUT.mkdir(parents=True, exist_ok=True)
    body = {"updated": datetime.now(timezone.utc).strftime("%Y-%m-%d"), "source": source, "cols": cols}
    text = json.dumps(body, ensure_ascii=False)[:-1] + ', "rows": [\n' + ",\n".join(json.dumps(r, ensure_ascii=False, separators=(",", ":")) for r in rows) + "\n]}\n"
    (OUT / name).write_text(text, encoding="utf-8")
    print(f"{name}: {len(rows)} rows, {len(text) / 1024:.0f} kB")


PCOLS = ["name", "host", "ra", "dec", "vmag", "period", "period_err", "t0", "t0_err", "dur_h", "depth_pct", "k", "b", "teff", "need", "id",
         "a", "inc", "met", "rs"]  # orbit in star radii, its tilt, metal content, radius of the star in suns where known


def degrees(text, hours=False):
    """'-08:40:16.8' to degrees"""
    p = text.replace(":", " ").split()
    v = sum(abs(float(x)) / 60 ** i for i, x in enumerate(p)) * (15 if hours else 1)
    return round(-v if text.strip().startswith("-") else v, 5)


def pretty(star):
    """ExoClock writes names without spaces: HD189733 to HD 189733, 55Cnc to 55 Cnc, AUMic to AU Mic"""
    s = re.sub(r"(\d)([A-C])$", r"\1 \2", star)
    if re.match(r"(K2|CoRoT|TrES|Qatar|KELT|WASP|HATS?|XO|TOI|NGTS|KOI|Kepler|KPS|WTS|DS)", s):
        return s
    m = re.match(r"^(\d+|V\d+|[A-Z]{1,2}|[a-z]+\d*)(And|Aql|Aqr|Aur|Boo|Cnc|Cen|Com|CrB|Cyg|Dra|Eri|Gem|Her|Hya|Leo|Lib|Lyr|Men|Mic|Oph|Ori|Peg|Pic|Psc|Tau|UMa|Vir|Vul)$", s)
    return f"{m[1]} {m[2]}" if m else re.sub(r"^(HD|HIP|GJ|LHS|LP|LTT|TIC|KIC|EPIC|BD|TYC|Wolf|HR|G|L|LSPM)(?=\d)", r"\1 ", s)


def planets():
    out = []
    for r in json.loads(get(EXOCLOCK)).values():
        k, a, inc, ecc, om = (num(r.get(x)) or 0 for x in ("rp_over_rs", "sma_over_rs", "inclination", "eccentricity", "periastron"))
        dep, per, dur = num(r.get("depth_r_mmag")), num(r.get("ephem_period")), num(r.get("duration_hours"))
        if not k or not dep or not per or not dur or r.get("ephem_mid_time_format") != "BJD_TDB":
            continue
        if num(r.get("v_mag")) is None or r["v_mag"] > 19.5:
            continue
        b = a * math.cos(math.radians(inc)) * (1 - ecc ** 2) / (1 + ecc * math.sin(math.radians(om)))
        letter = r["name"][len(r["star"]):] if r["name"].startswith(r["star"]) else ""
        name = pretty(r["star"]) + " " + letter if letter else r["name"]
        out.append([name, pretty(r["star"]), degrees(r["ra_j2000"], True), degrees(r["dec_j2000"]), num(r["v_mag"], 2), num(per, 9), num(r["ephem_period_e1"], 9),
                    num(r["ephem_mid_time"], 6), num(r["ephem_mid_time_e1"], 6), num(dur, 3), round(100 * (1 - 10 ** (-0.4 * dep / 1000)), 4), round(k, 5), round(b, 3),
                    num(r.get("teff"), 0), r.get("priority"), r["name"], round(a, 3) or None, round(inc, 2) or None, num(r.get("meta"), 2), None])
    out.sort(key=lambda r: r[0])
    write("planets.json", PCOLS, out, "ExoClock database")


def orbit(period, radius, logg):
    """orbit in star radii from Kepler's third law; surface gravity and radius of the star stand in for its mass"""
    if not (period and radius and logg):
        return None
    return round((10 ** logg / 100 * (period * 86400) ** 2 / (4 * math.pi ** 2 * radius * 6.957e8)) ** (1 / 3), 3)


def candidates():
    if os.environ.get("GITHUB_ACTIONS"):
        print("toi.json: skipped, the NASA archive does not answer GitHub's computers")
        return
    rows = tap(NASA, "select toi,tid,ra,dec,st_tmag,pl_orbper,pl_orbpererr1,pl_tranmid,pl_tranmiderr1,pl_trandurh,pl_trandep,pl_rade,st_rad,st_teff,st_logg,tfopwg_disp "
                     "from toi where tfopwg_disp in ('PC','APC') and pl_orbper is not null and pl_tranmid is not null and pl_trandurh is not null and pl_trandep>=500 and st_tmag<=14")
    out = []
    for r in rows:
        dep, rp, rs = num(r["pl_trandep"]), num(r["pl_rade"]), num(r["st_rad"])
        k = rp * R_EARTH_IN_SUN / rs if rp and rs else math.sqrt(dep / 1e6)
        if not num(r["pl_orbper"]) or not (0 < k < 1):
            continue
        out.append(["TOI-" + r["toi"], "TIC " + r["tid"], num(r["ra"], 5), num(r["dec"], 5), num(r["st_tmag"], 2), num(r["pl_orbper"], 9), num(r["pl_orbpererr1"], 9),
                    num(r["pl_tranmid"], 6), num(r["pl_tranmiderr1"], 6), num(r["pl_trandurh"], 3), round(dep / 1e4, 4), round(k, 5), None, num(r["st_teff"], 0), None, r["tid"], orbit(num(r["pl_orbper"]), rs, num(r["st_logg"])), None, None, num(rs, 3)])
    out.sort(key=lambda r: float(r[0][4:]))
    write("toi.json", PCOLS, out, "NASA Exoplanet Archive, TESS Objects of Interest")


VOUT = "Name,Type,RAJ2000,DEJ2000,max,n_max,f_min,min,n_min,Epoch,Period,Sp"


def vizier(**conditions):
    ask = "?" + urllib.parse.urlencode({"-source": "B/vsx/vsx", "-out": VOUT, "-out.max": "unlimited", **conditions}, safe="/*<>=,")
    for server in list(VIZIER):
        try:
            text = get(server + ask, tries=2)
            lines = [x for x in text.splitlines() if x and not x.startswith("#")]
            if len(lines) < 4:
                raise RuntimeError("Empty answer: " + text[-300:])
            break
        except RuntimeError as e:
            print(f"  {server.split('/')[2]}: {e}")
            VIZIER.append(VIZIER.pop(0))  # start with the next one from now on
    else:
        raise RuntimeError("none of the VizieR servers answered")
    head = [h.strip() for h in lines[0].split("\t")]
    return [dict(zip(head, x.split("\t"))) for x in lines[3:]]


def krakow():
    """Current times and periods of eclipsing binaries, J. M. Kreiner 2004, Acta Astronomica 54, 207"""
    lines, out = get(KRAKOW).splitlines(), {}
    head = re.compile(r"^(\S+)\s+([A-Z][A-Za-z]{2})\s.*\b(ALL|PRI)\s*$")
    for one, two in zip(lines, lines[1:]):
        m = head.match(one)
        q = two[24:].split()
        if m and len(q) >= 5:
            try:
                star = m.group(1)
                star = re.sub(r"^V(\d{3})$", r"V0\1", star)
                out[f"{star} {m.group(2)}"] = (float(q[1]), float(q[3]), float(q[4]))
            except ValueError:
                continue
    return out


def vsx_row(r):
    mx, mn, per, ep = num(r["max"]), num(r["min"]), num(r["Period"]), num(r["Epoch"])
    if None in (mx, mn, per) or per <= 0:
        return None
    if (r["f_min"] or "").strip() in ("(", "Y"):  # here VSX gives the amplitude, not the faint limit
        amp = mn
    elif (r["n_max"] or "").strip() == (r["n_min"] or "").strip():
        amp = mn - mx
    else:
        return None
    return [re.sub(r"\s+", " ", r["Name"].strip()), r["Type"].strip(), num(r["RAJ2000"], 5), num(r["DEJ2000"], 5), round(mx, 2), (r["n_max"] or "").strip(), round(amp, 2), round(per, 8), None if ep is None else round(ep, 5), re.sub(r"\s+", "", r.get("Sp") or "")]


NAMED = re.compile(r"^(V\d+|[A-Z]{1,2}|[a-z]{2,3}\.?\d*) [A-Z][A-Za-z]{2}$")  # RR Cae, V0818 Tau, bet Lyr


def tokens(kind):
    return [t for t in re.split(r"[|+:/]", kind.strip()) if t]


def compact(kind):
    """white dwarf or hot subdwarf in the pair: EA/WD, EA/HW, or a star that exchanges gas and has eclipses, such as AM+E"""
    t = tokens(kind)
    return any(x in ("WD", "HW") for x in t) and any(re.match(r"E(A|B|W)?$", x) for x in t) or "E" in t and any(
        re.match(r"(AM|DQ|IP|UG|NL|CV|VY|SW|IBWD|CBSS|N$|N[ABCRL]$)", x) for x in t)


def faint(bright):
    """every eclipsing pair with a variable star name down to 15.5 (without names there would be far too many), plus the compact pairs"""
    rows = {}
    for step in ("12.5..13.2", "13.2..13.9", "13.9..14.5", "14.5..15", "15..15.5"):  # in parts, so that no answer gets too long
        got = vizier(Type="E*", max=step, Period=">0", Epoch=">0")
        for r in got:
            if NAMED.match(re.sub(r"\s+", " ", r["Name"].strip())):
                rows[r["Name"].strip()] = r
        print(f"  mag {step}: {len(got)} pairs, {len(rows)} with a name so far", flush=True)
    keep = False
    for kind in ("*WD*", "*HW*", "*+E*"):
        try:
            got = vizier(Type=kind, max="<=17.5", Period=">0", Epoch=">0")
        except RuntimeError as e:  # some mirrors give up on this slow question: keep the pairs of the old list
            print(f"  type {kind}: {e}")
            keep = True
            continue
        print(f"  type {kind}: {len(got)}", flush=True)
        for r in got:
            rows.setdefault(r["Name"].strip(), r)
    out = []
    for r in rows.values():
        kind = r["Type"].strip()
        small = compact(kind)
        if not small and not any(re.match(r"E(A|B|W)?$", t) for t in re.split(r"[|+:]", kind.split("/")[0])):
            continue
        q = vsx_row(r)
        if not q or not q[8] or q[0] in bright or q[6] < 0.1 or q[6] >= 12 and not re.search(r"(^|[|+:/])(UG|N)", kind) or q[4] > (17.5 if small else 15.5):
            continue
        if q[8] and q[7] > 0:
            out.append(q)
    if keep:
        have = {q[0] for q in out}
        old = before("faint.json")
        for r in (dict(zip(old.get("cols", []), r)) for r in old.get("rows", [])):
            if r["name"] not in have and r["name"] not in bright:
                out.append([r[c] for c in ("name", "type", "ra", "dec", "mag", "band", "amp", "period", "epoch")] + [r.get("sp", "")])
    return out


def binaries():
    rows = vizier(Type="E*", max="<=12.5", Period=">0", Epoch=">0")
    try:
        lyr = vizier(Name="bet Lyr")  # the catalogue does not list this famous one under the types that begin with E
        print("  bet Lyr:", [x.strip() for x in lyr[0].values()])
        rows += [{**r, "Type": "EB"} for r in lyr if not r["Type"].strip().startswith("E")]
    except RuntimeError as e:
        print(f"  bet Lyr not found: {e}")
    print(f"  VSX gave {len(rows)} rows with an eclipsing type")
    try:
        times = krakow()
    except RuntimeError as e:
        print(f"  Krakow ephemerides not available: {e}")
        times = {}
    print(f"  Krakow lists {len(times)} stars")

    def better(q):
        """time and period from Krakow, and the length of the eclipse where it is given well enough"""
        t = times.get(q[0])
        if not t or abs(t[1] / q[7] - 1) > 2e-3:
            return q[:9] + [None, 0, q[9]]
        days, per, t0 = t
        return q[:7] + [round(per, 10), round(t0, 5), round(days / per, 4) if 0.2 <= days < 0.45 * per else None, 1, q[9]]

    out = []
    for r in rows:
        if not any(re.match(r"E(A|B|W)?(/|$)", t) for t in re.split(r"[|+:]", r["Type"].strip())):
            continue
        q = vsx_row(r)
        if q and q[8] and 0.1 <= q[6] < 8:
            out.append(better(q))
    out.sort(key=lambda r: r[0])
    cols = ["name", "type", "ra", "dec", "mag", "band", "amp", "period", "epoch", "share", "fresh", "sp"]
    print(f"  {sum(r[10] for r in out)} with times from Krakow, {sum(r[9] is not None for r in out)} with a known length")
    source = "AAVSO International Variable Star Index (VSX) through VizieR, times from the Krakow ephemerides (Kreiner 2004)"
    write("binaries.json", cols, out, source)
    more = sorted((better(q) for q in faint({r[0] for r in out})), key=lambda r: r[0])
    write("faint.json", cols, more, source)


def place(code, name, lon, cos, sin):
    """latitude and height from the parallax constants: distance from the axis and the equatorial plane in radii of the Earth"""
    x, z, R, f = float(cos) * 6378137, float(sin) * 6378137, 6378137, 1 / 298.257223563
    if not x and not z:
        return None  # the centre of the Earth, or a telescope in space
    e2, lat = f * (2 - f), math.atan2(z, x)
    for _ in range(8):
        n = R / math.sqrt(1 - e2 * math.sin(lat) ** 2)
        h = x * math.cos(lat) + z * math.sin(lat) - R * R / n
        lat = math.atan2(z + e2 * n * math.sin(lat), x)
    lon = (float(lon) + 180) % 360 - 180
    fine = min(len(str(v).strip().lstrip("+-").partition(".")[2]) for v in (cos, sin)) >= 6  # the sixth digit is 6 m
    return [code, re.sub(r"\s+", " ", html.unescape(name)).strip(), round(math.degrees(lat), 4), round(lon, 4), round(h) if fine and -100 < h < 6000 else None, None]


def observatories():
    """the codes of the Minor Planet Center, such as B01 for the Taunus Observatory"""
    try:
        q = urllib.request.Request(MPC, data=b"{}", headers={**UA, "Content-Type": "application/json"}, method="GET")
        with urllib.request.urlopen(q, timeout=120) as r:
            got = json.load(r)
        got = [(o.get("obscode") or c, o.get("name_utf8") or o.get("name") or "", o.get("longitude"), o.get("rhocosphi"), o.get("rhosinphi")) for c, o in (got.items() if isinstance(got, dict) else ((None, o) for o in got))]
    except (OSError, ValueError, AttributeError) as e:
        print(f"  the interface gave no list ({e}), reading the page instead")
        got = [(x[:3], x[30:], x[4:13], x[13:21], x[21:30]) for x in get(MPC_PAGE).splitlines() if re.match(r"[0-9A-Z]\w\d ", x)]
    out = []
    for code, name, *pos in got:
        try:
            p = place(code, name, *pos)
        except (TypeError, ValueError):
            continue  # no position: space telescopes and travelling observers
        if p:
            out.append(p)
    out.sort(key=lambda p: p[0])
    known = {r[0]: r for r in before("observatories.json").get("rows", [])}
    for p in out:
        k = known.get(p[0])
        if k and k[2:4] == p[2:4]:
            p[4:] = k[4] if p[4] is None else p[4], k[5]
    low = [p for p in out if p[4] is None]
    try:
        for i in range(0, len(low), 100):
            part = low[i:i + 100]
            h = json.loads(get(HEIGHTS + "?latitude=" + ",".join(str(p[2]) for p in part) + "&longitude=" + ",".join(str(p[3]) for p in part)))["elevation"]
            for p, v in zip(part, h):
                p[4] = None if v is None else round(v)
            time.sleep(1)
    except (RuntimeError, ValueError, KeyError) as e:
        print(f"  no heights from the terrain model: {e}")
    try:
        from timezonefinder import TimezoneFinder  # pip install timezonefinder; without it the page asks for the time zone
        tf = TimezoneFinder()
        for p in (p for p in out if p[5] is None):
            p[5] = tf.timezone_at(lng=p[3], lat=p[2])
    except ImportError:
        print("  timezonefinder is not installed, time zones are left out")
    print(f"  {sum(p[4] is None for p in out)} without a height, {sum(p[5] is None for p in out)} without a time zone")
    write("observatories.json", ["code", "name", "lat", "lon", "elev", "tz"], out, "Minor Planet Center, list of observatory codes")


if __name__ == "__main__":
    failed = []
    for job in (planets, candidates, binaries):
        try:
            job()
        except Exception as e:  # noqa: BLE001 - one missing service must not stop the others
            print(f"{job.__name__} failed: {e}", file=sys.stderr)
            # one week without an answer does no harm. Only a list older than a month is worth a mail.
            old = before(f"{job.__name__}.json").get("updated", "2000-01-01")
            if (datetime.now(timezone.utc).date() - datetime.fromisoformat(old).date()).days > 31:
                failed.append(job.__name__)
    try:
        observatories()
    except Exception as e:  # noqa: BLE001 - the old list is still good
        print(f"observatories failed, the old list stays: {e}", file=sys.stderr)
    sys.exit(1 if failed else 0)
