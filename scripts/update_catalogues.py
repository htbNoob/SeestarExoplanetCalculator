#!/usr/bin/env python3
"""Fetch the star catalogues that the web app reads and store them as small JSON files.

Runs in a scheduled GitHub job (.github/workflows/catalogues.yml), because browsers may not query
these services from another site and the AAVSO query would take minutes. Standard library only.

  planets.json   confirmed transiting planets  (NASA Exoplanet Archive, table pscomppars)
  toi.json       TESS planet candidates        (NASA Exoplanet Archive, table toi)
  binaries.json  eclipsing binaries            (AAVSO VSX, through the copy at VizieR, B/vsx)
"""
import csv
import io
import json
import math
import re
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

OUT = Path(__file__).resolve().parent.parent / "docs" / "data"
NASA = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
VIZIER = ["https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync", "https://tapvizier.u-strasbg.fr/TAPVizieR/tap/sync"]
UA = {"User-Agent": "SeestarExoplanetCalculator (github.com/htbNoob/SeestarExoplanetCalculator)"}
R_EARTH_IN_SUN = 0.009157683


def get(url, params, tries=3, timeout=300):
    data = urllib.parse.urlencode(params).encode()
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=data, headers=UA), timeout=timeout) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:  # noqa: BLE001 - any network trouble is retried, then reported
            print(f"  attempt {i + 1} at {url} failed: {e}", file=sys.stderr)
            if hasattr(e, "read"):
                print("  " + e.read()[:600].decode("utf-8", "replace"), file=sys.stderr)
            time.sleep(10 * (i + 1))
    raise RuntimeError(f"No answer from {url}")


def tap(url, adql, **extra):
    text = get(url, {"query": adql, "format": "csv", "lang": "ADQL", "request": "doQuery", **extra})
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


def write(name, cols, rows, source):
    if len(rows) < 100:
        raise RuntimeError(f"{name}: only {len(rows)} rows, the old file is kept")
    OUT.mkdir(parents=True, exist_ok=True)
    body = {"updated": datetime.now(timezone.utc).strftime("%Y-%m-%d"), "source": source, "cols": cols}
    text = json.dumps(body, ensure_ascii=False)[:-1] + ', "rows": [\n' + ",\n".join(json.dumps(r, ensure_ascii=False, separators=(",", ":")) for r in rows) + "\n]}\n"
    (OUT / name).write_text(text, encoding="utf-8")
    print(f"{name}: {len(rows)} rows, {len(text) / 1024:.0f} kB")


PCOLS = ["name", "host", "ra", "dec", "vmag", "period", "period_err", "t0", "t0_err", "dur_h", "depth_pct", "k", "b", "teff"]


def planets():
    rows = tap(NASA, "select pl_name,hostname,ra,dec,sy_vmag,pl_orbper,pl_orbpererr1,pl_tranmid,pl_tranmiderr1,pl_trandur,pl_trandep,pl_ratror,pl_imppar,st_teff "
                     "from pscomppars where tran_flag=1 and pl_orbper is not null and pl_tranmid is not null and pl_trandur is not null and sy_vmag<=16")
    out = []
    for r in rows:
        k, dep = num(r["pl_ratror"], 5), num(r["pl_trandep"], 4)
        if k is None and dep:
            k = round(math.sqrt(dep / 100), 5)
        if dep is None and k:
            dep = round(100 * k * k, 4)
        if not k or not dep or dep < 0.05 or not num(r["pl_trandur"]):
            continue
        out.append([r["pl_name"], r["hostname"], num(r["ra"], 5), num(r["dec"], 5), num(r["sy_vmag"], 2), num(r["pl_orbper"], 9), num(r["pl_orbpererr1"], 9),
                    num(r["pl_tranmid"], 6), num(r["pl_tranmiderr1"], 6), num(r["pl_trandur"], 3), dep, k, num(r["pl_imppar"], 3), num(r["st_teff"], 0)])
    out.sort(key=lambda r: r[0])
    write("planets.json", PCOLS, out, "NASA Exoplanet Archive, pscomppars")


def candidates():
    rows = tap(NASA, "select toi,tid,ra,dec,st_tmag,pl_orbper,pl_orbpererr1,pl_tranmid,pl_tranmiderr1,pl_trandurh,pl_trandep,pl_rade,st_rad,st_teff,tfopwg_disp "
                     "from toi where tfopwg_disp in ('PC','APC') and pl_orbper is not null and pl_tranmid is not null and pl_trandurh is not null and pl_trandep>=500 and st_tmag<=14")
    out = []
    for r in rows:
        dep, rp, rs = num(r["pl_trandep"]), num(r["pl_rade"]), num(r["st_rad"])
        k = rp * R_EARTH_IN_SUN / rs if rp and rs else math.sqrt(dep / 1e6)
        if not num(r["pl_orbper"]) or not (0 < k < 1):
            continue
        out.append(["TOI-" + r["toi"], "TIC " + r["tid"], num(r["ra"], 5), num(r["dec"], 5), num(r["st_tmag"], 2), num(r["pl_orbper"], 9), num(r["pl_orbpererr1"], 9),
                    num(r["pl_tranmid"], 6), num(r["pl_tranmiderr1"], 6), num(r["pl_trandurh"], 3), round(dep / 1e4, 4), round(k, 5), None, num(r["st_teff"], 0)])
    out.sort(key=lambda r: float(r[0][4:]))
    write("toi.json", PCOLS, out, "NASA Exoplanet Archive, TESS Objects of Interest")


# Systems with a white dwarf, neutron star or black hole. Their positions and periods come from the catalogue as well.
SPECIAL = ["V0471 Tau", "HW Vir", "V0470 Cam", "NN Ser", "NY Vir", "UX UMa", "DQ Her", "IP Peg", "HZ Her", "V1341 Cyg", "V1357 Cyg", "KV UMa", "V1033 Sco", "IK Peg", "RW Tri", "EX Hya", "U Gem"]
VCOLS = '"Name","Type","RAJ2000","DEJ2000","max","n_max","f_min","min","n_min","Epoch","Period"'


def vizier(adql):
    err = None
    for url in VIZIER:
        try:
            return tap(url, adql, maxrec=400000)
        except RuntimeError as e:
            err = e
    raise err


def vsx_row(r):
    mx, mn, per, ep = num(r["max"]), num(r["min"]), num(r["Period"]), num(r["Epoch"])
    if None in (mx, mn, per) or per <= 0:
        return None
    if (r["f_min"] or "").strip() == "(":  # in brackets VSX gives the amplitude, not the faint limit
        amp = mn
    elif (r["n_max"] or "").strip() == (r["n_min"] or "").strip():
        amp = mn - mx
    else:
        return None
    return [r["Name"].strip(), r["Type"].strip(), num(r["RAJ2000"], 4), num(r["DEJ2000"], 4), round(mx, 2), (r["n_max"] or "").strip(), round(amp, 2), round(per, 8), None if ep is None else round(ep, 5)]


def binaries():
    rows = vizier(f'select {VCOLS} from "B/vsx/vsx" where "Type" like \'E%\' and "max"<=12.5 and "Period">0 and "Epoch">0')
    print(f"  VSX gave {len(rows)} rows with a type that begins with E")
    out = []
    for r in rows:
        if not any(re.match(r"E(A|B|W)?(/|$)", t) for t in re.split(r"[|+:]", r["Type"].strip())):
            continue
        q = vsx_row(r)
        if q and q[8] and 0.1 <= q[6] < 8:
            out.append(q)
    out.sort(key=lambda r: r[0])
    cols = ["name", "type", "ra", "dec", "mag", "band", "amp", "period", "epoch"]
    write("binaries.json", cols, out, "AAVSO International Variable Star Index (VSX), VizieR copy B/vsx")
    names = ",".join("'" + n + "'" for n in SPECIAL)
    sp = [q for q in (vsx_row(r) for r in vizier(f'select {VCOLS} from "B/vsx/vsx" where "Name" in ({names})')) if q]
    for q in sp:
        print("  ", q)
    (OUT / "special.json").write_text(json.dumps({"cols": cols, "rows": sorted(sp)}, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    failed = []
    for job in (planets, candidates, binaries):
        try:
            job()
        except Exception as e:  # noqa: BLE001 - one missing service must not stop the others
            print(f"{job.__name__} failed: {e}", file=sys.stderr)
            failed.append(job.__name__)
    sys.exit(1 if len(failed) == 3 else 0)
