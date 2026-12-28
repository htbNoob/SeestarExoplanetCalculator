"""Pack the star map of the web app into docs/data/sky.json. Needed only once, the sky does not change.

    npm pack d3-celestial && tar xzf d3-celestial-*.tgz
    python scripts/build_skymap.py package/data

Source: d3-celestial by Olaf Frohn (BSD licence, see docs/data/sky-licence.txt): stars from the XHIP catalogue,
constellation lines and names, Milky Way outlines by Jose R. Vieira."""
import json
import sys
from pathlib import Path

src = Path(sys.argv[1])
read = lambda n: json.loads((src / n).read_text(encoding="utf-8"))["features"]
names = json.loads((src / "starnames.json").read_text(encoding="utf-8"))

stars, named = [], []
for f in sorted(read("stars.6.json"), key=lambda f: f["properties"]["mag"]):
    ra, dec = f["geometry"]["coordinates"]
    mag, bv = f["properties"]["mag"], float(f["properties"]["bv"] or 0.5)
    if mag > 6 or f["id"] == 0:
        continue
    name = names.get(str(f["id"]), {}).get("name", "")
    if name and mag < 3.2:
        named.append([len(stars) // 4, name])
    stars += [round(ra % 360, 2), round(dec, 2), round(mag, 1), round(bv, 1)]

con = {f["id"]: f["properties"] for f in read("constellations.json")}
where = {f["id"]: f["geometry"]["coordinates"] for f in read("constellations.json")}
out = []
for f in read("constellations.lines.json"):
    p, c = con[f["id"]], where[f["id"]]
    out.append([f["id"], p["name"], p["gen"], int(p["rank"]), round(c[0] % 360, 1), round(c[1], 1), [[round(v, 2) for q in l for v in (q[0] % 360, q[1])] for l in f["geometry"]["coordinates"]]])

# Milky Way: number of outlines around each point of a 2 degree grid. The celestial north pole lies outside all of them,
# so an odd number of crossings on the way there means "inside".
grid = [[0] * 180 for _ in range(90)]
for f in read("mw.json"):
    hits = [[] for _ in range(180)]
    for poly in f["geometry"]["coordinates"]:
        for ring in poly:
            for (a, p), (b, q) in zip(ring, ring[1:] + ring[:1]):
                d = (b - a + 180) % 360 - 180
                if not d or abs(d) > 90:
                    continue
                for i in range(180):
                    t = (i * 2 + 1.0137 - (a if d > 0 else a + d)) % 360
                    if t < abs(d):
                        s = t / abs(d) if d > 0 else 1 - t / abs(d)
                        hits[i].append(p + s * (q - p))
    for i in range(180):
        for k in range(90):
            grid[k][i] += sum(h > k * 2 - 89 for h in hits[i]) % 2
way = ["".join(map(str, row)) for row in grid]

target = Path(__file__).resolve().parent.parent / "docs" / "data" / "sky.json"
target.write_text(json.dumps({"stars": stars, "names": named, "constellations": out, "milkyway": way}, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")
print(len(stars) // 4, "stars,", len(named), "names,", len(out), "constellations,", target.stat().st_size // 1000, "kB")
for row in reversed(way[::4]):
    print("".join(" .:+*#"[int(c)] for c in row[::2]))
print([n for _, n in named][:60])
