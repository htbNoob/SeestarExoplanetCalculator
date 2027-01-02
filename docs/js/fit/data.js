/* Measurements: reading the files, sorting out bad points, preparing the fit. Ported from VarFit (Data.kt) and extended:
   several nights in one data set, a check for outliers, bins that never reach across a gap. */
import { convert, offset, airmassAt, SYSTEMS } from './time.js';
export const median = a => { const s = [...a].sort((x, y) => x - y), n = s.length; return n ? n % 2 ? s[n >> 1] : (s[n / 2 - 1] + s[n / 2]) / 2 : NaN; };
export const mean = a => a.reduce((s, x) => s + x, 0) / a.length;
const key = s => s.toLowerCase().replace(/[^\p{L}\p{N}]/gu, '');
function split(line, d) { const out = []; let s = '', q = false; for (const c of line) { if (c === '"') q = !q; else if (c === d && !q) { out.push(s.trim()); s = ''; } else s += c; } out.push(s.trim()); return out; }
/* A table of measurements: the export of the Seestar app, or any file with a column for the time (JD, HJD or BJD) and one for the magnitude */
export function readCsv(text, file = 'data.csv') {
  const lines = text.replace(/^\uFEFF/, '').split(/\r?\n/).filter(l => l.trim()); let head = lines.findIndex(l => !l.startsWith('#'));
  /* files for the AAVSO carry their column names in the last comment line */
  const aavso = lines.some(l => /^#TYPE=EXTENDED/i.test(l)); let rows;
  if (aavso) { const sys = (lines.find(l => /^#DATE=/i.test(l)) || '').split('=')[1]?.trim().toUpperCase() === 'HJD' ? 'HJD' : 'JD'; rows = [`NAME,${sys},MAG,MERR`, ...lines.slice(head)]; } else rows = lines.filter(l => !l.startsWith('#'));
  if (rows.length < 2) throw new Error('This file has no measurements in it.');
  let d = [',', ';', '\t'].map(c => [rows[0].split(c).length, c]).sort((a, b) => b[0] - a[0])[0]; d = d[0] > 1 ? d[1] : /\s/.test(rows[0].trim()) ? ' ' : ',';
  if (d === ' ') rows = rows.map(l => l.trim().replace(/\s+/g, ' ')); const comma = d !== ',', num = s => { if (s == null) return NaN; let t = s.trim().replace(/s$/i, '').trim(); if (comma) t = t.replace(',', '.'); return t === '' ? NaN : Number(t); };
  const cols = split(rows[0], d).map(key), col = (...n) => { for (const x of n) { const i = cols.indexOf(x); if (i >= 0) return i; } return -1; };
  const c = { name: col('name', 'star', 'starid', 'object'), type: col('type'), ra: col('ra', 'ra2000', 'radeg'), dec: col('dec', 'dec2000', 'decdeg'), refs: col('validreferencestars', 'nref'), mag: col('magobs', 'mag', 'magnitude', 'vmag', 'm'), err: col('magerr', 'err', 'error', 'merr', 'magerror', 'sigma', 'uncertainty'), snr: col('snr'), exp: col('exp', 'exptime', 'exposure'), from: col('expstartjd'), till: col('expendjd'), jd: col('jd', 'jdutc', 'jdmid', 'mjd', 'time', 'date'), hjd: col('hjd', 'hjdutc'), bjd: col('bjd', 'bjdtdb', 'btjd') };
  const seestar = c.from >= 0; if (c.mag < 0) throw new Error('This file has no column for the magnitude. Its name should be Mag(obs), Mag or Magnitude.'); if (!seestar && c.jd < 0 && c.hjd < 0 && c.bjd < 0) throw new Error('This file has no column for the time. Its name should be JD, HJD or BJD.');
  const sys = seestar ? 'JD' : c.bjd >= 0 ? 'BJD' : c.hjd >= 0 ? 'HJD' : 'JD', notes = [], all = [];
  for (const line of rows.slice(1)) {
    const f = split(line, d), g = i => i >= 0 ? f[i] : undefined, n = i => num(g(i)), mag = n(c.mag), exp = n(c.exp); if (!Number.isFinite(mag) || mag > 40 || mag < -30) continue;
    let t; if (seestar) { const a = n(c.from), b = n(c.till); t = Number.isFinite(a) && Number.isFinite(b) ? (a + b) / 2 : Number.isFinite(exp) ? a + exp / 172800 : a; } else t = n(sys === 'BJD' ? c.bjd : sys === 'HJD' ? c.hjd : c.jd);
    if (!Number.isFinite(t)) continue; if (t > 40000 && t < 100000) t += 2400000.5; else if (t > 0 && t < 40000) t += 2457000;
    all.push({ name: g(c.name) || file.replace(/\.[^.]*$/, ''), type: (g(c.type) || '').toLowerCase(), t, exp, mag, err: n(c.err), snr: n(c.snr), refs: Number.isFinite(n(c.refs)) ? Math.trunc(n(c.refs)) : -1, ra: n(c.ra), dec: n(c.dec) });
  }
  if (!all.length) throw new Error('No line of this file has both a time and a magnitude.');
  let use = all.filter(r => !(r.type.includes('reference') && !r.type.includes('non'))); if (!use.length) use = all; const count = new Map(); for (const r of use) count.set(r.name, (count.get(r.name) || 0) + 1); const [name, many] = [...count].sort((a, b) => b[1] - a[1])[0];
  if (count.size > 1) notes.push(`The file holds ${count.size} stars. This page uses ${name} with ${many} lines.`); use = use.filter(r => r.name === name).sort((a, b) => a.t - b.t);
  const ra = median(use.map(r => r.ra).filter(Number.isFinite)), dec = median(use.map(r => r.dec).filter(Number.isFinite)); if (!Number.isFinite(ra)) notes.push('The file gives no position of the star. Look the star up under “Star”, so that the times can be corrected.');
  if (sys !== 'JD') notes.push(`The times in the file are ${SYSTEMS[sys]}.`); if (use.some(r => !(r.err > 0))) notes.push('Some lines give no error. The scatter of the points is used instead.');
  return { name, ra, dec, file, seestar, sys, notes, obs: use.map(r => ({ t: r.t, exp: r.exp, mag: r.mag, err: r.err, snr: r.snr, refs: r.refs })) };
}
/* One or more files as one data set. Times are brought to the clock on Earth, and every stretch after a gap of 7 hours is a night */
export function merge(files, ra, dec) {
  const f0 = files[0], R = Number.isFinite(ra) ? ra : files.find(f => Number.isFinite(f.ra))?.ra ?? NaN, E = Number.isFinite(dec) ? dec : files.find(f => Number.isFinite(f.dec))?.dec ?? NaN, seen = new Set(), obs = [];
  for (const f of files) for (const o of f.obs) { const jd = o.t - offset(o.t, R, E, 'JD', f.sys), k = `${jd.toFixed(6)}|${o.mag}`; if (seen.has(k)) continue; seen.add(k); obs.push({ ...o, jd }); }
  obs.sort((a, b) => a.jd - b.jd); let n = 0; const nights = []; obs.forEach((o, i) => { if (!i || o.jd - obs[i - 1].jd > 0.3) { nights.push({ from: o.jd, till: o.jd, n: 0 }); n = nights.length - 1; } o.i = i; o.night = n; nights[n].till = o.jd; nights[n].n++; });
  return { name: f0.name, ra: R, dec: E, obs, nights, notes: [...new Set(files.flatMap(f => f.notes))], seestar: f0.seestar, files: files.map(f => f.file), exp: median(obs.map(o => o.exp).filter(v => v > 0)) };
}
/* points far off their neighbours: more than `cut` times the usual scatter away from the running median. Returns their numbers */
export function outliers(obs, cut = 4) { const out = []; for (const night of new Set(obs.map(o => o.night))) { const L = obs.filter(o => o.night === night); if (L.length < 9) continue; const d = L.map((o, i) => { const a = Math.max(0, Math.min(L.length - 7, i - 3)); return o.mag - median(L.slice(a, a + 7).filter(q => q !== o).map(q => q.mag)); }), s = 1.4826 * median(d.map(Math.abs)) || 1e-4; d.forEach((v, i) => { if (Math.abs(v) > cut * s) out.push(L[i].i); }); } return out; }
export const fine = (o, q) => !(o.snr < q.minSnr) && !(o.refs >= 0 && o.refs < q.minRefs) && !(o.err > q.maxErr);
/* scatter of one point from the differences of neighbours, which a slow change of the star does not disturb */
export const scatter = L => { const d = []; for (let i = 1; i < L.length; i++) if (L[i].night === L[i - 1].night) d.push(Math.abs(L[i].mag - L[i - 1].mag)); return d.length ? Math.max(1e-4, median(d) / 0.6745 / Math.SQRT2) : 0.05; };
/* The points for the fit. s: { set, sys, off (Set of excluded numbers), q (limits), from, till, night, bin, ownErr, site } */
export function prepare(s) {
  const { set, sys } = s, C = Number.isFinite(set.ra) && Number.isFinite(set.dec), time = o => C ? convert(o.jd, set.ra, set.dec, sys) : o.jd, mid = set.obs[set.obs.length >> 1], ref = Math.floor(time(mid) * 1000) / 1000;
  const L = set.obs.filter(o => !s.off.has(o.i) && fine(o, s.q) && (s.night == null || o.night === s.night)).map(o => ({ ...o, T: time(o) - ref })).filter(o => (s.from == null || o.T >= s.from) && (s.till == null || o.T <= s.till)); if (L.length < 4) throw new Error('Fewer than four usable points are left. Loosen the limits or the time window.');
  const sc = scatter(L), equal = !s.ownErr || L.some(o => !(o.err > 0)), air = o => s.site && C ? airmassAt(o.jd, set.ra, set.dec, s.site.lat, s.site.lon) : NaN, b = Math.max(1, s.bin | 0), step = median(L.slice(1).map((o, i) => o.T - L[i].T)) || 1e-4, G = [];
  for (const o of L) { const g = G.at(-1); if (!g || g.length >= b || o.T - g.at(-1).T > Math.max(5 * step, 1.5e-3) || g[0].night !== o.night) G.push([o]); else g.push(o); } const use = b === 1 ? G : G.filter(g => g.length * 2 >= b); if (use.length < 4) throw new Error('Fewer than four averages are left. Average over fewer points.');
  const nights = [...new Set(use.map(g => g[0].night))], x = use.map(g => mean(g.map(air))), hasAir = x.every(Number.isFinite), day = v => Number.isFinite(v) ? v / 86400 : 0;
  return { n: use.length, ref, sys, t: Float64Array.from(use, g => mean(g.map(o => o.T))), y: Float64Array.from(use, g => mean(g.map(o => o.mag))), s: Float64Array.from(use, g => Math.sqrt(g.reduce((a, o) => a + (equal ? sc : o.err) ** 2, 0)) / g.length), x: Float64Array.from(x, v => hasAir ? v - 1 : 0), w: Float64Array.from(use, g => g.at(-1).T - g[0].T + day(g[0].exp)), g: Int32Array.from(use, g => nights.indexOf(g[0].night)), groups: nights.length, of: use.map(g => g.map(o => o.i)), hasAir, equal, scatter: sc, raw: L.length };
}
export const span = d => { let a = Infinity, b = -Infinity; for (const t of d.t) { if (t < a) a = t; if (t > b) b = t; } return [a, b]; };
