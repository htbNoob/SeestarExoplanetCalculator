/* Time systems and air mass. Ported from VarFit (TimeSystems.kt).
   Earth: solar theory of low precision (Meeus, chapter 25) in the system J2000. The way of the sun around the centre of mass of the solar
   system: Jupiter to Neptune on Kepler orbits (approximate elements of the JPL). Against astropy the times agree within a tenth of a second
   to a second. */
const D = Math.PI / 180, AU = 499.00478384 / 86400, EPS = 23.4392911 * D;
export const SYSTEMS = { JD: 'JD (UTC)', HJD: 'HJD (UTC)', BJD: 'BJD (TDB)' };
export const SYSTEM_WORDS = { JD: 'time on Earth', HJD: 'seen from the sun', BJD: 'seen from the centre of the solar system' };
/* seconds that atomic time is ahead of UTC */
const LEAP = [[2451179.5, 32], [2453736.5, 33], [2454832.5, 34], [2456109.5, 35], [2457204.5, 36], [2457754.5, 37]];
const ttMinusUtc = jd => { let v = 32; for (const [j, s] of LEAP) if (jd >= j) v = s; return v + 32.184; };
const equ = (x, y, z) => [x, y * Math.cos(EPS) - z * Math.sin(EPS), y * Math.sin(EPS) + z * Math.cos(EPS)];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
/* the Earth seen from the sun, equator of J2000, in astronomical units */
export function earth(tt) {
  const t = (tt - 2451545) / 36525, m = 357.52911 + 35999.05029 * t - 0.0001537 * t * t, mr = m * D;
  const c = (1.914602 - 0.004817 * t - 0.000014 * t * t) * Math.sin(mr) + (0.019993 - 0.000101 * t) * Math.sin(2 * mr) + 0.000289 * Math.sin(3 * mr);
  const e = 0.016708634 - 0.000042037 * t, R = 1.000001018 * (1 - e * e) / (1 + e * Math.cos((m + c) * D));
  const lon = (280.46646 + 36000.76983 * t + 0.0003032 * t * t + c - 1.397 * t) * D;
  return equ(-R * Math.cos(lon), -R * Math.sin(lon), 0);
}
/* a, e, i, L, perihelion, node with their change per century, and the mass in suns */
const PLANETS = [
  [5.202887, -0.00011607, 0.04838624, -0.00013253, 1.30439695, -0.00183714, 34.39644051, 3034.74612775, 14.72847983, 0.21252668, 100.47390909, 0.20469106, 1 / 1047.3486],
  [9.53667594, -0.0012506, 0.05386179, -0.00050991, 2.48599187, 0.00193609, 49.95424423, 1222.49362201, 92.59887831, -0.41897216, 113.66242448, -0.28867794, 1 / 3497.898],
  [19.18916464, -0.00196176, 0.04725744, -0.00004397, 0.77263783, -0.00242939, 313.23810451, 428.48202785, 170.9542763, 0.40805281, 74.01692503, 0.04240589, 1 / 22902.98],
  [30.06992276, 0.00026291, 0.00859048, 0.00005105, 1.77004347, 0.00035372, -55.12002969, 218.45945325, 44.96476227, -0.32241464, 131.78422574, -0.00508664, 1 / 19412.24]];
function planet(q, t) {
  const a = q[0] + q[1] * t, e = q[2] + q[3] * t, i = (q[4] + q[5] * t) * D, peri = q[8] + q[9] * t, node = (q[10] + q[11] * t) * D, w = peri * D - node;
  const M = ((q[6] + q[7] * t - peri) % 360) * D; let E = M + e * Math.sin(M); for (let n = 0; n < 8; n++) E -= (E - e * Math.sin(E) - M) / (1 - e * Math.cos(E));
  const x = a * (Math.cos(E) - e), y = a * Math.sqrt(1 - e * e) * Math.sin(E), [cw, sw, co, so, ci, si] = [Math.cos(w), Math.sin(w), Math.cos(node), Math.sin(node), Math.cos(i), Math.sin(i)];
  return equ((cw * co - sw * so * ci) * x + (-sw * co - cw * so * ci) * y, (cw * so + sw * co * ci) * x + (-sw * so + cw * co * ci) * y, sw * si * x + cw * si * y);
}
/* the sun seen from the centre of mass of the solar system */
export function sunFromCentre(tdb) { const t = (tdb - 2451545) / 36525, s = [0, 0, 0]; let mu = 0; for (const q of PLANETS) { const r = planet(q, t); for (let k = 0; k < 3; k++) s[k] -= q[12] * r[k]; mu += q[12]; } return s.map(v => v / (1 + mu)); }
/* from the Earth's UTC to another system, for a star at ra, dec (J2000, degrees) */
export function convert(jd, ra, dec, to) {
  if (to === 'JD') return jd; const n = [Math.cos(dec * D) * Math.cos(ra * D), Math.cos(dec * D) * Math.sin(ra * D), Math.sin(dec * D)], tt = jd + ttMinusUtc(jd) / 86400, e = earth(tt);
  if (to === 'HJD') return jd + dot(e, n) * AU;
  const g = (357.53 + 0.98560028 * (tt - 2451545)) * D, tdb = tt + (0.001657 * Math.sin(g) + 0.000014 * Math.sin(2 * g)) / 86400, s = sunFromCentre(tdb);
  return tdb + (dot(e, n) + dot(s, n)) * AU;
}
/* what to add to a time in one system to have it in another, near the date jd */
export const offset = (jd, ra, dec, from, to) => from === to || !Number.isFinite(ra) || !Number.isFinite(dec) ? 0 : convert(jd, ra, dec, to) - convert(jd, ra, dec, from);
/* back to the clock on Earth */
export function toUtc(t, ra, dec, from) { if (from === 'JD' || !Number.isFinite(ra)) return t; let u = t; for (let i = 0; i < 4; i++) u = t - (convert(u, ra, dec, from) - u); return u; }
export function altitude(jd, ra, dec, lat, lon) { const d = jd - 2451545, t = d / 36525, st = 280.46061837 + 360.98564736629 * d + 0.000387933 * t * t, h = (st + lon - ra) * D; return Math.asin(Math.max(-1, Math.min(1, Math.sin(lat * D) * Math.sin(dec * D) + Math.cos(lat * D) * Math.cos(dec * D) * Math.cos(h)))) / D; }
/* air mass after Pickering (2002), NaN below the horizon */
export function airmassAt(jd, ra, dec, lat, lon) { const h = altitude(jd, ra, dec, lat, lon); return h <= 0.5 ? NaN : 1 / Math.sin((h + 244 / (165 + 47 * h ** 1.1)) * D); }
