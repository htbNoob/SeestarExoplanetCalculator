/* Positions of sun, moon and stars, twilight, and the difference between the clock on Earth and the clock of the solar system's centre.
   Good to about 0.01 degrees for the sun, 0.1 for the moon and a few seconds of time. */
const R = Math.PI / 180, sin = d => Math.sin(d * R), cos = d => Math.cos(d * R), mod = (a, n) => ((a % n) + n) % n;
export const TT_UTC = 69.184; // seconds, since 2017
export const jd = ms => ms / 86400000 + 2440587.5, ms = j => Math.round((j - 2440587.5) * 86400) * 1000; // both UTC
const cent = j => (j + TT_UTC / 86400 - 2451545) / 36525;
export const gmst = j => { const d = j - 2451545, T = d / 36525; return mod(280.46061837 + 360.98564736629 * d + 0.000387933 * T * T, 360); };
const obliquity = T => 23.439291 - 0.0130042 * T;
const toEq = (lon, lat, T) => { const e = obliquity(T); return { ra: mod(Math.atan2(sin(lon) * cos(e) - Math.tan(lat * R) * sin(e), cos(lon)) / R, 360), dec: Math.asin(sin(lat) * cos(e) + cos(lat) * sin(e) * sin(lon)) / R }; };
export function sun(j) { const T = cent(j), M = 357.52911 + 35999.05029 * T, e = 0.016708634 - 0.000042037 * T, C = (1.914602 - 0.004817 * T) * sin(M) + 0.019993 * sin(2 * M) + 0.000289 * sin(3 * M), L = 280.46646 + 36000.76983 * T + C, r = 1.000001018 * (1 - e * e) / (1 + e * cos(M + C)); return { lon: mod(L, 360), r, ...toEq(L - 0.00569, 0, T) }; }
export function moon(j) { // main terms of the lunar theory (Meeus, chapter 47)
  const T = cent(j), L = 218.3164477 + 481267.88123421 * T, D = 297.8501921 + 445267.1114034 * T, M = 357.5291092 + 35999.0502909 * T, N = 134.9633964 + 477198.8675055 * T, F = 93.272095 + 483202.0175233 * T;
  const lon = L + 6.288774 * sin(N) + 1.274027 * sin(2 * D - N) + 0.658314 * sin(2 * D) + 0.213618 * sin(2 * N) - 0.185116 * sin(M) - 0.114332 * sin(2 * F) + 0.058793 * sin(2 * D - 2 * N) + 0.057066 * sin(2 * D - M - N) + 0.053322 * sin(2 * D + N) + 0.045758 * sin(2 * D - M) - 0.040923 * sin(M - N) - 0.03472 * sin(D) - 0.030383 * sin(M + N);
  const lat = 5.128122 * sin(F) + 0.280602 * sin(N + F) + 0.277693 * sin(N - F) + 0.173237 * sin(2 * D - F) + 0.055413 * sin(2 * D - N + F) + 0.046271 * sin(2 * D - N - F) + 0.032573 * sin(2 * D + F);
  const dist = 385000.56 - 20905.355 * cos(N) - 3699.111 * cos(2 * D - N) - 2955.968 * cos(2 * D) - 569.925 * cos(2 * N); const s = sun(j), phase = Math.acos(Math.max(-1, Math.min(1, cos(lat) * cos(lon - s.lon)))) / R, pa = 180 - phase - 0.1468 * sin(phase); return { ...toEq(lon, lat, T), dist, phase: pa, lit: (1 + cos(pa)) / 2, waxing: mod(lon - s.lon, 360) < 180 };
}
/* Catalogue position (J2000) to the position of the date */
export function precess(ra, dec, j) { const T = (j - 2451545) / 36525, z1 = (0.6406161 + (0.0000839 + 0.000005 * T) * T) * T, z2 = (0.6406161 + (0.0003041 + 0.0000051 * T) * T) * T, th = (0.556753 - (0.0001185 + 0.0000116 * T) * T) * T, A = cos(dec) * sin(ra + z1), B = cos(th) * cos(dec) * cos(ra + z1) - sin(th) * sin(dec), C = sin(th) * cos(dec) * cos(ra + z1) + cos(th) * sin(dec); return { ra: mod(Math.atan2(A, B) / R + z2, 360), dec: Math.asin(C) / R }; }
export function altaz(p, j, site) { const H = gmst(j) + site.lon - p.ra, alt = Math.asin(sin(site.lat) * sin(p.dec) + cos(site.lat) * cos(p.dec) * cos(H)) / R; return { alt, az: mod(Math.atan2(-cos(p.dec) * sin(H), sin(p.dec) * cos(site.lat) - cos(p.dec) * cos(H) * sin(site.lat)) / R, 360) }; }
export const moonAlt = (j, site) => { const m = moon(j), a = altaz(m, j, site); return a.alt - Math.asin(6378.14 / m.dist) / R * cos(a.alt); }; // the moon is near enough for the observer's place to matter
export const separation = (a, b) => Math.acos(Math.max(-1, Math.min(1, sin(a.dec) * sin(b.dec) + cos(a.dec) * cos(b.dec) * cos(a.ra - b.ra)))) / R;
export const airmass = alt => alt > 0 ? 1 / (sin(alt) + 0.50572 * (alt + 6.07995) ** -1.6364) : 40;
/* Days by which light reaches the centre of the solar system later than us, for a star at (ra, dec). Between -8.3 and +8.3 minutes.
   catalogue times are given for that centre: time on Earth = catalogue time - lightTime. The sun stands in for the true centre, at most 4 s away. */
export function lightTime(ra, dec, j) { const T = cent(j), s = sun(j), e = obliquity(0), l = s.lon - 1.397 * T, x = -s.r * cos(l), y = -s.r * sin(l) * cos(e), z = -s.r * sin(l) * sin(e); return (x * cos(dec) * cos(ra) + y * cos(dec) * sin(ra) + z * sin(dec)) * 499.00478 / 86400; }
/* ---------- the night ---------- */
export const validZone = z => { try { new Intl.DateTimeFormat('en', { timeZone: z }); return true; } catch { return false; } };
const fmt = {}; const parts = (t, z) => { const f = fmt[z] || (fmt[z] = new Intl.DateTimeFormat('en-GB', { timeZone: z, year: 'numeric', month: '2-digit', day: '2-digit', hour: '2-digit', minute: '2-digit', hourCycle: 'h23' })); return Object.fromEntries(f.formatToParts(t).map(p => [p.type, p.value])); };
export const clock = (t, z = 'UTC') => { const p = parts(t + 30000, z); return `${p.hour}:${p.minute}`; }, dateIn = (t, z) => { const p = parts(t, z); return `${p.year}-${p.month}-${p.day}`; };
/* local noon of a date (yyyy-mm-dd) in a time zone, as UTC milliseconds */
export function noon(date, z) { let t = Date.parse(date + 'T12:00:00Z'); for (let i = 0; i < 2; i++) { const p = parts(t, z), local = Date.UTC(+p.year, p.month - 1, +p.day, +p.hour, +p.minute); t -= local - Date.parse(date + 'T12:00:00Z'); } return t; }
/* All moments of one night. limit: height of the sun at which it is dark enough */
export function night(date, site, limit = -12) { const t0 = noon(date, site.tz), n = 24 * 12, J = [], S = [], M = []; for (let i = 0; i <= n; i++) { const j = jd(t0 + i * 300000); J.push(j); S.push(altaz(sun(j), j, site).alt); if (i % 3 === 0) M.push([j, moonAlt(j, site)]); }
  const cross = h => { let a = null, b = null; for (let i = 1; i <= n; i++) { const f = (h - S[i - 1]) / (S[i] - S[i - 1]); if (S[i - 1] >= h && S[i] < h && a === null) a = J[i - 1] + f * (J[i] - J[i - 1]); if (S[i - 1] < h && S[i] >= h) b = J[i - 1] + f * (J[i] - J[i - 1]); } if (a === null && b === null) return S[n >> 1] < h ? [J[0], J[n]] : null; return [a ?? J[0], b ?? J[n]]; };
  return { date, site, limit, J, sun: S, moon: M, dark: cross(limit), set: cross(-0.833), civil: cross(-6), nautical: cross(-12), astro: cross(-18), lowest: Math.min(...S) }; }
/* the evening whose night is running or comes next */
export const tonight = site => { const now = Date.now(), y = dateIn(now - 86400000, site.tz), n = night(y, site); return n.set && jd(now) < n.set[1] ? y : dateIn(now, site.tz); };
