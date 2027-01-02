/* The curves that can be fitted. Ported from VarFit (Models.kt). Added here: the air mass term for every single dip or peak, several nights
   (the event repeats with the known period), and an exact integral for the part of the planet that lies fully inside a ring.
   A model is { id, name, text, formula, params, value(t, x, p), start(ctx), ... }. Times are days from the reference time of the data,
   x is the air mass minus 1, brightness is in magnitudes. */
import { span, median } from './data.js';
const PI2 = 2 * Math.PI, { max, min, abs, cos, sin, sqrt, round } = Math, INF = Infinity, clamp = (v, a, b) => max(a, min(b, v));
export const KINDS = {
  DSCT: ['Pulsating, δ Scuti or similar', 'max'], RRLYR: ['Pulsating, RR Lyrae', 'max'], CEP: ['Pulsating, Cepheid', 'max'], LPV: ['Slow red giant (Mira, semiregular)', 'max'], ECL: ['Eclipsing binary', 'min'], TRANSIT: ['Star with a transiting planet', 'transit'], OTHER: ['Something else, or unknown', 'auto'] };
export const EVENTS = { max: 'Brightest moment', min: 'Faintest moment', transit: 'Middle of the transit', auto: 'The larger of the two' };
export const pulsates = k => k === 'DSCT' || k === 'RRLYR' || k === 'CEP' || k === 'LPV';
export const usualSystem = k => k === 'TRANSIT' ? 'BJD' : 'HJD';
/* kind of star from the type that the AAVSO gives */
export function kindOf(type) { const t = (type || '').toUpperCase().replace(/:/g, '').trim(); if (!t) return 'OTHER'; if (/^(HADS|DSCT|SXPHE)/.test(t)) return 'DSCT'; if (/^RR/.test(t)) return 'RRLYR'; if (/^(DCEP|CEP|CW|RV|BLAP)/.test(t)) return 'CEP'; if (/^EP/.test(t)) return 'TRANSIT'; if (/^(M(?!ISC)|SR|L)/.test(t)) return 'LPV'; if (/(^|[|+/])E([ABWCP]|$|[|+/])/.test(t)) return 'ECL'; return 'OTHER'; }
/* limb darkening for green light by temperature, quadratic law */
export function darkening(T) { const a = [3500, 4000, 4500, 5000, 5500, 6000, 6500, 7000, 7500], u = [0.6, 0.72, 0.66, 0.58, 0.5, 0.42, 0.36, 0.31, 0.27], v = [0.2, 0.07, 0.12, 0.18, 0.24, 0.29, 0.32, 0.34, 0.35]; if (!(T > 0)) return [0.45, 0.27]; T = clamp(T, 3500, 7500); let i = 0; while (i < 7 && T > a[i + 1]) i++; const f = (T - a[i]) / 500; return [u[i] + f * (u[i + 1] - u[i]), v[i] + f * (v[i + 1] - v[i])].map(q => +q.toFixed(3)); }

/* ---------- small helpers for the first guess ---------- */
export const smooth = y => Array.from(y, (_, i) => median(Array.from(y.slice(max(0, i - 2), i + 3))));
export function extreme(d, ev) { const s = smooth(d.y); let b = 0; s.forEach((v, i) => { if (ev === 'max' ? v < s[b] : v > s[b]) b = i; }); return { t: d.t[b], m: s[b] }; }
const base = d => { const k = max(1, d.n >> 2), I = Array.from(d.t, (_, i) => i).sort((a, b) => d.t[a] - d.t[b]); return median([...I.slice(0, k), ...I.slice(-k)].map(i => d.y[i])); };
/* which event the data show, when the user leaves it open */
export function resolve(ev, d) { if (ev !== 'auto') return ev; const s = smooth(d.y), m = median(s); return m - min(...s) >= max(...s) - m ? 'max' : 'min'; }
export function solve(A, b) { const n = b.length, M = A.map((r, i) => [...r, b[i]]); for (let c = 0; c < n; c++) { let p = c; for (let r = c + 1; r < n; r++) if (abs(M[r][c]) > abs(M[p][c])) p = r; if (!(abs(M[p][c]) > 1e-300)) return null; [M[c], M[p]] = [M[p], M[c]]; for (let r = c + 1; r < n; r++) { const f = M[r][c] / M[c][c]; if (f) for (let k = c; k <= n; k++) M[r][k] -= f * M[c][k]; } } const x = Array(n); for (let r = n - 1; r >= 0; r--) { let s = M[r][n]; for (let c = r + 1; c < n; c++) s -= M[r][c] * x[c]; x[r] = s / M[r][r]; } return x.every(Number.isFinite) ? x : null; }
/* straight least squares: y = sum of c_k * basis_k */
export function linear(basis, d) { const k = basis.length, A = Array.from({ length: k }, () => Array(k).fill(0)), b = Array(k).fill(0); for (let i = 0; i < d.n; i++) { const w = 1 / d.s[i] ** 2; for (let u = 0; u < k; u++) { b[u] += w * basis[u][i] * d.y[i]; for (let v = 0; v <= u; v++) A[u][v] += w * basis[u][i] * basis[v][i]; } } for (let u = 0; u < k; u++) { for (let v = u + 1; v < k; v++) A[u][v] = A[v][u]; A[u][u] *= 1 + 1e-12; } return solve(A, b); }
const offsets = d => Array.from({ length: d.groups - 1 }, (_, k) => Float64Array.from(d.g, g => g === k + 1 ? 1 : 0));

/* ---------- transit ---------- */
/* light of a star with quadratic limb darkening, inside radius r */
const inside = (r, u1, u2) => { const m = sqrt(max(0, 1 - r * r)), F = q => (1 - u1 - u2) * q * q / 2 + (u1 + 2 * u2) * q ** 3 / 3 - u2 * q ** 4 / 4; return PI2 * (F(1) - F(m)); };
const STEPS = 40, NODE = Float64Array.from({ length: STEPS }, (_, i) => sin(-Math.PI / 2 + (i + 0.5) * Math.PI / STEPS)), WEIGHT = Float64Array.from({ length: STEPS }, (_, i) => cos(-Math.PI / 2 + (i + 0.5) * Math.PI / STEPS) * Math.PI / STEPS);
/* share of the light that is left when a disc of radius k covers the star at distance z from its centre, all in star radii */
export function flux(z, k, u1, u2) {
  if (k <= 0 || z >= 1 + k) return 1; let s = z < k ? inside(min(1, k - z), u1, u2) : 0; const a = abs(z - k), b = min(1, z + k);
  if (b > a) { const c = (a + b) / 2, h = (b - a) / 2; for (let i = 0; i < STEPS; i++) { const r = c + h * NODE[i], q = (r * r + z * z - k * k) / (2 * r * z), m = 1 - sqrt(max(0, 1 - r * r)); s += WEIGHT[i] * h * 2 * r * Math.acos(q > 1 ? 1 : q < -1 ? -1 : q) * (1 - u1 * m - u2 * m * m); } }
  return 1 - s / (Math.PI * (1 - u1 / 3 - u2 / 6));
}
/* distance of the planet from the middle of the star as we see it, on a circular orbit. Huge when it is behind the star */
export function distance(t, t0, per, a, b) { const f = PI2 * (t - t0) / per, c = cos(f); return c <= 0 ? 1e9 : Math.hypot(a * sin(f), b * c); }
const MAG = 2.5 / Math.LN10, fromFlux = f => -MAG * Math.log(max(f, 1e-6));
/* duration from first to last contact, in days */
export function t14(p) { const [, , , , k, a, b, per] = p, s = sqrt(max(1 - (b / a) ** 2, 1e-12)); return per / Math.PI * Math.asin(min(1, sqrt(max((1 + k) ** 2 - b * b, 0)) / (a * s))); }
/* scaled orbit from the duration, the other way round */
const orbitFrom = (per, dur, k, b) => clamp(sqrt(max(((1 + k) ** 2 - b * b) / sin(min(Math.PI * dur / per, 1.5)) ** 2 + b * b, 2)), 1.2, 300);

/* ---------- the models ---------- */
const P = (n, unit, step, text, o = {}) => ({ n, unit, step, text, lo: -INF, hi: INF, ...o });
const M0 = P('m₀', 'mag', 1e-4, 'level'), SLOPE = P('slope', 'mag/day', 1e-4, 'steady drift'), KX = P('kₓ', 'mag per air mass', 1e-4, 'effect of the air mass'), T0 = t => P('T₀', '', 1e-5, t, { time: true });
/* T0 within reach of the data; the same start for all single dips and peaks */
const reach = (d, f = 0.5) => { const [a, b] = span(d); return [a - f * (b - a), b + f * (b - a)]; };
const firstT = (c, ev) => { const q = c.predicted(), [a, b] = span(c.d); return q != null && q > a && q < b ? q : extreme(c.d, ev).t; };
const noAir = c => !c.d.hasAir || (x => max(...x) - min(...x) < 0.05)(c.d.x);
const fold = (dt, per) => per ? dt - per * round(dt / per) : dt;

function line() { return { id: 'line', name: 'Straight line', text: 'Nothing happens, only a drift. The yardstick for all others.', formula: 'm = m₀ + slope · t + kₓ · (X − 1)', params: [M0, SLOPE, KX], fits: () => true, value: (t, x, p) => p[0] + p[1] * t + p[2] * x, start: c => { const d = c.d, q = linear([Float64Array.from(d.t, () => 1), d.t], d); return [q ? q[0] : median(d.y), d.groups > 1 || !q ? 0 : q[1], 0]; }, fixed: c => [false, c.d.groups > 1, true], pair: () => [0, 1] }; }
function poly(n, h = 1 / 24) {
  const M = { id: `poly${n}`, h, name: `Polynomial of degree ${n}`, text: 'A smooth bend around one brightest or faintest moment.', formula: `m = m₀ + Σ cₖ · ((t − T₀) / H)ᵏ with k = 2 to ${n}`, single: true, params: [{ ...M0, text: 'magnitude at the event' }, T0('time of the event'), ...Array.from({ length: n - 1 }, (_, k) => P(`c${'₂₃₄₅'[k]}`, 'mag', 1e-4, `bend of order ${k + 2}`))], fits: k => k !== 'TRANSIT', event: p => p[2] > 0 ? 'max' : 'min', time: 1,
    value(t, x, p) { const u = (t - p[1]) / this.h; let s = p[0], q = u * u; for (let k = 2; k <= n; k++) { s += p[k] * q; q *= u; } return s; },
    start(c) { const d = c.d, [a, b] = span(d), ev = c.event === 'max' ? 'max' : 'min', t0 = extreme(d, ev).t; this.h = max((b - a) / 2, 1e-4); const q = linear(Array.from({ length: n }, (_, j) => Float64Array.from(d.t, t => j ? ((t - t0) / this.h) ** (j + 1) : 1)), d); return q ? [q[0], t0, ...q.slice(1)] : [extreme(d, ev).m, t0, ...Array(n - 1).fill(0)]; },
    limits(c, lo, hi) { [lo[1], hi[1]] = reach(c.d); }, pair: () => [1, 2] }; return M; }
const wrap = a => { let x = a % PI2; if (x > Math.PI) x -= PI2; if (x <= -Math.PI) x += PI2; return x; };
function fourier(n) { const sub = '₁₂₃₄₅₆'; return { id: `fourier${n}`, n, name: n === 1 ? 'Sine wave' : `Repeating wave with ${n} terms`, text: n === 1 ? 'The simplest wave that repeats.' : 'A wave that repeats and can rise faster than it falls.', formula: `m = m₀ − A₁ · cos(ω(t − T₀))${n > 1 ? ` − Σ Aₖ · cos(kω(t − T₀) + φₖ), k to ${n}` : ''}, ω = 2π / P`, periodic: true, params: [{ ...M0, text: 'mean magnitude' }, T0('top of the first wave'), P('P', 'days', 1e-7, 'period', { lo: 1e-4 }), P('A₁', 'mag', 1e-4, 'height of the first wave', { lo: 0 }), ...Array.from({ length: n - 1 }, (_, i) => [P(`A${sub[i + 1]}`, 'mag', 1e-4, `height of wave ${i + 2}`), P(`φ${sub[i + 1]}`, 'rad', 1e-3, `shift of wave ${i + 2}`)]).flat()], fits: k => pulsates(k) || k === 'ECL' || k === 'OTHER',
  value(t, x, p) { const f = PI2 * (t - p[1]) / p[2]; let s = p[0] - p[3] * cos(f); for (let k = 2; k <= n; k++) s -= p[2 * k] * cos(k * f + p[2 * k + 1]); return s; },
  start(c) { const d = c.d, per = c.guess(), w = PI2 / per, B = [Float64Array.from(d.t, () => 1)]; for (let k = 1; k <= n; k++) B.push(Float64Array.from(d.t, t => cos(k * w * t)), Float64Array.from(d.t, t => sin(k * w * t))); const q = linear([...B, ...offsets(d)], d); if (!q) return [median(d.y), extreme(d, 'max').t, per, (max(...d.y) - min(...d.y)) / 2, ...Array(2 * n - 2).fill(0)];
    let t0 = Math.atan2(-q[2], -q[1]) / w; t0 += per * round((c.centre - t0) / per); const p = [q[0], t0, per, Math.hypot(q[1], q[2])]; for (let k = 2; k <= n; k++) p.push(Math.hypot(q[2 * k - 1], q[2 * k]), wrap(k * w * t0 - Math.atan2(-q[2 * k], -q[2 * k - 1]))); return p; },
  fixed(c) { const [a, b] = span(c.d); return this.params.map((_, i) => i === 2 && !!c.per && b - a < 2.5 * c.per); }, limits(c, lo, hi) { const per = c.guess(), [a, b] = span(c.d), cyc = (b - a) / per, f = cyc > 5 ? min(0.5, 1 / cyc) : 0.5; lo[2] = per * (1 - f); hi[2] = per * (1 + 2 * f); },
  tidy(p, d) { const [a, b] = span(d); p[1] += p[2] * round(((a + b) / 2 - p[1]) / p[2]); for (let k = 2; k <= n; k++) { if (p[2 * k] < 0) { p[2 * k] = -p[2 * k]; p[2 * k + 1] += Math.PI; } p[2 * k + 1] = wrap(p[2 * k + 1]); } }, pair: f => f[2] ? [1, 3] : [1, 2] }; }
/* a single dip or peak: the two bell shapes share everything but the outline */
const bump = (id, name, text, formula, extra, outline, fits, width) => ({ id, name, text, formula, single: true, params: [M0, SLOPE, KX, T0('middle'), P('A', 'mag', 1e-4, 'depth, negative for a peak'), ...extra], fits, event: (p, want) => want === 'transit' ? 'transit' : p[4] > 0 ? 'min' : 'max', time: 3, value(t, x, p) { return p[0] + p[1] * t + p[2] * x + p[4] * outline(fold(t - p[3], this.per), p); },
  start(c) { const d = c.d, ev = c.event === 'max' ? 'max' : 'min', b = base(d), [u, v] = span(d); return [b, 0, 0, firstT(c, ev), extreme(d, ev).m - b, max((c.dur || (v - u) / (d.groups > 1 ? 40 : 1)) / width, 1e-4), ...extra.slice(1).map(() => 1)]; },
  fixed(c) { return this.params.map((_, i) => i === 1 && c.d.groups > 1 || i === 2); }, limits(c, lo, hi) { const [a, b] = span(c.d); [lo[3], hi[3]] = reach(c.d); hi[5] = 5 * (b - a); }, pair: () => [3, 5] });
const gauss = () => bump('gauss', 'Bell curve', 'One round dip or peak on a drifting level.', 'm = m₀ + slope · t + kₓ · (X − 1) + A · exp(−(t − T₀)² / 2σ²)', [P('σ', 'days', 1e-6, 'width', { lo: 1e-5 })], (u, p) => Math.exp(-0.5 * (u / p[5]) ** 2), k => k !== 'LPV', 6);
const mikulasek = () => bump('mikulasek', 'Eclipse of two stars', 'A dip with a round or flat bottom, made for eclipsing binaries (Mikulášek 2015).', 'm = m₀ + slope · t + kₓ · (X − 1) + A · (1 − {1 − exp[1 − cosh((t − T₀) / D)]}^Γ)', [P('D', 'days', 1e-6, 'width', { lo: 1e-5 }), P('Γ', '', 1e-4, 'flatness of the bottom', { lo: 0.2, hi: 5 })], (u, p) => { const q = abs(u / p[5]), i = 1 - Math.exp(1 - (q > 30 ? 1e13 : Math.cosh(q))); return 1 - (i <= 0 ? 0 : i ** p[6]); }, k => k === 'ECL' || k === 'OTHER' || k === 'TRANSIT', 8);
const depthOf = c => c.star.k ? c.star.k ** 2 : clamp(1 - 10 ** (-0.4 * (extreme(c.d, 'min').m - base(c.d))), 0.001, 0.2);
const transitT = c => c.predicted() ?? extreme(c.d, 'min').t;
function trapezoid() { return { id: 'trapezoid', name: 'Transit, simple trapezoid', text: 'Straight sides and a flat bottom. Good for a quick time and depth.', formula: 'm = m₀ + slope · t + kₓ · (X − 1) − 2.5 · log₁₀(1 − δ · trapezoid(t; T₀, T₁₄, T₁₂))', transit: true, single: true, params: [{ ...M0, text: 'level outside the transit' }, SLOPE, KX, T0('middle of the transit'), P('δ', '', 1e-5, 'depth, share of the light', { lo: 0, hi: 0.9 }), P('T₁₄', 'days', 1e-5, 'whole duration', { lo: 1e-3 }), P('T₁₂', 'days', 1e-5, 'time to slide on', { lo: 1e-4 })], fits: k => k === 'TRANSIT', time: 3,
  value(t, x, p) { const h = p[5] / 2, i = min(p[6], h), u = abs(fold(t - p[3], this.per)); return p[0] + p[1] * t + p[2] * x + fromFlux(u >= h ? 1 : u <= h - i ? 1 - p[4] : 1 - p[4] * (h - u) / i); },
  start(c) { const [a, b] = span(c.d), T = c.dur || max((b - a) / 3, 0.02), q = depthOf(c), k = sqrt(q); return [base(c.d), 0, 0, transitT(c), q, T, T * k / (1 + k) + 1e-3]; }, fixed: c => [false, c.d.groups > 1, noAir(c), false, false, false, false], limits(c, lo, hi) { [lo[3], hi[3]] = reach(c.d, 1); const [a, b] = span(c.d); hi[5] = 3 * (b - a) + 0.5; }, pair: () => [3, 4] }; }
function disc() { return { id: 'ldtransit', name: 'Transit of a planet', text: 'A dark disc crosses a star that is darker at its edge. The standard for planets.', formula: 'm = m₀ + slope · t + kₓ · (X − 1) − 2.5 · log₁₀ F(distance; Rp/R★, u₁, u₂)', transit: true, single: true, params: [{ ...M0, text: 'level outside the transit' }, SLOPE, KX, T0('middle of the transit'), P('Rp/R★', '', 1e-5, 'width of the planet, star = 1', { lo: 0.005, hi: 0.6 }), P('a/R★', '', 1e-3, 'size of the orbit, star radius = 1', { lo: 1.2, hi: 300 }), P('b', '', 1e-4, 'distance from the centre, 0 to 1', { lo: 0, hi: 1.5 }), P('P', 'days', 1e-7, 'orbital period', { lo: 0.05 }), P('u₁', '', 1e-4, 'limb darkening', { lo: -1, hi: 2 }), P('u₂', '', 1e-4, 'limb darkening', { lo: -1, hi: 2 })], fits: k => k === 'TRANSIT', time: 3,
  value: (t, x, p) => p[0] + p[1] * t + p[2] * x + fromFlux(flux(distance(t, p[3], p[7], p[5], p[6]), p[4], p[8], p[9])),
  start(c) { const s = c.star, k = s.k || sqrt(depthOf(c)), per = c.per || 3, [a, e] = span(c.d), b = clamp(s.b ?? (s.a && s.inc ? s.a * cos(s.inc * Math.PI / 180) : 0.3), 0, 1 + k - 0.01); return [base(c.d), 0, 0, transitT(c), k, s.a || orbitFrom(per, c.dur || (e - a) / 3, k, b), b, per, s.u1 ?? 0.45, s.u2 ?? 0.27]; },
  fixed: c => [false, c.d.groups > 1, noAir(c), false, false, !!(c.star.a || c.star.dur), c.star.b != null || !!(c.star.a && c.star.inc), true, true, true], limits(c, lo, hi) { [lo[3], hi[3]] = reach(c.d, 1); }, pair: () => [3, 4] }; }

const MAKE = { line, gauss, mikulasek, trapezoid, ldtransit: disc };
export const IDS = ['line', 'poly2', 'poly3', 'poly4', 'poly5', 'fourier1', 'fourier2', 'fourier3', 'fourier4', 'fourier5', 'fourier6', 'gauss', 'mikulasek', 'trapezoid', 'ldtransit'];
/* A fresh model. o.h: time scale of the polynomials, o.per: the event repeats with this period, o.groups: number of nights. Every night after
   the first gets its own small shift in brightness */
export function model(id, o = {}) {
  const m = MAKE[id] ? MAKE[id]() : id.startsWith('poly') ? poly(+id.slice(4), o.h) : fourier(+id.slice(7)); m.per = o.per || 0; m.core = m.params.length; const G = o.groups || 1; for (let g = 1; g < G; g++) m.params.push(P(`night ${g + 1}`, 'mag', 1e-4, `shift of night ${g + 1} against night 1`, { lo: -3, hi: 3 })); m.groups = G;
  /* model at the time of every point. Averages over minutes are compared with the average of the curve, not with its middle */
  m.at = (d, p, out = new Float64Array(d.n)) => { for (let i = 0; i < d.n; i++) { const t = d.t[i], x = d.x[i], w = d.w[i]; let v = m.value(t, x, p); if (w > 0.0014) v = (m.value(t - w / 2, x, p) + 4 * v + m.value(t + w / 2, x, p)) / 6; out[i] = d.g[i] ? v + p[m.core + d.g[i] - 1] : v; } return out; };
  return m;
}
/* star: { kind, per, epoch (relative to the data), dur (days), k, a, inc, b, u1, u2 }, want: the event to time */
export function context(d, star, want) { const [a, b] = span(d), per = star.per > 0 ? star.per : 0, c = { d, star, event: resolve(want, d), per, centre: (a + b) / 2, dur: star.dur || 0, predicted: () => per && Number.isFinite(star.epoch) ? star.epoch + per * round(((a + b) / 2 - star.epoch) / per) : null, _g: 0, guess: () => per || c._g || (c._g = c.search ? c.search(d) : max(2 * (b - a), 0.01)) }; return c; }
/* start values, what is held fixed and the limits for a model */
export function begin(m, c) { const E = Array(m.groups - 1).fill(0); let p = m.start(c); if (m.groups > 1 && !m.periodic) { const lev = k => median(Array.from(c.d.y).filter((_, i) => c.d.g[i] === k)); for (let g = 1; g < m.groups; g++) E[g - 1] = lev(g) - lev(0); } p = [...p, ...E]; const lo = m.params.map(q => q.lo), hi = m.params.map(q => q.hi), fix = [...(m.fixed ? m.fixed(c) : Array(m.core).fill(false)), ...E.map(() => false)]; m.limits?.(c, lo, hi); return { p: p.map((v, i) => clamp(v, lo[i], hi[i])), fix, lo, hi }; }
/* models for a kind of star that the number of points can carry. Single events are left out when several nights have no common period */
export const suited = (kind, d, per) => IDS.filter(id => { const m = model(id); if (!m.fits(kind) || d.n < m.core + d.groups + 2) return false; return d.groups === 1 || !m.single || (!id.startsWith('poly') && per > 0); });
export const usual = kind => ({ DSCT: 'fourier2', RRLYR: 'fourier3', CEP: 'fourier2', LPV: 'poly3', ECL: 'mikulasek', TRANSIT: 'ldtransit' })[kind] || 'poly4';
