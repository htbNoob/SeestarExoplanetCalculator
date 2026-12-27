/* Light curves. Same model as seestar_model.py. */
/* Loss of light when a dark disc of radius k (in star radii) stands at distance z from the centre of a star with quadratic limb
   darkening. The star is cut into rings; the covered part of every ring is known exactly, and the rings are summed by Gauss-like steps. */
const N = 96, NODES = Array.from({ length: N }, (_, i) => { const p = -Math.PI / 2 + (i + 0.5) * Math.PI / N; return [Math.sin(p), Math.cos(p) * Math.PI / N]; });
export function loss(z, k, u1, u2) {
  z = Math.abs(z); if (z >= 1 + k) return 0; const I = r => { const m = 1 - Math.sqrt(Math.max(0, 1 - r * r)); return 1 - u1 * m - u2 * m * m; }, total = Math.PI * (1 - u1 / 3 - u2 / 6); let s = 0;
  const part = (a, b, f) => { if (b <= a) return; const c = (a + b) / 2, h = (b - a) / 2; for (const [x, w] of NODES) { const r = c + h * x; s += w * h * I(r) * 2 * r * f(r); } };
  if (z < k) part(0, Math.min(1, k - z), () => Math.PI); part(Math.abs(k - z), Math.min(1, z + k), r => Math.acos(Math.max(-1, Math.min(1, (r * r + z * z - k * k) / (2 * r * z || 1e-12))))); return Math.min(1, s / total);
}
/* Geometry from radius ratio, impact parameter and total duration (h). ok is false when the planet misses the star */
export function geometry(k, b, t14) { const d2 = (1 + k) ** 2 - b * b; if (!(d2 > 0) || !(t14 > 0)) return { ok: false }; const path = Math.sqrt(d2), in2 = (1 - k) ** 2 - b * b, t23 = in2 > 0 ? t14 * Math.sqrt(in2) / path : 0; return { ok: true, path, t14, t23, ingress: (t14 - t23) / 2, grazing: in2 <= 0, z: t => Math.hypot(b, 2 * t / t14 * path) }; }
export const transitFlux = (k, b, t14, u1, u2) => { const g = geometry(k, b, t14); return t => g.ok ? 1 - loss(g.z(t), k, u1, u2) : 1; };
/* Eclipse of a binary. ing: share of the half duration that the flank takes. Stars that touch or almost fill the dip get a round one */
export const eclipseFlux = (depth, dur, ing = 0.5) => { const h = dur / 2, i = h * ing; return t => { const a = Math.abs(t); return a >= h ? 1 : ing >= 0.9 ? 1 - depth * (0.5 + 0.5 * Math.cos(Math.PI * a / h)) : a <= h - i ? 1 - depth : 1 - depth * (h - a) / i; }; };
export const magToDepth = m => 1 - 10 ** (-0.4 * m);
export const depthToMag = d => -2.5 * Math.log10(1 - d);
/* Limb darkening of a star seen in green light, a rough guide by temperature (after Claret's tables) */
export const limb = T => { const t = [[3200, 0.55, 0.30], [4000, 0.70, 0.10], [5000, 0.60, 0.15], [5800, 0.45, 0.25], [6500, 0.35, 0.30], [7500, 0.28, 0.34], [10000, 0.25, 0.30]]; if (!T) return [0.45, 0.25]; if (T <= t[0][0]) return t[0].slice(1); for (let i = 1; i < t.length; i++) if (T <= t[i][0]) { const f = (T - t[i - 1][0]) / (t[i][0] - t[i - 1][0]); return [1, 2].map(j => +(t[i - 1][j] + f * (t[i][j] - t[i - 1][j])).toFixed(2)); } return t.at(-1).slice(1); };
/* repeatable random numbers */
export function random(seed) { let a = seed >>> 0 || 1; const u = () => { a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; return { u, g: () => Math.sqrt(-2 * Math.log(1 - u())) * Math.cos(2 * Math.PI * u()) }; }
/* What the telescope would record. flux: function of the hour, from..to in hours, step: seconds between frames */
export function observe(flux, sigma, from, to, step, binMin, seed) {
  const n = Math.max(2, Math.floor((to - from) * 3600 / step) + 1), R = random(seed), t = new Float64Array(n), y = new Float64Array(n); let ss = 0; for (let i = 0; i < n; i++) { t[i] = from + i * step / 3600; const e = sigma * R.g(); y[i] = flux(t[i]) + e; ss += e * e; }
  const bins = [], w = binMin / 60, m = Math.ceil((to - from) / w); for (let j = 0; j < m; j++) bins.push({ t: from + (j + 0.5) * w, s: 0, n: 0, model: 0 }); for (let i = 0; i < n; i++) { const b = bins[Math.min(m - 1, Math.floor((t[i] - from) / w))]; b.s += y[i]; b.n++; b.model += flux(t[i]); } return { t, y, rms: Math.sqrt(ss / n), bins: bins.filter(b => b.n).map(b => ({ t: b.t, y: b.s / b.n, e: sigma / Math.sqrt(b.n), model: b.model / b.n })) };
}
