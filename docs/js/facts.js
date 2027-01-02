/* What kind of star and planet it is: sizes, distance and temperature, and words for them.
   The size of the star is not in the list. It follows from what is: the orbit in star radii and the period give the mean density of the star
   (Kepler's third law), and density, temperature and metal content give mass and radius (Enoch and others 2010, A&A 516, A33). Red dwarfs
   lie outside that formula. For them the density alone gives the radius (a power law
   through well measured ones from 0.12 to 0.45 solar radii). Checked with 15 planets: 1 to 4 % off for stars like the sun, about 10 % for red dwarfs.
   Very young red dwarfs are still shrinking: there the mass is held at 0.62 suns. */
const G = 6.6743e-11, SUN = { m: 1.98847e30, r: 6.957e8, rho: 1408 }, AU = 1.495978707e11, RJ = 7.1492e7, RE = 6.3781e6;
export const IN_SUN = { jupiter: RJ / SUN.r, earth: RE / SUN.r };
/* o: { period (days), a (orbit in star radii), teff, k, inc, ecc, met, rs (star radius in suns, where a catalogue gives it) } */
export function physical(o) {
  const P = o.period * 86400, T = o.teff; let rs = o.rs || null, ms = null, rho = null;
  if (o.a > 1 && P > 0) { rho = 3 * Math.PI * o.a ** 3 / (G * P * P) / SUN.rho; if (!rs && T > 0) { const q = Math.log10(rho), x = Math.log10(T) - 4.1, f = o.met || 0, hot = 10 ** (0.150 + 0.434 * x - 0.381 * q + 0.012 * f), cool = rho > 3.37 ? 1.133 * rho ** -0.567 : (0.62 / rho) ** (1 / 3), w = Math.max(0, Math.min(1, (T - 3900) / 700)); rs = hot * w + cool * (1 - w); if (!(rs > 0.05 && rs < 20)) rs = null; } if (rs) ms = rho * rs ** 3; }
  const au = o.au || (rs && o.a > 1 ? o.a * rs * SUN.r / AU : null), rp = rs && o.k ? o.k * rs * SUN.r : null;
  return { rs, ms, rho, au, km: au ? au * AU / 1000 : null, jup: rp ? rp / RJ : null, earth: rp ? rp / RE : null, teq: T > 0 && o.a > 1 ? T * Math.sqrt(0.5 / o.a) : null, teff: T || null, inc: o.inc || null, logg: rs && ms ? 4.438 + Math.log10(ms / rs / rs) : null };
}
const CLASS = [[30000, 'O', 'blue'], [10000, 'B', 'blue-white'], [7400, 'A', 'white'], [6000, 'F', 'yellow-white'], [5270, 'G', 'yellow'], [3930, 'K', 'orange'], [0, 'M', 'red']];
export const classOf = T => CLASS.find(c => T >= c[0]);
/* 'G star like the sun', 'small red dwarf (M)' */
export function starWords(f) { if (!f.teff) return ''; const [, c, col] = classOf(f.teff), big = f.logg && f.logg < 3.5 ? ' giant' : f.logg && f.logg < 3.95 && f.teff < 7000 ? ' star' : ''; if (big) return `${col}${big}, type ${c}${big === ' star' ? ', already swelling with age' : ''}`; if (c === 'M') return 'red dwarf, type M'; if (c === 'G') return 'yellow star like the sun, type G'; return `${col} star, type ${c}`; }
export function planetWords(f, period) { const e = f.earth; if (!e) return ''; const hot = f.teq > 1000; return e < 1.25 ? `${hot ? 'hot ' : ''}rocky planet of about Earth’s size` : e < 2 ? `${hot ? 'hot ' : ''}super-Earth` : e < 3.5 ? `${hot ? 'hot ' : ''}planet between Earth and Neptune` : e < 6 ? `${hot ? 'hot ' : ''}planet of about Neptune’s size` : e < 8.5 ? `${hot ? 'hot ' : ''}planet between Neptune and Jupiter` : hot && period < 10 ? 'hot Jupiter, a gas giant very close to its star' : f.teq > 600 ? 'warm gas giant' : 'gas giant'; }
/* colour that the eye would give a star of this temperature, as [r, g, b] (a fit to the Planck curve after T. Helland), a little stronger */
export function colourOf(T = 5800) { const t = Math.max(2300, Math.min(15000, T)) / 100, c = v => Math.max(0, Math.min(255, v)); const r = t <= 66 ? 255 : c(329.7 * (t - 60) ** -0.1332), g = t <= 66 ? c(99.47 * Math.log(t) - 161.12) : c(288.12 * (t - 60) ** -0.0755), b = t >= 66 ? 255 : t <= 19 ? 0 : c(138.52 * Math.log(t - 10) - 305.04), s = 1.35, m = (r + g + b) / 3; return [r, g, b].map(v => c(m + (v - m) * s)); }
/* spectral types of a pair as the catalogue writes them, 'F8V+K2', in words */
export const pairWords = sp => { const L = (sp || '').split('+').slice(0, 2).map(t => { if (/^\(?sd[OB]/.test(t)) return 'a small, very hot star'; const c = /^[(\[]*(?:d|s[dg]|k|h)?([OBAFGKMD])/.exec(t)?.[1]; return !c ? '' : c === 'D' ? 'a white dwarf' : c === 'M' ? /I/.test(t) ? 'a red giant' : 'a red dwarf' : `${c === 'K' ? 'an' : 'a'} ${CLASS.find(q => q[1] === c)[2]} star`; }); return L.every(Boolean) && L.length ? L.join(' and ') : ''; };
