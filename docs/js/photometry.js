/* Telescope, camera and noise. Same model as seestar_core.py.

   The zero point rests on one observation: with a Seestar S50 a star of magnitude 5.25 fills a pixel in about one second.
   What fills up is the brightest pixel, and that pixel holds only a part of the starlight. The rest falls next to it. */
export const OTAS = {
  s50: { name: 'Seestar S50', aperture: 50, focal: 250, fwhm: 5 },
  cdk: { name: 'Taunus Westkuppel, PlaneWave CDK12.5', aperture: 317.5, focal: 2531, fwhm: 3 },
  t60p: { name: 'Taunus Ostkuppel 60 cm, primary focus', aperture: 600, focal: 2000, fwhm: 3 },
  t60s: { name: 'Taunus Ostkuppel 60 cm, secondary focus', aperture: 600, focal: 6000, fwhm: 3 },
  mpo: { name: 'MPO61, RCOS 610 (24″)', aperture: 609.6, focal: 4814, fwhm: 2.5 },
};
export const CAMERAS = {
  imx462: { name: 'Seestar, Sony IMX462', pixel: 2.9, fullWell: 3855 * 1.5, read: 3.0, dark: 0.1, qe: 0.8 },
  atik: { name: 'Atik 383L+ (KAF-8300)', pixel: 5.4, fullWell: 25500, read: 8.5, dark: 0.02, qe: 0.5 },
  c3: { name: 'Moravian C3-61000 (IMX455)', pixel: 3.76, fullWell: 50000, read: 2.0, dark: 0.001, qe: 0.85 },
  qhy: { name: 'QHY461PH (MPO61)', pixel: 3.76, fullWell: 75600, read: 3.5, dark: 0.0005, qe: 0.85 },
};
export const MMAG = 2500 / Math.LN10; // small relative flux change to millimagnitudes: 1085.7
const SAT_MAG_1S = 5.25;
// error function, Abramowitz and Stegun 7.1.26, good to 1.5e-7
const erf = x => { const t = 1 / (1 + 0.3275911 * Math.abs(x)), y = 1 - ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x); return x < 0 ? -y : y; };
/* share of the light of a round Gaussian star image that lands in a pixel centred on it */
export const peakFraction = (scale, fwhm) => { const e = erf(Math.sqrt(Math.LN2) * scale / fwhm); return e * e; };
export function instrument(ota, cam, fwhm) {
  const o = OTAS[ota], c = CAMERAS[cam], f = fwhm || o.fwhm, scale = c.pixel * 1e-3 / o.focal * 206264.806, radius = Math.max(7.178015, 1.4 * f);
  const ref = CAMERAS.imx462, rs = ref.pixel * 1e-3 / OTAS.s50.focal * 206264.806;
  const zp = ref.fullWell / peakFraction(rs, OTAS.s50.fwhm) * 10 ** (0.4 * SAT_MAG_1S) * (o.aperture ** 2 * c.qe) / (OTAS.s50.aperture ** 2 * ref.qe);
  return { ota, cam, o, c, fwhm: f, scale, radius, npix: Math.PI * (radius / scale) ** 2, inside: 1 - 2 ** (-4 * (radius / f) ** 2), peak: peakFraction(scale, f), zp, ratio: o.focal / o.aperture, seestar: ota === 's50' && cam === 'imx462', name: `${o.name} with ${c.name.split(',').pop().replace(/ \(.*/, '').trim()}` };
}
export const starFlux = (I, mag) => I.zp * 10 ** (-0.4 * mag); // electrons per second, whole star
export const skyFlux = (I, sky) => I.zp * 10 ** (-0.4 * sky) * I.scale ** 2; // electrons per second and pixel
/* Longest exposure before the brightest pixel reaches `fill` of its capacity, sky and dark current included */
export const maxExposure = (I, mag, sky = 20.5, fill = 0.8) => I.c.fullWell * fill / (starFlux(I, mag) * I.peak + skyFlux(I, sky) + I.c.dark);
export const saturationMag = (I, t, sky = 20.5, fill = 1) => { const f = I.c.fullWell * fill / t - skyFlux(I, sky) - I.c.dark; return f > 0 ? -2.5 * Math.log10(f / (I.zp * I.peak)) : Infinity; };
/* Scintillation, the twinkling of the star, as a relative error. Young's formula: aperture in cm, height of the site in m */
export const scintillation = (I, t, airmass = 1.3, height = 100) => 0.09 * (I.o.aperture / 10) ** (-2 / 3) * airmass ** 1.75 / Math.sqrt(2 * t) * Math.exp(-height / 8000);
/* Relative error of one exposure and its parts */
export function noise(I, mag, t, sky, air) {
  const S = starFlux(I, mag) * t * I.inside, B = skyFlux(I, sky) * t * I.npix, D = I.c.dark * t * I.npix, R = I.npix * I.c.read ** 2, sc = air ? scintillation(I, t, air.airmass, air.height) : 0;
  const parts = { star: Math.sqrt(S) / S, sky: Math.sqrt(B) / S, camera: Math.sqrt(D + R) / S, air: sc };
  return { S, sigma: Math.hypot(parts.star, parts.sky, parts.camera, parts.air), parts };
}
export const snr = (I, mag, t, sky, air) => 1 / noise(I, mag, t, sky, air).sigma;
/* The Seestar app offers fixed exposure times, other cameras take any. over: the star saturates even in the shortest exposure */
export const STEPS = [60, 30, 20, 10, 2];
export function chooseExposure(I, mag, sky, longest = 60) {
  const max = maxExposure(I, mag, sky); if (I.seestar) { const t = STEPS.find(x => x <= max && x <= longest); return { t: t || 2, over: !t, max }; }
  const m = Math.min(max, longest); return { t: Math.max(0.1, m >= 1 ? Math.floor(m) : m), over: max < 0.1, max };
}
/* Moonlight, Krisciunas and Schaefer (1991). Angles in degrees, phase 0 at full moon. Returns the darker or brighter sky in mag per square arcsecond */
export function moonlitSky(base, moonAlt, moonPhase, sep, alt, k = 0.25) { if (moonAlt <= 0) return base; const r = Math.PI / 180, X = z => 1 / Math.sqrt(1 - 0.96 * Math.sin(z * r) ** 2), I = 10 ** (-0.4 * (3.84 + 0.026 * moonPhase + 4e-9 * moonPhase ** 4)), s = Math.max(5, sep), f = 10 ** 5.36 * (1.06 + Math.cos(s * r) ** 2) + 10 ** (6.15 - s / 40); const Bm = f * I * 10 ** (-0.4 * k * X(90 - moonAlt)) * (1 - 10 ** (-0.4 * k * X(90 - alt))), nl = v => 34.08 * Math.exp(20.7233 - 0.92104 * v); return (20.7233 - Math.log((nl(base) + Bm) / 34.08)) / 0.92104; }
