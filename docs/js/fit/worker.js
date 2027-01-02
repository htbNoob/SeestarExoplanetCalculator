/* Long calculations run here, next to the page, so that it stays usable. A new job or a stop ends the old worker. */
import * as E from './engine.js';
import { model, context, begin } from './models.js';
self.onmessage = ({ data: { job, a } }) => {
  let last = 0; const tell = (f, t) => { const n = performance.now(); if (n - last > 60) { last = n; postMessage({ f, t }); } };
  try {
    let out; if (job === 'fit') out = E.fit(model(a.m.id, a.m), a.d, a.p, a.fix, a.lo, a.hi, { scale: a.scale });
    else if (job === 'all') out = E.tryAll(a.d, a.star, a.want, { scale: a.scale, size: a.size }, tell);
    else if (job === 'grid') out = E.grid(model(a.m.id, a.m), a.d, a.p, a.fix, a.lo, a.hi, a.ix, a.iy, a.X, a.Y, a.n, a.profile, tell);
    else if (job === 'period') out = E.periodogram(a.d, a.f0, a.f1, a.n, tell);
    else if (job === 'check') out = E.check(a.r, a.d, a.want, 150, tell);
    else if (job === 'begin') { const c = context(a.d, a.star, a.want); c.search = E.search; const m = model(a.m.id, a.m), b = begin(m, c); out = { ...b, h: m.h }; }
    postMessage({ out });
  } catch (e) { postMessage({ error: e.message }); }
};
