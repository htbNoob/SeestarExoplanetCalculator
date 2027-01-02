/* What differs between the web page and the Android app. In the app, MainActivity.java offers window.NativeApp. */
export const app = globalThis.NativeApp || null;
const base64 = async blob => { const b = new Uint8Array(await blob.arrayBuffer()); let s = ''; for (let i = 0; i < b.length; i += 32768) s += String.fromCharCode(...b.subarray(i, i + 32768)); return btoa(s); };
/* save a file: a download in the browser, the phone's own dialog in the app */
export async function saveFile(name, data, type = 'text/plain') {
  const blob = data instanceof Blob ? data : new Blob([data], { type }); if (app) { app.save(name, type, await base64(blob)); return; }
  const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name; a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 5000);
}
/* hand a file to another program. Only offered where that works */
export const canShare = !!app || !!(navigator.canShare && matchMedia('(pointer:coarse)').matches);
export async function shareFile(name, data, type = 'text/plain') { const blob = data instanceof Blob ? data : new Blob([data], { type }); if (app) { app.share(name, type, await base64(blob)); return; } const f = new File([blob], name, { type }); if (navigator.canShare?.({ files: [f] })) await navigator.share({ files: [f] }).catch(() => {}); else saveFile(name, blob, type); }
/* dates for the calendar */
export const toCalendar = (name, text) => app ? app.open(name, 'text/calendar', btoa(unescape(encodeURIComponent(text)))) : saveFile(name, text, 'text/calendar');
