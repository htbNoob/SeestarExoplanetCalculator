# Seestar Exoplanet Calculator

Which planet transits and star eclipses can your telescope catch tonight, and how clearly will you see them? Built around the **ZWO Seestar S50**, with presets for larger telescopes.

**Open the web app: https://htbnoob.github.io/SeestarExoplanetCalculator/**

![The night at a glance](docs/preview.jpg)

![The planner](docs/planner.jpg)

It runs completely in the browser, on computers, tablets and phones. Nothing to install, no server, no account.

| Tool | What it does |
|------|--------------|
| **Tonight** | A picture of your night from sunset to sunrise with twilight, moon, clouds and the height of every candidate. Below it the ranked planet transits or eclipsing binaries with start, middle and end in local time, the expected light curve, and a calendar entry |
| **Planner** | One exoplanet or eclipsing binary over a month up to a year: a map of dates and hours that shows how high the star stands and marks every transit. Click a night for its course, the expected light curve, and a sky map with constellations, moon and planets. All dates can go to your calendar. Each object has its own link to share |
| **Seen from Earth** | Part of every planet: the star in its colour and the planet to scale on its path, with the brightness below, to play or to drag. A second view shows the whole orbit. With it come the type of the star, the size of the planet, its distance to the star and its heat |
| **Your data** | Opens the table that the Seestar app exports after a photometry run, finds out which star it is, fits a curve and gives the time of the maximum, eclipse or transit with its error. Writes files for the AAVSO |
| **Light curve** | Simulates the measurement of one transit, for any of about 760 planets or your own values, and shows where the noise comes from |
| **Signal to noise** | How precisely you can measure a star, by exposure, brightness and sky |
| **Method** | The method, its limits and the sources |

Three colour schemes: dusk, day, and night vision (red only).

## Observing place

Choose *another place…* in the list of places and type an **observatory code** of the Minor Planet Center (`B01`, `309`, `K88`), the **name of an observatory**, or a **town**. About 2,700 observatories with height and time zone are in `docs/data/observatories.json`. Towns are looked up at Open-Meteo. The last twelve places stay in the list. How dark the sky is there is only guessed, from the height of an observatory or the size of a town, and can be changed under *All settings*.

## Size of star and planet

A transit shows the planet only as a share of its star. The true sizes follow from the mean density of the star (period and width of the orbit, Kepler's third law), its temperature and its metal content, with the formula of [Enoch and others 2010](https://doi.org/10.1051/0004-6361/201014326). Red dwarfs get a power law in density. Checked with 15 well studied planets from TRAPPIST-1 b to KELT-9 b: 12 star radii within 4 % of the published ones, all within 11 %. Planets that the Android app takes from the NASA archive come with a measured star radius.

The picture uses the same numbers as the light curve. For the planets of the list, the speed of the planet across the star agrees with its orbit (median ratio 0.997).

## Your data: measuring the time of an event

The calculations of [VarFit](https://github.com/htbNoob/VarFit), the Kotlin app, in JavaScript. Files stay in the browser. Only the name or position of the star goes to the AAVSO, and only when you press "Look up".

- **From VarFit:** reading Seestar and other CSV files, limits for signal to noise, comparison stars and errors, averaging, conversion to HJD and BJD, air mass, 15 curves (polynomials, repeating waves with up to 6 terms, bell curve, eclipse profile of Mikulášek, trapezoid, planet with limb darkening), values held fixed or limited, comparison of all curves, χ² map of two values, period search, Kwee and van Woerden, difference to the catalogue, AAVSO Extended and Exoplanet files, fit report
- **New here:**
  - Several nights in one fit. Each night gets its own small shift in brightness, and single events repeat with the known period. The period search allows for the shifts too and names rival periods
  - Curves are compared without trusting the size of the errors in the file, which are often twice too large. VarFit's ranking underrates the differences then
  - "Check the error" repeats the fit 300 times with the real deviations shuffled and moved along, because slow drifts make errors larger than a fit says
  - A list of the times you kept, a picture of how early or late the star runs, and a new period from three times on
  - The star is recognised by its position from the page's own lists, without a network
  - Outliers can be left out with one button, a part of the night is chosen by dragging across the picture
  - The air mass can be fitted for every single dip or peak. Averages over minutes are compared with the average of the curve

Checked against VarFit's own tests, scipy (all curves: same χ², errors equal within 0.1 %), astropy (times within a second, periodogram to 5e-10) and 40 simulated transits (the times scatter as the errors say).

## How the web app is built

Plain HTML, CSS and JavaScript in `docs/`, served by GitHub Pages. No build step, no libraries. To try it locally, run `python -m http.server` in `docs/` and open `http://localhost:8000`.

| File | Contents |
|------|----------|
| `docs/js/photometry.js` | Telescopes, cameras, exposure, noise, moonlight |
| `docs/js/transit.js` | Light curves of transits and eclipses |
| `docs/js/sky.js` | Sun, moon, twilight, heights, conversion of catalogue times to times on Earth |
| `docs/js/search.js` | Finds and ranks the events of a night |
| `docs/js/planner.js`, `docs/js/starmap.js` | Name search, season map, sky map, places of the planets |
| `docs/js/fit/*.js`, `docs/js/yourdata.js` | "Your data": files and time systems, curves, fitting, AAVSO files, and the page for them |
| `docs/js/facts.js`, `docs/js/view.js` | Sizes, distance and temperature, words for them, and the picture of the transit |
| `docs/js/places.js` | Search for the observing place |
| `docs/js/draw.js`, `docs/js/app.js` | Charts and page |
| `docs/js/native.js`, `applists.js`, `menus.js`, `docs/css/app.css` | The same pages inside the [Android app](https://github.com/htbNoob/SeestarExoplanetCalculatorAndroidApp): saving and sharing, lists from the NASA archive, buttons with menus, phone layout. Add `?app` to the address to see that layout in a browser |
| `docs/data/*.json` | Star lists and observatories |
| `scripts/update_catalogues.py` | Fetches the star lists. A GitHub job runs it every Monday (`.github/workflows/catalogues.yml`) |

**Data:** transit times from [ExoClock](https://www.exoclock.space) (CC BY 4.0), eclipsing binaries from the [AAVSO VSX](https://www.aavso.org/vsx/) through VizieR (all down to magnitude 12.5, those with a variable star name down to 15.5, pairs with a white dwarf or hot subdwarf down to 17.5; any other star can be looked up by name, live), eclipse times from the [Kraków ephemerides](https://www.as.up.krakow.pl/ephem/) (J. M. Kreiner 2004, Acta Astronomica 54, 207), stars and constellations from [d3-celestial](https://github.com/ofrohn/d3-celestial) (BSD), star field pictures from the Digitized Sky Survey through [CDS](https://alasky.cds.unistra.fr), weather and towns from [Open-Meteo](https://open-meteo.com) (CC BY 4.0), observatory codes from the [Minor Planet Center](https://www.minorplanetcenter.net/iau/lists/ObsCodes.html). When one VizieR server is down, the job asks the next, and keeps the old list if none answers. GitHub does not run scheduled jobs in a repository without any activity for 60 days. If the date under the list gets old, start "Update star catalogues" once under *Actions*.

**TESS candidates:** the NASA archive does not answer GitHub's computers, so the web app has no unconfirmed candidates. Run `python scripts/update_catalogues.py` on your own computer and commit `docs/data/toi.json`, and a switch for them appears.

**Setting it up in a fork:** *Settings > Pages > Deploy from a branch*, branch `main`, folder `/docs`.

---

# The Python app

The original Streamlit app is still here and uses the same formulas. For the same night both apps find the same events, with times within 3 seconds.

## Requirements

```
streamlit
numpy
matplotlib
astropy
requests
```

Install with:

```bash
pip install -r requirements.txt
```

## Running the app

```bash
streamlit run app.py
```

This opens the app in your browser (default `http://localhost:8501`). Use the sidebar to switch between the four tools below. Stop it with `Ctrl+C`.

## The four tools

### 1. SNR Explorer
SNR as a function of exposure time, star magnitude, and sky brightness, for the selected instrument's aperture-photometry model (shot noise, sky background, dark current, read noise). Three linked panels, each with adjustable overlay values.

### 2. Light Curve Simulator
Simulates a single-target transit light curve: limb-darkened stellar disk, per-frame photon noise, binned overlay, residuals panel, and a stellar-disk diagram showing the planet's path. Inputs: star magnitude, Rp/Rs, impact parameter, T₁₄, limb-darkening coefficients, exposure time, sky brightness, observation window, bin width, and random seed.

Includes presets for twelve targets, from hot Jupiters such as HAT-P-32 b and HD 189733 b to small planets such as GJ 1214 b and TRAPPIST-1 b.

### 3. Tonight's Best Observable Transits
Queries the [NASA Exoplanet Archive TAP service](https://exoplanetarchive.ipac.caltech.edu/TAP/sync) live (no API key needed), filters by your site's altitude/magnitude/depth constraints, and ranks candidates by depth × SNR × sky coverage × altitude. Plots simulated light curves for the top hits.

Optionally include **unverified TOI candidates** (TESS Objects of Interest — the same catalog ExoFOP-TESS serves) alongside confirmed planets via a checkbox. These are flagged separately in the results table and plot titles, since their transit parameters are less certain and some will turn out to be false positives.

### 4. Tonight's Best Eclipsing Binaries & Compact-Object Systems
Ranks the eclipsing binaries of the [AAVSO VSX](https://www.aavso.org/vsx/) for your site and plots eclipse models. By default it reads the list in `docs/data/binaries.json`, which covers the whole sky down to magnitude 12.5. Optionally it asks VSX live, which also finds fainter stars but takes 1-2 minutes and only covers the sky around the zenith at the middle of the night. A few pairs with a white dwarf or hot subdwarf are included as well.

### Observer site & local time
Pages 3 & 4 share a site form (name, latitude, longitude, elevation, IANA timezone e.g. `Europe/Berlin`) persisted across both pages. Pick a preset observatory from the dropdown, or choose **Manual (custom location)** to type in your own coordinates:

| Preset | Lat, Lon | Elevation | Timezone | Sky brightness |
|--------|----------|-----------|----------|----------------|
| Frankfurt am Main, Germany | 50.0853, 8.5822 | 100 m | Europe/Berlin | 18.0 mag/arcsec² |
| Taunus Observatory (Kleiner Feldberg) | 50.2217, 8.4458 | 826 m | Europe/Berlin | 20.8 mag/arcsec² (Bortle 4) |
| Teide Observatory, Tenerife | 28.3000, −16.5097 | 2390 m | Atlantic/Canary | 21.59 mag/arcsec² (Bortle 4) |
| Madrona Peak Observatory | 29.8442, −99.3558 | 379 m | America/Chicago | 21.89 mag/arcsec² (Bortle 2) |

Selecting a preset also prefills the "sky brightness" field on the transits/EB pages with that site's typical value — it stays editable, since actual conditions (moon phase, haze) vary night to night.

"Tonight's dark window" is computed as the time the sun is below −12° (nautical twilight) at your site, shown in both UTC and your local timezone.

### Weather forecast
Both "tonight" pages fetch an hourly cloud cover / precipitation probability / temperature / dew point / wind speed forecast for your site from [Open-Meteo](https://open-meteo.com) (free, no API key) and summarize it over just the dark-window hours: a Good/Fair/Poor rating (based on mean cloud cover and precipitation probability) plus a two-panel forecast chart with the dark window shaded. Cached for 30 minutes per site. If the service does not answer, the page says so and goes on.

Light pollution is still a manual input (the "sky brightness" field) — there's no equivalent free live API for that; it would require bundling a static VIIRS-derived raster dataset, which is a bigger addition than this app currently needs.

## Instrument model

Every page has an **Instrument** picker: pick an optical tube (aperture + focal length) and a camera (pixel size, full well, read noise, dark current, QE) independently, mix and match. The Seestar S50 is the reference: a star of magnitude 5.25 fills its **brightest pixel** in about 1 s. That pixel holds about 18 % of the starlight (star images 5″ wide), the rest falls beside it. Other instruments are scaled by light-collecting power (aperture² × QE), and their own pixel size and star size decide when they saturate. See `flux_zp_e_s()` and `peak_fraction` in `seestar_core.py`.

**Optical tubes:**

| Preset | Aperture | Focal length | f-ratio |
|--------|----------|--------------|---------|
| Seestar S50 | 50 mm | 250 mm | f/5 |
| Taunus Westkuppel (PlaneWave CDK12.5) | 317.5 mm | 2531 mm | f/8 |
| Taunus Ostkuppel 60cm, primary focus | 600 mm | 2000 mm | f/3.3 |
| Taunus Ostkuppel 60cm, secondary focus | 600 mm | 6000 mm | f/10 |
| MPO61 RCOS 610 (24") | 609.6 mm | 4814 mm | f/7.9 |

**Cameras:**

| Preset | Pixel size | Full well | Read noise | QE | Notes |
|--------|-----------|-----------|------------|-----|-------|
| Seestar Sony IMX462 | 2.9 µm | 5783 e⁻ | 3.0 e⁻ | 80% | Reference calibration |
| Atik 383L+ (KAF-8300 CCD) | 5.4 µm | 25500 e⁻ | 8.5 e⁻ | 50% | Dark current & gain estimated |
| Moravian C3-61000 (Sony IMX455 CMOS) | 3.76 µm | 50000 e⁻ | 2.0 e⁻ | 85% | Dark current & gain estimated |
| QHY461PH (MPO61) | 3.76 µm | 75600 e⁻ | 3.5 e⁻ (est.) | 85% (est.) | Full well & gain from MPO61's own config; read noise/QE/dark current estimated from QHYCCD literature |

Values not published directly in the source spec sheets (dark current for both Taunus cameras; gain for Atik/Moravian; read noise/QE/dark current for the QHY461PH) are estimated and flagged in `app.py`'s `CAMERA_PRESETS` comments — worth confirming against your own calibration frames if precision matters.

**Not modeled:** per-filter photometry (all instruments share the single V-band-proxy zero point the Seestar was calibrated on — swapping the camera/aperture changes signal levels correctly, but not filter response), and sensor binning (e.g. MPO61 commonly runs 2×2 binned — pick the native pixel size and mentally adjust, or ask for binning support as a follow-up).

## Sky brightness guide

Used for the "sky brightness" inputs throughout the app:

| Value (mag/arcsec²) | Bortle class | Typical location |
|----------------------|---------------|-------------------|
| 17.0 | 9 | Inner city |
| 18.5 | 7 | Suburban |
| 20.5 | 4–5 | Rural / suburban border |
| 21.7 | 1–2 | Truly dark site |

## Code layout

| File | Contents |
|------|----------|
| `app.py` | Streamlit UI — page routing, forms, cached network calls |
| `seestar_core.py` | OTA/Camera/Instrument model + pure physics functions (saturation, SNR, mag↔depth conversions) — no I/O |
| `seestar_model.py` | Exact transit light curve with limb darkening |
| `seestar_site.py` | Observer site, tonight's dark-window computation, UTC↔local time formatting, catalogue time → time on Earth |
| `seestar_snr.py` | SNR overview plot |
| `seestar_lightcurve.py` | Single-target transit simulator |
| `seestar_transits.py` | NASA Exoplanet Archive query (confirmed planets + TOI candidates), ranking, and plotting |
| `seestar_eb.py` | Stored star list, live VSX query, compact-object list, ranking, and plotting |
| `seestar_weather.py` | Open-Meteo forecast fetch, dark-window summary/rating, forecast plot |

## License

MIT
