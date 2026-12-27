"""
Instrument model (optical tube + camera) and the pure, side-effect-free
photometry/SNR functions built on top of it.

The flux zero point is empirically calibrated for the Seestar S50 specifically
(community reports: a mag-5.25 star saturates its 12-bit sensor in ~1s).
What saturates is the brightest pixel, and that pixel holds only part of the
starlight (about 18 % on the Seestar): see `peak_fraction`. The zero point is
scaled to other instruments by relative light-collecting power
(aperture^2 x QE) - see `flux_zp_e_s()` - rather than derived from a
from-scratch physical V-band zero point. This keeps Seestar numbers exactly
as calibrated while extending sensibly to larger apertures and different QE.
"""
from dataclasses import dataclass
from math import erf, log, sqrt

import numpy as np


@dataclass
class OTA:
    """Optical tube assembly: aperture + focal length set light-collecting
    area and plate scale, independent of whatever camera it's paired with."""
    name: str
    aperture_mm: float
    focal_length_mm: float
    fwhm_arcsec: float = 3.0   # width of a star image (seeing, optics, focus)

    @property
    def f_ratio(self) -> float:
        return self.focal_length_mm / self.aperture_mm


@dataclass
class Camera:
    """Detector: pixel geometry + noise/QE/full-well characteristics."""
    name: str
    pixel_size_um: float
    full_well_e: float      # electrons
    read_noise_e: float
    dark_current_e_s: float
    qe: float                # quantum efficiency, 0-1
    gain_e_per_adu: float
    bit_depth: int = 16


@dataclass
class Instrument:
    ota: OTA
    camera: Camera
    min_aperture_radius_arcsec: float = 7.178015   # = 3 px on the Seestar

    @property
    def name(self) -> str:
        return f"{self.ota.name} + {self.camera.name}"

    @property
    def pixel_scale_arcsec(self) -> float:
        return (self.camera.pixel_size_um * 1e-3 / self.ota.focal_length_mm) * (180 / np.pi * 3600)

    @property
    def photometric_aperture_radius_arcsec(self) -> float:
        return max(self.min_aperture_radius_arcsec, 1.4 * self.ota.fwhm_arcsec)

    @property
    def peak_fraction(self) -> float:
        """Share of a star's light that falls on its brightest pixel (round Gaussian star image)."""
        return erf(sqrt(log(2)) * self.pixel_scale_arcsec / self.ota.fwhm_arcsec) ** 2

    @property
    def enclosed_fraction(self) -> float:
        """Share of a star's light inside the photometric aperture."""
        return 1 - 2 ** (-4 * (self.photometric_aperture_radius_arcsec / self.ota.fwhm_arcsec) ** 2)

    @property
    def aperture_radius_px(self) -> float:
        return self.photometric_aperture_radius_arcsec / self.pixel_scale_arcsec

    @property
    def n_pix(self) -> float:
        return np.pi * self.aperture_radius_px ** 2


# =============================================================================
# Seestar S50 / Sony IMX462 - the reference instrument
# =============================================================================
SEESTAR_OTA = OTA(name="Seestar S50", aperture_mm=50.0, focal_length_mm=250.0, fwhm_arcsec=5.0)
SEESTAR_CAMERA = Camera(
    name="Sony IMX462", pixel_size_um=2.9,
    full_well_e=3855 * 1.5,   # SATURATION_ADU (12-bit) * GAIN_E_PER_ADU
    read_noise_e=3.0, dark_current_e_s=0.1, qe=0.8, gain_e_per_adu=1.5, bit_depth=12,
)
SEESTAR = Instrument(ota=SEESTAR_OTA, camera=SEESTAR_CAMERA)

_SEESTAR_SAT_MAG_1S = 5.25   # empirical: mag at which the Seestar saturates in a 1s exposure
_SEESTAR_FLUX_ZP_E_S = SEESTAR_CAMERA.full_well_e / SEESTAR.peak_fraction / 10 ** (-0.4 * _SEESTAR_SAT_MAG_1S)


def flux_zp_e_s(instrument: Instrument = SEESTAR) -> float:
    """Zero-point flux (e-/s for a mag-0 star), scaled from the Seestar's
    empirical calibration by relative light-collecting power (aperture^2 x QE)."""
    power_ratio = (instrument.ota.aperture_mm ** 2 * instrument.camera.qe) / \
                  (SEESTAR_OTA.aperture_mm ** 2 * SEESTAR_CAMERA.qe)
    return _SEESTAR_FLUX_ZP_E_S * power_ratio


# =============================================================================
# Saturation / exposure
# =============================================================================
SEESTAR_EXPOSURES_S = (60, 30, 20, 10, 2)   # fixed choices of the Seestar app (firmware of December 2025: 2 to 60 s)


def calculate_max_exposure(magnitude, instrument: Instrument = SEESTAR, safety_factor: float = 0.8,
                           sky_mag_arcsec2: float = 20.5):
    """Maximum exposure time (s) before the brightest pixel of a star of `magnitude`,
    sky and dark current included, reaches `safety_factor` of full well (default: 80%)."""
    target_e = instrument.camera.full_well_e * safety_factor
    return target_e / (star_flux(magnitude, instrument) * instrument.peak_fraction
                       + sky_flux_per_pix(sky_mag_arcsec2, instrument) + instrument.camera.dark_current_e_s)


def choose_exposure(magnitude, instrument: Instrument = SEESTAR, sky_mag_arcsec2: float = 20.5, longest: float = 60.0):
    """Exposure (s) that stays below 80% of full well, and whether the star saturates even so."""
    t_max = calculate_max_exposure(magnitude, instrument, sky_mag_arcsec2=sky_mag_arcsec2)
    if instrument.ota is SEESTAR_OTA and instrument.camera is SEESTAR_CAMERA:
        fits = [t for t in SEESTAR_EXPOSURES_S if t <= min(t_max, longest)]
        return (float(fits[0]), False) if fits else (float(SEESTAR_EXPOSURES_S[-1]), True)
    t = min(t_max, longest)
    return float(max(0.1, np.floor(t) if t >= 1 else t)), bool(t_max < 0.1)


def calculate_saturation_magnitude(exposure_time_s, instrument: Instrument = SEESTAR,
                                    safety_factor: float = 1.0):
    """Approximate magnitude at which a star reaches `safety_factor` of full
    well (default 100% = true saturation) in a given exposure time."""
    target_e = instrument.camera.full_well_e * safety_factor
    return -2.5 * np.log10(target_e / (flux_zp_e_s(instrument) * instrument.peak_fraction * exposure_time_s))


# =============================================================================
# Magnitude <-> depth conversions
# =============================================================================
def transit_depth_to_magnitude(depth_frac):
    """Fractional transit depth -> magnitude change (positive = fainter)."""
    return -2.5 * np.log10(1 - depth_frac)


def magnitude_to_transit_depth(mag_change):
    """Magnitude change -> fractional depth (0 to 1)."""
    return 1 - 10 ** (-mag_change / 2.5)


# =============================================================================
# SNR
# =============================================================================
def signal_to_noise(flux_electrons, read_noise=3.0, dark_current=0.1):
    """SNR for a given signal in electrons (simple point-source model)."""
    noise_electrons = np.sqrt(flux_electrons + read_noise ** 2)
    return flux_electrons / noise_electrons


def required_flux_for_snr(snr_target, read_noise=3.0):
    """Signal (electrons) required to reach a target SNR."""
    a = 1
    b = -snr_target ** 2
    c = -snr_target ** 2 * read_noise ** 2
    flux = (-b + np.sqrt(b ** 2 - 4 * a * c)) / (2 * a)
    return flux


def star_flux(mag, instrument: Instrument = SEESTAR):
    """Star flux in e-/s."""
    return flux_zp_e_s(instrument) * 10 ** (-0.4 * mag)


def sky_flux_per_pix(sky_mag_arcsec2, instrument: Instrument = SEESTAR):
    """Sky background in e-/pix/s given surface brightness in mag/arcsec^2."""
    return flux_zp_e_s(instrument) * 10 ** (-0.4 * sky_mag_arcsec2) * instrument.pixel_scale_arcsec ** 2


def scintillation(exposure_s, instrument: Instrument = SEESTAR, airmass=1.3, height_m=100.0):
    """Relative error from the twinkling of the star (Young's formula)."""
    return (0.09 * (instrument.ota.aperture_mm / 10) ** (-2 / 3) * airmass ** 1.75
            / np.sqrt(2 * np.asarray(exposure_s, float)) * np.exp(-height_m / 8000))


def snr_full(mag, exposure_s, sky_mag_arcsec2=20.5, instrument: Instrument = SEESTAR, airmass=None, height_m=100.0):
    """Full aperture-photometry SNR including sky, dark, and read noise.
    With an airmass, the twinkling of the star is included as well."""
    S = star_flux(mag, instrument) * exposure_s * instrument.enclosed_fraction
    B = sky_flux_per_pix(sky_mag_arcsec2, instrument) * exposure_s
    D = instrument.camera.dark_current_e_s * exposure_s
    noise_sq = S + instrument.n_pix * (B + D + instrument.camera.read_noise_e ** 2)
    if airmass is not None:
        noise_sq = noise_sq + (S * scintillation(exposure_s, instrument, airmass, height_m)) ** 2
    return S / np.sqrt(noise_sq)
