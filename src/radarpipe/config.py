"""Radar front-end parameters and the quantities derived from them."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

C0 = 299_792_458.0  # speed of light [m/s]


@dataclass(frozen=True)
class RadarConfig:
    """77 GHz TDM-MIMO FMCW radar, roughly in the class of automotive corner radars.

    Defaults give ~0.2 m range resolution, ~50 m max range and ~+/-12 m/s
    unambiguous velocity with a 2 TX x 4 RX virtual array (8 elements, lambda/2).
    """

    fc: float = 77e9  # carrier frequency [Hz]
    slope: float = 30e12  # chirp slope [Hz/s]
    fs: float = 10e6  # ADC sample rate [Hz]
    n_samples: int = 256  # ADC samples per chirp
    chirp_period: float = 40e-6  # ramp + idle time of one chirp [s]
    n_chirps: int = 128  # chirps per TX in one frame
    n_tx: int = 2
    n_rx: int = 4
    noise_power_dbm: float = -90.0  # receiver noise power per complex sample
    tx_power_dbm: float = 12.0
    antenna_gain_db: float = 10.0
    n_angle_fft: int = 64

    # ---- derived quantities -------------------------------------------------
    @property
    def wavelength(self) -> float:
        return C0 / self.fc

    @property
    def bandwidth(self) -> float:
        """Bandwidth actually covered by the sampled part of the chirp."""
        return self.slope * self.n_samples / self.fs

    @property
    def range_resolution(self) -> float:
        return C0 / (2.0 * self.bandwidth)

    @property
    def max_range(self) -> float:
        # complex (IQ) sampling: beat frequency up to fs
        return self.fs * C0 / (2.0 * self.slope)

    @property
    def tdm_period(self) -> float:
        """Time between two chirps of the same TX in TDM-MIMO."""
        return self.chirp_period * self.n_tx

    @property
    def max_velocity(self) -> float:
        return self.wavelength / (4.0 * self.tdm_period)

    @property
    def velocity_resolution(self) -> float:
        return self.wavelength / (2.0 * self.n_chirps * self.tdm_period)

    @property
    def n_virtual(self) -> int:
        return self.n_tx * self.n_rx

    @property
    def range_axis(self) -> np.ndarray:
        return np.arange(self.n_samples) * self.range_resolution

    @property
    def velocity_axis(self) -> np.ndarray:
        return (np.arange(self.n_chirps) - self.n_chirps // 2) * self.velocity_resolution

    @property
    def angle_axis(self) -> np.ndarray:
        """Azimuth grid [rad] of the zero-padded angle FFT (lambda/2 spacing)."""
        u = (np.arange(self.n_angle_fft) - self.n_angle_fft // 2) * 2.0 / self.n_angle_fft
        return np.arcsin(np.clip(u, -1.0, 1.0))

    def summary(self) -> dict:
        return {
            "range_resolution_m": round(self.range_resolution, 3),
            "max_range_m": round(self.max_range, 1),
            "velocity_resolution_mps": round(self.velocity_resolution, 3),
            "max_velocity_mps": round(self.max_velocity, 2),
            "virtual_elements": self.n_virtual,
        }


@dataclass
class PipelineConfig:
    """Detection / clustering / tracking parameters."""

    cfar_kind: str = "ca"  # "ca" or "os"
    cfar_guard: tuple = (2, 2)  # guard cells (range, doppler)
    cfar_train: tuple = (8, 4)  # training cells (range, doppler)
    pfa: float = 1e-5
    os_rank: float = 0.75  # OS-CFAR rank as a fraction of training cells
    min_range_m: float = 1.0
    dbscan_eps: float = 2.6  # [m] in the (x, y, k*v) space
    dbscan_min_samples: int = 2
    velocity_weight: float = 0.5  # k in the clustering metric
    gate_chi2: float = 9.21  # 99 % gate for 2-D measurement
    confirm_m: int = 3  # M-of-N confirmation
    confirm_n: int = 5
    max_misses: int = 6
    process_noise: float = 2.0  # white-acceleration PSD [m^2/s^3]
    meas_noise: tuple = field(default=(0.6, 0.6))  # std [m] of a cluster centroid in x and y
    vr_noise: float = 1.0  # std [m/s] of the cluster radial velocity (spread over an extended object)
    use_doppler: bool = True  # fuse radial velocity in the tracker (EKF)
    # Options since version 0.4. The defaults keep the behaviour of version 0.3.
    doppler_gate: bool = False  # associate with position and radial velocity instead of position only
    report_misses: int | None = None  # report a track only while it has at most this many misses in a row
    merge_distance: float = 0.0  # [m] two confirmed tracks closer than this ...
    merge_speed: float = 1.5  # [m/s] ... and with a similar velocity ...
    merge_frames: int = 8  # ... for this many frames are one object. The younger one is dropped
    cfar_looks: int = 1  # channels averaged into the CFAR map; 1 = original threshold (METHODOLOGY.md)
    moving_threshold: float | None = None  # [m/s] drop slower points; None = half a Doppler bin, only with MTI
    velocity_ambiguity: float | None = None  # [m/s] full unambiguous span; wraps the Doppler innovation
    # [s] averaging time of the static background. None: subtract the mean of each frame, which also removes objects
    # slower than about one Doppler bin. Needs a sensor whose phase is stable from frame to frame.
    background_time: float | None = None
    # [s] a confirmed track that was slower than hold_speed [m/s] and is no longer detected stays where it is for this
    # time: a person who stops has no Doppler shift and disappears with the background. None: off
    hold_time: float | None = None
    hold_speed: float = 0.5
    single_precision: bool = False  # 32-bit FFTs, about a third faster
