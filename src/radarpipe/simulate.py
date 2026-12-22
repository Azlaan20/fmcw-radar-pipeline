"""Scene description and raw IF-signal synthesis for a TDM-MIMO FMCW radar.

The radar sits at the origin looking along +y. Azimuth is measured from the
boresight (+y) towards +x.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .config import C0, RadarConfig


@dataclass
class Target:
    x: float
    y: float
    vx: float = 0.0
    vy: float = 0.0
    rcs: float = 10.0  # [m^2]
    tid: int = -1  # ground-truth id (-1 = clutter)
    length: float = 0.0  # extent along the heading [m]; 0 = point target
    width: float = 0.0

    @property
    def range(self) -> float:
        return float(np.hypot(self.x, self.y))

    @property
    def azimuth(self) -> float:
        return float(np.arctan2(self.x, self.y))

    @property
    def radial_velocity(self) -> float:
        """Positive = moving away from the radar."""
        r = self.range
        return float((self.x * self.vx + self.y * self.vy) / r) if r > 0 else 0.0

    def step(self, dt: float) -> Target:
        return Target(
            self.x + self.vx * dt, self.y + self.vy * dt, self.vx, self.vy, self.rcs, self.tid, self.length, self.width
        )

    def scatterers(self) -> list[Target]:
        """Split an extended object into point scatterers on its outline.

        A car seen by a 77 GHz radar returns from wheel houses, bumpers and
        mirrors, so it appears as several points. The RCS is shared between them.
        """
        if self.length <= 0:
            return [self]
        speed = np.hypot(self.vx, self.vy)
        heading = np.arctan2(self.vx, self.vy) if speed > 0.1 else 0.0
        hl, hw = self.length / 2, self.width / 2
        local = [(-hw, -hl), (hw, -hl), (-hw, hl), (hw, hl), (0.0, -hl), (0.0, hl), (-hw, 0.0), (hw, 0.0)]
        ca, sa = np.cos(heading), np.sin(heading)
        pts = []
        for lx, ly in local:
            # local frame: y along the heading, x to the right
            gx = self.x + lx * ca + ly * sa
            gy = self.y - lx * sa + ly * ca
            pts.append(Target(gx, gy, self.vx, self.vy, self.rcs / len(local), self.tid))
        return pts


@dataclass
class Scenario:
    """A list of moving targets plus static clutter, advanced frame by frame."""

    targets: list[Target]
    clutter: list[Target] = field(default_factory=list)
    frame_period: float = 0.05

    def frames(self, n_frames: int):
        current = list(self.targets)
        for k in range(n_frames):
            yield k, current, self.clutter
            current = [t.step(self.frame_period) for t in current]


def urban_scenario(seed: int = 0) -> Scenario:
    """Crossing traffic, an oncoming car, a pedestrian and a guard rail."""
    rng = np.random.default_rng(seed)
    targets = [
        Target(-12.0, 25.0, 6.0, 0.0, rcs=15.0, tid=0, length=4.5, width=1.8),  # crossing car
        Target(4.0, 40.0, 0.0, -8.0, rcs=20.0, tid=1, length=4.8, width=1.9),  # oncoming car
        Target(8.0, 12.0, -1.2, 0.3, rcs=1.0, tid=2, length=0.4, width=0.5),  # pedestrian
        Target(-3.0, 18.0, 0.0, 4.0, rcs=8.0, tid=3, length=4.2, width=1.8),  # car driving away
    ]
    rail = [
        Target(9.5 + rng.normal(0, 0.05), y, rcs=0.6)  # guard rail reflections
        for y in np.arange(6.0, 45.0, 1.5)
    ]
    return Scenario(targets, rail)


def received_amplitude(cfg: RadarConfig, rng_m: float, rcs: float) -> float:
    """Radar equation, returned as amplitude relative to unit noise power."""
    lam = cfg.wavelength
    pt = 10 ** ((cfg.tx_power_dbm - 30) / 10)
    g = 10 ** (cfg.antenna_gain_db / 10)
    pr = pt * g * g * lam**2 * rcs / ((4 * np.pi) ** 3 * max(rng_m, 0.5) ** 4)
    pn = 10 ** ((cfg.noise_power_dbm - 30) / 10)
    return float(np.sqrt(pr / pn))


def synthesize_frame(
    cfg: RadarConfig, scatterers: list[Target], rng: np.random.Generator, coherent: bool = False
) -> np.ndarray:
    """Return the raw IF cube with shape (n_virtual, n_chirps, n_samples).

    Virtual channel index = tx * n_rx + rx. The model includes the beat
    frequency, the Doppler phase progression (including the extra phase each
    TX picks up from its time offset inside the TDM cycle) and the array phase
    for a lambda/2 virtual ULA. Noise has unit power per complex sample.
    ``coherent`` keeps the phase of each point from frame to frame, as a sensor with a stable oscillator does. By default
    every frame has a new random phase.
    """
    lam = cfg.wavelength
    t = np.arange(cfg.n_samples) / cfg.fs  # fast time
    m = np.arange(cfg.n_chirps)  # slow time (per TX)
    tx = np.repeat(np.arange(cfg.n_tx), cfg.n_rx)  # TX index per virtual channel
    v_idx = np.arange(cfg.n_virtual)

    cube = np.zeros((cfg.n_virtual, cfg.n_chirps, cfg.n_samples), dtype=np.complex128)
    points = [p for obj in scatterers for p in obj.scatterers()]
    for s in points:
        r, vr, az = s.range, s.radial_velocity, s.azimuth
        if r > cfg.max_range * 0.98:
            continue
        a = received_amplitude(cfg, r, s.rcs)
        fb = 2 * cfg.slope * r / C0
        fast = np.exp(1j * 2 * np.pi * fb * t)  # (S,)
        slow_time = m[None, :] * cfg.tdm_period + tx[:, None] * cfg.chirp_period  # (V, M)
        slow = np.exp(1j * 4 * np.pi * vr * slow_time / lam)
        spatial = np.exp(1j * np.pi * v_idx * np.sin(az))  # (V,)
        phase0 = np.exp(1j * (4 * np.pi * r / lam + rng.uniform(0, 2 * np.pi) * (not coherent)))
        cube += a * phase0 * (spatial[:, None, None] * slow[:, :, None] * fast[None, None, :])

    noise = (rng.standard_normal(cube.shape) + 1j * rng.standard_normal(cube.shape)) / np.sqrt(2)
    return cube + noise
