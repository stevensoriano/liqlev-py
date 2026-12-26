"""Axisymmetric tank shapes described by height, area, volume and wall area.

Each shape is a list of heights with the cross-section area A(h) at every
height. Volume is the exact integral of A(h) when the radius is linear in
height or the head is an ellipsoid. Between heights the volume is a cubic whose
slope equals A(h) at both ends, so dV/dh and A(h) are always consistent. The
wetted perimeter is 2*sqrt(pi*A).
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np
from numba import njit

HEAD_INTERVALS = 64
BARREL_INTERVALS = 160


@njit(cache=True, error_model="numpy")
def _interval(x: float, nodes: np.ndarray) -> int:
    low = 0
    high = len(nodes) - 1
    while low < high - 1:
        middle = (low + high) // 2
        if nodes[middle] <= x:
            low = middle
        else:
            high = middle
    return low


@njit(cache=True, error_model="numpy")
def volume_at(h: float, height: np.ndarray, area: np.ndarray, volume: np.ndarray) -> float:
    """Volume below height h."""
    i = _interval(h, height)
    w = height[i + 1] - height[i]
    x = min(max(h, height[0]), height[-1]) - height[i]
    slope = (volume[i + 1] - volume[i]) / w
    c2 = (3.0 * slope - 2.0 * area[i] - area[i + 1]) / w
    c3 = (area[i] + area[i + 1] - 2.0 * slope) / w**2
    return volume[i] + x * (area[i] + x * (c2 + x * c3))


@njit(cache=True, error_model="numpy")
def area_at(h: float, height: np.ndarray, area: np.ndarray, volume: np.ndarray) -> float:
    """Cross-section area at height h, the slope of the volume cubic."""
    i = _interval(h, height)
    w = height[i + 1] - height[i]
    x = min(max(h, height[0]), height[-1]) - height[i]
    slope = (volume[i + 1] - volume[i]) / w
    c2 = (3.0 * slope - 2.0 * area[i] - area[i + 1]) / w
    c3 = (area[i] + area[i + 1] - 2.0 * slope) / w**2
    return max(0.0, area[i] + x * (2.0 * c2 + 3.0 * c3 * x))


@njit(cache=True, error_model="numpy")
def height_at(target: float, height: np.ndarray, area: np.ndarray, volume: np.ndarray) -> float:
    """Height that holds a given volume, by safeguarded Newton iteration."""
    if target <= volume[0]:
        return height[0]
    if target >= volume[-1]:
        return height[-1]
    i = _interval(target, volume)
    low = height[i]
    high = height[i + 1]
    h = low + (high - low) * (target - volume[i]) / (volume[i + 1] - volume[i])
    for _ in range(100):
        error = volume_at(h, height, area, volume) - target
        if error > 0.0:
            high = h
        else:
            low = h
        slope = area_at(h, height, area, volume)
        trial = h - error / slope if slope > 0.0 else low
        if not low < trial < high:
            trial = 0.5 * (low + high)
        if abs(trial - h) <= 1.0e-14 * height[-1]:
            return trial
        h = trial
    return h


@njit(cache=True, error_model="numpy")
def _layer_slopes(area: float, q: float, k3: float) -> tuple[float, float]:
    perimeter = 2.0 * np.sqrt(np.pi * area)
    if perimeter <= 0.0:
        return 0.0, 0.0
    delta = min((1.5 * max(q, 0.0) / perimeter) ** (2.0 / 3.0), area / perimeter)
    return k3 * (area - perimeter * delta), perimeter * delta


@njit(cache=True, error_model="numpy")
def boundary_layer(
    k3: float,
    top: float,
    height: np.ndarray,
    area: np.ndarray,
    volume: np.ndarray,
) -> tuple[float, float, float]:
    """Integrate the wall layer from the bottom to the height top.

    The variable is q = (2/3)*P*delta**1.5, so that K1*q is the vapor volume
    flow. The report's film balance (Eqs. 4-22 and 4-26) becomes
        dq/dZ = K3*(A - P*delta),   dV_BL/dZ = P*delta
    and reduces to Eq. 4-33 for a constant diameter.
    Returns the thickness at the top, the layer volume and q at the top.
    """
    q = 0.0
    v = 0.0
    for i in range(len(height) - 1):
        z = height[i]
        if z >= top:
            break
        s = min(height[i + 1], top) - z
        a0 = area_at(z, height, area, volume)
        am = area_at(z + 0.5 * s, height, area, volume)
        a1 = area_at(z + s, height, area, volume)
        q1, v1 = _layer_slopes(a0, q, k3)
        q2, v2 = _layer_slopes(am, q + 0.5 * s * q1, k3)
        q3, v3 = _layer_slopes(am, q + 0.5 * s * q2, k3)
        q4, v4 = _layer_slopes(a1, q + s * q3, k3)
        q = max(0.0, q + s * (q1 + 2.0 * q2 + 2.0 * q3 + q4) / 6.0)
        v += s * (v1 + 2.0 * v2 + 2.0 * v3 + v4) / 6.0
        # A film cannot be thicker than A/P; limit q to the matching value.
        p1 = 2.0 * np.sqrt(np.pi * a1)
        q = min(q, (2.0 / 3.0) * p1 * (a1 / p1) ** 1.5 if p1 > 0.0 else 0.0)
    a = area_at(top, height, area, volume)
    p = 2.0 * np.sqrt(np.pi * a)
    delta = min((1.5 * q / p) ** (2.0 / 3.0), a / p) if p > 0.0 else 0.0
    return delta, v, q


@dataclass(frozen=True, eq=False)
class TankGeometry:
    """Tabulated axisymmetric tank. Lengths are in feet."""

    name: str
    height_ft: np.ndarray
    area_ft2: np.ndarray
    volume_ft3: np.ndarray
    wall_area_ft2: np.ndarray

    def __post_init__(self) -> None:
        for field in ("height_ft", "area_ft2", "volume_ft3", "wall_area_ft2"):
            values = np.ascontiguousarray(getattr(self, field), dtype=np.float64)
            if values.ndim != 1 or len(values) != len(self.height_ft):
                raise ValueError(f"{field} must be a 1D array like height_ft")
            if not np.all(np.isfinite(values)) or np.any(values < 0.0):
                raise ValueError(f"{field} must be finite and not negative")
            object.__setattr__(self, field, values)
        if len(self.height_ft) < 3 or np.any(np.diff(self.height_ft) <= 0.0):
            raise ValueError("height_ft needs at least 3 increasing values")
        if np.any(np.diff(self.volume_ft3) <= 0.0) or np.any(np.diff(self.wall_area_ft2) < 0.0):
            raise ValueError("volume and wall area must increase with height")
        if self.height_ft[0] != 0.0 or self.volume_ft3[0] != 0.0:
            raise ValueError("height and volume must start at zero")

    @property
    def total_height_ft(self) -> float:
        return float(self.height_ft[-1])

    @property
    def total_volume_ft3(self) -> float:
        return float(self.volume_ft3[-1])

    def volume(self, h_ft: float) -> float:
        """Volume below h_ft."""
        self._check_height(h_ft)
        return float(volume_at(h_ft, self.height_ft, self.area_ft2, self.volume_ft3))

    def area(self, h_ft: float) -> float:
        """Cross-section area at h_ft."""
        self._check_height(h_ft)
        return float(area_at(h_ft, self.height_ft, self.area_ft2, self.volume_ft3))

    def wall_area(self, h_ft: float) -> float:
        """Curved wall area below h_ft. A flat bottom is not counted."""
        self._check_height(h_ft)
        return float(np.interp(h_ft, self.height_ft, self.wall_area_ft2))

    def height(self, volume_ft3: float) -> float:
        """Height that holds volume_ft3."""
        if not 0.0 <= volume_ft3 <= self.total_volume_ft3:
            raise ValueError("volume is outside the tank")
        return float(height_at(volume_ft3, self.height_ft, self.area_ft2, self.volume_ft3))

    def _check_height(self, h_ft: float) -> None:
        if not 0.0 <= h_ft <= self.total_height_ft:
            raise ValueError("height is outside the tank")


def _build(name: str, nodes: np.ndarray, radius: Callable[[np.ndarray], np.ndarray]) -> TankGeometry:
    r = radius(nodes)
    middle = radius(0.5 * (nodes[:-1] + nodes[1:]))
    dz = np.diff(nodes)
    area = np.pi * r**2
    slices = dz * np.pi * (r[:-1] ** 2 + 4.0 * middle**2 + r[1:] ** 2) / 6.0
    bands = np.pi * (r[:-1] + r[1:]) * np.hypot(dz, np.diff(r))
    return TankGeometry(
        name,
        nodes,
        area,
        np.concatenate(([0.0], np.cumsum(slices))),
        np.concatenate(([0.0], np.cumsum(bands))),
    )


def _positive(**values: float) -> None:
    for name, value in values.items():
        if not (np.isfinite(value) and value > 0.0):
            raise ValueError(f"{name} must be positive")


def from_profile(
    height_ft: Sequence[float], radius_ft: Sequence[float], name: str = "profile"
) -> TankGeometry:
    """Build a tank from radius against height, linear between the points."""
    z = np.asarray(height_ft, dtype=np.float64)
    r = np.asarray(radius_ft, dtype=np.float64)
    if z.ndim != 1 or z.shape != r.shape or len(z) < 2:
        raise ValueError("height_ft and radius_ft must be equal-length lists of 2 or more")
    if not (np.all(np.isfinite(z)) and np.all(np.isfinite(r))):
        raise ValueError("height_ft and radius_ft must be finite")
    if z[0] != 0.0 or np.any(np.diff(z) <= 0.0):
        raise ValueError("height_ft must start at zero and increase")
    if np.any(r < 0.0) or np.any(r[:-1] + r[1:] <= 0.0):
        raise ValueError("radius_ft must be positive except at a point end")
    nodes = np.union1d(z, np.linspace(0.0, z[-1], BARREL_INTERVALS + 1))
    keep = np.concatenate(([True], np.diff(nodes) > 1.0e-9 * z[-1]))
    return _build(name, nodes[keep], lambda x: np.interp(x, z, r))


def cylinder(diameter_ft: float, height_ft: float) -> TankGeometry:
    """Cylinder with flat ends."""
    _positive(diameter_ft=diameter_ft, height_ft=height_ft)
    r = 0.5 * diameter_ft
    return from_profile([0.0, height_ft], [r, r], "cylinder")


def cylinder_with_heads(
    diameter_ft: float, height_ft: float, head_depth_ft: float
) -> TankGeometry:
    """Cylinder closed by two ellipsoidal heads; height_ft is the total height."""
    _positive(diameter_ft=diameter_ft, height_ft=height_ft, head_depth_ft=head_depth_ft)
    a = head_depth_ft
    r = 0.5 * diameter_ft
    barrel = height_ft - 2.0 * a
    if barrel < -1.0e-12 * height_ft:
        raise ValueError("the two heads are deeper than the tank is high")
    barrel = max(barrel, 0.0)
    phi = np.linspace(0.0, 0.5 * np.pi, HEAD_INTERVALS + 1)
    lower = a * (1.0 - np.cos(phi))
    if barrel > 1.0e-9 * height_ft:
        middle = a + np.linspace(0.0, barrel, BARREL_INTERVALS + 1)[1:]
    else:
        middle = np.empty(0)
    nodes = np.concatenate((lower, middle, (height_ft - lower[::-1])[1:]))
    nodes[-1] = height_ft

    def radius(z: np.ndarray) -> np.ndarray:
        depth = np.maximum(np.maximum(a - z, z - (height_ft - a)), 0.0) / a
        return r * np.sqrt(np.maximum(0.0, 1.0 - depth**2))

    return _build("cylinder_with_heads", nodes, radius)


def hemispherical_heads(diameter_ft: float, height_ft: float) -> TankGeometry:
    """Cylinder with hemispherical heads; height_ft is the total height."""
    return cylinder_with_heads(diameter_ft, height_ft, 0.5 * diameter_ft)


def elliptical_heads(
    diameter_ft: float, height_ft: float, aspect_ratio: float = 2.0
) -> TankGeometry:
    """Cylinder with elliptical heads; aspect_ratio is radius over head depth."""
    _positive(aspect_ratio=aspect_ratio)
    return cylinder_with_heads(diameter_ft, height_ft, 0.5 * diameter_ft / aspect_ratio)


def sphere(diameter_ft: float) -> TankGeometry:
    """Sphere."""
    return cylinder_with_heads(diameter_ft, diameter_ft, 0.5 * diameter_ft)
