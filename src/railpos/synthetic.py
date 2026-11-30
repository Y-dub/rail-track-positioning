"""A small synthetic network with the situations that make track-level positioning hard.

- A main line ~12 km long with a gentle curve.
- At 2 km a branch leaves the main line and runs **12 m alongside it for 1.2 km**
  before diverging (think of a parallel goods line or a separate pair of tracks).
- From 5 km to 7 km a **loop line runs 6 m from the main line** (closer than typical
  GPS error) and rejoins it.

Units are metres in a local east/north frame.
"""

from __future__ import annotations

import numpy as np

from .network import Network

STEP = 10.0


def _main(x):
    y = 150.0 * np.sin(x / 3000.0)
    dy = 150.0 / 3000.0 * np.cos(x / 3000.0)
    n = np.stack([-dy, np.ones_like(x)], axis=-1)
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    return np.stack([x, y], axis=-1), n


def _smoothstep(x, x0, x1):
    t = np.clip((x - x0) / (x1 - x0), 0, 1)
    return t * t * (3 - 2 * t)


def build() -> tuple[Network, dict[str, int]]:
    J1, J2, J3 = 2000.0, 5000.0, 7000.0
    END = 12000.0

    def main_seg(x0, x1):
        xs = np.arange(x0, x1 + 1e-9, STEP)
        if xs[-1] < x1:
            xs = np.append(xs, x1)
        return _main(xs)[0]

    # Branch: 0 -> 12 m offset over 2.0-2.3 km, 12 m until 3.5 km, then diverge to 900 m by 6.5 km
    xb = np.arange(J1, 8000.0 + 1e-9, STEP)
    pb, nb = _main(xb)
    off_b = 12.0 * _smoothstep(xb, J1, J1 + 300) + 888.0 * _smoothstep(xb, 3500.0, 6500.0)
    branch = pb + nb * off_b[:, None]

    # Loop: 0 -> 6 m over 150 m, 6 m along, back to 0 over the last 150 m
    xl = np.arange(J2, J3 + 1e-9, STEP)
    pl, nl = _main(xl)
    off_l = 6.0 * (_smoothstep(xl, J2, J2 + 150) - _smoothstep(xl, J3 - 150, J3))
    loop = pl + nl * off_l[:, None]

    nodes = {
        0: _main(np.array([0.0]))[0][0],
        1: _main(np.array([J1]))[0][0],
        2: _main(np.array([J2]))[0][0],
        3: _main(np.array([J3]))[0][0],
        4: _main(np.array([END]))[0][0],
        5: branch[-1],
    }
    edges = [
        (0, 1, main_seg(0, J1)),
        (1, 2, main_seg(J1, J2)),
        (2, 3, main_seg(J2, J3)),
        (3, 4, main_seg(J3, END)),
        (1, 5, branch),
        (2, 3, loop),
    ]
    names = {"main_start": 0, "j1": 1, "j2": 2, "j3": 3, "main_end": 4, "branch_end": 5}
    return Network(nodes, edges), names
