"""Run every method over many simulated runs and score defect localisation."""

from __future__ import annotations

import numpy as np
import pandas as pd

from . import simulate as sim
from .methods import METHODS
from .network import Network, Path


def score_run(net: Network, run: sim.Run, methods=METHODS) -> pd.DataFrame:
    zones = [sim.label_zone(net, d) for d in run.defects]
    rows = []
    for name, fn in methods.items():
        for d, est, zone in zip(run.defects, fn(net, run), zones, strict=False):
            true_edge = d["loc_true"].edge
            off_track = net.distance_to_edge(est["xy"], true_edge)
            rows.append({
                "method": name,
                "zone": zone,
                "error_m": float(np.linalg.norm(est["xy"] - d["xy_true"])),
                # wrong track = placed on a different edge and not actually on the true one
                "wrong_track": bool(est["edge"] != true_edge and off_track > 2.0),
            })
    return pd.DataFrame(rows)


def run_experiment(net: Network, routes: dict[str, tuple[Path, list[tuple[float, float]]]],
                   seeds: range, cfg_kwargs: dict | None = None) -> pd.DataFrame:
    frames = []
    for route_name, (route, outages) in routes.items():
        for seed in seeds:
            cfg = sim.SimConfig(outages=outages, seed=seed, **(cfg_kwargs or {}))
            df = score_run(net, sim.simulate(route, cfg))
            df["route"], df["seed"] = route_name, seed
            frames.append(df)
    return pd.concat(frames, ignore_index=True)


def summarise(df: pd.DataFrame) -> pd.DataFrame:
    def agg(g):
        return pd.Series({
            "n": len(g),
            "median_m": g["error_m"].median(),
            "p95_m": g["error_m"].quantile(0.95),
            "wrong_track_pct": 100 * g["wrong_track"].mean(),
        })

    by_zone = df.groupby(["method", "zone"]).apply(agg, include_groups=False).reset_index()
    overall = df.groupby("method").apply(agg, include_groups=False).reset_index()
    overall["zone"] = "all"
    out = pd.concat([overall, by_zone], ignore_index=True)
    order = {m: i for i, m in enumerate(METHODS)}
    zorder = {"all": 0, "open": 1, "parallel": 2, "outage": 3}
    return out.sort_values(["zone", "method"], key=lambda c: c.map(zorder if c.name == "zone" else order))
