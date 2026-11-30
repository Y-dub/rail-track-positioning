"""Evaluate all methods on the synthetic network over many simulated runs.

Writes results/synthetic_defects.csv, results/summary.md and docs/*.png.
"""

import argparse
import time
from pathlib import Path as P

from railpos import evaluate, plots, synthetic
from railpos.network import path_edges


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=int, default=30)
    ap.add_argument("--out", default="results")
    args = ap.parse_args()

    net, _ = synthetic.build()
    routes = {
        # main line: passes the parallel branch (12 m) and the loop (6 m) while on the main line
        "main_line": (path_edges(net, [(0, True), (1, True), (2, True), (3, True)]), [(8500.0, 9300.0)]),
        # diverges onto the branch and runs 12 m from the main line
        "branch": (path_edges(net, [(0, True), (4, True)]), [(4200.0, 4900.0)]),
        # takes the loop, 6 m from the main line
        "loop": (path_edges(net, [(0, True), (1, True), (5, True), (3, True)]), [(8500.0, 9300.0)]),
    }
    t0 = time.time()
    df = evaluate.run_experiment(net, routes, range(args.seeds))
    out = P(args.out)
    out.mkdir(exist_ok=True)
    df.to_csv(out / "synthetic_defects.csv", index=False)
    summ = evaluate.summarise(df)
    by_route = (df[df.zone == "parallel"].groupby(["route", "method"])["wrong_track"].mean()
                .mul(100).round(1).unstack())
    md = ["## Defect localisation error by zone", "", summ.round(1).to_markdown(index=False), "",
          "## Wrong-track rate in parallel-track zones, by route (%)", "", by_route.to_markdown(), ""]
    (out / "summary.md").write_text("\n".join(md))
    print("\n".join(md))
    print(f"{len(df) // len(df.method.unique())} defects per method, {time.time() - t0:.0f}s")

    plots.network_figure(net, routes, "docs/network_and_run.png")
    plots.results_figure(summ, by_route, "docs/results.png")


if __name__ == "__main__":
    main()
