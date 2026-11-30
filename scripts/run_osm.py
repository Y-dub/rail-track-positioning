"""Run the same comparison on real track geometry from OpenStreetMap.

Run this on your own machine (it downloads data from the Overpass API):

    python scripts/run_osm.py --bbox 52.88 -1.50 52.93 -1.42 --name derby

The default box covers the railway around Derby station. Writes results/osm_<name>.md.
"""

import argparse
import json
from pathlib import Path as P

from railpos import evaluate, osm
from railpos.network import path_through


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bbox", nargs=4, type=float, default=[52.88, -1.50, 52.93, -1.42],
                    metavar=("SOUTH", "WEST", "NORTH", "EAST"))
    ap.add_argument("--name", default="derby")
    ap.add_argument("--seeds", type=int, default=20)
    ap.add_argument("--cache", default="data")
    args = ap.parse_args()

    cache = P(args.cache) / f"osm_{args.name}.json"
    if cache.exists():
        data = json.loads(cache.read_text())
    else:
        data = osm.fetch(tuple(args.bbox))
        cache.parent.mkdir(exist_ok=True)
        cache.write_text(json.dumps(data))
    net = osm.build_network(data)
    a, b = osm.longest_route_nodes(net)
    route = path_through(net, [a, b])
    print(f"{len(net.edges)} track edges, test route {route.length / 1000:.1f} km")

    # a GPS outage over 10% of the route, starting at 60% of the way along
    outage = [(0.6 * route.length, 0.7 * route.length)]
    df = evaluate.run_experiment(net, {args.name: (route, outage)}, range(args.seeds))
    summ = evaluate.summarise(df)
    out = P("results")
    out.mkdir(exist_ok=True)
    text = (f"## OpenStreetMap: {args.name} (bbox {args.bbox})\n\n"
            f"{len(net.edges)} track edges; simulated route {route.length / 1000:.1f} km; "
            f"{args.seeds} runs.\n\n{summ.round(1).to_markdown(index=False)}\n")
    (out / f"osm_{args.name}.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
