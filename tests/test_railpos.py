import numpy as np
import pytest

from railpos import evaluate, methods, osm, synthetic
from railpos import simulate as sim
from railpos.network import Loc, Network, path_edges, path_through


@pytest.fixture(scope="module")
def tee():
    """A 1 km line with a 500 m spur leaving at its midpoint, plus a separate parallel track."""
    nodes = {0: (0, 0), 1: (500, 0), 2: (1000, 0), 3: (500, 500), 4: (0, 20), 5: (1000, 20)}
    edges = [
        (0, 1, np.array([[0, 0], [500, 0]])),
        (1, 2, np.array([[500, 0], [1000, 0]])),
        (1, 3, np.array([[500, 0], [500, 500]])),
        (4, 5, np.array([[0, 20], [1000, 20]])),
    ]
    return Network(nodes, edges)


def test_projection_and_candidates(tee):
    loc, d = tee.nearest([250, 3])
    assert loc.edge == 0 and loc.s == pytest.approx(250) and d == pytest.approx(3)
    cands = tee.candidates([250, 8], radius=30)
    assert [c[0].edge for c in cands][:2] == [0, 3]       # main line first, parallel track second
    assert np.allclose(tee.point(Loc(2, 100)), [500, 100])


def test_network_distance_and_path(tee):
    a, b = Loc(0, 100), Loc(2, 200)                        # 400 m to the junction, 200 m up the spur
    assert tee.net_distance(a, b) == pytest.approx(600)
    p = tee.path(a, b)
    assert p.length == pytest.approx(600)
    assert np.allclose(p.xy(500), [500, 100])
    assert p.loc(500) == Loc(2, pytest.approx(100))
    assert tee.net_distance(Loc(0, 100), Loc(3, 100)) == np.inf   # disconnected track
    assert tee.net_distance(Loc(0, 300), Loc(0, 100)) == pytest.approx(200)


def test_path_loc_at_junction_boundary(tee):
    p = path_edges(tee, [(0, True), (2, True)])
    assert p.length == pytest.approx(1000)
    assert p.loc(499.0).edge == 0 and p.loc(501.0).edge == 2
    assert path_through(tee, [0, 3]).length == pytest.approx(1000)


def test_simulation_outage_and_odometry_bias():
    net, _ = synthetic.build()
    route = path_edges(net, [(0, True), (1, True), (2, True), (3, True)])
    run = sim.simulate(route, sim.SimConfig(outages=[(3000, 3500)], seed=0, n_defects=10))
    in_out = (run.s_true >= 3000) & (run.s_true <= 3500)
    assert np.isnan(run.gps[in_out]).all() and not np.isnan(run.gps[~in_out]).any()
    assert run.odo[-1] / run.s_true[-1] == pytest.approx(1.012, abs=0.004)   # 1.2% scale error
    assert len(run.defects) == 10


def test_kalman_smoother_beats_raw_measurements_and_learns_bias():
    rng = np.random.default_rng(0)
    n = 600
    true_s = np.cumsum(np.full(n, 20.0))
    odo_inc = np.full(n, 20.0 * 1.02)                      # odometer reads 2% long
    z = true_s + rng.normal(0, 5, n)
    z[200:260] = np.nan                                    # outage
    s_hat, b_hat = methods.kalman_smooth(odo_inc, z, r=5.0)
    raw_err = np.nanmean(np.abs(z - true_s))
    assert np.mean(np.abs(s_hat - true_s)) < raw_err / 2
    assert np.max(np.abs(s_hat[200:260] - true_s[200:260])) < 10      # bridges the outage
    assert b_hat[-1] == pytest.approx(-0.0196, abs=0.005)               # 1/1.02 - 1


def test_kalman_smoother_recovers_from_jump_in_track_coordinate():
    # the matched path's coordinate jumps by 300 m (a detour), which odometry can't explain
    rng = np.random.default_rng(1)
    n = 600
    true_s = np.cumsum(np.full(n, 20.0)) + np.where(np.arange(n) >= 300, 300.0, 0.0)
    z = true_s + rng.normal(0, 5, n)
    s_hat, _ = methods.kalman_smooth(np.full(n, 20.0), z, r=5.0)
    assert np.max(np.abs(s_hat[310:] - true_s[310:])) < 15
    assert np.max(np.abs(s_hat[:295] - true_s[:295])) < 15   # smoother doesn't smear the jump backwards


def test_hmm_keeps_train_on_branch_where_snapping_fails():
    net, _ = synthetic.build()
    route = path_edges(net, [(0, True), (4, True)])
    wrong = {m: [] for m in ("snap", "hmm")}
    for seed in range(4):
        run = sim.simulate(route, sim.SimConfig(seed=seed, n_defects=30))
        zones = [sim.label_zone(net, d) for d in run.defects]
        for m in wrong:
            for d, est, z in zip(run.defects, methods.METHODS[m](net, run), zones, strict=False):
                if z == "parallel":
                    wrong[m].append(est["edge"] != d["loc_true"].edge)
    assert np.mean(wrong["hmm"]) == 0.0
    assert np.mean(wrong["snap"]) > 0.02


def test_methods_score_and_summary():
    net, _ = synthetic.build()
    route = path_edges(net, [(0, True), (1, True), (2, True), (3, True)])
    df = evaluate.score_run(net, sim.simulate(route, sim.SimConfig(outages=[(8500, 9300)], seed=1)))
    assert set(df.method) == set(methods.METHODS)
    summ = evaluate.summarise(df)
    med = summ[summ.zone == "all"].set_index("method")["median_m"]
    assert med["hmm_kalman"] < med["raw_gps"]
    out = df[df.zone == "outage"].groupby("method")["error_m"].median()
    assert out["hmm"] < out["raw_gps"]                     # odometry carries the gap


def test_zone_labels_ignore_junction_neighbours():
    net, _ = synthetic.build()
    route = path_edges(net, [(0, True), (1, True), (2, True), (3, True)])
    near_j1 = {"in_outage": False, "xy_true": route.xy(1990.0), "loc_true": route.loc(1990.0)}
    alongside = {"in_outage": False, "xy_true": route.xy(3000.0), "loc_true": route.loc(3000.0)}
    open_track = {"in_outage": False, "xy_true": route.xy(10500.0), "loc_true": route.loc(10500.0)}
    assert sim.label_zone(net, near_j1) == "open"
    assert sim.label_zone(net, alongside) == "parallel"
    assert sim.label_zone(net, open_track) == "open"


def test_osm_parsing_splits_ways_at_junctions():
    # way A runs west-east through node 2; way B branches from node 2
    def g(lat, lon):
        return {"lat": lat, "lon": lon}

    data = {"elements": [
        {"type": "way", "id": 1, "nodes": [1, 2, 3],
         "geometry": [g(52.90, -1.48), g(52.90, -1.47), g(52.90, -1.46)]},
        {"type": "way", "id": 2, "nodes": [2, 4],
         "geometry": [g(52.90, -1.47), g(52.91, -1.47)]},
    ]}
    net = osm.build_network(data)
    assert len(net.edges) == 3 and len(net.nodes) == 4
    lengths = sorted(round(e.length) for e in net.edges)
    assert lengths[0] == pytest.approx(673, abs=3)          # 0.01 deg lon at 52.9 N
    assert lengths[2] == pytest.approx(1112, abs=3)         # 0.01 deg lat
    a, b = osm.longest_route_nodes(net)
    assert net.node_distance(a, b) == pytest.approx(673 + 1112, abs=6)
