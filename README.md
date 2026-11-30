# Track-level positioning for railway inspection

[![CI](https://github.com/Y-dub/rail-track-positioning/actions/workflows/ci.yml/badge.svg)](https://github.com/Y-dub/rail-track-positioning/actions/workflows/ci.yml)

**The problem.** An inspection train finds a rail defect. Maintenance crews need to know exactly where it
is: which track, and where along it. GPS alone isn't good enough. Its error is several metres and changes
slowly over tens of seconds, it drops out in tunnels and cuttings, and on multi-track railways the next
track is often only 4–12 m away.

**What this project does.** It compares four ways of placing a defect on the track network, from raw GPS
to fusing GPS, wheel odometry and the network's layout. It measures each method's error in metres and how
often it puts the defect on the wrong track.

![network](docs/network_and_run.png)

## Methods

| Method | Idea |
|---|---|
| Raw GPS | Interpolate the GPS fixes to the moment of detection. |
| Nearest-track snap | Move each fix to the closest track. |
| **HMM map matching** | A hidden Markov model (Newson & Krumm, 2009) chooses the sequence of track positions that best explains both the GPS fixes and the distance the wheels travelled between them. Jumping to a parallel track means a long detour through a junction, which the odometry rules out. Between fixes, the position advances along the matched track by odometry. |
| **HMM + Kalman smoother** | The HMM decides which track; a 1-D Kalman filter plus Rauch–Tung–Striebel smoother then fuses every odometry step with GPS along that track, and estimates the odometer's scale error. Inspection data is analysed after the run, so it can use the fixes on both sides of each defect. |

The simulation is deliberately unfriendly:
- **GPS:** white noise (2.5 m) plus a slowly varying bias (3.5 m, correlated over ~45 s) and outages
- **Odometry:** a 1.2% scale error the estimator doesn't know about, plus random noise
- **Speed:** varies throughout the run

The synthetic network contains a branch running 12 m from the main line for 1.2 km, a loop 6 m from the
main line for 2 km, and an 800 m GPS outage.

## Results

30 simulated runs on each of three routes: 3,600 defects per method.

![results](docs/results.png)

| Zone | Raw GPS | Snap | HMM | HMM + Kalman |
|---|---|---|---|---|
| **All defects:** median / 95th percentile error | 5.1 / 11.4 m | 3.1 / 10.8 m | 2.9 / 8.1 m | **2.3 / 6.9 m** |
| Parallel tracks: wrong-track rate | 13.7% | 15.2% | 4.4% | 4.4% |
| GPS outage: 95th percentile error | 25.1 m | 25.1 m | 8.6 m | **6.7 m** |

**What this shows**

- **Snapping makes parallel tracks worse, not better.** It put 15% of defects in parallel sections on the
  wrong track, more than raw GPS. The slow GPS bias pushes a whole run of fixes towards the neighbouring
  track, and snapping commits to it.
- **Network topology fixes most wrong-track errors.** On the branch, the HMM reduced the wrong-track rate
  from about 10% to 0%. The odometry can't support a jump to a track that is only reachable through a
  junction 1 km behind.
- **It can't fix them all, and that matters for the real problem.** On the loop, which leaves and rejoins
  the main line at the same two junctions with almost identical length, the HMM still placed 9% of
  defects on the wrong track. Geometry and odometry alone can't tell the two tracks apart there. Something
  else has to: switch positions, track-circuit data, or **imagery of the track itself**.
- **Odometry carries the outages.** Inside the 800 m GPS gap, the 95th percentile error fell from 25 m
  (interpolating GPS) to under 9 m. The Kalman smoother learns the odometer's scale error from the GPS
  before and after, which brings it to 6.7 m.
- **The Kalman smoother adds about 20% precision along the track** (median 2.9 → 2.3 m). It can't remove
  the slowly varying GPS bias, which limits every method here.

Full tables: [`results/summary.md`](results/summary.md).

## Real track geometry: Derby (OpenStreetMap)

`scripts/run_osm.py` downloads railway lines from OpenStreetMap for a bounding box, builds the track graph
by splitting ways at every junction, and runs the same comparison on a long route through it. Around Derby
station that gives **529 track edges** and a **10.5 km test route**, with a GPS outage over 10% of it:
20 runs, 800 defects per method.

```bash
python scripts/run_osm.py --bbox 52.88 -1.50 52.93 -1.42 --name derby
```

| Zone | Raw GPS | Snap | HMM | HMM + Kalman |
|---|---|---|---|---|
| **All defects:** median / 95th percentile error | 5.1 / 16.2 m | 4.1 / 15.9 m | 3.7 / 8.6 m | **3.3 / 6.9 m** |
| Wrong-track rate | 35.9% | 37.4% | 25.0% | 25.0% |
| GPS outage: 95th percentile error | 43.2 m | 42.9 m | 6.8 m | **6.7 m** |

**On real track the position error holds up, but the track identification doesn't.**
- **Error in metres holds up.** The fused method stays under 7 m at the 95th percentile, including through
  the outage, where interpolating GPS reaches 43 m.
- **Most defects (710 of 800) are on stretches with another track within 25 m.** Derby has four-track main
  lines, sidings and depots, and real adjacent tracks are about 4 m apart. That's less than the GPS error,
  so even the HMM puts a quarter of defects on the wrong track. Network layout and odometry narrow the
  options but can't separate tracks that run side by side for kilometres. This result supports adding a
  sensor that observes the track itself.
- **Real data exposed a bug the synthetic network didn't.** On a dense network, the HMM's matched path
  sometimes detours through a crossover, so the along-track coordinate jumps by hundreds of metres. The
  original Kalman filter then rejected every later GPS fix as an outlier and drifted (95th percentile error
  166 m). The filter now restarts after three rejections in a row, and the smoother doesn't run across the
  restart. `test_kalman_smoother_recovers_from_jump_in_track_coordinate` covers this case.

Results: [`results/osm_derby.md`](results/osm_derby.md). Map data © OpenStreetMap contributors, ODbL.

## Run it

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
pytest -q                               # 10 tests, a few seconds
python scripts/run_synthetic.py         # ~1.5 minutes; writes results/ and docs/
```

## Tests

The tests cover:
- projection, candidate search and network distances on a hand-built network
- paths that cross junctions, and disconnected tracks
- the simulator's outages and odometer bias
- that the Kalman smoother beats raw measurements, bridges an outage, recovers a known 2% odometer error
  and recovers from a jump in the along-track coordinate
- that the HMM keeps a train on the branch where snapping fails
- zone labelling near junctions
- OpenStreetMap parsing

## Limitations and next steps

- **Simulated data.** The GPS and odometry error models are realistic in shape, but the parameters are
  assumptions, not measurements from an inspection vehicle.
- **The HMM decides the track before the Kalman step.** A joint approach, such as a particle filter over
  track hypotheses, could recover from early mistakes.
- **No imagery yet.** The loop result and the 25% wrong-track rate around Derby show where it would add the most. The obvious next step is a vision
  model that reads track features (switches, crossings, mileposts) and adds them to the HMM as extra
  observations.
