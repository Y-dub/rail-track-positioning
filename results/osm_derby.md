## OpenStreetMap: derby (bbox [52.88, -1.5, 52.93, -1.42])

529 track edges; simulated route 10.5 km; 20 runs.

| method     |   n |   median_m |   p95_m |   wrong_track_pct | zone     |
|:-----------|----:|-----------:|--------:|------------------:|:---------|
| raw_gps    | 800 |        5.1 |    16.2 |              35.9 | all      |
| snap       | 800 |        4.1 |    15.9 |              37.4 | all      |
| hmm        | 800 |        3.7 |     8.6 |              25   | all      |
| hmm_kalman | 800 |        3.3 |     6.9 |              25   | all      |
| raw_gps    | 710 |        4.8 |     9.8 |              32.5 | parallel |
| snap       | 710 |        3.8 |     8.8 |              34.9 | parallel |
| hmm        | 710 |        3.7 |     8.6 |              24.4 | parallel |
| hmm_kalman | 710 |        3.3 |     6.9 |              24.4 | parallel |
| raw_gps    |  90 |       12.6 |    43.2 |              62.2 | outage   |
| snap       |  90 |       12.6 |    42.9 |              56.7 | outage   |
| hmm        |  90 |        3.8 |     6.8 |              30   | outage   |
| hmm_kalman |  90 |        3.6 |     6.7 |              30   | outage   |
