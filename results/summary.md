## Defect localisation error by zone

| method     |    n |   median_m |   p95_m |   wrong_track_pct | zone     |
|:-----------|-----:|-----------:|--------:|------------------:|:---------|
| raw_gps    | 3600 |        5.1 |    11.4 |               4.4 | all      |
| snap       | 3600 |        3.1 |    10.8 |               4.2 | all      |
| hmm        | 3600 |        2.9 |     8.1 |               1.2 | all      |
| hmm_kalman | 3600 |        2.3 |     6.9 |               1.2 | all      |
| raw_gps    | 2493 |        5   |    10.4 |               1.7 | open     |
| snap       | 2493 |        2.9 |     8.1 |               0.9 | open     |
| hmm        | 2493 |        2.9 |     8.1 |               0.2 | open     |
| hmm_kalman | 2493 |        2.3 |     6.8 |               0.2 | open     |
| raw_gps    |  861 |        4.8 |     9.4 |              13.7 | parallel |
| snap       |  861 |        3.7 |    12   |              15.2 | parallel |
| hmm        |  861 |        3   |     7.9 |               4.4 | parallel |
| hmm_kalman |  861 |        2.5 |     7.2 |               4.4 | parallel |
| raw_gps    |  246 |       10.7 |    25.1 |               0   | outage   |
| snap       |  246 |        7.6 |    25.1 |               0   | outage   |
| hmm        |  246 |        2.5 |     8.6 |               0   | outage   |
| hmm_kalman |  246 |        2.1 |     6.7 |               0   | outage   |

## Wrong-track rate in parallel-track zones, by route (%)

| route     |   hmm |   hmm_kalman |   raw_gps |   snap |
|:----------|------:|-------------:|----------:|-------:|
| branch    |   0   |          0   |       8.5 |    9.9 |
| loop      |   9   |          9   |      16   |   18.8 |
| main_line |   2.8 |          2.8 |      14.8 |   15.1 |
