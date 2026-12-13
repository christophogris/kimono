| scenario | method | AUPR | AUROC | precision | recall | edges | runtime_s |
|---|---|---|---|---|---|---|---|
| linear | SGL | 0.86 | 0.92 | 0.37 | 0.85 | 123 | 2.2 |
| linear | SGL (stability) | 0.86 | 0.91 | 0.32 | 0.85 | 141 | 18.9 |
| linear | RF | 0.82 | 0.90 | 0.17 | 0.85 | 274 | 3.5 |
| nonlinear | RF | 0.80 | 0.89 | 0.16 | 0.84 | 295 | 3.8 |
| nonlinear | SGL (stability) | 0.42 | 0.74 | 0.40 | 0.52 | 74 | 15.9 |
| nonlinear | SGL | 0.38 | 0.69 | 0.47 | 0.42 | 50 | 2.0 |
| missing | ngMice + GALasso | 0.86 | 0.92 | 0.52 | 0.84 | 87 | 218.4 |
| missing | ngMice + SALasso | 0.86 | 0.92 | 0.44 | 0.85 | 104 | 70.9 |
| missing | kNN + SGL | 0.85 | 0.91 | 0.38 | 0.84 | 119 | 2.2 |
| missing | kNN + RF | 0.81 | 0.90 | 0.17 | 0.85 | 274 | 3.6 |
| missing | SGL | 0.17 | 0.53 | 0.35 | 0.07 | 15 | 1.2 |
| missing | RF | 0.14 | 0.49 | 0.05 | 0.08 | 78 | 2.0 |
