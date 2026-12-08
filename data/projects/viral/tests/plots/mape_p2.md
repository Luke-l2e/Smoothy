# MAPE p2: Mittelwert ± Standardabweichung über die Seeds, in %

Topic Models ohne Konsistenzgewicht; naive und Bracken streng. Ohne ± bei nur einem Seed.

## Genomebene, Read-Anteil

| Probe | naive, perfect | Topic Model (core), perfect | Topic Model (FT), perfect | naive, err10 | Topic Model (core), err10 | Topic Model (FT), err10 |
|---|---:|---:|---:|---:|---:|---:|
| equal | 36,1 ± 0,104 | 0,544 ± 0,163 | 0,199 ± 0,103 | 67,5 ± 0,096 | 0,401 ± 0,174 | 0,377 ± 0,0283 |
| skew a | 36 ± 0,127 | 0,971 ± 0,271 | 0,906 ± 0,552 | 60,2 ± 0,23 | 18,8 ± 0,146 | 19 ± 0,134 |
| skew b | 36,1 ± 0,137 | 0,558 ± 0,212 | 0,436 ± 0,138 | 60,9 ± 0,139 | 17,4 ± 1,18 | 17,4 ± 1,17 |

## Genomebene, Organismen-Anteil

| Probe | naive, perfect | Topic Model (core), perfect | Topic Model (FT), perfect | naive, err10 | Topic Model (core), err10 | Topic Model (FT), err10 |
|---|---:|---:|---:|---:|---:|---:|
| equal | 39,8 ± 0,12 | 0,548 ± 0,157 | 0,203 ± 0,098 | 71,1 ± 0,0858 | 0,604 ± 0,101 | 1,29 ± 0,539 |
| skew a | 38,8 ± 0,146 | 0,973 ± 0,271 | 0,908 ± 0,552 | 64,3 ± 0,192 | 18,7 ± 0,153 | 18,5 ± 0,123 |
| skew b | 40,1 ± 0,122 | 0,56 ± 0,214 | 0,442 ± 0,146 | 65,5 ± 0,111 | 17,2 ± 1,15 | 17,1 ± 1,14 |

## Artebene, Read-Anteil

| Probe | Topic Model (core), perfect | Topic Model (FT), perfect | Bracken, perfect | Topic Model (core), err10 | Topic Model (FT), err10 | Bracken, err10 |
|---|---:|---:|---:|---:|---:|---:|
| equal | 2,6e-07 ± 4,5e-07 | 6,5e-15 ± 0 | 0 ± 0 | 0,225 ± 0,0432 | 0,252 ± 0,0398 | 0,122 ± 0,00149 |
| skew a | 3,2e-07 ± 5,6e-07 | 3,2e-07 ± 5,6e-07 | 0 ± 0 | 0,26 ± 0,0651 | 0,283 ± 0,0616 | 0,118 ± 0,00499 |
| skew b | 6,6e-07 ± 1,1e-06 | 9,2e-15 ± 8,5e-15 | 0 ± 0 | 0,187 ± 0,00507 | 0,217 ± 0,00185 | 0,124 ± 0,00356 |
