# MAPE p1: Mittelwert ± Standardabweichung über die Seeds, in %

Topic Models ohne Konsistenzgewicht; naive und Bracken streng. Ohne ± bei nur einem Seed.

## Genomebene, Read-Anteil

| Probe | naive, perfect | Topic Model (core), perfect | Topic Model (FT), perfect | naive, err10 | Topic Model (core), err10 | Topic Model (FT), err10 |
|---|---:|---:|---:|---:|---:|---:|
| equal | 0,789 ± 0,0307 | 0,899 ± 0,0287 | 0,927 ± 0,0279 | 0,905 ± 0,0413 | 0,869 ± 0,0599 | 0,997 ± 0,026 |
| skew | 1,45 ± 0,0202 | 1,5 ± 0,016 | 1,55 ± 0,0146 | 1 ± 0,157 | 1,36 ± 0,191 | 1,63 ± 0,202 |

## Genomebene, Organismen-Anteil

| Probe | naive, perfect | Topic Model (core), perfect | Topic Model (FT), perfect | naive, err10 | Topic Model (core), err10 | Topic Model (FT), err10 |
|---|---:|---:|---:|---:|---:|---:|
| equal | 0,808 ± 0,0328 | 0,146 ± 0,0145 | 0,174 ± 0,0187 | 1,05 ± 0,152 | 10,4 ± 0,712 | 7,85 ± 1,16 |
| skew | 1,42 ± 0,0198 | 0,151 ± 0,0141 | 0,168 ± 0,0147 | 0,932 ± 0,106 | 11,9 ± 0,794 | 12,2 ± 0,94 |

## Artebene, Read-Anteil

| Probe | Topic Model (core), perfect | Topic Model (FT), perfect | Bracken, perfect | Topic Model (core), err10 | Topic Model (FT), err10 | Bracken, err10 |
|---|---:|---:|---:|---:|---:|---:|
| equal | 0,899 ± 0,0287 | 0,927 ± 0,0279 | 0,934 ± 0,0281 | 0,869 ± 0,0599 | 0,997 ± 0,026 | 0,815 ± 0,0129 |
| skew | 1,5 ± 0,016 | 1,55 ± 0,0146 | 1,61 ± 0,0172 | 1,36 ± 0,191 | 1,63 ± 0,202 | 1,45 ± 0,026 |
