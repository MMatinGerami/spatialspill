# Simulator benchmark (geometry: perturb_fish)

| scenario   | estimator   | kind       |   ring |   null_fpr_q |   null_cov95 |   ntc_cov95 |   ntc_fpr_p05 |   power_q |   auroc |   fdp_q |   n_tests |
|:-----------|:------------|:-----------|-------:|-------------:|-------------:|------------:|--------------:|----------:|--------:|--------:|----------:|
| no_effect  | E4          | autonomous |     -1 |        0.832 |        0.181 |       0.167 |         0.833 |   nan     | nan     |   1     |      1500 |
| no_effect  | E4_ens      | autonomous |     -1 |        0.106 |        0.811 |       0.856 |         0.144 |   nan     | nan     |   1     |      1500 |
| spill      | E4          | autonomous |     -1 |        0.872 |        0.145 |       0.149 |         0.851 |     0.965 |   0.889 |   0.908 |      1500 |
| spill      | E4_ens      | autonomous |     -1 |        0.19  |        0.766 |       0.79  |         0.21  |     0.828 |   0.898 |   0.714 |      1500 |
