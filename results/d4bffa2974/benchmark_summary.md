# Simulator benchmark (geometry: perturb_fish)

| scenario     | estimator   | kind       |   ring |   null_fpr_q |   null_cov95 |   ntc_cov95 |   ntc_fpr_p05 |   power_q |   auroc |   fdp_q |   n_tests |
|:-------------|:------------|:-----------|-------:|-------------:|-------------:|------------:|--------------:|----------:|--------:|--------:|----------:|
| no_effect    | E1          | autonomous |     -1 |        0.002 |        0.951 |       0.942 |         0.063 |   nan     | nan     |   1     |      1500 |
| no_effect    | E1          | spillover  |      2 |        0.005 |        0.945 |     nan     |       nan     |   nan     | nan     |   1     |       900 |
| no_effect    | E5_ncem     | autonomous |     -1 |        0.058 |        0.79  |       0.847 |         0.153 |   nan     | nan     |   1     |      1500 |
| no_effect    | E5_ncem     | spillover  |      0 |        0.004 |        0.946 |       0.944 |         0.056 |   nan     | nan     |   1     |      1500 |
| spill        | E1          | autonomous |     -1 |        0.009 |        0.94  |       0.937 |         0.062 |     0.716 |   0.924 |   0.122 |      1500 |
| spill        | E1          | spillover  |      2 |        0.019 |        0.938 |     nan     |       nan     |     0     |   0.519 |   1     |       900 |
| spill        | E5_ncem     | autonomous |     -1 |        0.112 |        0.77  |       0.802 |         0.198 |     0.837 |   0.925 |   0.606 |      1500 |
| spill        | E5_ncem     | spillover  |      0 |        0.013 |        0.938 |       0.936 |         0.064 |     0     |   0.544 |   1     |      1500 |
| spill_clonal | E1          | spillover  |      2 |        0.035 |        0.908 |       0.95  |         0.05  |     0.111 |   0.422 |   0.958 |       300 |
| spill_clonal | E5_ncem     | autonomous |     -1 |        0.021 |        0.902 |       0.906 |         0.094 |     0.562 |   0.837 |   0.273 |      1500 |
| spill_clonal | E5_ncem     | spillover  |      0 |        0.008 |        0.935 |       0.933 |         0.067 |     0     |   0.433 |   1     |      1080 |
