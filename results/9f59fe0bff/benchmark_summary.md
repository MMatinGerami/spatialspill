# Simulator benchmark (geometry: perturb_fish)

| scenario     | estimator   | kind       |   ring |   null_fpr_q |   null_cov95 |   ntc_cov95 |   ntc_fpr_p05 |   power_q |   auroc |   fdp_q |   n_tests |
|:-------------|:------------|:-----------|-------:|-------------:|-------------:|------------:|--------------:|----------:|--------:|--------:|----------:|
| everything   | E1          | spillover  |      2 |        0.018 |        0.925 |       0.908 |         0.092 |     0     |   0.528 |   1     |       380 |
| everything   | E1_clone    | spillover  |      2 |        0.009 |        0.936 |     nan     |       nan     |     0     |   0.506 |   1     |       240 |
| no_effect    | E1          | autonomous |     -1 |        0.002 |        0.951 |       0.942 |         0.063 |   nan     | nan     |   1     |      1500 |
| no_effect    | E1          | spillover  |      2 |        0.005 |        0.945 |     nan     |       nan     |   nan     | nan     |   1     |       900 |
| no_effect    | E1_clone    | autonomous |     -1 |        0.002 |        0.947 |       0.939 |         0.057 |   nan     | nan     |   1     |      1500 |
| no_effect    | E1_clone    | spillover  |      2 |        0.007 |        0.946 |       0.95  |         0.05  |   nan     | nan     |   1     |       920 |
| spill        | E1          | autonomous |     -1 |        0.009 |        0.94  |       0.937 |         0.062 |     0.716 |   0.924 |   0.122 |      1500 |
| spill        | E1          | spillover  |      2 |        0.019 |        0.938 |     nan     |       nan     |     0     |   0.519 |   1     |       900 |
| spill        | E1_clone    | autonomous |     -1 |        0.008 |        0.938 |       0.942 |         0.061 |     0.724 |   0.924 |   0.116 |      1500 |
| spill        | E1_clone    | spillover  |      2 |        0.018 |        0.934 |       0.917 |         0.083 |     0     |   0.507 |   1     |       920 |
| spill_clonal | E1          | spillover  |      2 |        0.035 |        0.908 |       0.95  |         0.05  |     0.111 |   0.422 |   0.958 |       300 |
| spill_clonal | E1_clone    | spillover  |      2 |        0.015 |        0.922 |     nan     |       nan     |     0     |   0.496 |   1     |       200 |
