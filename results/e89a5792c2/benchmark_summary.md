# Simulator benchmark (geometry: perturb_fish)

| scenario        | estimator   | kind       |   ring |   null_fpr_q |   null_cov95 |   ntc_cov95 |   ntc_fpr_p05 |   power_q |   auroc |   fdp_q |   n_tests |
|:----------------|:------------|:-----------|-------:|-------------:|-------------:|------------:|--------------:|----------:|--------:|--------:|----------:|
| no_effect       | E4          | autonomous |     -1 |        0.962 |        0.044 |       0.041 |         0.959 |   nan     | nan     |   1     |      1500 |
| no_effect       | E4          | spillover  |      0 |        0.872 |        0.145 |     nan     |       nan     |   nan     | nan     |   1     |       600 |
| no_effect       | E4          | spillover  |      1 |        0.939 |        0.071 |       0.063 |         0.937 |   nan     | nan     |   1     |      1500 |
| no_effect       | E4          | spillover  |      2 |        0.96  |        0.046 |       0.045 |         0.955 |   nan     | nan     |   1     |      1500 |
| no_effect       | E4_ens      | autonomous |     -1 |        0.17  |        0.726 |       0.761 |         0.239 |   nan     | nan     |   1     |      1500 |
| no_effect       | E4_ens      | spillover  |      0 |        0.117 |        0.798 |     nan     |       nan     |   nan     | nan     |   1     |       600 |
| no_effect       | E4_ens      | spillover  |      1 |        0.133 |        0.789 |       0.824 |         0.176 |   nan     | nan     |   1     |      1500 |
| no_effect       | E4_ens      | spillover  |      2 |        0.13  |        0.792 |       0.824 |         0.176 |   nan     | nan     |   1     |      1500 |
| spill           | E4          | autonomous |     -1 |        0.942 |        0.073 |       0.058 |         0.942 |     0.991 |   0.913 |   0.911 |      1500 |
| spill           | E4          | spillover  |      0 |        0.928 |        0.086 |     nan     |       nan     |     0.95  |   0.613 |   0.984 |       600 |
| spill           | E4          | spillover  |      1 |        0.952 |        0.056 |       0.053 |         0.947 |     0.969 |   0.6   |   0.992 |      1500 |
| spill           | E4          | spillover  |      2 |        0.97  |        0.036 |       0.031 |         0.969 |     0.944 |   0.592 |   0.992 |      1500 |
| spill           | E4_ens      | autonomous |     -1 |        0.439 |        0.525 |       0.582 |         0.418 |     0.944 |   0.927 |   0.836 |      1500 |
| spill           | E4_ens      | spillover  |      0 |        0.174 |        0.788 |     nan     |       nan     |     0.372 |   0.614 |   0.967 |       600 |
| spill           | E4_ens      | spillover  |      1 |        0.186 |        0.77  |       0.796 |         0.204 |     0.535 |   0.651 |   0.976 |      1500 |
| spill           | E4_ens      | spillover  |      2 |        0.187 |        0.769 |       0.791 |         0.209 |     0.448 |   0.659 |   0.979 |      1500 |
| spill_clonal    | E4          | autonomous |     -1 |        0.925 |        0.087 |       0.1   |         0.9   |     0.982 |   0.842 |   0.861 |       900 |
| spill_clonal    | E4          | spillover  |      2 |        0.955 |        0.055 |       0.067 |         0.933 |     0.85  |   0.484 |   0.989 |       780 |
| spill_clonal    | E4_ens      | autonomous |     -1 |        0.159 |        0.781 |       0.833 |         0.167 |     0.785 |   0.866 |   0.566 |       900 |
| spill_clonal    | E4_ens      | spillover  |      2 |        0.103 |        0.836 |       0.825 |         0.175 |     0.15  |   0.461 |   0.982 |       780 |
| spill_misassign | E4          | autonomous |     -1 |        0.947 |        0.062 |       0.057 |         0.943 |     0.995 |   0.902 |   0.911 |      1500 |
| spill_misassign | E4          | spillover  |      0 |        0.89  |        0.131 |     nan     |       nan     |     1     |   0.676 |   0.982 |       600 |
| spill_misassign | E4          | spillover  |      1 |        0.949 |        0.062 |       0.058 |         0.942 |     1     |   0.635 |   0.991 |      1500 |
| spill_misassign | E4          | spillover  |      2 |        0.972 |        0.033 |       0.031 |         0.969 |     0.944 |   0.611 |   0.992 |      1500 |
| spill_misassign | E4_ens      | autonomous |     -1 |        0.445 |        0.514 |       0.576 |         0.424 |     0.954 |   0.929 |   0.836 |      1500 |
| spill_misassign | E4_ens      | spillover  |      0 |        0.173 |        0.786 |     nan     |       nan     |     0.367 |   0.627 |   0.967 |       600 |
| spill_misassign | E4_ens      | spillover  |      1 |        0.19  |        0.77  |       0.789 |         0.211 |     0.337 |   0.646 |   0.984 |      1500 |
| spill_misassign | E4_ens      | spillover  |      2 |        0.193 |        0.762 |       0.79  |         0.21  |     0.337 |   0.625 |   0.983 |      1500 |
