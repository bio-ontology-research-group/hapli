# Direct Paired Per-Assay Bootstrap Audit — Option D v2 (Domain-Invariant Residual-Gated) & Option C Ensembles

| Comparison | Metric | Ref -> New Median Rho | Median Delta | Assay Wins | Bootstrap p |
| :--- | :--- | :---: | :---: | :---: | :---: |
| `haplinet_v2_full__tsuboyama_test` vs `optC_thermompnn_d__tsuboyama_test` | joint_sab | 0.7083 -> 0.6909 | -0.0028 | 8/20 | p=0.7473 |
| `haplinet_v2_full__tsuboyama_test` vs `optC_thermompnn_d__tsuboyama_test` | res_eexp | 0.3563 -> 0.2351 | -0.1133 | 4/20 | p=0.9950 |
| `haplinet_v2_full__tsuboyama_test` vs `optC_prosst2048__tsuboyama_test` | joint_sab | 0.3036 -> 0.6909 | +0.2424 | 19/20 | p=0.0010 |
| `haplinet_v2_full__tsuboyama_test` vs `optC_masked_esm2__tsuboyama_test` | joint_sab | 0.3009 -> 0.6909 | +0.3179 | 20/20 | p=0.0010 |
| `haplinet_v2_full__tsuboyama_test` vs `optC_trio_unsupervised_ens__tsuboyama_test` | joint_sab | 0.4864 -> 0.6909 | +0.1253 | 20/20 | p=0.0010 |
| `haplinet_v2_full__tsuboyama_test` vs `baseline_ridge_null_tsuboyama_test` | joint_sab | 0.6506 -> 0.6909 | +0.0281 | 13/20 | p=0.0899 |
| `haplinet_v2_full__tsuboyama_test` vs `baseline_hgbm_null_tsuboyama_test` | joint_sab | 0.6372 -> 0.6909 | +0.0389 | 15/20 | p=0.0130 |
| `haplinet_v2_full__tsuboyama_test` vs `haplinet_v2_no_3d__tsuboyama_test` | joint_sab | 0.3878 -> 0.6909 | +0.2711 | 17/20 | p=0.0010 |
| `haplinet_v2_full__tsuboyama_test` vs `haplinet_v2_mit_permissive__tsuboyama_test` | joint_sab | 0.7137 -> 0.6909 | -0.0035 | 7/20 | p=0.8811 |
| `optC_trio_unsupervised_ens__tsuboyama_test` vs `optC_thermompnn_d__tsuboyama_test` | joint_sab | 0.7083 -> 0.4864 | -0.1620 | 2/20 | p=1.0000 |
| `haplinet_v2_full__human_zeroshot` vs `optC_prosst2048__human_zeroshot` | joint_sab | 0.6186 -> 0.4278 | -0.0947 | 0/6 | p=1.0000 |
| `haplinet_v2_full__human_zeroshot` vs `optC_thermompnn_d__human_zeroshot` | joint_sab | 0.3681 -> 0.4278 | +0.0784 | 6/6 | p=0.0010 |
| `haplinet_v2_full__human_zeroshot` vs `optC_masked_esm2__human_zeroshot` | joint_sab | 0.4034 -> 0.4278 | -0.0045 | 3/6 | p=0.5784 |
| `optC_trio_unsupervised_ens__human_zeroshot` vs `optC_prosst2048__human_zeroshot` | joint_sab | 0.6186 -> 0.5733 | -0.0453 | 2/6 | p=0.8951 |
| `optC_plm_duo_unsupervised_ens__human_zeroshot` vs `optC_prosst2048__human_zeroshot` | joint_sab | 0.6186 -> 0.5420 | -0.0212 | 1/6 | p=0.9660 |
| `haplinet_v2_loho_cv__human` vs `optC_prosst2048__human_zeroshot` | joint_sab | 0.6186 -> 0.5517 | -0.0304 | 2/6 | p=0.8761 |
| `haplinet_v2_loho_cv__human` vs `optC_trio_unsupervised_ens__human_zeroshot` | joint_sab | 0.5733 -> 0.5517 | +0.0142 | 3/6 | p=0.3357 |
| `haplinet_v2_loho_cv__human` vs `baseline_ridge_loho_cv_human` | joint_sab | 0.4692 -> 0.5517 | +0.0414 | 6/6 | p=0.0010 |
| `haplinet_v2_loho_cv__human` vs `baseline_hgbm_loho_cv_human` | joint_sab | 0.3913 -> 0.5517 | +0.0774 | 6/6 | p=0.0010 |
