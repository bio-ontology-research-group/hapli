# Adversarial Review & Falsification Report

| Tier | Model / Subject | Attack | Verdict | Critique |
| :--- | :--- | :--- | :---: | :--- |
| Tier1 | `masked_esm2_t33_650M_UR50D` | `global_epistasis_monotone_null` | **CAVEAT** | Statistically positive but modest gain over additive monotone null (rho 0.3179 -> 0.3423, median delta=+0.0093, p=0.0033, wins=120/183; median post-isotonic residual rho=0.1211). |
| Tier1 | `masked_esm2_t33_650M_UR50D` | `matched_background_s_add_confound` | **CAVEAT** | CAVEAT_MATCHED_BACKGROUND_WEAK: corr(res, -s_add)=0.4184; matched-background rescue AUROC=0.6753 (null -s_add=0.5504, lift=+0.1249), matched-background synergy AUROC=0.4964 (null +s_add=0.4047). |
| Tier1 | `masked_esm2_t33_650M_UR50D` | `allosteric_non_contact_collapse` | **CAVEAT** | CAVEAT_CONTACT_ONLY: Beyond 8A, rescue AUROC collapses to 0.5054 (vs <8A=0.7824) and joint vs additive rho is 0.1373 vs 0.1483 (rho_far_e_exp=0.268); paper must NOT claim long-range 3D allosteric rescue. |
| Tier1 | `masked_esm2_t33_650M_UR50D` | `within_assay_permutation_null` | **PASS** | Both rescue (AUROC=0.8066, p=0.005) and synergy (AUROC=0.5823, p=0.005) beat within-assay permutation null. |
| Tier1 | `masked_esm2_t33_650M_UR50D` | `leave_one_assay_out_fragility` | **PASS** | Stable across assays under LOAO (median rho=0.284; without top '2K5P.pdb'=0.281). |
| Tier1 | `masked_esm2_t33_650M_UR50D::non_tsuboyama_functional_human` | `global_epistasis_monotone_null` | **DISPROVED** | DISPROVED_GLOBAL_EPISTASIS: Joint model (rho=0.4034) does NOT significantly beat monotone-invariant additive ranking (rho=0.4014, median delta=+0.0025, p=0.0631). |
| Tier1 | `masked_esm2_t33_650M_UR50D::non_tsuboyama_functional_human` | `matched_background_s_add_confound` | **DISPROVED** | DISPROVED_BACKGROUND_CONFOUND: Unmatched rescue AUROC (0.543) is confounded by corr(res, -s_add)=0.297 (null -s_add AUROC=0.5169). Under matched backgrounds, rescue AUROC=0.4658 (vs -s_add 0.4822) and synergy AUROC=0.4951. |
| Tier1 | `masked_esm2_t33_650M_UR50D::non_tsuboyama_functional_human` | `allosteric_non_contact_collapse` | **CAVEAT** | CAVEAT_CONTACT_ONLY: Beyond 8A, rescue AUROC collapses to 0.4554 (vs <8A=0.6384) and joint vs additive rho is 0.2758 vs 0.2735 (rho_far_e_exp=0.0287); paper must NOT claim long-range 3D allosteric rescue. |
| Tier1 | `masked_esm2_t33_650M_UR50D::non_tsuboyama_functional_human` | `within_assay_permutation_null` | **DISPROVED** | DISPROVED_PERMUTATION_NULL: Neither rescue (AUROC=0.543, p=0.1045) nor synergy (AUROC=0.4947, p=0.005) clears within-assay permutation null. |
| Tier1 | `masked_esm2_t33_650M_UR50D::non_tsuboyama_functional_human` | `leave_one_assay_out_fragility` | **PASS** | Stable across assays under LOAO (median rho=0.027; without top 'DLG4_HUMAN_Faure_2021'=0.024). |

**Summary:** 3 PASS, 4 CAVEAT, 3 DISPROVED.
