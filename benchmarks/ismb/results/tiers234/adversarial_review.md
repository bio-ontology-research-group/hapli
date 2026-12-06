# Adversarial Review & Falsification Report

| Tier | Model / Subject | Attack | Verdict | Critique |
| :--- | :--- | :--- | :---: | :--- |
| Tier2 | `hapli` | `same_codon_translation_artifact` | **PASS** | Cross-codon (>2 bp) AUROC=0.6702 (long-range >30 bp=0.6477) holds independently of same-codon MNVs (0.9937). |
| Tier2 | `hapli` | `single_variant_confounding` | **PASS** | Joint scoring genuinely improves over single-variant baseline (AUROC 0.1022 -> 0.8763, gain=+0.7741). |
| Tier3 | `hapli` | `synthetic_vs_real_separation` | **PASS** | Includes 69 real biological relocation/decoy/BCA loci evaluated separately from 20 synthetic controls. |
| Tier3 | `hapli` | `retrocopy_and_pseudogene_false_rescue` | **PASS** | Retrocopy & pseudogene decoy false-rescue rate held at 0.0% (0/27 <= 5%). |
| Tier3 | `hapli` | `position_effect_blindness` | **CAVEAT** | CAVEAT_CDS_ONLY_BLIND_TO_POSITION_EFFECT: Only 8.3% (1/12) of pathogenic ectopic position-effect relocations were flagged as non-functional; intact-CDS bias persists. |
| Tier3 | `hapli` | `native_control_preservation` | **PASS** | Preserves 100.0% (10/10 >= 80%) of real native intact controls. |
| Tier4 | `hapli` | `naive_phased_min_null` | **PASS** | Beats naive phased min(hap1, hap2) on hard diploid regimes (AUROC 0.875 -> 1.0, delta=+0.1250). |
| Tier4 | `hapli` | `regime5_trans_over_rescue` | **PASS** | Regime 5 false-rescue rate on non-complementing recessive disease cases is 0.0% (0/271 <= 2%). |

**Summary:** 7 PASS, 1 CAVEAT, 0 DISPROVED.
