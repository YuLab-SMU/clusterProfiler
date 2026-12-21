# 机制解读重构评估报告（由 eval/run-eval.R 生成）

时间：2026-12-21T10:20:26+0800
manifest sha256：d138934855a445332d8c979ba8b79018d3469fb3ea1d6e7830a9c456b342d40e（bytes=4044; FROZEN.sha256 校验=TRUE）

总体：**PASS**

## 主门槛
- P1 类型化语义陷阱：36/36 -> PASS
- P2 旧 A 标签类型化降级与 necessity 保留 -> PASS
- P4 17-profile 候选召回非劣 -> PASS (hit1=6, hit5=10, hit10=13, pool=17)
- P6 工程/冻结/回归守卫 -> PASS

## 非门槛报告项
- P3 witness/system/direction 子报告：12/12
- P5 replay 诊断：ran=TRUE; rows 390->50; profiles 15->11; necessity_agreement=1; driver_support=0

## P2 指标
- legacy_a_driver_support_rate = 0
- legacy_a_driver_support_rate_de = 0
- legacy_a_necessity_support_rate = 1
- truth_necessity_retention = 1
- driver_state_all_undetermined = TRUE
- legacy_a_gap_completeness = TRUE

## P1 逐 case
| case | pass | state (got/exp) | gaps (got/exp) | sw (got/exp) | cw (got/exp) |
|---|---|---|---|---|---|
| binding_only_driver | TRUE | undetermined / undetermined | necessity_not_established;wrong_evidence_kind / necessity_not_established;wrong_evidence_kind | 0 / 0 | 0 / 0 |
| curated_prior_only_driver | TRUE | undetermined / undetermined | necessity_not_established;wrong_evidence_kind / necessity_not_established;wrong_evidence_kind | 0 / 0 | 0 / 0 |
| necessity_only_driver | TRUE | undetermined / undetermined | upstreamness_not_established / upstreamness_not_established | 1 / 1 | 0 / 0 |
| necessity_only_driver_de | TRUE | undetermined / undetermined | entity_is_de;upstreamness_not_established / entity_is_de;upstreamness_not_established | 1 / 1 | 0 / 0 |
| driver_full_support | TRUE | support / support |  /  | 2 / 2 | 0 / 0 |
| driver_same_witness_only | TRUE | undetermined / undetermined | insufficient_independent_witnesses / insufficient_independent_witnesses | 1 / 1 | 0 / 0 |
| driver_same_witness_relaxed | TRUE | support / support |  /  | 1 / 1 | 0 / 0 |
| driver_by_chain | TRUE | support / support |  /  | 2 / 2 | 0 / 0 |
| driver_mixed | TRUE | mixed / mixed |  /  | 2 / 2 | 1 / 1 |
| driver_conflict_only | TRUE | conflict / conflict |  /  | 0 / 0 | 1 / 1 |
| driver_foreign_system | TRUE | undetermined / undetermined | foreign_system_evidence / foreign_system_evidence | 0 / 0 | 0 / 0 |
| driver_unknown_system | TRUE | undetermined / undetermined | unknown_system_evidence / unknown_system_evidence | 0 / 0 | 0 / 0 |
| driver_only_failed | TRUE | noncomputable / noncomputable | only_failed_or_no_data / only_failed_or_no_data | 0 / 0 | 0 / 0 |
| driver_no_evidence | TRUE | undetermined / undetermined | no_evidence / no_evidence | 0 / 0 | 0 / 0 |
| driver_nonsignificant_not_conflict | TRUE | undetermined / undetermined | necessity_not_established;not_significant / necessity_not_established;not_significant | 0 / 0 | 0 / 0 |
| binding_mixed | TRUE | mixed / mixed |  /  | 1 / 1 | 1 / 1 |
| binding_categorical_support | TRUE | support / support |  /  | 1 / 1 | 0 / 0 |
| necessity_conflict | TRUE | conflict / conflict |  /  | 0 / 0 | 1 / 1 |
| witness_dedupe_sources | TRUE | support / support |  /  | 1 / 1 | 0 / 0 |
| driver_alias_match | TRUE | support / support |  /  | 2 / 2 | 0 / 0 |
| context_only_driver | TRUE | undetermined / undetermined | necessity_not_established;wrong_evidence_kind / necessity_not_established;wrong_evidence_kind | 0 / 0 | 0 / 0 |
| driver_is_de_full_support | TRUE | support / support | entity_is_de / entity_is_de | 2 / 2 | 0 / 0 |
| binding_same_witness_two_sources | TRUE | support / support |  /  | 1 / 1 | 0 / 0 |
| regulatory_prior_support | TRUE | support / support |  /  | 1 / 1 | 0 / 0 |
| sufficiency_support | TRUE | support / support |  /  | 1 / 1 | 0 / 0 |
| specificity_support | TRUE | support / support |  /  | 1 / 1 | 0 / 0 |
| chain_support | TRUE | support / support |  /  | 1 / 1 | 0 / 0 |
| driver_same_witness_support_oppose | TRUE | mixed / mixed |  /  | 1 / 1 | 1 / 1 |
| not_tested_only | TRUE | undetermined / undetermined | not_computed_evidence / not_computed_evidence | 0 / 0 | 0 / 0 |
| partial_failed_gap | TRUE | support / support | partial_failed / partial_failed | 1 / 1 | 0 / 0 |
| indeterminate_effect | TRUE | undetermined / undetermined | indeterminate_effect / indeterminate_effect | 0 / 0 | 0 / 0 |
| polarity_unspecified | TRUE | undetermined / undetermined | polarity_unspecified / polarity_unspecified | 0 / 0 | 0 / 0 |
| nonstat_false_opposes | TRUE | conflict / conflict |  /  | 0 / 0 | 1 / 1 |
| claim_system_unspecified | TRUE | support / support |  /  | 1 / 1 | 0 / 0 |
| no_data_only | TRUE | noncomputable / noncomputable | only_failed_or_no_data / only_failed_or_no_data | 0 / 0 | 0 / 0 |
| not_applicable_only | TRUE | undetermined / undetermined | not_computed_evidence / not_computed_evidence | 0 / 0 | 0 / 0 |

## P2 逐候选
| case | candidate | entity_is_de | necessity | driver | driver gaps |
|---|---|---|---|---|---|
| hypoxia | ATF3 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| hypoxia | CITED2 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| hypoxia | EGR1 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| hypoxia | HIF1A | FALSE | support | undetermined | upstreamness_not_established |
| hypoxia | HIF2A | FALSE | support | undetermined | upstreamness_not_established |
| hypoxia | KLF4 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| hypoxia | NOTCH3 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| hypoxia | PDGFB | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| hypoxia | PDK1 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| airway | ATF3 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| airway | CITED2 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| airway | FOXO1 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| airway | FOXO3 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| airway | GR | FALSE | support | undetermined | upstreamness_not_established |
| airway | PPARG | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| airway | SOX4 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| mcf7_esr1 | ESR1 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| mcf7_esr1 | PGR | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| mcf7_foxa1 | ATF3 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| mcf7_foxa1 | CCL5 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| mcf7_foxa1 | CD36 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| mcf7_foxa1 | CXCL8 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| mcf7_foxa1 | EPHA2 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| mcf7_foxa1 | FOXA1 | FALSE | support | undetermined | upstreamness_not_established |
| mcf7_foxa1 | IFITM1 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| mcf7_foxa1 | IL6 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| mcf7_foxa1 | JUNB | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| mcf7_foxa1 | NOX1 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| mcf7_foxa1 | OASL | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |
| mcf7_foxa1 | RSAD2 | TRUE | support | undetermined | entity_is_de;upstreamness_not_established |

## P4 逐 profile
| dataset | expected | found | rank | hit1 | hit5 | hit10 |
|---|---|---|---|---|---|---|
| 1 缺氧 GSE319526 | HIF1A | TRUE | 1 | TRUE | TRUE | TRUE |
| 2 airway 地塞米松 | NR3C1 | TRUE | 1 | TRUE | TRUE | TRUE |
| 3 MCF-7 ESR1 敲除 | ESR1 | TRUE | 639 | FALSE | FALSE | FALSE |
| 4 GSE286890 地塞米松 | NR3C1 | TRUE | 1 | TRUE | TRUE | TRUE |
| 5 GSE311462 雌二醇 | ESR1 | TRUE | 10 | FALSE | FALSE | TRUE |
| 6 GSE275316 舒拉芬 | NFE2L2 | TRUE | 20 | FALSE | FALSE | FALSE |
| 7 GSE286515 DHT | AR | TRUE | 2 | FALSE | TRUE | TRUE |
| 8 GSE285498 依托泊苷 | TP53 | TRUE | 1 | TRUE | TRUE | TRUE |
| 9 GSE348245 IL-6 | STAT3 | TRUE | 247 | FALSE | FALSE | FALSE |
| 10 GSE315572 骨化三醇 | VDR | TRUE | 151 | FALSE | FALSE | FALSE |
| 11 GSE276150 香烟提取物 | AHR | TRUE | 2 | FALSE | TRUE | TRUE |
| 12 Oci-AML3 毒胡萝卜素 24h | XBP1 | TRUE | 3 | FALSE | TRUE | TRUE |
| 13 HEK293T 毒胡萝卜素 24h | XBP1 | TRUE | 7 | FALSE | FALSE | TRUE |
| 13b Oci-AML3 毒胡萝卜素 4h | XBP1 | TRUE | 3 | FALSE | TRUE | TRUE |
| 14 PDAC-CAF IFN-gamma | STAT1 | TRUE | 1 | TRUE | TRUE | TRUE |
| 15 PDAC-CAF LPS | RELA | TRUE | 7 | FALSE | FALSE | TRUE |
| 16 A549 TGF-beta1 | SMAD3 | TRUE | 1 | TRUE | TRUE | TRUE |

## P7 两通道可行性（决策端点）
- P7 ran=TRUE; channelA candidates=0/30; channelA truth=0/4; driver support truth=0; downstream false support=0/26 (0); KnockTF truth covered=16/17, significant=8; decision=data-limited: specificity coverage below the pre-registered floor; no improvement claim

## P6 守卫项
- freeze_integrity=TRUE; frozen_self_anchor=TRUE; api_resolution=TRUE; load_all=TRUE; git_ok=TRUE; new_files_exist=TRUE; isolation_ok=TRUE; determinism_ok=TRUE; next_tests_ok=TRUE; report_ok=TRUE; new_tests_ok=TRUE; legacy_tests_ok=TRUE; old_files_untouched=TRUE; legacy_test_files_untouched=TRUE; old_exports_ok=TRUE; offline_static_ok=TRUE
- exported_ok=TRUE; docs_ok=TRUE; ast_parse_ok=TRUE; git_ok=TRUE
- P5 report: n_claim_keys=47; n_claims=94; n_evidence=50
- make_check: pending (required before merge/replace proposal; not run in this evaluation)
