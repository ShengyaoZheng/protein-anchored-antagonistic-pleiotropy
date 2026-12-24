# SAP AMENDMENT 2（v1.2，归档完整性、标签溯源与统计软件设置说明）

依据 SAP v1.0 §5（修订规则：不改写已归档的 SAP v1.0 原文，另建 AMENDMENT_n.md，写明修订时间、修订内容、修订原因、修订时是否已看过相关结果）记录如下。

- 修订日期（仅归档元数据，不在正文或 Cover Letter 展示）：2026-12-24
- 修订性质：**文档、归档完整性与标签口径说明性修订；不改变任何统计门槛、检验数、P 值、FDR 家族、共定位后验概率、分层代码判定规则或样本排除规则。** 原 SAP v1.0 文件（MD5 `065282a3d36cf0168aee829a4726a3c0`）与 §6 所列 7 个脚本保持字节不变。
- 修订时是否已看过相关结果：**是。** 本修订是在完成 FinnGen R12 全量扫描、coloc.abf 共定位、上游 Stage B 部分 SuSiE 裁决与下游深度分析之后，为修正打包遗漏、标签解释和软件参数显式化而制定。它只改变文字归属与补充非门控敏感性对照，不为任何已有显著结果新造判据，也不重选候选蛋白。

## A2.1 归档补全 SAP Amendment 1（v1.1）
v8 复现包收录了 `PREREGISTRATION_SAP_v1.0.md`，但漏拷上游已执行的 Amendment 1（v1.1，`PREREGISTRATION_AMENDMENT_1.md`，MD5 `a4349484289d2a1ec059bad115465b68`）。本包按原字节补回该文件，并在正文 Methods 如实说明两标签到多标签的演变：
1. SAP v1.0 制定时仅定义 `known` 与 `novel_screen` 两类查新标签；
2. Amendment 1（v1.1）在 coloc.abf 单 SNP 共定位和 strict PubMed 检索之后形成，引入双轨候选层级（`N_T1_pot` 与 `N_T1_cons`）、`tier_pot` 规则、人工 `likely_novel` 复核和疾病谱继承、Open Targets / GWAS Catalog 规则（查询失败记 `uncertain`）；
3. 实际执行的 `novelty_final.py` 将疾病谱继承（`known_inherited == 1`）并入 `known`，并对 1 对 GWAS 目录宽泛命中未裁决项输出 `uncertain`（最终 1,296 对 `coloc_pos` 中：`novel_screen` 864、`known` 431（含 `known_inherited=1` 的 29 对）、`uncertain` 1 对）。
因此正文不再写“SAP 预先规定三个查新标签”，也不使用前瞻盲法注册（pre-registration）表述。SAP v1.0 在制定前已查看过 BBJ v1 全扫描结果（574 条全局 `q_glob` 命中）、较早 FinnGen 轮次（94 个蛋白）和字母序前 314 个终点的 pilot；v1.1 又在单 SNP coloc 与 PubMed 检索后形成，故统一界定为**有版本控制的内部统计分析计划（version-controlled internal statistical analysis plan）**，正文只区分 `SAP-specified`（上游计划规定）与 `post hoc`（下游事后）两类分析。

## A2.2 `tier_pot` 与 `tier_final` 的真实关系及部分裁决边界
- `tier_pot` 由 `stage4_tier.py` 确定性生成，在 1,296 对 `coloc_pos` 上分布为 `Tier1_pot` 764、`Tier2` 431、`Tier3` 101。
- `tier_final` 并非对全部 1,296 对完成 SuSiE 裁决后的“SAP 最终保守 Tier 1”，而是上游部分事后裁决台账：
  - 上游 Stage B 只对 `Tier1_pot` 按信号簇选取的代表对中的 23 对运行了 SuSiE-coloc（对应 `susie/results_a.tsv` 14 行与 `results_b.tsv` 中属于 1,296 集合的部分），其中 21 对有数值 `susie_h4_max`，2 对返回 `no_summary`（无 H4）；`susie_results.tsv` 另有 5 对不在 1,296 集合内的 CFHR 家族蛋白–`H7_AMD` 配对，用于单独裁决 ABF 将 AMD 判为 H3=1/H4≈0 的多信号假象（`CFHR5` SuSiE H4=1.0000，其余 4 个 H4 < 0.016）。
  - 人工复核表 `manual_review_top.tsv` 覆盖 15 对：`likely_novel` 9、`likely_known` 4、`uncertain` 2。
  - 所有 `tier_pot == Tier1_pot` 对还接受了 ±500 kb 窗口方向一致性检查（`sens500`），其中 4 对方向不一致（`sens500_pass = False`，满足 `dir_ok & (k500 >= 2 | pass_p_500)` 解析规则）被降为 `Tier2`（`tier_reason = pass+sens500_fail`）。
- 精确流向（由本包 `stage0c_rebuild_tier_ledger.py` 从打包的 SuSiE 结果、人工裁决、±500 kb 原始字段与 `tier_pot` 离线重算，并与归档 `tier_final` 和 `tier_reason` 断言 1,296 行全部 0 差异）：
  - `Tier1_pot`（764）→ `Tier1_cons` 9 + `Tier1_pot_pending` 737 + 降至 `Tier2` 18（`susie_drop_conflict` 6、`susie_hold_manual_likely_known` 4、`susie_na:no_summary` 2、`susie_hold_manual_uncertain` 2、`pass+sens500_fail` 4）；
  - `Tier2_pot`（431，`known_colpos`）全部保持 `Tier2`，加上述 18 对后 `Tier2` 合计 449；
  - `Tier3`（101）全部保持 `Tier3`。
- `tier_final` 仅作描述性补充信息，**不用于本文下游 12 蛋白深度面板的任何门控、分层或主张**。工作表 S17 更名为 `S17_SAP_Tier_Ledger`，如实标注该台账为“部分事后裁决（partial post hoc adjudication）”。

## A2.3 下游 interpretive 分层（anchor/control/secondary/excluded）与跨域描述的区别
下游 12 蛋白的分层由 `stage5_build_tables.py` 确定性给出（事后规则）：
- 先排除 `st_fail`（任一边 Steiger 方向不一致且 `P < 0.05`）或 `pk_fail`（至少有一个初始 Pan-UKB ICD-10 代理映射且所有映射边均未按“同向且 P < 0.05”复制）的非对照蛋白；
- `control` 为生物学参照对照蛋白 FSHB 与 IL10；
- 其余蛋白中，若至少一条边**同时满足**查新标签 `novel_screen`、有初始 Pan-UKB 映射且该映射在 Pan-UKB 以同向 `P < 0.05` 复制，则归为 `anchor`；不满足该条件的剩余非对照蛋白为 `secondary`（BMP6、EFEMP1）。

该 `anchor` 代码规则**不含“跨疾病域”条件**。在 3 个 anchor 蛋白中，只有 TGFB1（Circulatory `I9_CABG` 与 Eye `H7_RETINASEPAR`）和 SDCCAG8（Circulatory `I9_ANGINA` 与 Neoplasm `C3_THYROID_PAPILLARY_ADENO_EXALLC`）的两条代表边跨疾病域；PDLIM5 两条代表边（前列腺癌 `C3_PROSTATE_EXALLC` 与子宫肌瘤 `CD2_BENIGN_LEIOMYOMA_UTERI`）均属 Neoplasm 大类（`rep_extremes_cross_disease_domain = False`），是肿瘤域内不同性别特异终点的方向对比。正文与 Cover Letter 相应改为：
- anchor 定义为“证据优先级分层（含一条在 Pan-UKB 复制的 `novel_screen` 映射边）”，不再把“跨无关疾病域”写成 anchor 定义；
- PDLIM5 解释为同域内跨性别/性别特异组织方向对比（提示性别分层安全性假说，而非同一个体同时承受跨疾病获益与风险）；跨域用药获益–风险权衡仅落在 TGFB1 与 SDCCAG8。
分层成员与所有统计数值不变。

## A2.4 SuSiE-coloc 残差方差参数显式化与非门控敏感性对照
本包运行环境 susieR 0.14.2 中，`susie_rss` 在传入汇总 z 分数和样本量 `n` 时，`estimate_residual_variance` 默认值为 `FALSE`（残差方差固定为 1）。为避免其他 susieR 版本默认 `TRUE` 导致的跨环境不可复现，本包在 `susie_coloc.R` 中对主分析**显式指定 `estimate_residual_variance=FALSE`**，并在同一清理后的 LD 矩阵上同步运行 `estimate_residual_variance=TRUE` 敏感性拟合：
- 主分析结果写入原 `stage3b_susie_coloc.tsv`（13 列、行序与原逻辑完全一致）；
- 敏感性结果与两模式残差方差/收敛对照写入 `stage3b_susie_coloc_ervTRUE.tsv` 与 `stage3b_susie_erv_comparison_metrics.tsv`，并并入工作表 S9（新增残差方差、`erv=TRUE` 的 H4/可信集数/收敛状态及 H4 绝对差列）。
该敏感性对照不改变任何主分析数值，只直接回应“`n_cs2 = 0` 是否由残差方差估计造成”的潜在疑问。

## A2.5 补充列与补充表（全部为新增描述/敏感性输出，不改既有主结果）
1. **S8（WM 与 leave-one-out IVW）**：原代码已算 `beta_wm`（`stage2b_mr.py`），但未并入 S8 且未算加权中位数 SE。`wm_loo_robustness.py`（`run_repro.sh` 独立步骤 27，结果由步骤 30 `stage7_build_esm.py` 合入 S8） 对四套工具集（主 `P5e8_r205`、LD `r2_01`、`P1e4_r205`、`P1e4_r2_01`）输出 `wm_<tag>_beta`（与原 `beta_wm` 断言误差 < 1e-12）、10,000 次非参数 bootstrap SE（SHA-256 派生固定种子，跨运行完全确定）、95% CI（±1.96 SE）、P 值；`k = 1` 时退化为单 SNP Wald ratio 并使用解析 SE。同时输出原代码定义的 **leave-one-out 固定效应 IVW 上下界**（剔除第 j 个工具后权重归零重算 IVW 加权均值，与原 `loo_min/loo_max` 断言误差 < 1e-12），命名为 `loo_ivw_<tag>_min/max`（`k = 1` 时留空并在表注说明）。
2. **S11 与新增 S11b（EFEMP1 `rs17278665` 跨队列对拍与两信号 GLS）**：
   - 明确 `r_ld` 按 pQTL effect allele 对齐（`G`/`G` 编码，`r_ld = -0.2459`），新增按蛋白升高等位对齐的 `r_ld_protein_raising_alleles`（`rs3791679` 的 `G` 与 `rs17278665` 的 `C`，由打包的 503 份 1000G EUR 基因型剂量离线重算，`r = +0.2459`，`r² = 0.0605`）。条件化 Wald 比值对单 SNP 等位编码整体翻转严格不变（分子分母同时变号）。
   - 新增 `efemp1_crosscheck.py` 从打包的原始 SNP 快照离线计算五个数据集的 lead 单 SNP Wald OR、次信号单 SNP Wald OR、两信号独立 IVW 与 **相关感知 GLS 两信号 IVW 及其 Cochran Q**（`V = R * outer(seo, seo)`）：FinnGen R12 `K11_HERING`、FinnGen R13 `K11_HERING`、Pan-UK Biobank `K40`（与已发表 Wang et al., 2026, *J Cell Mol Med* 同终点直接对拍）以及本研究原 S11 的 R12 `HERING_UNILATERAL` 与 R12 `O15_LABOUR_LONG`。S11 两行同步并入对应 R12 终点的 GLS 列；完整五数据集结果放入新增 `S11b_EFEMP1_HerniaCross`。
3. **新增 S18（BBJ 跨祖源方向参考，回应正文悬空引用）**：`stage7b_bbj_directional.py` 用 SAP 的固定映射表 `MAP`（31 个 FinnGen 终点映射到 31 个不同的 BBJ 表型标签）和打包的 BBJ 汇总统计切片，对全部 1,296 对 `coloc_pos` 生成无重复 `(oid, pheno, bbj_pheno)` 键的长表（1,578 行），未映射或映射后 BBJ 未测到工具的行均显式保留（`no_bbj_mapping`、`not_tested_in_bbj`），方向类别互斥且完备。BBJ 暴露工具与 FinnGen 主扫描相同（UKB-PPP 欧洲 cis lead SNP，单 SNP Wald ratio），结局为日本人群 BBJ 220 个 GWAS（182 二元 SAIGE + 38 定量 BOLT），仅作跨祖源方向参考，不进入任何 FDR 家族或蛋白门控。
4. 工作表总数由 19 变为 **21**（Cover + 20 个数据表；新增 `S11b`、`S18`，S17 更名）。`run_repro.sh` 总步数由 v8 的 26 步变为 **30**（新增 4 步：`03_stage0c_tier_ledger`（`stage0c_rebuild_tier_ledger.py`）、`27_wm_loo`（`wm_loo_robustness.py`）、`28_efemp1_gls`（`efemp1_crosscheck.py`）与 `29_bbj_directional`（`stage7b_bbj_directional.py`），工作簿汇总在步骤 `30_esm`）。
