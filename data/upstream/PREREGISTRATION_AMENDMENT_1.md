# PREREGISTRATION AMENDMENT 1（v1.1）

- 日期：2026-12-22 20:55（CST）
- 基础文件：`PREREGISTRATION_SAP_v1.0.md`（md5 `065282a3d36cf0168aee829a4726a3c0`，原文件不动）、`EXECUTION_PLAN_v3.md`
- 依据：Stage 2（coloc.abf 全量）与 Stage 3（PubMed 严格检索）执行后暴露的问题，以及 2026-12-22 20:50 审稿式反馈。
- 原则：按 SAP §2 约定"改规则只能另建 AMENDMENT_n.md"；本文件只增补，不删除 v1.0 任何阈值；所有变更均在看 Stage 3/4 最终计数之前写入。

## A1. 规则变更

### A1.1 N_T1 双轨定义（替代原"单一 N_T1 粗算"分叉）

原 v1.0 Step 4 的 Tier 1 定义不变，仅在"是否启动 SuSiE 阶段"前新增两套计数：

- **潜在 Tier 1（`N_T1_pot`）**：满足 v1.0 Tier 1 全部条件，其中
  - 共定位 = `coloc.abf` H4≥0.80（尚未跑 SuSiE 的条目按 abf 计，但标记 `susie_pending=1`）；
  - 查新 = 自动初筛未见报道（PubMed 严格+放宽均 0 命中，或放宽有命中但标题初筛非遗传关联；GWAS Catalog 无同疾病/同疾病谱命中）；
  - ±100 kb 窗口复核通过（见 A1.4）：要么 p 通过"全量 q_glob=0.05 对应的 p 阈值"，要么方向一致。
- **保守 Tier 1（`N_T1_cons`）**：在 `N_T1_pot` 基础上再全部满足
  1. **多信号裁定通过**：SuSiE-coloc 或条件分析后 H4 仍≥0.80（未做 SuSiE 的记 `susie_pending=1`，**不计入 cons**）；
  2. **人工复核通过**：读题录后确认"同一蛋白–同一表型（或同疾病谱）无已发表 MR/coloc/遗传关联"；
  3. **共享信号簇去重**：同一信号簇（top SNP 相距 ≤1 Mb 或 LD r²>0.1 的蛋白–表型对）只计 1 个（见 A1.5）；
  4. **GWAS Catalog 同疾病/同疾病谱无命中**（见 A1.3）。

**分叉规则（替代原"粗算 <5 就不做 SuSiE"）**
- `N_T1_cons ≥ 2` **或** `N_T1_pot ≥ 5` → 进入 Stage B：对 Top 20–30 候选（按 H4、|β|/SE、是否独立信号簇、疾病负载排序）做小规模 SuSiE-coloc + 全敏感性复核；
- `N_T1_cons = 0–1` 且 `N_T1_pot < 5` → 转 B 档资源型写法，但**仍对 Top 5–10 候选做 SuSiE-coloc**（低成本保险，避免把"多信号假高"或"abf 被多信号压低"误判）；
- 同步报告：H4≥0.99 但 SNP 覆盖不足而降级的条目数、回文位点数、同区共享信号簇数。

### A1.2 查新升级（Step 3 → 3.1 / 3.2 / 3.3 / 3.4）

- **3.1 PubMed 三级检索**：
  - 严格（v2，已跑完，1,296 对 → 223 有命中 / 1,073 为 0）；
  - 放宽（broad：去精确短语限制，补 genetic/genetics/genome-wide/GWAS/Mendelian/pQTL/QTL/variant/polymorphism/allele/SNP/heritability/locus/causal/polygenic 等词；对严格 0 命中的 1,053 个 symbol×term 组合重查）；
  - 宽松（loose：`SYMBOL[tiab] AND "term"[tiab]`，不带遗传词；仅当 broad 仍为 0 时跑；命中取标题供人工分诊）。
  - **人工只有 Tier 候选读题录**（`N_T1_pot` 全部 + 排序 Top 30），不逐条读全量。
- **3.2 GWAS Catalog**：不只按 lead rsID；同步查
  - rsID（lead 工具 `inst_rsid` + coloc top `top_rsid`）；
  - chr:pos（GRCh38，±500 kb 窗口内的关联，可用时）；
  - 基因名（symbol）、蛋白名、疾病名/同义名（清洗词 + FinnGen label 词干）；
  - 每次查询记录查询串、日期、命中数、命中类型；接口不稳时按"重试 + 降并发"处理，失败条目单列 `query_failed`，不静默丢弃。
- **3.3 Open Targets**：只作补充证据，不作为单独定 known 的判据；改用遗传证据数据源（如 `gwas_credible_sets` 等）过滤；命中写入 `ot_support` 列。
- **3.4 疾病谱继承**：满足以下任一即继承已知 → `known`：
  - pheno 代码前缀相同（如 `N14_ENDOMETRIOSIS` → `N14_ENDOMETRIOSIS_OVARY`、`I9_HYPTENS` → `I9_HYPTENSESS`、`T2D` → `T2D_WIDE`）；
  - 清洗后的疾病词存在包含关系（如 "Endometriosis" ⊂ "Endometriosis of ovary"）。
- **novelty_log.tsv 字段（最低要求）**：`oid, symbol, pheno, database, query, query_date, n_hits, hit_type (protein-disease / gene-disease / rsID / same-locus / same-mechanism), pmids, manual_conclusion (known / likely_novel / novel / uncertain), note`。

### A1.3 GWAS Catalog 的定位规则

- lead/top rsID 命中"同疾病或同疾病谱"的 GWAS Catalog 关联 → 记 `gwas_locus_known=1`（按 v1.0 第 36 行：rsID+疾病命中 → known）；
- 仅命中"其他疾病"（同一 rsID 多效性）→ 只记为 `pleiotropic_locus=1`，不直接判 known，供人工与 SuSiE 参考；
- 按基因名/蛋白名 + 疾病名查到已发表关联 → 记 `gene_disease_known=1`；
- 查询失败/无法判定 → 记 `uncertain`，不算 novel，最终由人工定。

### A1.4 ±100 kb 窗口复核的操作化定义（补 v1.0 第 50 行）

- 主分析窗口为 TSS±500 kb（`windows.tsv`）；敏感性窗口为 TSS±100 kb。
- 对每个待复核 pair：从 UKB-PPP cis 文件中取 TSS±100 kb 内的显著 SNP（P<5e-8，maf≥0.01），LD clumping（1000G EUR，r²<0.1，窗口 1 Mb）得 k' 个工具；从 FinnGen R12 对应终点 tabix 拉取这些 SNP 的效应，等位对齐后做固定效应 IVW。
- "q_glob<0.05"判定：用全量 4,074,493 次检验中 q_glob<0.05 对应的最大 p 值作为阈值 \(p^*\)；±100 kb 的 p < \(p^*\) 视为通过；否则看方向是否与主分析一致。
- 若 ±100 kb 内无任何 P<5e-8 的 SNP（罕见）→ 记 `no_sig_in_100kb`，按"未通过"降级并注明。

### A1.5 共享信号簇去重

- 对 `coloc_pos` 全部条目，按 `top_rsid` 相同或 `top_pos` 相距 ≤1 Mb（同染色体）聚类为"信号簇"；同一簇内的多个蛋白–表型对合并计数为 1 个独立信号。
- Tier 表新增列：`cluster_id`、`cluster_n_proteins`、`cluster_n_pairs`。
- 文章正文按"信号簇"计数，不按"蛋白条目"计数；簇内多蛋白只在表格列全部成员。

### A1.6 档位含义（明确化）

- **C 档（高目标）**：Diabetologia / Diabetes / Atherosclerosis / J Lipid Res，前提 `N_T1_cons ≥ 2 或 N_T1_pot ≥ 5`；
- **B 档（资源型/图谱型）**：EJHG / J Hum Genet / HMG / Clinical Genetics / Genetic Epidemiology，前提 `N_T1_cons = 0–1 且 N_T1_pot < 5` 或无强新轴；
- **0 档**：资源型短文、预印本 + 公开数据库，不编故事。

### A1.7 预算与资源（现实化）

- Stage B 按 **3–6 h** 墙钟预算（网络瓶颈：GWAS Catalog API 响应 4–15 s/页且 503 频发；1000G 下载未测速）；4 vCPU / 7 GB 内存，SuSiE 逐区域串行，单次 ≤20 区域。
- 1000G LD 分祖源：UKB-PPP + FinnGen（EUR 主导）用 1000G EUR；涉及 BBJ（EAS）映射的敏感性用 1000G EAS。

### A1.8 不变项

- 表述红线：写"新的蛋白–疾病关联"，不写"新位点"；
- BBJ 只作 Tier1/2 可映射表型的方向一致支持，不称独立验证；
- 不改 `PREREGISTRATION_SAP_v1.0.md` 文件本身；
- 发现新结果/意外先口头报告，不夸大。

## A2. 修正后的执行顺序

1. **Stage A（查新补齐）**：PubMed broad/loose 复筛（后台运行中）→ 疾病谱继承 → GWAS Catalog（先按 rsID 对 Tier 候选，再对剩余）→ OT 遗传证据过滤 → 合并 `coloc/novelty_final.tsv` + `novelty_log.tsv`。
2. **Stage A′（双轨计数）**：±100 kb 复核 + 信号簇聚类 → `N_T1_pot` / `N_T1_cons`（cons 先按"未做 SuSiE 不计入"给区间）→ 触发分叉。
3. **Stage B（Top 20–30 候选）**：1000G EUR（+EAS 如需）→ SuSiE-coloc → 多工具 clumping → 回文 308 定向回扫 → 更新 cons。
4. **Stage C（定级与交付）**：Tier 1/2/3 双轨表、止损线判断、`FINNGEN_STAGE34_RESULTS.md`、自查清单（无法确认写"待作者核实"）、脚本 md5。