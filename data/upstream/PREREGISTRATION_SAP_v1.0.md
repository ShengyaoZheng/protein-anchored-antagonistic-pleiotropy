# 预注册分析计划（SAP v1.0）——FinnGen R12 全量扫描与收窄规则

**锁定时间**：2026-12-22 18:24（Asia/Shanghai），**在 FinnGen 全量扫描开始之前**写入
**适用**：UKB-PPP cis-pQTL × FinnGen R12 全表型（2,489 终点）主扫描、以及其后的收窄、共定位、查新、止损
**文件指纹**：`md5(PREREGISTRATION_SAP_v1.0.md)` 见 `logs/PREREGISTRATION.md5`；代码指纹见 §6
**说明**：写此文件前已看过：BBJ v1 全量结果（574 条 q_glob 命中）、FinnGen 旧轮（94 蛋白）结果、FinnGen pilot（字母序前 314 终点）结果。**本文件规定的规则对所有尚未看过的 FinnGen 终点一视同仁，写完即锁，不再改。**

---

## 1. 主分析口径（Primary）

| 项 | 规定 |
|---|---|
| 暴露工具 | 1,736 个非回文 cis lead（来自 2,833 个有 cis 窗口的 UKB-PPP 蛋白；2,044 lead 剔 308 回文）；不再改工具集 |
| 结局 | FinnGen R12 全部 **2,489** 个终点（位置匹配 chr:pos + ref/alt 对齐） |
| 检验 | 每蛋白×终点 1 个工具 → 单 SNP Wald ratio（= IVW 固定效应）：β=β_out/β_exp，SE=SE_out/\|β_exp\|，z=β/SE，双侧 P |
| **多重比较（主口径）** | **全局 BH-FDR q_glob < 0.05（全家庭 = 本次 FinnGen 全部有效检验，≈4.32M）** |
| 描述性口径（不进主判） | 蛋白内 BH q_prot、表型内 BH q_pheno、名义阈值（P<5e-8、P<1e-5）→ 仅作描述与排序，不单独作为“通过”依据 |
| 剔除区 | **MHC（chr6:25–34 Mb，hg38）从主“命中”中剔除**，保留 `MHC=yes` 标记单独附表、不解读 |
| 效应方向 | `alt==ea & ref==oa → +β`；`ref==ea & alt==oa → −β`；其他 → skip；β/SE 非有限 → skip；SE≤0 → skip |
| 输出 | `res/mr_scan_finngen.tsv.gz`（全量行，含 q_glob、q_prot、q_pheno、Q、sign_conc）与 `res/hits_qglob005.tsv`（q_glob<0.05，含 95% CI、工具位点） |

> BBJ 面板：同口径（q_glob<0.05 主口径）；但**只作参考（方向一致性）**，不作为收窄的通过条件。

## 2. 收窄（narrow-down）规则——写死，按顺序执行

**Step 1 屏阳（screen-positive）**：FinnGen 主分析中 **非 MHC + q_glob<0.05** 的蛋白—终点对（`screen_pos`）。

**Step 2 共定位（coloc）**：对 Step 1 的每一对做 UKB-PPP cis 区域 × FinnGen 同区域 coloc（coloc.abf，默认先验；完整 PP.H0–H4 入表；LD 参考 = 1000G EUR；MAF≥0.01；每条至少 100 个共同 SNP 才判读，否则记“无法判断”）。
- **coloc 阳性（coloc_pos）** = **PP.H4 ≥ 0.80**；
- 0.50–0.80 = 有一定支持（`coloc_suggest`）；
- <0.50 = 不支持（`coloc_no`）；数据不足 = `coloc_na`。
- 多独立信号区域：以 SuSiE-coloc 为裁定（若两者结论冲突，报告两者，按低者计）。

**Step 3 查新（仅对 `coloc_pos` 条目）**：对每条 `coloc_pos` 做统一检索，来源：GWAS Catalog、Open Targets Genetics、PubMed（蛋白名/基因名/rsID + 疾病；+ Mendelian randomization；+ colocalization；+ GWAS）。
- 任一条命中「同一蛋白–同一表型（或同一疾病谱）的已发表 MR/coloc/观察性遗传关联」→ 记为 **已知（`known`）**；
- 均未命中 → **未报道（`novel_screen`）**；
- 检索日期、检索串、命中文献（PMID/DOI/链接）记录在 `novelty_log.tsv`。

**Step 4 定 Tier（固定定义，不得事后调）**

| Tier | 定义 |
|---|---|
| **Tier 1（强共定位且未报道）** | `非MHC` + `q_glob<0.05` + `coloc H4≥0.80` + `novel_screen` + （若该蛋白-表型在 ±100 kb 窗口亦有 q_glob<0.05 或方向一致） |
| **Tier 2** | `非MHC` + `q_glob<0.05` +（`coloc_suggest 0.5≤H4<0.8` 或 `coloc_pos 但 known`） |
| **Tier 3** | 其余（仅名义显著 / 无 coloc / 数据不足）→ 补充材料或线索，不入核心结论 |

**BBJ 的角色**：只对 Tier 1/2 的蛋白—可映射表型（T1D、T2D、BMI、Hei 等 15–40 个映射终点）报告方向一致与否；BBJ 一致 = 支持性（`supportive`），**不一致或缺失不影响 Tier 定级**；不称 BBJ 为独立验证。

**±100 kb 敏感性**：Tier 1 候选需复核（在 ±100 kb 窗口下 q_glob<0.05 或方向一致）；不符合则降 Tier 2 并记录原因。
**多工具 clumping 敏感性**：1000G EUR clumping 后若该蛋白 k≥2，则多工具 IVW 与单工具需方向一致；不一致降级。
**回文 308 敏感性**：定向回扫作为附录，不作为 Tier 条件。

## 3. 止损线（写死）

**统计对象 = Tier 1 的条目数 N_T1（满足“非 MHC + q_glob<0.05 + coloc H4≥0.80 + novel_screen”的蛋白—终点对）。**

| 情形 | 动作 |
|---|---|
| **N_T1 ≥ 5** | 冲高分：按“1–2 个新轴”写故事型，目标 C 档（Diabetologia / Diabetes / Atherosclerosis / J Lipid Res） |
| **1 ≤ N_T1 ≤ 4** | 不冲高分：按资源型/图谱型写（目标 B 档：EJHG / J Hum Genet / HMG / Clinical Genetics / Genetic Epidemiology），Tier 1 作亮点但不吹 |
| **N_T1 = 0** | 资源/数据型短文或并入大项目；不编故事 |

**止损线 = 5（Tier 1 少于 5 个就不冲高分）**。
**额外红线**：若 `coloc_pos` 总数 <5，同样不冲高分（说明没有足够共定位支撑）。
**不允许**：拿 q_prot/q_pheno 或名义 P 当主口径补数；把 known 改写成 novel；把 MHC 计入；把 BBJ 说成独立验证。

## 4. 一级结果汇报规则

- 全部结果按 q_glob、q_prot、q_pheno 三口径分别计数；报告 `screen_pos` 数、`coloc_pos` 数、`novel_screen` 数、`Tier 1/2/3` 数。
- 论文/汇报里每一个数字可回溯到 `res/mr_scan_finngen.tsv.gz` 的行。
- 不隐瞒阴性：`coloc_no`、`coloc_na` 数量照报。

## 5. 修订（amendment）规则

写完本文件后，任何改动必须：
1. 以 `AMENDMENT_n.md` 形式另建文件，写明时间、改什么、为什么、是否已看过相关结果；
2. 不得修改本文件原文；原文件 md5 保留。

## 6. 代码与文件指纹（锁定）

| 文件 | md5 |
|---|---|
| `finngen_pqtl_scan/scripts/extract_finngen.py` | `04ba6e568897ad9c767d0aedba226d19` |
| `finngen_pqtl_scan/scripts/scan_finngen.py` | `602764cef9bd183a62c96a9d327a81f1` |
| `bbj_pqtl_scan/scripts/build_windows.py` | `3170125452b9804a2103a4a29fc4379c` |
| `bbj_pqtl_scan/scripts/extract_cis.py` | `2a56e43674b61e73edbfa3a90346d1f8` |
| `bbj_pqtl_scan/scripts/build_instruments.py` | `8070d8fe25d562af52c4e42824f736ee` |
| `bbj_pqtl_scan/scripts/extract_bbj.py` | `694150134a2a7d0e8cee418b0120d508` |
| `bbj_pqtl_scan/scripts/scan.py` | `8483fa9cea34700e84edc6273d383ac2` |

**扫描起始状态**：FinnGen outcome 已抽 314 / 2,489（pilot，已校验）；待续抽 2,175 个终点（`extract_finngen.py 8`，断点续跑）；随后 `scan_finngen.py` 全量（1,736 蛋白 × 2,489 终点 ≈ 4.32M 检验）。

---

*锁定于 2026-12-22 18:24，之后只追加 amendment，不改本文。*