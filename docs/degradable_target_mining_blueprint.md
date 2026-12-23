# 公开数据驱动的“高价值可降解靶点”挖掘方案与数据源清单

本方案旨在通过多维公开数据的正交融合，系统性筛选出**“降解显著优于抑制（Degradation-over-Inhibition）”**、具备**技术可降解性**、**组织特异性安全窗**及**临床竞争空白**的高价值蛋白靶点，直接服务于生物医药立项（Target Assessment）与模态选择（Modality Selection）。

---

## 一、核心基准文献库（Benchmark Literature）

以下 5 类奠基性文献提供了该领域的正负样本训练集、评估基准与方法论框架：

1. **全人类蛋白质组可降解性框架 — *The PROTACtable Genome***
   - **文献**：Schneider M, Radoux CJ, Hercules A, et al. *Nature Reviews Drug Discovery* (2021), 20: 789–797. DOI: `10.1038/s41573-021-00245-x`
   - **核心贡献**：EMBL-EBI、Sanger 与 GSK/Sanofi/BMS 联合建立，整合配体可及性、亚细胞定位、泛素化位点、半衰期等指标，将人类蛋白质组划分为不同可降解“桶（Buckets）”，并直接集成至 **Open Targets Platform**，识别出 1,067 个尚未报道的高潜力 PROTAC 靶点。
2. **大规模实验级可降解性基准 — *Mapping the Degradable Kinome***
   - **文献**：Donovan KA, Ferguson FM, Bushman JW, Fischer ES, et al. *Cell* (2020), 183(6): 1714–1731.e10. (PMCID: `PMC7755675`)
   - **核心贡献**：用全局定量蛋白质组学系统测试了大量多靶点激酶降解剂，绘制了约 200 个激酶的真实可降解图谱，证实靶点结合亲和力并非决定降解的唯一因素（三元复合物协同性与 E3 兼容性至关重要）。原始质谱数据归档于 PRIDE（`PXD019166` 等）。
3. **蛋白周转动力学基准 — *Systematic Analysis of Protein Turnover in Primary Cells***
   - **文献**：Mathieson T, Franken H, Kosinski J, Savitski MM, et al. *Nature Communications* (2018), 9: 689. DOI: `10.1038/s41467-018-03106-1`
   - **核心贡献**：通过动态 pSILAC 测定了人类多种原代细胞（B 细胞、单核细胞、NK 细胞、肝细胞）中数千种蛋白的真实半衰期（$t_{1/2}$），是评估降解动力学可行性的金标准。
4. **机器学习可降解性预测 — *MAPD (Model-based Analysis of Protein Degradability)***
   - **核心贡献**：基于蛋白内源特征（稳定性、翻译后修饰、表达水平、互作网络拓扑）训练机器学习模型预测蛋白可降解性，并在激酶组及更广蛋白质组上进行基准验证。
5. **组织特异性 E3 连接酶表达图谱 — *ELiAH & E3Atlas***
   - **核心贡献**：整合 GTEx、HPA 与 TCGA 数据，系统映射人类 600+ E3 连接酶在正常组织与肿瘤中的差异表达，用于匹配“病灶高表达、毒性器官低表达”的 E3-靶点配对。

---

## 二、可直接下载的公开数据源清单（按 5 大功能模块）

> [!IMPORTANT]
> **主键统一规范（ID Mapping）**：所有跨库融合必须统一映射至 **HGNC Gene Symbol** + **Ensembl Gene ID (`ENSG...`)** + **Reviewed UniProt Accession (Swiss-Prot)**，避免异名和亚型错配（推荐使用 MyGene.info 或 UniProt ID Mapping API 批量转换）。

### 模块 A：遗传依赖 vs 小分子抑制分歧（回答：为什么必须降解？）

| 数据集名称 | 核心提取指标 | 格式与下载入口 | 关键用途 |
| :--- | :--- | :--- | :--- |
| **DepMap Public (CRISPR Chronos)** | `CRISPRGeneEffect.csv` (基因敲除效应值)、`CRISPRGeneDependency.csv` | CSV 批量下载：[depmap.org/portal/download](https://depmap.org/portal/download/all/) | 量化靶点彻底清除后的细胞生存依赖度与谱系选择性 |
| **PRISM Repurposing** | 小分子在 ~900 株癌细胞系中的 AUC / IC50 / log-fold change | CSV 下载（同 DepMap Portal） | 与 CRISPR Chronos 逐细胞系计算相关性与表型分歧度 |
| **GDSC / CTRP v2** | 经典抗癌小分子抑制剂与探针的药敏矩阵 | CSV：[cancerrxgene.org](https://www.cancerrxgene.org/) | 补充 PRISM 未覆盖的高选择性激酶/表观抑制剂 |
| **LINCS L1000 (Level 5)** | 基因敲降（shRNA/CRISPR）vs 小分子处理后的 Z-score 转录组特征 | GCTX/API：[clue.io](https://clue.io/) / GEO | 计算同一靶点“基因清除”与“小分子抑制”的转录组余弦背离度 |
| **Chemical Probes Portal** | 经专家同行评议的高质量、高选择性化学探针清单及细胞内活性标准 | CSV/API：[chemicalprobes.org](https://www.chemicalprobes.org/) | **关键质控滤网**：剔除因“烂抑制剂/低透膜性”导致的假分歧 |

### 模块 B：可降解性先验与化学空间（回答：前人做过哪些？有无弹头？）

| 数据集名称 | 核心提取指标 | 格式与下载入口 | 关键用途 |
| :--- | :--- | :--- | :--- |
| **PROTAC-DB 3.0** | 数千个 PROTAC 分子、弹头、Linker、E3 配体、$\text{DC}_{50}$ 与 $D_{\max}$ | CSV/SDF：[cadd.zju.edu.cn/protacdb](http://cadd.zju.edu.cn/protacdb/) | 构建正样本集、识别已有成熟弹头及竞争拥挤度 |
| **PROTACpedia** | 专家策展的高质量 PROTAC 活性与三元复合物数据 | CSV：[protacpedia.weizmann.ac.il](https://protacpedia.weizmann.ac.il/) | 交叉验证高质量降解记录 |
| **Degradable Kinome** | ~200 个激酶的定量蛋白质组降解倍数与化合物谱 | PRIDE (`PXD019166`, `PXD019142`, `PXD019168`, `PXD021313`) 及 *Cell* 附表 | 训练与校准蛋白可降解性子模型 |
| **Open Targets Tractability** | 每个人类基因的 `PROTACtability` 桶评级、小分子配体证据 | Parquet/JSON：[platform.opentargets.org/downloads](https://platform.opentargets.org/downloads) | 直接获取工业界认可的 PROTAC 可成药性基线评分 |

### 模块 C：结构特征、复合物架构与周转动力学（回答：有无支架？能不能被泛素化？）

| 数据集名称 | 核心提取指标 | 格式与下载入口 | 关键用途 |
| :--- | :--- | :--- | :--- |
| **CORUM / OpenCell** | 哺乳动物蛋白复合物成员、核心亚基度、内源定位 | TSV/JSON：[mips.helmholtz-muenchen.de/corum](https://mips.helmholtz-muenchen.de/corum/) / [opencell.czbiohub.org](https://opencell.czbiohub.org/) | 量化**非催化支架/复合物架构依赖度** |
| **UniProt / InterPro** | 结构域组成（区分催化域 vs PPI/支架域）、亚细胞定位 | TSV/API：[uniprot.org](https://www.uniprot.org/) | 识别“多结构域复合体核心蛋白”与模态路由（胞内 vs 膜蛋白） |
| **pSILAC 蛋白半衰期库** | 人类多原代细胞蛋白 $t_{1/2}$ 与周转速率常数 $k_{\text{deg}}$ | *Nat Commun* 2018 附表 / PRIDE (`PXD008511`–`PXD008515`) | 过滤极短半衰期（再合成过快难以压低稳态）的靶点 |
| **PhosphoSitePlus / CPLM** | 实测内源泛素化赖氨酸（Ub-Lys）位点 | TSV：[phosphosite.org](https://www.phosphosite.org/) | 证明该蛋白在生理状态下可被泛素-蛋白酶体系统（UPS）识别 |
| **AlphaFold DB** | 3D 预测结构与 pLDDT（识别柔性无序区 IDR 与表面可及赖氨酸） | PDB/mmCIF：[alphafold.ebi.ac.uk](https://alphafold.ebi.ac.uk/) | 结合 Fpocket/PocketMiner 评估浅表非催化口袋与赖氨酸暴露度 |

### 模块 D：组织特异性 E3 表达与安全窗（回答：能不能实现减毒增效？）

| 数据集名称 | 核心提取指标 | 格式与下载入口 | 关键用途 |
| :--- | :--- | :--- | :--- |
| **GTEx (v8 / v10)** | 54 种正常人体组织的基因表达中位 TPM | GCT/TSV：[gtexportal.org](https://gtexportal.org/home/downloads/adult-gtex/bulk_tissue_expression) | 构建“正常毒性器官 E3 表达矩阵” |
| **Human Protein Atlas (HPA)** | 组织特异性分类、免疫组化蛋白验证、单细胞表达（含血小板/骨髓等） | TSV：[proteinatlas.org/about/download](https://www.proteinatlas.org/about/download) | 验证 mRNA 到蛋白的一致性，精准排查造血/心肌等毒性器官 |
| **TCGA / DepMap Expression** | 33 种癌症及 ~1,400 株细胞系的表达谱 | TSV/CSV：[portal.gdc.cancer.gov](https://portal.gdc.cancer.gov/) / DepMap | 计算“病灶 vs 毒性器官”的 E3 表达比值 |
| **ELiAH / E3Atlas** | 600+ E3 连接酶的组织富集度、配体化状态与三元复合物兼容性 | Web/数据下载：`eliahdb.org` | 筛选可配体化的组织选择性 E3 连接酶（如 VHL、DCAF16、KLHDC2 等） |

### 模块 E：临床遗传证据与竞争格局（回答：业界是否愿意重金立项？）

| 数据集名称 | 核心提取指标 | 格式与下载入口 | 关键用途 |
| :--- | :--- | :--- | :--- |
| **Open Targets Platform** | 靶点-疾病关联总分、人类遗传学证据（GWAS/ClinVar/体细胞突变）、已知药物阶段 | Parquet / GraphQL API：[platform.opentargets.org](https://platform.opentargets.org/) | 锚定高临床成功率的因果靶点，排除纯假说靶点 |
| **ClinicalTrials.gov (API v2)** | 临床试验状态（Terminated / Suspended / Completed）、干预药物类型 | JSON REST API：[clinicaltrials.gov/api/v2/studies](https://clinicaltrials.gov/api/v2/studies) | **核心商业过滤**：锁定“抑制剂临床受挫 + 尚无降解剂入临床”的黄金靶点 |
| **ChEMBL** | 已有小分子结合亲和力（$K_i/\text{IC}_{50}$）、化学骨架多样性、专利活性 | SQLite / API：[ebi.ac.uk/chembl](https://www.ebi.ac.uk/chembl/) | 评估是否具备现成的“高亲和力弹头（Warhead）”可直接改造为 PROTAC |

---

## 三、量化打分公式设计：降解优先度得分（DPS）

为了避免“黑盒打分”难以获得药物研发团队信任，建议设计一套**分层、可解释、带硬性门控（Gating）的量化评分体系**，对任意“靶点 $g$ × 适应症 $c$”计算**降解优先度总分（Degradation Priority Score, $\text{DPS}$）**：

$$\text{DPS}(g, c) = \text{Gate}(g) \times \Big( w_1 \cdot S_{\text{DoI}}(g, c) + w_2 \cdot S_{\text{Deg}}(g) + w_3 \cdot S_{\text{TW}}(g, c) + w_4 \cdot S_{\text{Clin}}(g, c) \Big)$$

建议初始权重（可基于回溯正样本集做敏感性分析微调）：$w_1 = 0.35,\ w_2 = 0.25,\ w_3 = 0.20,\ w_4 = 0.20$，所有子分均归一化至 $[0, 1]$。

### 0. 硬性门控与模态路由 $\text{Gate}(g)$
* **亚细胞定位路由**：若蛋白位于**胞质、细胞核、线粒体或单次跨膜且具胞内域**，路由至 **UPS 降解（PROTAC / 分子胶）**，$\text{Gate}(g) = 1$；若为纯分泌蛋白或无胞内域膜蛋白，标记为 **溶酶体降解路由（LYTAC / AbTAC）**，独立评估（不与胞内 PROTAC 混排）。
* **排除低价值噪声**：若在目标适应症 $c$ 中靶点基本不表达（$\text{TPM}_{g,c} < 1$ 且 HPA 蛋白未检出），直接置 $\text{Gate}(g) = 0$。

---

### 1. 降解相对抑制的生物学净增益分 $S_{\text{DoI}}(g, c)$（权重 0.35）

$$S_{\text{DoI}}(g, c) = 0.40 \cdot \tilde{D}_{\text{CRISPR-Drug}}(g, c) + 0.25 \cdot \tilde{D}_{\text{L1000}}(g) + 0.20 \cdot \tilde{C}_{\text{Scaffold}}(g) + 0.15 \cdot \tilde{R}_{\text{Mut}}(g, c)$$

* **$\tilde{D}_{\text{CRISPR-Drug}}$（遗传-药敏分歧度）**：仅纳入通过 Chemical Probes Portal 或 ChEMBL 细胞内活性质控的抑制剂。对于适应症 $c$ 内的细胞系集合，计算：
  $$D_{\text{CRISPR-Drug}} = \max\big(0,\ -\overline{\text{Chronos}}_{g,c} - \tau_1\big) \times \big(1 - \max(0, \rho_{\text{CRISPR, Drug}})\big) \times \mathbb{I}(\text{Drug\_AUC}_{g,c} > \tau_2)$$
  含义：CRISPR 敲除致死性强（Chronos 显著为负），但高质量抑制剂的药敏曲线 AUC 仍高（杀伤弱）且二者跨细胞系相关性 $\rho$ 低。
  *(注：对于非肿瘤/免疫炎症适应症，该项由“人类遗传学功能缺失（LoF）表型强度 × 抑制剂临床前/临床疗效不足标记”替代。)*
* **$\tilde{D}_{\text{L1000}}$（扰动转录组背离度）**：同一靶点基因敲降特征向量 $\mathbf{v}_{\text{KD}}$ 与小分子抑制特征向量 $\mathbf{v}_{\text{Inh}}$ 的余弦距离 $\frac{1 - \cos(\mathbf{v}_{\text{KD}}, \mathbf{v}_{\text{Inh}})}{2}$。距离越大，说明存在越强的非催化转录调控或反馈代偿。
* **$\tilde{C}_{\text{Scaffold}}$（支架与复合物复杂度）**：基于 UniProt 非催化结构域数量、CORUM 复合物参与度及 PPI 节点度（Degree）的百分位秩（Percentile Rank）。
* **$\tilde{R}_{\text{Mut}}$（耐药与同源亚型选择性痛点）**：若该靶点存在已知抑制剂结合口袋耐药突变（COSMIC/GENIE），或存在高同源亚型（序列一致性 $> 70\%$ 且具合成致死关系，如 SMARCA2/4），给予加分。

---

### 2. 技术可降解性分 $S_{\text{Deg}}(g)$（权重 0.25）

$$S_{\text{Deg}}(g) = 0.30 \cdot \tilde{T}_{\text{half-life}}(g) + 0.25 \cdot \tilde{U}_{\text{Lys}}(g) + 0.30 \cdot \tilde{L}_{\text{Warhead}}(g) + 0.15 \cdot \tilde{P}_{\text{Prior}}(g)$$

* **$\tilde{T}_{\text{half-life}}$（蛋白半衰期适宜度）**：基于 pSILAC 数据构造单调递增的 Sigmoid 惩罚函数：
  $$\tilde{T}_{\text{half-life}} = \frac{1}{1 + \exp\big(-0.5 \cdot (\log_2 t_{1/2} - \log_2 8)\big)}$$
  当 $t_{1/2} < 4\text{ h}$（再合成极快）时得分大幅下降；当 $t_{1/2} \ge 12\text{ h}$ 时趋近于 1，最利于催化型降解维持长效清除。
* **$\tilde{U}_{\text{Lys}}$（泛素化与表面赖氨酸可及性）**：结合 PhosphoSitePlus 实测泛素化位点数（二值/对数缩放）+ AlphaFold 结构中表面暴露赖氨酸比例与柔性区长度。
* **$\tilde{L}_{\text{Warhead}}$（弹头可及性）**：直接映射 Open Targets PROTACtability 桶评分 + ChEMBL 中是否存在 $K_i/\text{IC}_{50} < 100\text{ nM}$ 的已知结合配体（即便是非催化结合配体也计分）。
* **$\tilde{P}_{\text{Prior}}$（同家族先验可降解性）**：若靶点或其近源家族成员在 PROTAC-DB / Degradable Kinome 中已被证实可被高效降解（$D_{\max} > 70\%$），赋予先验加分。

---

### 3. E3 差异表达治疗窗增益分 $S_{\text{TW}}(g, c)$（权重 0.20）

$$S_{\text{TW}}(g, c) = \big(1 - P_{\text{CommonEss}}(g)\big) \times \max_{e \in \mathcal{E}_{\text{ligandable}}} \left[ \sigma\Big(\log_2 \frac{\text{TPM}_{e, \text{disease}(c)} + 1}{\text{TPM}_{e, \text{tox\_organ}(g)} + 1}\Big) \right]$$

* $\mathcal{E}_{\text{ligandable}}$：当前已有成熟配体或明确可配体化的 E3 连接酶集合（如 VHL、CRBN、DCAF16、DCAF11、KLHDC2、KEAP1、RNF114、FBXO22、IAP 等）。
* $\text{tox\_organ}(g)$：该靶点在正常人体中表达最高、或已知易发生剂量限制性毒性的关键器官（如血小板、骨髓、心肌、肝脏、中枢神经）。
* $P_{\text{CommonEss}}(g)$：基于 DepMap Common Essential 比例与正常组织泛必需性的安全惩罚项；**关键设计**：若存在某个可配体化 E3 在毒性器官中几乎不表达（如血小板中的 VHL），则大幅减免该惩罚项，精准捕获类似 **BCL-xL + VHL** 的“黄金安全窗配对”。

---

### 4. 临床转化价值与竞争空白分 $S_{\text{Clin}}(g, c)$（权重 0.20）

$$S_{\text{Clin}}(g, c) = 0.45 \cdot S_{\text{Genetics}}(g, c) + 0.35 \cdot S_{\text{Rescuable}}(g, c) + 0.20 \cdot S_{\text{Whitespace}}(g)$$

* **$S_{\text{Genetics}}$**：直接取自 Open Targets 人类遗传学因果证据得分（GWAS + 罕见病 + 驱动突变）。
* **$S_{\text{Rescuable}}$（可救赎的抑制剂受挫加分）**：通过 ClinicalTrials.gov 检索，若该靶点曾有小分子抑制剂进入临床 I/II 期但因疗效不足、耐药或毒性停滞，赋予高分（说明生物学靶点受业界认可，但抑制模态存在天花板）。
* **$S_{\text{Whitespace}}$（降解剂竞争空白度）**：若 PROTAC-DB 与 ClinicalTrials.gov 中尚无针对该靶点的临床阶段降解剂，得分为 1；若已有 $\ge 3$ 款降解剂进入临床 II/III 期（如 BTK、ER、AR），则大幅衰减得分，聚焦真正的蓝海靶点。

---

## 四、数据融合与验证落地流程

```mermaid
flowchart TD
    A["多源公开数据接入\n(DepMap/PRISM/L1000/PROTAC-DB/pSILAC/GTEx/OpenTargets)"] --> B["统一主键映射与质控清洗\n(Ensembl + UniProt + 化学探针质控滤网)"]
    B --> C["四维特征矩阵计算\n(S_DoI, S_Deg, S_TW, S_Clin + Gate模态路由)"]
    C --> D["回溯正负对照集校准\n(验证 IRAK4/BTK/FAK/SMARCA2/BCL-xL/STAT3 是否稳居 Top 5%)"]
    D --> E["输出高价值蓝海候选靶点池\n(Target Dossier: 机制假设 + 推荐E3 + 失败抑制剂复盘)"]
    E --> F["最小湿实验闭环验证\n(Top 2-3 新靶点: dTAG 急性降解 vs 催化失活突变/失活异构体)"]
```

### 关键的“回溯校验（Retrospective Validation）”机制
在正式挖掘未知靶点之前，必须先用公认的**正对照（Positive Controls）**和**负对照（Negative Controls）**检验公式是否靠谱（在隐藏 `Whitespace` 惩罚项的前提下）：
* **正对照（应稳居各自适应症 Top 5%）**：IRAK4、BTK、FAK、SMARCA2、BCL-xL（配对 VHL）、STAT3、BRAF、ER、AR、BRD4。
* **负对照（应排在后段）**：纯催化活性主导且小分子抑制剂已极高效/安全（如某些经典代谢酶或激酶），以及半衰期极短难以维持降解的蛋白。
* **检验指标**：计算 ROC-AUC / Precision@50，并通过消融实验（Ablation Study）确认四个维度各自带来正向增益，防止单一数据集主导排名。
