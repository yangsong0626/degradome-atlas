# 分治疗领域可降解靶点真实数据挖掘榜单（v2：含作用方向校验）

数据来源：Open Targets Platform GraphQL API v4 + UniProt REST API + ClinicalTrials.gov API v2（干预字段精准检索）。
核心质控：已自动剔除经典抑癌基因（TSG）、孟德尔隐性功能缺失（LOF）基因及纯激动剂靶点（如 GLP1R/PPARG）。


## 肿瘤学 (Oncology)

### Top 8 蓝海/早期潜力可降解靶点（尚无临床降解剂）

| 排名 | 靶点 | DPS | 竞争格局 | 推荐模态 | 蛋白类型 | 结构域数 | OT综合/遗传分 | 抑制剂临床(终止) | 降解剂临床 |
| :--- | :--- | :---: | :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| #1 | **SOS1** | 0.972 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Non-enzymatic / Scaffold / Secreted | 12 | 0.80 / 0.91 | 3 (2) | 0 |
| #3 | **MAPK1** | 0.926 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 7 | 0.82 / 0.95 | 4 (2) | 0 |
| #4 | **CDK12** | 0.924 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 5 | 0.80 / 0.92 | 6 (2) | 0 |
| #5 | **ERBB3** | 0.906 | 蓝海 (无报道) | eTPD (LYTAC / MoDE-A) | Multi-domain Kinase (Catalytic + Scaffold) | 11 | 0.88 / 0.96 | 9 (3) | 0 |
| #6 | **AKT2** | 0.906 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 10 | 0.79 / 0.98 | 3 (1) | 0 |
| #7 | **FGFR2** | 0.901 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 14 | 0.92 / 0.94 | 22 (7) | 0 |
| #8 | **AKT1** | 0.879 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 10 | 0.89 / 0.95 | 15 (3) | 1 |
| #9 | **JAK1** | 0.861 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 18 | 0.81 / 0.84 | 90 (17) | 0 |

**同领域临床降解标杆（用于模型校准）**：**STAT3** (DPS=0.927, CT_Deg=1)、**BRD4** (DPS=0.854, CT_Deg=0)、**BRAF** (DPS=0.835, CT_Deg=2)、**ALK** (DPS=0.821, CT_Deg=1)、**CDK4** (DPS=0.776, CT_Deg=16)、**BCL6** (DPS=0.757, CT_Deg=0)


## 自身免疫与炎症 (Autoimmune & I&I)

### Top 8 蓝海/早期潜力可降解靶点（尚无临床降解剂）

| 排名 | 靶点 | DPS | 竞争格局 | 推荐模态 | 蛋白类型 | 结构域数 | OT综合/遗传分 | 抑制剂临床(终止) | 降解剂临床 |
| :--- | :--- | :---: | :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| #1 | **IL6R** | 0.917 | 蓝海 (无报道) | eTPD (LYTAC / MoDE-A) | Receptor | 10 | 0.79 / 0.90 | 47 (7) | 0 |
| #3 | **TYK2** | 0.902 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 17 | 0.78 / 0.98 | 20 (5) | 0 |
| #4 | **IRAK1** | 0.890 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 7 | 0.62 / 0.85 | 6 (1) | 0 |
| #5 | **JAK1** | 0.881 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 18 | 0.79 / 0.89 | 90 (17) | 0 |
| #6 | **IL12B** | 0.880 | 蓝海 (无报道) | eTPD (LYTAC / MoDE-A) | Non-enzymatic / Scaffold / Secreted | 10 | 0.75 / 0.93 | 9 (0) | 0 |
| #7 | **CDK1** | 0.877 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 5 | 0.58 / 0.28 | 4 (2) | 0 |
| #8 | **FGFR2** | 0.875 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 14 | 0.66 / 0.63 | 22 (7) | 0 |
| #9 | **CD80** | 0.856 | 蓝海 (无报道) | eTPD (LYTAC / AbTAC) | Receptor | 9 | 0.71 / 0.62 | 12 (2) | 0 |

**同领域临床降解标杆（用于模型校准）**：**STAT3** (DPS=0.917, CT_Deg=1)、**BRD4** (DPS=0.849, CT_Deg=0)、**BTK** (DPS=0.759, CT_Deg=17)、**IRAK4** (DPS=0.752, CT_Deg=1)、**STAT6** (DPS=0.737, CT_Deg=7)、**IRF5** (DPS=0.703, CT_Deg=1)


## 神经退行性 (CNS & Neurodegeneration)

### Top 8 蓝海/早期潜力可降解靶点（尚无临床降解剂）

| 排名 | 靶点 | DPS | 竞争格局 | 推荐模态 | 蛋白类型 | 结构域数 | OT综合/遗传分 | 抑制剂临床(终止) | 降解剂临床 |
| :--- | :--- | :---: | :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| #1 | **APP** | 0.877 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Non-enzymatic / Scaffold / Secreted | 17 | 0.90 / 0.95 | 53 (6) | 0 |
| #2 | **CSF1R** | 0.863 | 蓝海 (无报道) | eTPD (LYTAC / AbTAC) | Multi-domain Kinase (Catalytic + Scaffold) | 15 | 0.86 / 0.93 | 34 (8) | 0 |
| #3 | **LRRK2** | 0.849 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 21 | 0.86 / 0.90 | 1 (0) | 0 |
| #4 | **VCP** | 0.837 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Multi-domain Enzyme (Catalytic + Scaffold) | 11 | 0.87 / 0.95 | 1 (0) | 0 |
| #5 | **DNMT1** | 0.835 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Multi-domain Enzyme (Catalytic + Scaffold) | 10 | 0.85 / 0.89 | 24 (3) | 0 |
| #6 | **TYK2** | 0.823 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 17 | 0.43 / 0.00 | 20 (5) | 0 |
| #7 | **BACE1** | 0.814 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Multi-domain Enzyme (Catalytic + Scaffold) | 7 | 0.25 / 0.00 | 2 (2) | 0 |
| #8 | **RIPK1** | 0.793 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 8 | 0.51 / 0.00 | 3 (0) | 0 |

**同领域临床降解标杆（用于模型校准）**：**IRAK4** (DPS=0.768, CT_Deg=1)、**BTK** (DPS=0.720, CT_Deg=17)、**STAT6** (DPS=0.668, CT_Deg=7)


## 心血管疾病 (Cardiovascular)

### Top 8 蓝海/早期潜力可降解靶点（尚无临床降解剂）

| 排名 | 靶点 | DPS | 竞争格局 | 推荐模态 | 蛋白类型 | 结构域数 | OT综合/遗传分 | 抑制剂临床(终止) | 降解剂临床 |
| :--- | :--- | :---: | :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| #1 | **SOS1** | 0.975 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Non-enzymatic / Scaffold / Secreted | 12 | 0.88 / 0.94 | 3 (2) | 0 |
| #2 | **TGFBR1** | 0.972 | 早期 (临床前) | eTPD (LYTAC / AbTAC) | Multi-domain Kinase (Catalytic + Scaffold) | 8 | 0.87 / 0.91 | 5 (2) | 0 |
| #3 | **EPHB4** | 0.926 | 早期 (临床前) | eTPD (LYTAC / AbTAC) | Multi-domain Kinase (Catalytic + Scaffold) | 22 | 0.88 / 0.93 | 2 (1) | 0 |
| #4 | **MAPK1** | 0.908 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 7 | 0.82 / 0.84 | 4 (2) | 0 |
| #5 | **APP** | 0.889 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Non-enzymatic / Scaffold / Secreted | 17 | 0.88 / 0.92 | 53 (6) | 0 |
| #6 | **PCSK9** | 0.877 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Non-enzymatic / Scaffold / Secreted | 10 | 0.73 / 0.90 | 149 (7) | 0 |
| #7 | **GAA** | 0.865 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Multi-domain Enzyme (Catalytic + Scaffold) | 11 | 0.89 / 0.97 | 23 (2) | 0 |
| #8 | **PTPN11** | 0.849 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Enzyme (Catalytic + Scaffold) | 8 | 0.91 / 0.97 | 5 (0) | 0 |

**同领域临床降解标杆（用于模型校准）**：**BRAF** (DPS=0.844, CT_Deg=2)、**STAT3** (DPS=0.833, CT_Deg=1)、**BRD4** (DPS=0.797, CT_Deg=0)、**KRAS** (DPS=0.735, CT_Deg=2)


## 代谢与肝纤维化 (MASH / Metabolic)

### Top 8 蓝海/早期潜力可降解靶点（尚无临床降解剂）

| 排名 | 靶点 | DPS | 竞争格局 | 推荐模态 | 蛋白类型 | 结构域数 | OT综合/遗传分 | 抑制剂临床(终止) | 降解剂临床 |
| :--- | :--- | :---: | :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| #1 | **TGFBR1** | 0.905 | 早期 (临床前) | eTPD (LYTAC / AbTAC) | Multi-domain Kinase (Catalytic + Scaffold) | 8 | 0.35 / 0.00 | 5 (2) | 0 |
| #4 | **CCR2** | 0.804 | 蓝海 (无报道) | eTPD (LYTAC / AbTAC) | Receptor | 5 | 0.17 / 0.00 | 12 (3) | 0 |
| #6 | **PDCD1** | 0.797 | 早期 (临床前) | eTPD (LYTAC / AbTAC) | Non-enzymatic / Scaffold / Secreted | 6 | 0.10 / 0.00 | 128 (25) | 0 |
| #7 | **CCR5** | 0.762 | 蓝海 (无报道) | eTPD (LYTAC / AbTAC) | Receptor | 5 | 0.17 / 0.00 | 58 (14) | 0 |
| #8 | **PCSK9** | 0.745 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Non-enzymatic / Scaffold / Secreted | 10 | 0.06 / 0.00 | 149 (7) | 0 |
| #9 | **LGALS3** | 0.744 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Non-enzymatic / Scaffold / Secreted | 3 | 0.06 / 0.00 | 10 (3) | 0 |
| #10 | **LOXL2** | 0.737 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Enzyme | 4 | 0.08 / 0.00 | 2 (1) | 0 |
| #11 | **HMGCR** | 0.731 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Enzyme (Catalytic + Scaffold) | 10 | 0.29 / 0.00 | 96 (9) | 0 |

**同领域临床降解标杆（用于模型校准）**：**BRD4** (DPS=0.849, CT_Deg=0)、**IRAK4** (DPS=0.811, CT_Deg=1)、**STAT3** (DPS=0.799, CT_Deg=1)、**ESR1** (DPS=0.576, CT_Deg=40)、**AR** (DPS=0.514, CT_Deg=9)
