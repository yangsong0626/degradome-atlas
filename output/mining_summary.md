# 分治疗领域可降解靶点真实数据挖掘榜单（v2：含作用方向校验）

数据来源：Open Targets Platform GraphQL API v4 + UniProt REST API + ClinicalTrials.gov API v2（干预字段精准检索）。
核心质控：已自动剔除经典抑癌基因（TSG）、孟德尔隐性功能缺失（LOF）基因及纯激动剂靶点（如 GLP1R/PPARG）。


## 肿瘤学 (Oncology)

### Top 8 蓝海/早期潜力可降解靶点（尚无临床降解剂）

| 排名 | 靶点 | DPS | 竞争格局 | 推荐模态 | 蛋白类型 | 结构域数 | OT综合/遗传分 | 抑制剂临床(终止) | 降解剂临床 |
| :--- | :--- | :---: | :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| #1 | **SOS1** | 0.972 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Non-enzymatic / Scaffold / Secreted | 12 | 0.80 / 0.91 | 3 (2) | 0 |
| #3 | **MAPK1** | 0.926 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 7 | 0.82 / 0.95 | 4 (2) | 0 |
| #4 | **ERBB3** | 0.906 | 蓝海 (无报道) | eTPD (LYTAC / MoDE-A) | Multi-domain Kinase (Catalytic + Scaffold) | 11 | 0.88 / 0.96 | 9 (3) | 0 |
| #5 | **FGFR2** | 0.901 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 14 | 0.92 / 0.94 | 22 (7) | 0 |
| #6 | **WRN** | 0.855 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Multi-domain Enzyme (Catalytic + Scaffold) | 16 | 0.83 / 0.98 | 4 (0) | 0 |
| #9 | **FGFR3** | 0.832 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 14 | 0.92 / 0.96 | 18 (6) | 0 |
| #10 | **JAK2** | 0.831 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 23 | 0.91 / 0.93 | 75 (13) | 0 |
| #11 | **FLT3** | 0.822 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 12 | 0.89 / 0.92 | 75 (17) | 0 |

**同领域临床降解标杆（用于模型校准）**：**STAT3** (DPS=0.927, CT_Deg=1)、**AKT1** (DPS=0.851, CT_Deg=1)、**ALK** (DPS=0.833, CT_Deg=1)、**MET** (DPS=0.818, CT_Deg=2)、**ERBB2** (DPS=0.760, CT_Deg=34)、**PIK3CA** (DPS=0.755, CT_Deg=5)


## 自身免疫与炎症 (Autoimmune & I&I)

### Top 8 蓝海/早期潜力可降解靶点（尚无临床降解剂）

| 排名 | 靶点 | DPS | 竞争格局 | 推荐模态 | 蛋白类型 | 结构域数 | OT综合/遗传分 | 抑制剂临床(终止) | 降解剂临床 |
| :--- | :--- | :---: | :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| #1 | **IL6R** | 0.917 | 蓝海 (无报道) | eTPD (LYTAC / MoDE-A) | Receptor | 10 | 0.79 / 0.90 | 47 (7) | 0 |
| #3 | **TYK2** | 0.902 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 17 | 0.78 / 0.98 | 20 (5) | 0 |
| #4 | **IRAK1** | 0.890 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 7 | 0.62 / 0.85 | 6 (1) | 0 |
| #5 | **JAK1** | 0.881 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 18 | 0.79 / 0.89 | 90 (17) | 0 |
| #6 | **IL12B** | 0.880 | 蓝海 (无报道) | eTPD (LYTAC / MoDE-A) | Non-enzymatic / Scaffold / Secreted | 10 | 0.75 / 0.93 | 9 (0) | 0 |
| #7 | **NFKB1** | 0.876 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Transcription Factor / Chromatin Regulator | 16 | 0.66 / 0.90 | 1 (1) | 0 |
| #8 | **CD86** | 0.866 | 蓝海 (无报道) | eTPD (LYTAC / AbTAC) | Receptor | 7 | 0.74 / 0.80 | 3 (1) | 0 |
| #9 | **CD80** | 0.856 | 蓝海 (无报道) | eTPD (LYTAC / AbTAC) | Receptor | 9 | 0.71 / 0.62 | 12 (2) | 0 |

**同领域临床降解标杆（用于模型校准）**：**STAT3** (DPS=0.917, CT_Deg=1)、**NRAS** (DPS=0.747, CT_Deg=1)、**KRAS** (DPS=0.720, CT_Deg=2)、**TYR** (DPS=0.537, CT_Deg=13)


## 神经退行性 (CNS & Neurodegeneration)

### Top 8 蓝海/早期潜力可降解靶点（尚无临床降解剂）

| 排名 | 靶点 | DPS | 竞争格局 | 推荐模态 | 蛋白类型 | 结构域数 | OT综合/遗传分 | 抑制剂临床(终止) | 降解剂临床 |
| :--- | :--- | :---: | :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| #1 | **APP** | 0.877 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Non-enzymatic / Scaffold / Secreted | 17 | 0.90 / 0.95 | 52 (6) | 0 |
| #2 | **CSF1R** | 0.863 | 蓝海 (无报道) | eTPD (LYTAC / AbTAC) | Multi-domain Kinase (Catalytic + Scaffold) | 15 | 0.86 / 0.93 | 34 (8) | 0 |
| #3 | **LRRK2** | 0.849 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 21 | 0.86 / 0.90 | 1 (0) | 0 |
| #4 | **VCP** | 0.837 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Multi-domain Enzyme (Catalytic + Scaffold) | 11 | 0.87 / 0.95 | 1 (0) | 0 |
| #5 | **DNMT1** | 0.835 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Multi-domain Enzyme (Catalytic + Scaffold) | 10 | 0.85 / 0.89 | 24 (3) | 0 |
| #6 | **TYK2** | 0.823 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 17 | 0.43 / 0.00 | 20 (5) | 0 |
| #7 | **BACE1** | 0.814 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Multi-domain Enzyme (Catalytic + Scaffold) | 7 | 0.25 / 0.00 | 2 (2) | 0 |
| #8 | **KCND3** | 0.794 | 蓝海 (无报道) | eTPD (LYTAC / AbTAC) | Multi-domain Enzyme (Catalytic + Scaffold) | 11 | 0.87 / 0.88 | 0 (0) | 0 |

## 心血管疾病 (Cardiovascular)

### Top 8 蓝海/早期潜力可降解靶点（尚无临床降解剂）

| 排名 | 靶点 | DPS | 竞争格局 | 推荐模态 | 蛋白类型 | 结构域数 | OT综合/遗传分 | 抑制剂临床(终止) | 降解剂临床 |
| :--- | :--- | :---: | :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| #1 | **SOS1** | 0.975 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Non-enzymatic / Scaffold / Secreted | 12 | 0.88 / 0.94 | 3 (2) | 0 |
| #2 | **TGFBR1** | 0.972 | 早期 (临床前) | eTPD (LYTAC / AbTAC) | Multi-domain Kinase (Catalytic + Scaffold) | 8 | 0.87 / 0.91 | 5 (2) | 0 |
| #3 | **EPHB4** | 0.926 | 早期 (临床前) | eTPD (LYTAC / AbTAC) | Multi-domain Kinase (Catalytic + Scaffold) | 22 | 0.88 / 0.93 | 2 (1) | 0 |
| #4 | **APP** | 0.889 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Non-enzymatic / Scaffold / Secreted | 17 | 0.88 / 0.92 | 52 (6) | 0 |
| #5 | **PCSK9** | 0.877 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Non-enzymatic / Scaffold / Secreted | 10 | 0.73 / 0.90 | 148 (7) | 0 |
| #6 | **GAA** | 0.865 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Multi-domain Enzyme (Catalytic + Scaffold) | 11 | 0.89 / 0.97 | 23 (2) | 0 |
| #7 | **PTPN11** | 0.849 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Enzyme (Catalytic + Scaffold) | 8 | 0.91 / 0.97 | 5 (0) | 0 |
| #9 | **RAF1** | 0.835 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 11 | 0.91 / 0.94 | 9 (2) | 0 |

**同领域临床降解标杆（用于模型校准）**：**BRAF** (DPS=0.844, CT_Deg=2)、**NRAS** (DPS=0.778, CT_Deg=1)、**KRAS** (DPS=0.762, CT_Deg=2)


## 代谢与肝纤维化 (MASH / Metabolic)

### Top 8 蓝海/早期潜力可降解靶点（尚无临床降解剂）

| 排名 | 靶点 | DPS | 竞争格局 | 推荐模态 | 蛋白类型 | 结构域数 | OT综合/遗传分 | 抑制剂临床(终止) | 降解剂临床 |
| :--- | :--- | :---: | :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| #1 | **TGFBR1** | 0.905 | 早期 (临床前) | eTPD (LYTAC / AbTAC) | Multi-domain Kinase (Catalytic + Scaffold) | 8 | 0.35 / 0.00 | 5 (2) | 0 |
| #2 | **CCR2** | 0.804 | 蓝海 (无报道) | eTPD (LYTAC / AbTAC) | Receptor | 5 | 0.17 / 0.00 | 12 (3) | 0 |
| #3 | **CCR5** | 0.762 | 蓝海 (无报道) | eTPD (LYTAC / AbTAC) | Receptor | 5 | 0.17 / 0.00 | 58 (14) | 0 |
| #4 | **ADORA2B** | 0.706 | 蓝海 (无报道) | eTPD (LYTAC / AbTAC) | Receptor | 4 | 0.31 / 0.00 | 12 (2) | 0 |
| #5 | **MAP3K5** | 0.703 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 9 | 0.20 / 0.00 | 1 (0) | 0 |
| #6 | **PDE1A** | 0.693 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Multi-domain Enzyme (Catalytic + Scaffold) | 6 | 0.31 / 0.00 | 0 (0) | 0 |
| #7 | **PDE8A** | 0.692 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Multi-domain Enzyme (Catalytic + Scaffold) | 11 | 0.31 / 0.00 | 0 (0) | 0 |
| #8 | **GCGR** | 0.689 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Receptor | 8 | 0.38 / 0.00 | 9 (1) | 0 |