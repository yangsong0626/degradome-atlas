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
| #6 | **CDK12** | 0.837 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 5 | 0.80 / 0.92 | 6 (2) | 0 |
| #7 | **BCL2** | 0.830 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Non-enzymatic / Scaffold / Secreted | 11 | 0.78 / 0.97 | 158 (23) | 8 |
| #8 | **AKT2** | 0.819 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 10 | 0.79 / 0.98 | 3 (1) | 0 |
| #9 | **FGFR2** | 0.813 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) [species uncurated] | Multi-domain Kinase (Catalytic + Scaffold) | 14 | 0.92 / 0.94 | 22 (7) | 0 |
| #10 | **ERBB2** | 0.810 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) [species uncurated] | Multi-domain Kinase (Catalytic + Scaffold) | 15 | 0.92 / 0.97 | 709 (96) | 34 |

**同领域临床降解标杆（用于模型校准）**：**STAT3** (DPS=0.927, CT_Deg=1)、**BRD4** (DPS=0.854, CT_Deg=0)、**BCL6** (DPS=0.757, CT_Deg=0)、**KAT6A** (DPS=0.752, CT_Deg=2)、**BRAF** (DPS=0.747, CT_Deg=2)、**ALK** (DPS=0.733, CT_Deg=1)


## 自身免疫与炎症 (Autoimmune & I&I)

### Top 8 蓝海/早期潜力可降解靶点（尚无临床降解剂）

| 排名 | 靶点 | DPS | 竞争格局 | 推荐模态 | 蛋白类型 | 结构域数 | OT综合/遗传分 | 抑制剂临床(终止) | 降解剂临床 |
| :--- | :--- | :---: | :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| #2 | **IL12B** | 0.880 | 蓝海 (无报道) | eTPD (LYTAC / MoDE-A) | Non-enzymatic / Scaffold / Secreted | 10 | 0.75 / 0.93 | 9 (0) | 0 |
| #4 | **IL6R** | 0.842 | 蓝海 (无报道) | eTPD (LYTAC / MoDE-A) | Receptor | 10 | 0.79 / 0.90 | 47 (7) | 0 |
| #5 | **MAPK14** | 0.829 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 7 | 0.58 / 0.45 | 26 (1) | 0 |
| #6 | **TYK2** | 0.827 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 17 | 0.78 / 0.98 | 20 (5) | 0 |
| #7 | **IRAK1** | 0.815 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 7 | 0.62 / 0.85 | 6 (1) | 0 |
| #8 | **JAK1** | 0.806 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 18 | 0.79 / 0.89 | 90 (17) | 0 |
| #9 | **CDK1** | 0.802 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 5 | 0.58 / 0.28 | 4 (2) | 0 |
| #10 | **FGFR2** | 0.800 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) [species uncurated] | Multi-domain Kinase (Catalytic + Scaffold) | 14 | 0.66 / 0.63 | 22 (7) | 0 |

**同领域临床降解标杆（用于模型校准）**：**STAT3** (DPS=0.917, CT_Deg=1)、**BRD4** (DPS=0.849, CT_Deg=0)、**BTK** (DPS=0.759, CT_Deg=17)、**STAT6** (DPS=0.737, CT_Deg=7)、**IRF5** (DPS=0.703, CT_Deg=1)、**KRAS** (DPS=0.698, CT_Deg=2)


## 神经退行性 (CNS & Neurodegeneration)

### Top 8 蓝海/早期潜力可降解靶点（尚无临床降解剂）

| 排名 | 靶点 | DPS | 竞争格局 | 推荐模态 | 蛋白类型 | 结构域数 | OT综合/遗传分 | 抑制剂临床(终止) | 降解剂临床 |
| :--- | :--- | :---: | :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| #1 | **APP** | 0.877 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) [species uncurated] | Non-enzymatic / Scaffold / Secreted | 17 | 0.90 / 0.95 | 53 (6) | 0 |
| #2 | **DNMT1** | 0.835 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Multi-domain Enzyme (Catalytic + Scaffold) | 10 | 0.85 / 0.89 | 24 (3) | 0 |
| #3 | **HTT** | 0.793 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Non-enzymatic / Scaffold / Secreted | 8 | 0.51 / 0.00 | 9 (0) | 0 |
| #4 | **TARDBP** | 0.785 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Transcription Factor / Chromatin Regulator | 5 | 0.87 / 0.96 | 0 (0) | 0 |
| #5 | **MAPT** | 0.779 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Non-enzymatic / Scaffold / Secreted | 3 | 0.87 / 0.94 | 0 (0) | 0 |
| #6 | **PSEN1** | 0.777 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) [species uncurated] | Non-enzymatic / Scaffold / Secreted | 4 | 0.88 / 0.98 | 0 (0) | 0 |
| #7 | **CSF1R** | 0.776 | 蓝海 (无报道) | eTPD (LYTAC / AbTAC) | Multi-domain Kinase (Catalytic + Scaffold) | 15 | 0.86 / 0.93 | 34 (8) | 0 |
| #8 | **TUBB4A** | 0.773 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Non-enzymatic / Scaffold / Secreted | 10 | 0.85 / 0.85 | 0 (0) | 0 |

**同领域临床降解标杆（用于模型校准）**：**BTK** (DPS=0.720, CT_Deg=17)、**IRAK4** (DPS=0.680, CT_Deg=1)、**STAT6** (DPS=0.668, CT_Deg=7)


## 心血管疾病 (Cardiovascular)

### Top 8 蓝海/早期潜力可降解靶点（尚无临床降解剂）

| 排名 | 靶点 | DPS | 竞争格局 | 推荐模态 | 蛋白类型 | 结构域数 | OT综合/遗传分 | 抑制剂临床(终止) | 降解剂临床 |
| :--- | :--- | :---: | :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| #1 | **SOS1** | 0.975 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) | Non-enzymatic / Scaffold / Secreted | 12 | 0.88 / 0.94 | 3 (2) | 0 |
| #2 | **PCSK9** | 0.932 | 蓝海 (无报道) | eTPD (LYTAC / MoDE-A) | Non-enzymatic / Scaffold / Secreted | 10 | 0.73 / 0.90 | 149 (7) | 0 |
| #3 | **TGFBR1** | 0.910 | 早期 (临床前) | eTPD (LYTAC / AbTAC) | Multi-domain Kinase (Catalytic + Scaffold) | 8 | 0.87 / 0.91 | 5 (2) | 0 |
| #4 | **MAPK1** | 0.908 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Multi-domain Kinase (Catalytic + Scaffold) | 7 | 0.82 / 0.84 | 4 (2) | 0 |
| #5 | **APP** | 0.889 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) [species uncurated] | Non-enzymatic / Scaffold / Secreted | 17 | 0.88 / 0.92 | 53 (6) | 0 |
| #6 | **NOTCH3** | 0.863 | 蓝海 (无报道) | eTPD (LYTAC / AbTAC) | Transcription Factor / Chromatin Regulator | 17 | 0.88 / 0.92 | 0 (0) | 0 |
| #7 | **EPHB4** | 0.863 | 早期 (临床前) | eTPD (LYTAC / AbTAC) | Multi-domain Kinase (Catalytic + Scaffold) | 22 | 0.88 / 0.93 | 2 (1) | 0 |
| #8 | **NOTCH2** | 0.837 | 蓝海 (无报道) | UPS (PROTAC / Molecular Glue) [species uncurated] | Transcription Factor / Chromatin Regulator | 17 | 0.83 / 0.85 | 0 (0) | 0 |

**同领域临床降解标杆（用于模型校准）**：**STAT3** (DPS=0.833, CT_Deg=1)、**BRD4** (DPS=0.797, CT_Deg=0)、**BRAF** (DPS=0.781, CT_Deg=2)、**KRAS** (DPS=0.735, CT_Deg=2)


## 代谢与肝纤维化 (MASH / Metabolic)

### Top 8 蓝海/早期潜力可降解靶点（尚无临床降解剂）

| 排名 | 靶点 | DPS | 竞争格局 | 推荐模态 | 蛋白类型 | 结构域数 | OT综合/遗传分 | 抑制剂临床(终止) | 降解剂临床 |
| :--- | :--- | :---: | :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| #2 | **TGFBR1** | 0.830 | 早期 (临床前) | eTPD (LYTAC / AbTAC) | Multi-domain Kinase (Catalytic + Scaffold) | 8 | 0.35 / 0.00 | 5 (2) | 0 |
| #3 | **PCSK9** | 0.800 | 蓝海 (无报道) | eTPD (LYTAC / MoDE-A) | Non-enzymatic / Scaffold / Secreted | 10 | 0.06 / 0.00 | 149 (7) | 0 |
| #5 | **PDCD1** | 0.797 | 早期 (临床前) | eTPD (LYTAC / AbTAC) | Non-enzymatic / Scaffold / Secreted | 6 | 0.10 / 0.00 | 128 (25) | 0 |
| #6 | **LOXL2** | 0.792 | 蓝海 (无报道) | eTPD (LYTAC / MoDE-A) | Enzyme | 4 | 0.08 / 0.00 | 2 (1) | 0 |
| #7 | **LGALS3** | 0.761 | 蓝海 (无报道) | eTPD (LYTAC / MoDE-A) | Non-enzymatic / Scaffold / Secreted | 3 | 0.06 / 0.00 | 10 (3) | 0 |
| #9 | **CCR2** | 0.729 | 蓝海 (无报道) | eTPD (LYTAC / AbTAC) | Receptor | 5 | 0.17 / 0.00 | 12 (3) | 0 |
| #10 | **PDE6D** | 0.693 | 早期 (临床前) | UPS (PROTAC / Molecular Glue) | Non-enzymatic / Scaffold / Secreted | 4 | 0.31 / 0.00 | 0 (0) | 0 |
| #11 | **CCR5** | 0.687 | 蓝海 (无报道) | eTPD (LYTAC / AbTAC) | Receptor | 5 | 0.17 / 0.00 | 58 (14) | 0 |

**同领域临床降解标杆（用于模型校准）**：**BRD4** (DPS=0.849, CT_Deg=0)、**STAT3** (DPS=0.799, CT_Deg=1)、**IRAK4** (DPS=0.736, CT_Deg=1)、**ESR1** (DPS=0.576, CT_Deg=40)、**AR** (DPS=0.514, CT_Deg=9)
