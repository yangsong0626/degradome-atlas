# 分治疗领域可降解靶点真实数据挖掘榜单（v3：融合 DepMap CRISPR + GTEx v8 54组织 E3 表达矩阵）

新增真实多组学维度：**DepMap 1,250+ 细胞系 CRISPR 依赖选择性**、**12 个可配体化 E3 连接酶 + ASGR1 的 GTEx v8 全 54 组织 TPM 矩阵**、以及自动计算的**最优减毒 E3 配对（$\log_2 	ext{FC}$ 治疗窗）**。


## 肿瘤学 (Oncology)

| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体配对 (log2FC) | DepMap 选择性 (依赖株数/最小效应) | 抑制剂临床(终止) |
| :--- | :--- | :---: | :--- | :--- | :--- | :---: |
| #1 | **SOS1** | 0.954 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+1.96) | Selective (195株, -2.16) | 3 (2) |
| #2 | **MAPK1** | 0.946 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+1.96) | Selective (139株, -2.22) | 4 (2) |
| #4 | **ERBB3** | 0.905 | eTPD (LYTAC / MoDE-A) | **CI-M6PR / Tissue-AbTAC** (+1.50) | Selective (100株, -2.88) | 9 (3) |
| #6 | **FGFR2** | 0.883 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+1.96) | Niche/Context (23株, -1.97) | 22 (7) |
| #7 | **WRN** | 0.859 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+1.96) | Selective (83株, -4.18) | 4 (0) |
| #8 | **JAK2** | 0.829 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+1.96) | Niche/Context (9株, -1.57) | 75 (13) |
| #9 | **FGFR3** | 0.823 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+1.96) | Niche/Context (6株, -2.27) | 18 (6) |
| #10 | **FLT3** | 0.813 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+1.96) | Niche/Context (11株, -2.18) | 75 (17) |

## 自身免疫与炎症 (Autoimmune & I&I)

| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体配对 (log2FC) | DepMap 选择性 (依赖株数/最小效应) | 抑制剂临床(终止) |
| :--- | :--- | :---: | :--- | :--- | :--- | :---: |
| #2 | **IL6R** | 0.898 | eTPD (LYTAC / MoDE-A) | **CI-M6PR / Tissue-AbTAC** (+1.50) | Niche/Context (11株, -0.72) | 47 (7) |
| #3 | **TYK2** | 0.874 | UPS (PROTAC / Molecular Glue) | **DCAF15** (+1.59) | Niche/Context (10株, -0.75) | 20 (5) |
| #4 | **IRAK1** | 0.861 | UPS (PROTAC / Molecular Glue) | **DCAF15** (+1.59) | Niche/Context (3株, -1.21) | 6 (1) |
| #5 | **NFKB1** | 0.858 | UPS (PROTAC / Molecular Glue) | **DCAF15** (+1.59) | Niche/Context (20株, -1.46) | 1 (1) |
| #6 | **JAK1** | 0.852 | UPS (PROTAC / Molecular Glue) | **DCAF15** (+1.59) | Niche/Context (34株, -1.56) | 90 (17) |
| #7 | **IL12B** | 0.850 | eTPD (LYTAC / MoDE-A) | **CI-M6PR / Tissue-AbTAC** (+1.50) | Non-Essential (0株, -0.28) | 9 (0) |
| #8 | **CD86** | 0.836 | eTPD (LYTAC / AbTAC) | **CI-M6PR / Tissue-AbTAC** (+1.50) | Niche/Context (5株, -0.72) | 3 (1) |
| #9 | **CASP10** | 0.831 | UPS (PROTAC / Molecular Glue) | **DCAF15** (+1.59) | Niche/Context (5株, -0.86) | 1 (1) |

## 神经退行性 (CNS & Neurodegeneration)

| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体配对 (log2FC) | DepMap 选择性 (依赖株数/最小效应) | 抑制剂临床(终止) |
| :--- | :--- | :---: | :--- | :--- | :--- | :---: |
| #1 | **APP** | 0.851 | UPS (PROTAC / Molecular Glue) | **CRBN** (+1.10) | Niche/Context (1株, -0.89) | 52 (6) |
| #2 | **CSF1R** | 0.849 | eTPD (LYTAC / AbTAC) | **CI-M6PR / Tissue-AbTAC** (+1.50) | Non-Essential (0株, -0.44) | 34 (8) |
| #3 | **LRRK2** | 0.822 | UPS (PROTAC / Molecular Glue) | **CRBN** (+1.10) | Niche/Context (5株, -0.77) | 1 (0) |
| #4 | **DNMT1** | 0.808 | UPS (PROTAC / Molecular Glue) | **CRBN** (+1.10) | Selective (893株, -1.80) | 24 (3) |
| #5 | **TYK2** | 0.797 | UPS (PROTAC / Molecular Glue) | **CRBN** (+1.10) | Niche/Context (10株, -0.75) | 20 (5) |
| #6 | **BACE1** | 0.795 | UPS (PROTAC / Molecular Glue) | **CRBN** (+1.10) | Non-Essential (1株, -0.57) | 2 (2) |
| #7 | **VCP** | 0.773 | UPS (PROTAC / Molecular Glue) | **CRBN** (+1.10) | Pan-Essential (1258株, -3.85) | 1 (0) |
| #8 | **KCND3** | 0.771 | eTPD (LYTAC / AbTAC) | **CI-M6PR / Tissue-AbTAC** (+1.50) | Selective (69株, -0.88) | 0 (0) |

## 心血管疾病 (Cardiovascular)

| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体配对 (log2FC) | DepMap 选择性 (依赖株数/最小效应) | 抑制剂临床(终止) |
| :--- | :--- | :---: | :--- | :--- | :--- | :---: |
| #1 | **TGFBR1** | 0.972 | eTPD (LYTAC / AbTAC) | **ASGR1 (Liver LYTAC/MoDE-A)** (+8.31) | Selective (86株, -1.50) | 5 (2) |
| #2 | **SOS1** | 0.934 | UPS (PROTAC / Molecular Glue) | **KLHDC2** (+0.80) | Selective (195株, -2.16) | 3 (2) |
| #3 | **EPHB4** | 0.925 | eTPD (LYTAC / AbTAC) | **ASGR1 (Liver LYTAC/MoDE-A)** (+8.31) | Non-Essential (0株, -0.46) | 2 (1) |
| #4 | **APP** | 0.849 | UPS (PROTAC / Molecular Glue) | **KLHDC2** (+0.80) | Niche/Context (1株, -0.89) | 52 (6) |
| #5 | **PCSK9** | 0.837 | UPS (PROTAC / Molecular Glue) | **KLHDC2** (+0.80) | Selective (56株, -0.97) | 148 (7) |
| #6 | **PTPN11** | 0.820 | UPS (PROTAC / Molecular Glue) | **KLHDC2** (+0.80) | Selective (863株, -2.60) | 5 (0) |
| #7 | **SCN9A** | 0.817 | eTPD (LYTAC / AbTAC) | **ASGR1 (Liver LYTAC/MoDE-A)** (+8.31) | Non-Essential (0株, -0.48) | 0 (0) |
| #8 | **RAF1** | 0.816 | UPS (PROTAC / Molecular Glue) | **KLHDC2** (+0.80) | Selective (117株, -2.10) | 9 (2) |

## 代谢与肝纤维化 (MASH / Metabolic)

| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体配对 (log2FC) | DepMap 选择性 (依赖株数/最小效应) | 抑制剂临床(终止) |
| :--- | :--- | :---: | :--- | :--- | :--- | :---: |
| #1 | **TGFBR1** | 0.905 | eTPD (LYTAC / AbTAC) | **ASGR1 (Liver LYTAC/MoDE-A)** (+8.31) | Selective (86株, -1.50) | 5 (2) |
| #2 | **CCR2** | 0.804 | eTPD (LYTAC / AbTAC) | **ASGR1 (Liver LYTAC/MoDE-A)** (+8.31) | Non-Essential (3株, -0.60) | 12 (3) |
| #3 | **CCR5** | 0.762 | eTPD (LYTAC / AbTAC) | **ASGR1 (Liver LYTAC/MoDE-A)** (+8.31) | Niche/Context (8株, -0.66) | 58 (14) |
| #4 | **ADORA2B** | 0.727 | eTPD (LYTAC / AbTAC) | **ASGR1 (Liver LYTAC/MoDE-A)** (+8.31) | Niche/Context (6株, -0.64) | 12 (2) |
| #5 | **ADORA2A** | 0.688 | eTPD (LYTAC / AbTAC) | **ASGR1 (Liver LYTAC/MoDE-A)** (+8.31) | Niche/Context (5株, -0.67) | 22 (5) |
| #6 | **MAP3K5** | 0.681 | UPS (PROTAC / Molecular Glue) | **DCAF11** (+1.30) | Niche/Context (5株, -0.69) | 1 (0) |
| #7 | **PDE4B** | 0.666 | UPS (PROTAC / Molecular Glue) | **DCAF11** (+1.30) | Niche/Context (2株, -1.11) | 1 (0) |
| #8 | **PDE1A** | 0.660 | UPS (PROTAC / Molecular Glue) | **DCAF11** (+1.30) | Non-Essential (0株, -0.43) | 0 (0) |