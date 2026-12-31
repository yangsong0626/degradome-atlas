# 分治疗领域可降解靶点榜单（v4：靶点 × E3 共表达治疗窗）

治疗窗按**每个组织的 min(靶点 TPM, E3 TPM)** 计算：降解剂只在靶点和 E3 同时存在的细胞里起作用。
v3 版本用的是 E3 自身的组织比值、完全不看靶点，因此同一治疗领域内每个靶点拿到的治疗窗都一样。

- 靶点/领域组合：211
- 无可用配对（共表达低于 1.0 TPM 下限）：18
- E3/受体候选：CRBN, VHL, DCAF16, DCAF11, DCAF15, KLHDC2, KEAP1, FBXO22, RNF114, BIRC2, XIAP, MDM2, ASGR1, ASGR2, IGF2R, MRC1, SORT1, TREM2


## 肿瘤学 (Oncology)

| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体 (log2FC) | 共表达依据 | DepMap 选择性 | 抑制剂临床(终止) |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- | :---: |
| #1 | **SOS1** | 0.954 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+1.99) | min(target,DCAF16) capacity 18.4 TPM in disease organ vs 3.9 TPM in Blood/Heart/Liver (2nd: CRBN +1.74) | Selective (195株, -2.16) | 3 (2) |
| #2 | **MAPK1** | 0.946 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+1.97) | min(target,DCAF16) capacity 18.2 TPM in disease organ vs 3.9 TPM in Blood/Heart/Liver (2nd: KLHDC2 +1.38) | Selective (139株, -2.22) | 4 (2) |
| #4 | **AKT1** | 0.916 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+2.16) | min(target,DCAF16) capacity 20.8 TPM in disease organ vs 3.9 TPM in Blood/Heart/Liver (2nd: CRBN +1.28) | Selective (42株, -1.94) | 15 (3) |
| #5 | **ERBB3** | 0.906 | eTPD (LYTAC / MoDE-A) | **IGF2R** (+1.64) | min(target,IGF2R) capacity 15.1 TPM in disease organ vs 4.2 TPM in Blood/Heart/Liver (2nd: MRC1 +1.11) | an ASGPR plasma-clearance route is also available for this secreted target and is deliberately not ranked here: its limiting quantity is clearance kinetics, not tissue co-expression | Selective (100株, -2.88) | 9 (3) |
| #6 | **CDK12** | 0.889 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+1.61) | min(target,DCAF16) capacity 11.6 TPM in disease organ vs 3.2 TPM in Blood/Heart/Liver (2nd: XIAP +1.14) | Selective (380株, -1.34) | 6 (2) |
| #7 | **AKT2** | 0.879 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+2.16) | min(target,DCAF16) capacity 20.8 TPM in disease organ vs 3.9 TPM in Blood/Heart/Liver (2nd: CRBN +1.28) | Niche/Context (33株, -2.13) | 3 (1) |
| #8 | **WRN** | 0.857 | UPS (PROTAC / Molecular Glue) | **BIRC2** (+1.79) | min(target,BIRC2) capacity 7.1 TPM in disease organ vs 1.3 TPM in Blood/Heart/Liver (2nd: CRBN +1.79) | Selective (83株, -4.18) | 4 (0) |
| #9 | **FGFR2** | 0.853 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+2.62) | min(target,DCAF16) capacity 12.4 TPM in disease organ vs 1.2 TPM in Blood/Heart/Liver (2nd: KEAP1 +2.17) | Niche/Context (23株, -1.97) | 22 (7) |

## 自身免疫与炎症 (Autoimmune & I&I)

| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体 (log2FC) | 共表达依据 | DepMap 选择性 | 抑制剂临床(终止) |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- | :---: |
| #2 | **IL6R** | 0.900 | eTPD (LYTAC / MoDE-A) | **IGF2R** (+1.63) | min(target,IGF2R) capacity 21.1 TPM in disease organ vs 6.1 TPM in Heart/Liver/Brain (2nd: MRC1 +1.29) | an ASGPR plasma-clearance route is also available for this secreted target and is deliberately not ranked here: its limiting quantity is clearance kinetics, not tissue co-expression | Niche/Context (11株, -0.72) | 47 (7) |
| #3 | **TYK2** | 0.875 | UPS (PROTAC / Molecular Glue) | **DCAF15** (+1.69) | min(target,DCAF15) capacity 40.2 TPM in disease organ vs 11.8 TPM in Heart/Liver/Brain (2nd: VHL +1.63) | Niche/Context (10株, -0.75) | 20 (5) |
| #4 | **JAK1** | 0.853 | UPS (PROTAC / Molecular Glue) | **DCAF15** (+1.69) | min(target,DCAF15) capacity 40.2 TPM in disease organ vs 11.8 TPM in Heart/Liver/Brain (2nd: VHL +1.63) | Niche/Context (34株, -1.56) | 90 (17) |
| #5 | **CD80** | 0.845 | eTPD (LYTAC / AbTAC) | **IGF2R** (+3.23) | min(target,IGF2R) capacity 8.9 TPM in disease organ vs 0.1 TPM in Heart/Liver/Brain | Non-Essential (3株, -0.53) | 12 (2) |
| #6 | **CASP10** | 0.839 | UPS (PROTAC / Molecular Glue) | **DCAF11** (+2.17) | min(target,DCAF11) capacity 14.8 TPM in disease organ vs 2.5 TPM in Heart/Liver/Brain (2nd: DCAF15 +2.17) | Niche/Context (5株, -0.86) | 1 (1) |
| #7 | **IRAK1** | 0.833 | UPS (PROTAC / Molecular Glue) | **DCAF15** (+1.69) | min(target,DCAF15) capacity 40.2 TPM in disease organ vs 11.8 TPM in Heart/Liver/Brain (2nd: VHL +1.63) | Niche/Context (3株, -1.21) | 6 (1) |
| #8 | **JAK3** | 0.825 | UPS (PROTAC / Molecular Glue) | **RNF114** (+3.28) | min(target,RNF114) capacity 35.4 TPM in disease organ vs 2.7 TPM in Heart/Liver/Brain (2nd: DCAF15 +3.10) | Niche/Context (7株, -1.99) | 9 (1) |
| #9 | **SYK** | 0.820 | UPS (PROTAC / Molecular Glue) | **RNF114** (+4.56) | min(target,RNF114) capacity 44.8 TPM in disease organ vs 0.9 TPM in Heart/Liver/Brain (2nd: DCAF11 +4.39) | Niche/Context (24株, -2.07) | 27 (11) |

## 神经退行性 (CNS & Neurodegeneration)

| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体 (log2FC) | 共表达依据 | DepMap 选择性 | 抑制剂临床(终止) |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- | :---: |
| #1 | **CSF1R** | 0.860 | eTPD (LYTAC / AbTAC) | **TREM2** (+2.84) | min(target,TREM2) capacity 8.5 TPM in disease organ vs 0.3 TPM in Blood/Liver/Heart (2nd: SORT1 +0.33) | needs a separate blood-brain-barrier module (TfR1/CD98hc shuttle or Angiopep-2/LRP1 vehicle); this window scores the target cell, not BBB transit | Non-Essential (0株, -0.44) | 34 (8) |
| #2 | **APP** | 0.850 | UPS (PROTAC / Molecular Glue) | **CRBN** (+1.09) | min(target,CRBN) capacity 21.5 TPM in disease organ vs 9.6 TPM in Blood/Liver/Heart (2nd: DCAF16 +1.01) | Niche/Context (1株, -0.89) | 53 (6) |
| #3 | **LRRK2** | 0.819 | UPS (PROTAC / Molecular Glue) | **FBXO22** (+0.84) | min(target,FBXO22) capacity 2.9 TPM in disease organ vs 1.2 TPM in Blood/Liver/Heart (2nd: DCAF16 +0.75) | Niche/Context (5株, -0.77) | 1 (0) |
| #4 | **BACE1** | 0.806 | UPS (PROTAC / Molecular Glue) | **RNF114** (+2.18) | min(target,RNF114) capacity 30.3 TPM in disease organ vs 5.9 TPM in Blood/Liver/Heart (2nd: DCAF11 +1.98) | Non-Essential (1株, -0.57) | 2 (2) |
| #5 | **TYK2** | 0.796 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+1.01) | min(target,DCAF16) capacity 8.9 TPM in disease organ vs 3.9 TPM in Blood/Liver/Heart (2nd: XIAP +0.74) | Niche/Context (10株, -0.75) | 20 (5) |
| #6 | **MAPT** | 0.774 | UPS (PROTAC / Molecular Glue) | **DCAF11** (+3.86) | min(target,DCAF11) capacity 38.5 TPM in disease organ vs 1.7 TPM in Blood/Liver/Heart (2nd: RNF114 +3.65) | Niche/Context (5株, -0.61) | 0 (0) |
| #7 | **VCP** | 0.773 | UPS (PROTAC / Molecular Glue) | **CRBN** (+1.09) | min(target,CRBN) capacity 21.5 TPM in disease organ vs 9.6 TPM in Blood/Liver/Heart (2nd: DCAF16 +1.01) | Pan-Essential (1258株, -3.85) | 1 (0) |
| #8 | **DNMT1** | 0.771 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+0.90) | min(target,DCAF16) capacity 8.1 TPM in disease organ vs 3.9 TPM in Blood/Liver/Heart (2nd: XIAP +0.69) | Selective (893株, -1.80) | 24 (3) |

## 心血管疾病 (Cardiovascular)

| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体 (log2FC) | 共表达依据 | DepMap 选择性 | 抑制剂临床(终止) |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- | :---: |
| #1 | **TGFBR1** | 0.949 | eTPD (LYTAC / AbTAC) | **MRC1** (+2.02) | min(target,MRC1) capacity 12.0 TPM in disease organ vs 2.2 TPM in Blood/Brain/Kidney/Liver (2nd: IGF2R +1.12) | Selective (86株, -1.50) | 5 (2) |
| #2 | **SOS1** | 0.942 | UPS (PROTAC / Molecular Glue) | **CRBN** (+1.30) | min(target,CRBN) capacity 16.3 TPM in disease organ vs 6.0 TPM in Blood/Brain/Kidney/Liver (2nd: DCAF11 +1.30) | Selective (195株, -2.16) | 3 (2) |
| #3 | **EPHB4** | 0.893 | eTPD (LYTAC / AbTAC) | **MRC1** (+1.34) | min(target,MRC1) capacity 9.4 TPM in disease organ vs 3.1 TPM in Blood/Brain/Kidney/Liver (2nd: IGF2R +0.80) | Non-Essential (0株, -0.46) | 2 (1) |
| #4 | **MAPK1** | 0.867 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+0.99) | min(target,DCAF16) capacity 12.4 TPM in disease organ vs 5.7 TPM in Blood/Brain/Kidney/Liver (2nd: KLHDC2 +0.96) | Selective (139株, -2.22) | 4 (2) |
| #5 | **PCSK9** | 0.858 | UPS (PROTAC / Molecular Glue) | **DCAF11** (+2.40) | min(target,DCAF11) capacity 5.2 TPM in disease organ vs 0.2 TPM in Blood/Brain/Kidney/Liver minus source organ(s) Liver (2nd: RNF114 +2.40) | Selective (56株, -0.97) | 149 (7) |
| #6 | **APP** | 0.852 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+0.99) | min(target,DCAF16) capacity 12.4 TPM in disease organ vs 5.7 TPM in Blood/Brain/Kidney/Liver (2nd: CRBN +0.67) | Niche/Context (1株, -0.89) | 53 (6) |
| #7 | **PTPN11** | 0.826 | UPS (PROTAC / Molecular Glue) | **RNF114** (+1.20) | min(target,RNF114) capacity 41.5 TPM in disease organ vs 17.5 TPM in Blood/Brain/Kidney/Liver (2nd: DCAF16 +0.99) | Selective (863株, -2.60) | 5 (0) |
| #8 | **F2** | 0.819 | eTPD (LYTAC / MoDE-A) | **IGF2R** (+1.67) | min(target,IGF2R) capacity 2.4 TPM in disease organ vs 0.1 TPM in Blood/Brain/Kidney/Liver minus source organ(s) Liver (2nd: MRC1 +1.38) | an ASGPR plasma-clearance route is also available for this secreted target and is deliberately not ranked here: its limiting quantity is clearance kinetics, not tissue co-expression | Niche/Context (18株, -0.97) | 95 (15) |

## 代谢与肝纤维化 (MASH / Metabolic)

| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体 (log2FC) | 共表达依据 | DepMap 选择性 | 抑制剂临床(终止) |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- | :---: |
| #1 | **TGFBR1** | 0.870 | eTPD (LYTAC / AbTAC) | **MRC1** (+1.14) | min(target,MRC1) capacity 4.9 TPM in disease organ vs 1.7 TPM in Heart/Blood/Brain (2nd: IGF2R -0.30) | Selective (86株, -1.50) | 5 (2) |
| #5 | **PCSK9** | 0.741 | UPS (PROTAC / Molecular Glue) | **DCAF11** (+4.59) | min(target,DCAF11) capacity 25.5 TPM in disease organ vs 0.1 TPM in Heart/Blood/Brain minus source organ(s) Liver (2nd: RNF114 +4.59) | Selective (56株, -0.97) | 149 (7) |
| #6 | **LOXL2** | 0.726 | UPS (PROTAC / Molecular Glue) | **RNF114** (+3.32) | min(target,RNF114) capacity 29.9 TPM in disease organ vs 2.1 TPM in Heart/Blood/Brain minus source organ(s) Cells_Cultured_fibroblasts (2nd: KEAP1 +3.18) | Non-Essential (0株, -0.47) | 2 (1) |
| #7 | **FASN** | 0.722 | UPS (PROTAC / Molecular Glue) | **DCAF11** (+1.93) | min(target,DCAF11) capacity 71.7 TPM in disease organ vs 18.0 TPM in Heart/Blood/Brain (2nd: RNF114 +1.16) | Selective (264株, -2.31) | 6 (1) |
| #8 | **CCR2** | 0.714 | eTPD (LYTAC / AbTAC) | **No viable pairing (target/E3 co-expression below floor)** (+0.00) | Target itself is 0.35 TPM in Liver (GTEx bulk normal tissue): no window is computable, which is not the same as not degradable -- haematological, retinal and tumour-restricted targets are invisible to this matrix | Non-Essential (3株, -0.60) | 12 (3) |
| #9 | **LGALS3** | 0.710 | UPS (PROTAC / Molecular Glue) | **FBXO22** (+0.53) | min(target,FBXO22) capacity 3.8 TPM in disease organ vs 2.3 TPM in Heart/Blood/Brain (2nd: MDM2 +0.18) | Non-Essential (0株, -0.41) | 10 (3) |
| #10 | **PDCD1** | 0.707 | eTPD (LYTAC / AbTAC) | **No viable pairing (target/E3 co-expression below floor)** (+0.00) | Target itself is 0.27 TPM in Liver (GTEx bulk normal tissue): no window is computable, which is not the same as not degradable -- haematological, retinal and tumour-restricted targets are invisible to this matrix | Non-Essential (0株, -0.49) | 128 (25) |
| #11 | **ACACB** | 0.695 | UPS (PROTAC / Molecular Glue) | **DCAF11** (+1.34) | min(target,DCAF11) capacity 36.0 TPM in disease organ vs 13.7 TPM in Heart/Blood/Brain (2nd: MDM2 +1.15) | Niche/Context (2株, -1.28) | 0 (0) |