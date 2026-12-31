# 分治疗领域可降解靶点榜单（v4：靶点 × E3 共表达治疗窗）

治疗窗按**每个组织的 min(靶点 TPM, E3 TPM)** 计算：降解剂只在靶点和 E3 同时存在的细胞里起作用。
v3 版本用的是 E3 自身的组织比值、完全不看靶点，因此同一治疗领域内每个靶点拿到的治疗窗都一样。

- 靶点/领域组合：138
- 无可用配对（共表达低于 1.0 TPM 下限）：27
- E3/受体候选：CRBN, VHL, DCAF16, DCAF11, DCAF15, KLHDC2, KEAP1, FBXO22, RNF114, BIRC2, XIAP, MDM2, ASGR1, ASGR2, IGF2R, MRC1, SORT1, TREM2


## 肿瘤学 (Oncology)

| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体 (log2FC) | 共表达依据 | DepMap 选择性 | 抑制剂临床(终止) |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- | :---: |
| #1 | **SOS1** | 0.954 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+1.99) | min(target,DCAF16) capacity 18.4 TPM in disease organ vs 3.9 TPM in Blood/Heart/Liver (2nd: CRBN +1.74) | Selective (195株, -2.16) | 3 (2) |
| #2 | **MAPK1** | 0.946 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+1.97) | min(target,DCAF16) capacity 18.2 TPM in disease organ vs 3.9 TPM in Blood/Heart/Liver (2nd: KLHDC2 +1.38) | Selective (139株, -2.22) | 4 (2) |
| #4 | **ERBB3** | 0.906 | eTPD (LYTAC / MoDE-A) | **IGF2R** (+1.64) | min(target,IGF2R) capacity 15.1 TPM in disease organ vs 4.2 TPM in Blood/Heart/Liver (2nd: MRC1 +1.11) | an ASGPR plasma-clearance route is also available for this secreted target and is deliberately not ranked here: its limiting quantity is clearance kinetics, not tissue co-expression | Selective (100株, -2.88) | 9 (3) |
| #5 | **WRN** | 0.857 | UPS (PROTAC / Molecular Glue) | **BIRC2** (+1.79) | min(target,BIRC2) capacity 7.1 TPM in disease organ vs 1.3 TPM in Blood/Heart/Liver (2nd: CRBN +1.79) | Selective (83株, -4.18) | 4 (0) |
| #7 | **FGFR2** | 0.853 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+2.62) | min(target,DCAF16) capacity 12.4 TPM in disease organ vs 1.2 TPM in Blood/Heart/Liver (2nd: KEAP1 +2.17) | Niche/Context (23株, -1.97) | 22 (7) |
| #8 | **JAK2** | 0.825 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+1.56) | min(target,DCAF16) capacity 11.1 TPM in disease organ vs 3.1 TPM in Blood/Heart/Liver (2nd: FBXO22 +1.34) | Niche/Context (9株, -1.57) | 75 (13) |
| #11 | **FGFR3** | 0.785 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+1.73) | min(target,DCAF16) capacity 8.3 TPM in disease organ vs 1.8 TPM in Blood/Heart/Liver (2nd: VHL +1.09) | Niche/Context (6株, -2.27) | 18 (6) |
| #12 | **EML4** | 0.777 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+2.24) | min(target,DCAF16) capacity 18.2 TPM in disease organ vs 3.1 TPM in Blood/Heart/Liver (2nd: CRBN +1.42) | Niche/Context (19株, -1.17) | 5 (0) |

## 自身免疫与炎症 (Autoimmune & I&I)

| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体 (log2FC) | 共表达依据 | DepMap 选择性 | 抑制剂临床(终止) |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- | :---: |
| #2 | **IL6R** | 0.900 | eTPD (LYTAC / MoDE-A) | **IGF2R** (+1.63) | min(target,IGF2R) capacity 21.1 TPM in disease organ vs 6.1 TPM in Heart/Liver/Brain (2nd: MRC1 +1.29) | an ASGPR plasma-clearance route is also available for this secreted target and is deliberately not ranked here: its limiting quantity is clearance kinetics, not tissue co-expression | Niche/Context (11株, -0.72) | 47 (7) |
| #3 | **TYK2** | 0.875 | UPS (PROTAC / Molecular Glue) | **DCAF15** (+1.69) | min(target,DCAF15) capacity 40.2 TPM in disease organ vs 11.8 TPM in Heart/Liver/Brain (2nd: VHL +1.63) | Niche/Context (10株, -0.75) | 20 (5) |
| #4 | **JAK1** | 0.853 | UPS (PROTAC / Molecular Glue) | **DCAF15** (+1.69) | min(target,DCAF15) capacity 40.2 TPM in disease organ vs 11.8 TPM in Heart/Liver/Brain (2nd: VHL +1.63) | Niche/Context (34株, -1.56) | 90 (17) |
| #5 | **CD80** | 0.845 | eTPD (LYTAC / AbTAC) | **IGF2R** (+3.23) | min(target,IGF2R) capacity 8.9 TPM in disease organ vs 0.1 TPM in Heart/Liver/Brain | Non-Essential (3株, -0.53) | 12 (2) |
| #6 | **CASP10** | 0.839 | UPS (PROTAC / Molecular Glue) | **DCAF11** (+2.17) | min(target,DCAF11) capacity 14.8 TPM in disease organ vs 2.5 TPM in Heart/Liver/Brain (2nd: DCAF15 +2.17) | Niche/Context (5株, -0.86) | 1 (1) |
| #7 | **NFKB1** | 0.837 | UPS (PROTAC / Molecular Glue) | **RNF114** (+2.30) | min(target,RNF114) capacity 33.7 TPM in disease organ vs 6.1 TPM in Heart/Liver/Brain (2nd: DCAF11 +2.14) | Niche/Context (20株, -1.46) | 1 (1) |
| #8 | **IRAK1** | 0.833 | UPS (PROTAC / Molecular Glue) | **DCAF15** (+1.69) | min(target,DCAF15) capacity 40.2 TPM in disease organ vs 11.8 TPM in Heart/Liver/Brain (2nd: VHL +1.63) | Niche/Context (3株, -1.21) | 6 (1) |
| #9 | **CD86** | 0.826 | eTPD (LYTAC / AbTAC) | **IGF2R** (+3.47) | min(target,IGF2R) capacity 15.0 TPM in disease organ vs 0.5 TPM in Heart/Liver/Brain (2nd: MRC1 +2.05) | Niche/Context (5株, -0.72) | 3 (1) |

## 神经退行性 (CNS & Neurodegeneration)

| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体 (log2FC) | 共表达依据 | DepMap 选择性 | 抑制剂临床(终止) |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- | :---: |
| #1 | **CSF1R** | 0.860 | eTPD (LYTAC / AbTAC) | **TREM2** (+2.84) | min(target,TREM2) capacity 8.5 TPM in disease organ vs 0.3 TPM in Blood/Liver/Heart (2nd: SORT1 +0.33) | needs a separate blood-brain-barrier module (TfR1/CD98hc shuttle or Angiopep-2/LRP1 vehicle); this window scores the target cell, not BBB transit | Non-Essential (0株, -0.44) | 34 (8) |
| #2 | **APP** | 0.850 | UPS (PROTAC / Molecular Glue) | **CRBN** (+1.09) | min(target,CRBN) capacity 21.5 TPM in disease organ vs 9.6 TPM in Blood/Liver/Heart (2nd: DCAF16 +1.01) | Niche/Context (1株, -0.89) | 52 (6) |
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
| #4 | **PCSK9** | 0.858 | UPS (PROTAC / Molecular Glue) | **DCAF11** (+2.40) | min(target,DCAF11) capacity 5.2 TPM in disease organ vs 0.2 TPM in Blood/Brain/Kidney/Liver minus source organ(s) Liver (2nd: RNF114 +2.40) | Selective (56株, -0.97) | 148 (7) |
| #5 | **APP** | 0.827 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+0.99) | min(target,DCAF16) capacity 12.4 TPM in disease organ vs 5.7 TPM in Blood/Brain/Kidney/Liver (2nd: CRBN +0.67) | Niche/Context (1株, -0.89) | 52 (6) |
| #6 | **PTPN11** | 0.826 | UPS (PROTAC / Molecular Glue) | **RNF114** (+1.20) | min(target,RNF114) capacity 41.5 TPM in disease organ vs 17.5 TPM in Blood/Brain/Kidney/Liver (2nd: DCAF16 +0.99) | Selective (863株, -2.60) | 5 (0) |
| #7 | **RAF1** | 0.794 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+0.99) | min(target,DCAF16) capacity 12.4 TPM in disease organ vs 5.7 TPM in Blood/Brain/Kidney/Liver (2nd: CRBN +0.67) | Selective (117株, -2.10) | 9 (2) |
| #8 | **NOTCH3** | 0.790 | UPS (PROTAC / Molecular Glue) | **RNF114** (+2.46) | min(target,RNF114) capacity 41.7 TPM in disease organ vs 6.8 TPM in Blood/Brain/Kidney/Liver (2nd: KEAP1 +2.03) | Niche/Context (6株, -0.79) | 0 (0) |

## 代谢与肝纤维化 (MASH / Metabolic)

| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体 (log2FC) | 共表达依据 | DepMap 选择性 | 抑制剂临床(终止) |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- | :---: |
| #1 | **TGFBR1** | 0.870 | eTPD (LYTAC / AbTAC) | **MRC1** (+1.14) | min(target,MRC1) capacity 4.9 TPM in disease organ vs 1.7 TPM in Heart/Blood/Brain (2nd: IGF2R -0.30) | Selective (86株, -1.50) | 5 (2) |
| #2 | **CCR2** | 0.714 | eTPD (LYTAC / AbTAC) | **No viable pairing (target/E3 co-expression below floor)** (+0.00) | Target itself is 0.35 TPM in Liver (GTEx bulk normal tissue): no window is computable, which is not the same as not degradable -- haematological, retinal and tumour-restricted targets are invisible to this matrix | Non-Essential (3株, -0.60) | 12 (3) |
| #3 | **GCGR** | 0.687 | UPS (PROTAC / Molecular Glue) | **DCAF11** (+6.15) | min(target,DCAF11) capacity 71.7 TPM in disease organ vs 0.0 TPM in Heart/Blood/Brain (2nd: RNF114 +4.97) | Niche/Context (2株, -0.89) | 9 (1) |
| #4 | **CCR5** | 0.672 | eTPD (LYTAC / AbTAC) | **No viable pairing (target/E3 co-expression below floor)** (+0.00) | Target itself is 0.41 TPM in Liver (GTEx bulk normal tissue): no window is computable, which is not the same as not degradable -- haematological, retinal and tumour-restricted targets are invisible to this matrix | Niche/Context (8株, -0.66) | 58 (14) |
| #5 | **MAP3K5** | 0.669 | UPS (PROTAC / Molecular Glue) | **FBXO22** (+0.53) | min(target,FBXO22) capacity 3.8 TPM in disease organ vs 2.3 TPM in Heart/Blood/Brain (2nd: XIAP +0.20) | Niche/Context (5株, -0.69) | 1 (0) |
| #6 | **PDE8A** | 0.655 | UPS (PROTAC / Molecular Glue) | **DCAF11** (+1.04) | min(target,DCAF11) capacity 20.1 TPM in disease organ vs 9.3 TPM in Heart/Blood/Brain (2nd: KEAP1 +1.04) | Non-Essential (0株, -0.49) | 0 (0) |
| #7 | **ADORA2A** | 0.652 | eTPD (LYTAC / AbTAC) | **MRC1** (+1.07) | min(target,MRC1) capacity 4.5 TPM in disease organ vs 1.6 TPM in Heart/Blood/Brain (2nd: IGF2R -0.84) | Niche/Context (5株, -0.67) | 22 (5) |
| #8 | **ADORA2B** | 0.638 | eTPD (LYTAC / AbTAC) | **No viable pairing (target/E3 co-expression below floor)** (+0.00) | Target itself is 0.26 TPM in Liver (GTEx bulk normal tissue): no window is computable, which is not the same as not degradable -- haematological, retinal and tumour-restricted targets are invisible to this matrix | Niche/Context (6株, -0.64) | 12 (2) |