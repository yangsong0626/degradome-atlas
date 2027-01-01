# 分治疗领域可降解靶点榜单（v4：靶点 × E3 共表达治疗窗）

治疗窗按**每个组织的 min(靶点 TPM, E3 TPM)** 计算：降解剂只在靶点和 E3 同时存在的细胞里起作用。
v3 版本用的是 E3 自身的组织比值、完全不看靶点，因此同一治疗领域内每个靶点拿到的治疗窗都一样。

- 靶点/领域组合：213
- 无可用配对（共表达低于 1.0 TPM 下限）：18
- E3/受体候选：CRBN, VHL, DCAF16, DCAF11, DCAF15, KLHDC2, KEAP1, FBXO22, RNF114, BIRC2, XIAP, MDM2, ASGR1, ASGR2, IGF2R, MRC1, SORT1, TREM2


## 肿瘤学 (Oncology)

| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体 (log2FC) | 共表达依据 | DepMap 选择性 | 抑制剂临床(终止) |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- | :---: |
| #1 | **SOS1** | 0.954 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+1.99) | min(target,DCAF16) capacity 18.4 TPM in disease organ vs 3.9 TPM in Blood/Heart/Liver (2nd: CRBN +1.74) | Selective (195株, -2.16) | 3 (2) |
| #2 | **MAPK1** | 0.946 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+1.97) | min(target,DCAF16) capacity 18.2 TPM in disease organ vs 3.9 TPM in Blood/Heart/Liver (2nd: KLHDC2 +1.38) | Selective (139株, -2.22) | 4 (2) |
| #4 | **ERBB3** | 0.906 | eTPD (LYTAC / MoDE-A) | **IGF2R** (+1.64) | min(target,IGF2R) capacity 15.1 TPM in disease organ vs 4.2 TPM in Blood/Heart/Liver (2nd: MRC1 +1.11) | an ASGPR plasma-clearance route is also available for this secreted target and is deliberately not ranked here: its limiting quantity is clearance kinetics, not tissue co-expression | Selective (100株, -2.88) | 9 (3) |
| #5 | **ERBB2** | 0.840 | UPS (PROTAC / Molecular Glue) [species uncurated] | **DCAF16** (+2.26) | min(target,DCAF16) capacity 19.9 TPM in disease organ vs 3.3 TPM in Blood/Heart/Liver (2nd: DCAF15 +1.80) | Selective (222株, -3.47) | 709 (96) |
| #6 | **AKT1** | 0.829 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+2.16) | min(target,DCAF16) capacity 20.8 TPM in disease organ vs 3.9 TPM in Blood/Heart/Liver (2nd: CRBN +1.28) | Selective (42株, -1.94) | 15 (3) |
| #7 | **BCL2** | 0.813 | UPS (PROTAC / Molecular Glue) | **BIRC2** (+1.79) | min(target,BIRC2) capacity 6.7 TPM in disease organ vs 1.2 TPM in Blood/Heart/Liver (2nd: CRBN +1.79) | Selective (41株, -2.62) | 158 (23) |
| #8 | **CDK12** | 0.802 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+1.61) | min(target,DCAF16) capacity 11.6 TPM in disease organ vs 3.2 TPM in Blood/Heart/Liver (2nd: XIAP +1.14) | Selective (380株, -1.34) | 6 (2) |
| #9 | **AKT2** | 0.792 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+2.16) | min(target,DCAF16) capacity 20.8 TPM in disease organ vs 3.9 TPM in Blood/Heart/Liver (2nd: CRBN +1.28) | Niche/Context (33株, -2.13) | 3 (1) |

## 自身免疫与炎症 (Autoimmune & I&I)

| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体 (log2FC) | 共表达依据 | DepMap 选择性 | 抑制剂临床(终止) |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- | :---: |
| #2 | **IL6R** | 0.825 | eTPD (LYTAC / MoDE-A) | **IGF2R** (+1.63) | min(target,IGF2R) capacity 21.1 TPM in disease organ vs 6.1 TPM in Heart/Liver/Brain (2nd: MRC1 +1.29) | an ASGPR plasma-clearance route is also available for this secreted target and is deliberately not ranked here: its limiting quantity is clearance kinetics, not tissue co-expression | Niche/Context (11株, -0.72) | 47 (7) |
| #3 | **TYK2** | 0.800 | UPS (PROTAC / Molecular Glue) | **DCAF15** (+1.69) | min(target,DCAF15) capacity 40.2 TPM in disease organ vs 11.8 TPM in Heart/Liver/Brain (2nd: VHL +1.63) | Niche/Context (10株, -0.75) | 20 (5) |
| #4 | **IL12B** | 0.790 | eTPD (LYTAC / MoDE-A) | **No viable pairing (target/E3 co-expression below floor)** (+0.00) | Target itself is 0.32 TPM in Spleen/Whole_Blood/Cells_EBV-transformed_lymphocytes/Small_Intestine_Terminal_Ileum/Colon_Transverse/Pituitary (GTEx bulk normal tissue): no window is computable, which is not the same as not degradable -- haematological, retinal and tumour-restricted targets are invisible to this matrix | Non-Essential (0株, -0.28) | 9 (0) |
| #6 | **JAK1** | 0.778 | UPS (PROTAC / Molecular Glue) | **DCAF15** (+1.69) | min(target,DCAF15) capacity 40.2 TPM in disease organ vs 11.8 TPM in Heart/Liver/Brain (2nd: VHL +1.63) | Niche/Context (34株, -1.56) | 90 (17) |
| #7 | **MAPK14** | 0.770 | UPS (PROTAC / Molecular Glue) | **DCAF15** (+1.57) | min(target,DCAF15) capacity 32.0 TPM in disease organ vs 10.1 TPM in Heart/Liver/Brain (2nd: VHL +1.37) | Selective (112株, -1.82) | 26 (1) |
| #8 | **CD80** | 0.770 | eTPD (LYTAC / AbTAC) | **IGF2R** (+3.23) | min(target,IGF2R) capacity 8.9 TPM in disease organ vs 0.1 TPM in Heart/Liver/Brain | Non-Essential (3株, -0.53) | 12 (2) |
| #10 | **CASP10** | 0.763 | UPS (PROTAC / Molecular Glue) | **DCAF11** (+2.17) | min(target,DCAF11) capacity 14.8 TPM in disease organ vs 2.5 TPM in Heart/Liver/Brain (2nd: DCAF15 +2.17) | Niche/Context (5株, -0.86) | 1 (1) |
| #11 | **IRAK1** | 0.758 | UPS (PROTAC / Molecular Glue) | **DCAF15** (+1.69) | min(target,DCAF15) capacity 40.2 TPM in disease organ vs 11.8 TPM in Heart/Liver/Brain (2nd: VHL +1.63) | Niche/Context (3株, -1.21) | 6 (1) |

## 神经退行性 (CNS & Neurodegeneration)

| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体 (log2FC) | 共表达依据 | DepMap 选择性 | 抑制剂临床(终止) |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- | :---: |
| #1 | **APP** | 0.850 | UPS (PROTAC / Molecular Glue) [species uncurated] | **CRBN** (+1.09) | min(target,CRBN) capacity 21.5 TPM in disease organ vs 9.6 TPM in Blood/Liver/Heart (2nd: DCAF16 +1.01) | Niche/Context (1株, -0.89) | 53 (6) |
| #2 | **MAPT** | 0.774 | UPS (PROTAC / Molecular Glue) | **DCAF11** (+3.86) | min(target,DCAF11) capacity 38.5 TPM in disease organ vs 1.7 TPM in Blood/Liver/Heart (2nd: RNF114 +3.65) | Niche/Context (5株, -0.61) | 0 (0) |
| #3 | **CSF1R** | 0.773 | eTPD (LYTAC / AbTAC) | **TREM2** (+2.84) | min(target,TREM2) capacity 8.5 TPM in disease organ vs 0.3 TPM in Blood/Liver/Heart (2nd: SORT1 +0.33) | needs a separate blood-brain-barrier module (TfR1/CD98hc shuttle or Angiopep-2/LRP1 vehicle); this window scores the target cell, not BBB transit | Non-Essential (0株, -0.44) | 34 (8) |
| #4 | **DNMT1** | 0.771 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+0.90) | min(target,DCAF16) capacity 8.1 TPM in disease organ vs 3.9 TPM in Blood/Liver/Heart (2nd: XIAP +0.69) | Selective (893株, -1.80) | 24 (3) |
| #5 | **TUBB4A** | 0.770 | UPS (PROTAC / Molecular Glue) | **DCAF11** (+4.78) | min(target,DCAF11) capacity 38.5 TPM in disease organ vs 0.4 TPM in Blood/Liver/Heart (2nd: RNF114 +4.57) | Selective (52株, -0.82) | 0 (0) |
| #6 | **HTT** | 0.769 | UPS (PROTAC / Molecular Glue) | **DCAF11** (+1.40) | min(target,DCAF11) capacity 17.5 TPM in disease organ vs 6.0 TPM in Blood/Liver/Heart (2nd: KEAP1 +1.40) | Selective (88株, -1.09) | 9 (0) |
| #7 | **SNCA** | 0.750 | UPS (PROTAC / Molecular Glue) [species uncurated] | **CRBN** (+2.38) | min(target,CRBN) capacity 21.5 TPM in disease organ vs 3.3 TPM in Blood/Liver/Heart (2nd: KEAP1 +2.35) | Non-Essential (0株, -0.43) | 0 (0) |
| #8 | **LRRK2** | 0.732 | UPS (PROTAC / Molecular Glue) | **FBXO22** (+0.84) | min(target,FBXO22) capacity 2.9 TPM in disease organ vs 1.2 TPM in Blood/Liver/Heart (2nd: DCAF16 +0.75) | Niche/Context (5株, -0.77) | 1 (0) |

## 心血管疾病 (Cardiovascular)

| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体 (log2FC) | 共表达依据 | DepMap 选择性 | 抑制剂临床(终止) |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- | :---: |
| #1 | **SOS1** | 0.942 | UPS (PROTAC / Molecular Glue) | **CRBN** (+1.30) | min(target,CRBN) capacity 16.3 TPM in disease organ vs 6.0 TPM in Blood/Brain/Kidney/Liver (2nd: DCAF11 +1.30) | Selective (195株, -2.16) | 3 (2) |
| #2 | **PCSK9** | 0.903 | eTPD (LYTAC / MoDE-A) | **IGF2R** (+1.54) | min(target,IGF2R) capacity 2.4 TPM in disease organ vs 0.2 TPM in Blood/Brain/Kidney/Liver minus source organ(s) Liver (2nd: MRC1 +1.24) | an ASGPR plasma-clearance route is also available for this secreted target and is deliberately not ranked here: its limiting quantity is clearance kinetics, not tissue co-expression | Selective (56株, -0.97) | 149 (7) |
| #3 | **TGFBR1** | 0.887 | eTPD (LYTAC / AbTAC) | **MRC1** (+2.02) | min(target,MRC1) capacity 12.0 TPM in disease organ vs 2.2 TPM in Blood/Brain/Kidney/Liver (2nd: IGF2R +1.12) | Selective (86株, -1.50) | 5 (2) |
| #4 | **MAPK1** | 0.867 | UPS (PROTAC / Molecular Glue) | **DCAF16** (+0.99) | min(target,DCAF16) capacity 12.4 TPM in disease organ vs 5.7 TPM in Blood/Brain/Kidney/Liver (2nd: KLHDC2 +0.96) | Selective (139株, -2.22) | 4 (2) |
| #5 | **APP** | 0.852 | UPS (PROTAC / Molecular Glue) [species uncurated] | **DCAF16** (+0.99) | min(target,DCAF16) capacity 12.4 TPM in disease organ vs 5.7 TPM in Blood/Brain/Kidney/Liver (2nd: CRBN +0.67) | Niche/Context (1株, -0.89) | 53 (6) |
| #6 | **NOTCH3** | 0.845 | eTPD (LYTAC / AbTAC) | **MRC1** (+2.49) | min(target,MRC1) capacity 12.0 TPM in disease organ vs 1.3 TPM in Blood/Brain/Kidney/Liver (2nd: IGF2R +1.88) | Niche/Context (6株, -0.79) | 0 (0) |
| #7 | **EPHB4** | 0.831 | eTPD (LYTAC / AbTAC) | **MRC1** (+1.34) | min(target,MRC1) capacity 9.4 TPM in disease organ vs 3.1 TPM in Blood/Brain/Kidney/Liver (2nd: IGF2R +0.80) | Non-Essential (0株, -0.46) | 2 (1) |
| #9 | **GDF2** | 0.791 | eTPD (LYTAC / MoDE-A) | **IGF2R** (+1.41) | min(target,IGF2R) capacity 1.7 TPM in disease organ vs 0.0 TPM in Blood/Brain/Kidney/Liver minus source organ(s) Liver (2nd: MRC1 +1.41) | an ASGPR plasma-clearance route is also available for this secreted target and is deliberately not ranked here: its limiting quantity is clearance kinetics, not tissue co-expression | Non-Essential (1株, -0.56) | 0 (0) |

## 代谢与肝纤维化 (MASH / Metabolic)

| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体 (log2FC) | 共表达依据 | DepMap 选择性 | 抑制剂临床(终止) |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- | :---: |
| #1 | **TGFBR1** | 0.795 | eTPD (LYTAC / AbTAC) | **MRC1** (+1.14) | min(target,MRC1) capacity 4.9 TPM in disease organ vs 1.7 TPM in Heart/Blood/Brain (2nd: IGF2R -0.30) | Selective (86株, -1.50) | 5 (2) |
| #2 | **PCSK9** | 0.791 | eTPD (LYTAC / MoDE-A) | **IGF2R** (+3.52) | min(target,IGF2R) capacity 11.7 TPM in disease organ vs 0.1 TPM in Heart/Blood/Brain minus source organ(s) Liver (2nd: MRC1 +3.11) | an ASGPR plasma-clearance route is also available for this secreted target and is deliberately not ranked here: its limiting quantity is clearance kinetics, not tissue co-expression | Selective (56株, -0.97) | 149 (7) |
| #3 | **LOXL2** | 0.782 | eTPD (LYTAC / MoDE-A) | **IGF2R** (+3.56) | min(target,IGF2R) capacity 35.6 TPM in disease organ vs 2.1 TPM in Heart/Blood/Brain minus source organ(s) Cells_Cultured_fibroblasts | an ASGPR plasma-clearance route is also available for this secreted target and is deliberately not ranked here: its limiting quantity is clearance kinetics, not tissue co-expression | Non-Essential (0株, -0.47) | 2 (1) |
| #6 | **LGALS3** | 0.739 | eTPD (LYTAC / MoDE-A) | **MRC1** (+1.30) | min(target,MRC1) capacity 5.6 TPM in disease organ vs 1.7 TPM in Heart/Blood/Brain (2nd: IGF2R -1.33) | an ASGPR plasma-clearance route is also available for this secreted target and is deliberately not ranked here: its limiting quantity is clearance kinetics, not tissue co-expression | Non-Essential (0株, -0.41) | 10 (3) |
| #7 | **PDCD1** | 0.707 | eTPD (LYTAC / AbTAC) | **No viable pairing (target/E3 co-expression below floor)** (+0.00) | Target itself is 0.27 TPM in Liver (GTEx bulk normal tissue): no window is computable, which is not the same as not degradable -- haematological, retinal and tumour-restricted targets are invisible to this matrix | Non-Essential (0株, -0.49) | 128 (25) |
| #9 | **NFE2L2** | 0.663 | UPS (PROTAC / Molecular Glue) | **MDM2** (+0.74) | min(target,MDM2) capacity 8.7 TPM in disease organ vs 4.8 TPM in Heart/Blood/Brain (2nd: BIRC2 +0.61) | Selective (154株, -1.97) | 4 (3) |
| #10 | **PDE6D** | 0.648 | UPS (PROTAC / Molecular Glue) | **FBXO22** (+0.53) | min(target,FBXO22) capacity 3.8 TPM in disease organ vs 2.3 TPM in Heart/Blood/Brain (2nd: MDM2 -0.08) | Non-Essential (1株, -0.57) | 0 (0) |
| #11 | **FASN** | 0.647 | UPS (PROTAC / Molecular Glue) | **DCAF11** (+1.93) | min(target,DCAF11) capacity 71.7 TPM in disease organ vs 18.0 TPM in Heart/Blood/Brain (2nd: RNF114 +1.16) | Selective (264株, -2.31) | 6 (1) |