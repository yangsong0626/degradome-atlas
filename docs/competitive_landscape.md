# 在研降解靶点盘点：重叠在哪，空白在哪

> 2026-12-31。临床阶段清单见 [`data/clinical_degraders.csv`](../data/clinical_degraders.csv)，
> 每行带一个 NCT 号；交叉计算用 `python3 compare_landscape.py` 复现。
> 数据源 ClinicalTrials.gov，检索当天状态。

## 一句话结论

**图谱 124 个靶点与临床阶段降解剂的 23 个靶点，只重叠 7 个。** 这个数字两头都有信息：
一头说明图谱没在挤已有赛道，另一头说明**图谱漏掉了这个领域一半以上的实际战场**。

> **2026-12-31 更新：下面这个缺陷已修复并重跑评分。** 竞争分层改为按
> `data/clinical_degraders.csv` 查表，whitespace 改为按最高临床阶段分级；
> 26 行排名变动，详见文末「修复后的变动」。本节保留原始诊断过程。

## 先说一个必须先修的问题：仓库自己的竞争分层不能用

流水线用 `competitive_tier` 标注「已有临床降解剂」，判据是 CT.gov 全文检索
`<symbol> AND (PROTAC OR degrader OR "molecular glue" OR LYTAC)` 命中数 > 0。
这是文本命中，不是靶点命中。逐个核对 13 个被标为 Benchmark 的靶点：

| 核实结果 | 靶点 |
| :--- | :--- |
| ✅ 确有临床降解剂 | ALK, AR, BRAF, EGFR, ESR1, KRAS, STAT3 |
| ❌ **查无此程序** | AKT1, ERBB2, MET, NRAS, PIK3CA, **TYR** |

**6/13 是假阳性。** `TYR` 命中 13 项「降解剂试验」，因为 "TYR" 匹配到了 tyrosine /
tyrosine kinase；对 `"AKT degrader" OR "PIK3CA degrader" OR "NRAS degrader" OR
"MET degrader" OR "HER2 degrader" OR "tyrosinase degrader"` 直接检索，CT.gov 返回 **0**。

这不只是标签错。`competitive_tier` 背后的 `ct_degrader_total` 喂进 `S_Clin` 的
whitespace 项（0 命中给 1.0，≤2 给 0.55，否则 0.20），所以这 6 个靶点的 DPS 被
无端压低了。`python3 compare_landscape.py --audit-tier` 复现这张表。

## 重叠的 7 个：图谱和临床战场的交集

| 靶点 | 最高阶段 | 代表资产 | 备注 |
| :--- | :---: | :--- | :--- |
| **AR** | Ph3 | BMS-986365、ARV-766、AZD9750、ONCT-534、AC176、TQB3201、QLH12016 | ≥6 家在抢，最拥挤 |
| **ESR1** | Ph3 | vepdegestrant (ARV-471) | 首个读出随机 Ph3 的 PROTAC |
| **KRAS** | Ph3 | setidegrasib (ASP3082) | G12D 选择性，NSCLC + 胰腺癌双 Ph3 |
| **ALK** | Ph2 | TRI-611 | 分子胶降解剂 |
| **BRAF** | Ph1 | CFT1946、HSK42360 | V600 |
| **EGFR** | Ph1 | CFT8919、HSK40118 | L858R 变构降解 |
| **STAT3** | Ph1 | KT-333、MDSY-1240 | |

注：ESR1 一行里 camizestrant / giredestrant / elacestrant / palazestrant / imlunestrant
是**单价 SERD**，降解 ER 但不是双功能 TPD，在 CSV 里单独标了 `monovalent SERD`，
不要和 PROTAC 混在一起数。

## 图谱漏掉的 16 个：这才是真正该补的

临床上有降解剂、而图谱根本没收录的靶点：

| 阶段 | 靶点 | 资产 |
| :---: | :--- | :--- |
| Ph3 | **BTK** | tacabrutideg (BGB-16673)、bexobrutideg (NX-5948)、NX-2127、ABBV-101、AC676 |
| Ph3 | **IKZF1/3** | mezigdomide、golcadomide、iberdomide（CELMoD） |
| Ph2 | **SMARCA2** | PRT3789、PRT7732、PLX-61639 |
| Ph2 | **STAT6** | KT-621 |
| Ph2 | **IRAK4** | KT-474 (SAR444656)、BGB-45035|
| Ph2 | **BCL2L1** (BCL-XL) | DT2216 |
| Ph2 | **GSPT1** | MRT-2359 |
| Ph2 | **BRD4** | RNK05047 |
| Ph2 | MYB | REM-422（mRNA 降解，邻近模态） |
| Ph1 | BCL6 / CDK2 / CDK4 / KAT6A / RBM39 / IRF5 / KIF18A | ARV-393、NKT3964、NKT5097、PRT13722、ST-01156、KT-579、BBI-940 |

**BTK 有三个 Ph3 在跑，图谱连这个基因都没有**（只收了同家族的 `BLK`）。
这说明问题出在**种子集的构建**，不是评分：这些靶点不是被评低了，是从来没进入候选池。
两条值得注意的线索：

- **非肿瘤降解剂的领头羊是 STAT6（KT-621，特应性皮炎 + 哮喘 Ph2b）和 IRAK4**，
  都是免疫炎症。图谱的自身免疫领域收了 IRAK1 却没收 IRAK4——而 IRAK4 的两个 Ph2
  都已终止，这件事本身对立项判断有用，却在图谱里看不到。
- **合成致死型降解靶点（SMARCA2、WRN、KAT6A、RBM39）是当前最活跃的一类**，
  图谱只收了 WRN 一个。

## 剩下 117 个：数字别当真，要按家族拆开看

117 不是 117 个独立机会：

| 家族 | 个数 | 说明 |
| :--- | ---: | :--- |
| PDE 家族 | 18 | PDE1A/1B/3A/3B/4A-D/5A/6A-H/7A/7B/8A/9A——整族被种子集一次性拉进来 |
| RAS/RAF/MAPK | 6 | HRAS、RAF1、MAP2K1、MAPK1、SOS1、PTPN11 |
| 肌小节蛋白 | 6 | MYH6/7、MYL2、TNNC1/I3/T2——这些是降解剂的可疑适应对象 |
| 离子通道 | 4 | 且本仓库的护栏已经把 LOF 通道病排除在外 |
| 其余 | 83 | |

整族被拉进来（18 个 PDE）本身是种子集的信号：候选池是按家族扩展的，
不是按「值得降解」筛的。真正的空白要在"其余 83"里面找。

## 按 DPS_v3 排，没有降解剂程序的前列靶点

（已剔除上面 7 个被占据的；只列有可行配对的）

| 靶点 | DPS_v3 | 领域 | 配对 | 窗口 |
| :--- | ---: | :--- | :--- | ---: |
| SOS1 | 0.954 | 肿瘤 | DCAF16 | +1.99 |
| TGFBR1 | 0.949 | 心血管 | MRC1 | +2.02 |
| MAPK1 | 0.946 | 肿瘤 | DCAF16 | +1.97 |
| ERBB3 | 0.906 | 肿瘤 | IGF2R | +1.64 |
| IL6R | 0.900 | 自免 | IGF2R | +1.63 |
| EPHB4 | 0.893 | 心血管 | MRC1 | +1.34 |
| TYK2 | 0.875 | 自免 | DCAF15 | +1.69 |
| CSF1R | 0.860 | CNS | TREM2 | +2.84 |
| PCSK9 | 0.858 | 心血管 | DCAF11 | +2.40 |
| WRN | 0.857 | 肿瘤 | BIRC2 | +1.79 |

**注意 TGFBR1 排第二，但[它的拦路石是递送不是选择性](target_dossiers_top5.md)**——
「没有人立项」和「值得立项」是两件事，这张表只回答前者。

## 修复后的变动（2026-12-31）

**改法**：新增 `degradome_atlas/landscape.py`，`competitive_tier` 与 `S_Clin` 的
whitespace 项都改为读 `data/clinical_degraders.csv`，CT.gov 文本计数
`ct_degrader_total` 保留为诊断字段但**不再参与评分**。

**顺带改掉了拥挤度的计量方式**：原来按试验条数（0 给 1.0，≤2 给 0.55，否则 0.20），
现在按**最高临床阶段**分级——两个 Ph1 资产不会关上一个领域，一个 Ph3 基本会。

| 最高阶段 | whitespace |
| :--- | ---: |
| 无临床降解剂 | 1.00 |
| Ph1 | 0.55 |
| Ph2 | 0.35 |
| Ph3 | 0.20 |

**26 行排名变动。** 六个假阳性全部上升，而真实的拥挤靶点因为改按阶段计量而下降：

| 靶点 | 领域 | 排名 | ΔDPS | 分层变化 |
| :--- | :--- | :--- | ---: | :--- |
| PIK3CA | 肿瘤 | #17 → **#11** | +0.050 | Benchmark → Emerging |
| NRAS | 心血管 | #17 → **#13** | +0.034 | Benchmark → Blue-Ocean |
| ERBB2 | 肿瘤 | #10 → **#8** | +0.050 | Benchmark → Emerging |
| AKT1 | 肿瘤 | #6 → **#5** | +0.028 | Benchmark → Emerging |
| MET | 肿瘤 | #9 → #9 | +0.028 | Benchmark → Emerging |
| TYR | 自免 | #29 → #29 | +0.050 | Benchmark → Blue-Ocean |
| KRAS | 肿瘤 | #26 → #28 | −0.022 | Benchmark（Ph3，更拥挤） |
| ALK | 肿瘤 | #15 → #17 | −0.012 | Benchmark（Ph2） |
| EGFR | 肿瘤 | #13 → **#12** | +0.022 | Benchmark（仅 Ph1，不算拥挤） |

各领域 Top5 本身没有换人（TGFBR1、SOS1、CSF1R、STAT3 等仍在原位），
变动集中在中段——这是合理的：被错标的六个都不是头部靶点。

**现在由 CI 守住**：`audit_outputs.py` 逐行核对 `competitive_tier`、
`clinical_degrader_phase` 与 `S_Clin` 是否与查表一致，对不上就失败。
`tests/test_landscape.py` 把这六个假阳性钉成回归测试。

## 这次盘点暴露的两件事

1. **竞争分层是靠文本匹配做的，6/13 是假的，而它喂进 DPS。** 这是继
   [治疗窗项不含靶点信息](audit_v3_to_v4.md)之后，同一类缺陷的第二次出现：
   **一个评分维度看起来在工作，是因为它总能返回一个数，而不是因为它测对了东西。**
   已修（见上），并补了 CI 不变量。
2. **种子集漏掉了领域内半数以上的实际战场。** 评分做得再细，也修不了没进候选池的靶点。
   BTK 三个 Ph3 完全不在图谱里，这是候选池的问题，不是排序的问题。

---

## 第五轮：重建候选池（2026-12-31）

上一轮的结论是「种子集漏掉 16 个有临床降解剂的靶点」。查下去发现漏得更早：
**种子集里本来就写着 BTK、SMARCA2、IRAK4、STAT6、CDK2、KAT6A、BCL2L1，它们是在流水线里被丢掉的。**

### 根因：三个缺陷挤在同十五行里

**1. 人工策展的种子被静默截断。** `prefilter_and_prepare` 以 `return res[:30]` 结尾——按初筛分排序后每个领域硬切前 30，**没有给种子任何豁免**。63 个种子符号里 26 个从未进入产出。每一个都是专门写进配置、专门发了一次网络请求取回来的，然后被一个切片丢掉，不计数、不告警。BTK 有三个 Ph3 降解剂在跑，却不在一个靶向降解图谱里。

**2. 那一刀切的是疾病关联度，不是可降解性。** 旧初筛分是：

```
0.35 × 疾病关联 + 0.25 × 遗传学 + 0.20 × (种子或作用方向) + 0.20 × (有任一降解抓手)
```

**六成权重在「这个基因和疾病的关联有多强」**，而可降解性那一项是二元的。按这个分数切前 30，选出来的就是疾病注释最强的基因——这正是 18 个 PDE 家族成员和 6 个肌小节蛋白进入降解图谱的原因：每个 PDE 都被注释到心血管疾病。现在疾病关联只做**准入闸门**，排序交给可降解性。

**3. 一个家族能吃掉整个配额。** 家族上限只作用于发现来的候选，从不作用于种子；家族成员显式列出而非按名字前缀推断，所以不相关的基因不会被静默合并。

### 修复过程中我自己引入的三个缺陷

**(a) ERBB3 的支架属性靠匹配基因名字符串判断。** scaffold 加分项检查 Open Targets 的 `approvedName` 里有没有 "pseudokinase"——而 ERBB3 的名字是 "erb-b2 receptor tyrosine kinase 3"。它拿了 0 分，掉出候选池。ERBB3 是经典假激酶支架，也是本仓库自己的档案 2。**名字字符串不是生物学事实**，现已改为显式列表 `PSEUDOKINASES_AND_SCAFFOLDS`。

**(b) 可降解性打分系统性压低了 eTPD 靶点。** Open Targets 的 PROTAC 证据——泛素化位点、实测半衰期——来自可溶胞内蛋白的蛋白质组学，膜蛋白和分泌蛋白**无论多适合降解都永远拿不到这些分**。把两类放在同一把尺子上打分，等于把每个胞外靶点排在每个激酶后面，而这与「另一半论点是溶酶体路由降解」的图谱正好相反：自免 #1 的 IL6R 就是这样整个掉出候选池的。现在按路由类别各自的上限归一化，**类内比较**。

**(c) 已发布的承诺被静默撤回。** 按可降解性重建候选池后，ERBB3（档案 2）、IL6R（自免 #1）、CD80（自免 #5）一声不响地消失了——**正是这个模块本来要修的缺陷，在上一层重新出现**。已发布档案或已交付 Top5 的靶点是已经做出并公开的决定，现按领域加入种子集。按领域而非全局：第一版用一张平表种进每个领域，把 MASH 的 CCR2、GCGR 推进了肿瘤学，候选池凭空涨了三分之一。

### 结果

| | 修复前 | 修复后 |
|---|---|---|
| 图谱靶点数 | 124 | 170 |
| 有临床降解剂且在图谱内 | 7 | **23** |
| 有临床降解剂但不在图谱（盲区） | **16** | **0** |
| PDE 家族成员 | 18 | 5 |
| 肌小节蛋白 | 6 | 3 |
| 未被立项的空白 | 117 | 147 |

各领域 Top5 与已发布版本一致（MASH 除外：IRAK4 Ph2、BRD4 Ph2、STAT3 Ph1 作为新增的临床降解种子进入前五，这是补齐盲区的直接结果，不是打分漂移）。

一个仍然打印出来的告警：`WARNING: 1 curated seed(s) not resolved: FXI`。FXI 是 F11（凝血因子 XI）的别名，不是 HGNC 符号，而 F11 本身也在种子里。**这正是过去被 `if extra:` 静默吞掉的那类情况**——现在它会说出来。
