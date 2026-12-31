# v3 → v4 审计：承重数字复核与七处缺陷

2026-12-31。本文件记录对 v3 发布版（`56b0c2f`）的逐条复核。每条都给出复现命令和实测值；
修复后的不变量写进了 `tests/` 和 `audit_outputs.py`，由 CI 执行。

结论先行：**v3 的靶点级 GTEx 层整体无效，治疗窗项不含任何靶点信息，排名因此被三类伪影污染。**
分子层（Open Targets 关联分、DepMap CRISPR、ClinicalTrials.gov 计数、gnomAD 约束）复核无误。

---

## 1. 靶点级 GTEx 层是空的（致命）

v3 的 148 个靶点里，`gtex_top3_tissues` 全部等于单一组织 `Pituitary`，
`gtex_liver_tpm` / `gtex_brain_tpm` / `gtex_heart_tpm` / `gtex_blood_tpm` **全部为 0.0**。

```bash
git show 56b0c2f:output/tpd_targets_v3_all.csv > /tmp/v3.csv
python3 -c "
import pandas as pd; d=pd.read_csv('/tmp/v3.csv')
print(d.gtex_top3_tissues.str.split(' ').str[0].value_counts())
print((d.filter(like='gtex_').select_dtypes('number')!=0).sum())"
```

根因不是网络抖动，是数据源选错了。`enrich_v3_depmap_e3.py` 用 Open Targets v4 的
`baselineExpression` 取 GTEx，而该字段每个基因只返回 **一行** GTEx 记录：

```bash
curl -s https://api.platform.opentargets.org/api/v4/graphql \
  -H 'content-type: application/json' \
  -d '{"query":"{target(ensemblId:\"ENSG00000115904\"){baselineExpression{rows{datasourceId tissueBiosampleFromSource}}}}"}' \
  | python3 -c "import json,sys,collections; r=json.load(sys.stdin)['data']['target']['baselineExpression']['rows']; print(collections.Counter(x['datasourceId'] for x in r))"
# Counter({'tabula_sapiens': 23, 'gtex': 1, 'PRIDE': 1})
```

SOS1 的唯一 GTEx 行就是 `Pituitary`。关键词匹配 `"liver" in k.lower()` 于是永远匹配不到，
而 `or [0.0]` 兜底把"没取到"写成了"不表达"。

README 宣称的"GTEx Portal API v2（54 个人体组织）"在 v3 里只对 13 个 E3 基因成立
（那部分走的是 `patch_gtex_e3_v3.py` 里真正的 GTEx API）。

**修复**：`degradome_atlas/gtex.py` 统一走 GTEx Portal API v2，返回不足 40 个组织就报错，
出现 v8 词表之外的组织名也报错。靶点矩阵落盘到 `output/target_gtex_matrix.csv`（124 × 54），
可独立核对。

---

## 2. 治疗窗项不含靶点信息

v3 的 `e3_window_log2fc` 在每个治疗领域里**只有 2 个取值**（UPS 一个常数、eTPD 一个常数）：

| 治疗领域 | v3 取值 | v4 不同取值数 |
| :--- | :--- | ---: |
| Oncology | `{+1.50, +1.96}` | 22 |
| Autoimmune_Inflammation | `{+1.50, +1.59}` | 25 |
| CNS_Neurodegeneration | `{+1.10, +1.50}` | 16 |
| Cardiovascular | `{+0.80, +8.31}` | 20 |
| MASH_Metabolic | `{+1.30, +8.31}` | 13 |

原因：`recommend_best_e3()` 只算 E3 自身的疾病/毒性组织 TPM 比值，根本没读靶点表达。
`S_TW_v3 = 0.55·S_TW + 0.45·sigmoid(window) − penalty` 里，那 0.45 的权重对领域内排序
几乎不产生区分度。

**修复**：窗口改为按组织计算**限量试剂容量** `min(靶点 TPM, E3 TPM)`，
再取疾病器官均值 / 毒性器官均值的 log2 比值。降解剂只在靶点和 E3 同处一个细胞时成立，
这是该定义的物理依据。

---

## 3. eTPD 把降解剂送到了错误的器官

v3 对任何 eTPD 靶点，只要治疗领域是 MASH 或心血管，就返回 ASGR1 的肝/心比值 `+8.31`
——这是**当时数据集中最大的窗口值**，于是 `S_TW_v3` 顶到 0.998。心血管领域 7/29 个靶点
拿到这个值，其中包括 KCNH2（hERG）、KCNJ2（Kir2.1）、ATP1A2、SCN9A。

把肝靶向 LYTAC 配给心肌离子通道，降解剂会富集在靶点不在的器官。

**修复**：肝细胞受体（ASGR1/ASGR2）的准入条件改为"**降解位点是肝细胞**"，
即疾病器官是肝，**或**靶点是肝脏合成的分泌蛋白（见第 7 条）。
心肌通道两条都不满足，`min(KCNJ2, ASGR1)` 在肝里本来也接近 0。

---

## 4. LOF 护栏漏掉了通道病

以下基因的人类**功能缺失等位基因就是疾病本身**，降解它们等于复制致病突变，
但它们都出现在 v3 榜单里，其中 3 个进了所在领域前 15：

| 基因 | v3 排名 | LOF 表型 |
| :--- | :--- | :--- |
| KCNH2 (hERG) | 心血管 #13 | 长 QT 综合征 2 型 / 药物性尖端扭转 |
| KCNJ2 | 心血管 #14 | Andersen-Tawil 综合征 |
| ATP1A2 | 心血管 #15 | 家族性偏瘫型偏头痛 2 型 |
| ATP1A3 | CNS #19 | 儿童交替性偏瘫、快速起病肌张力障碍帕金森综合征 |
| KCND3 | CNS #8 | 脊髓小脑共济失调 19/22 型 |
| SLC6A3 | CNS #27 | 多巴胺转运体缺乏症 |

**修复**：`degradome_atlas/guardrails.py` 的 `CHANNELOPATHY_LOF` 收录 11 个，
每条都写明"降解它会造成什么表型"，便于逐条反驳而不是面对一个黑箱名单。
本轮共剔除 10 个基因（含 GAA）。

注意 **SCN9A 没有被剔除**：SCN9A 的 LOF 人群是无痛但健康的，SCN9A 抑制本身就是
已验证的镇痛策略，所以它不属于这一类。它出现在心血管领域是治疗领域归属问题，不是护栏问题。

---

## 5. 基因家族前缀护栏误杀真靶点

`EXCLUDE_PREFIXES = ("HLA-", "IGH", ..., "TRA", "TRB", "OR", "KRT", "RPL", "RPS")`
用的是裸前缀匹配，因此在打分之前就删掉了：

- `OR` → **ORAI1**（CRAC 通道）、**ORMDL3**（哮喘 GWAS 位点）、ORC1、ORM1
- `TRA` → **TRAF6**、**TRAP1**、TRAK1
- `RPS` → **RPS6KB1**、**RPS6KA3**

**修复**：改为锚定正则（`^OR\d+[A-Z]\d*$` 等），并用两组参数化测试把"必须保留"和
"必须剔除"的名单都钉死。

---

## 6. GTEx 基因解析会静默张冠李戴

`fetch_gtex_v8_54tissues()` 在找不到精确符号匹配时回退到 `hits = r.get("data", [])`
再取 `hits[0]`——一个拼写错误或已停用符号会把**另一个基因**的 54 组织谱挂到靶点上。

**修复**：`resolve_gencode_id()` 不做模糊回退，无精确匹配直接抛 `GeneResolutionError`。

---

## 7. 分泌型靶点的降解位点被算错

修完第 3 条后 **PCSK9 掉出了心血管榜单**，因为心血管的疾病器官表是动脉/心肌，而 PCSK9
在这些组织里不表达。这暴露了规则本身的问题：分泌蛋白在血浆中起作用，降解剂必须到达
**合成它的细胞**。PCSK9、ANGPTL3、APOC3 都是肝脏合成、血浆起效。

**修复**：`scoring_organs()` 对分泌型靶点把合成器官（占总表达 ≥25% 的组织）并入疾病器官，
并从毒性器官中移除——在肝脏降解 PCSK9 是机制，不是肝毒性。PCSK9 回到心血管榜 **#4**（DPS 0.858），配 DCAF11（+2.40），配对理由明确标注毒性器官已剔除肝脏。

---

## 排名变化（v3 → v4）

| 领域 | v3 #1 | v4 #1 | 备注 |
| :--- | :--- | :--- | :--- |
| Oncology | SOS1 0.954 (DCAF16 +1.96) | SOS1 0.954 (DCAF16 +1.99) | 稳定 |
| Autoimmune | STAT3 0.899 (DCAF15 +1.59) | IL6R 0.900 (IGF2R +1.63) | 窗口真实化后换位 |
| CNS | APP 0.851 (CRBN +1.10) | APP 0.850 (CRBN +1.09) | 稳定 |
| Cardiovascular | TGFBR1 0.972 (ASGR1 **+8.31**) | TGFBR1 0.949 (MRC1 +2.02) | 伪影窗口移除 |
| MASH | TGFBR1 0.905 (ASGR1 **+8.31**) | TGFBR1 0.870 (MRC1 +1.14) | 同上 |

靶点/领域组合从 148 降到 138（护栏剔除 10 个基因）。
**27 行标记为"无可用配对"**，这是诚实的输出而不是失败：GTEx 正常组织矩阵看不见
血液系统（FLT3/AML）、视网膜（PDE6A-H）和肿瘤特异（TERT）靶点，
配对理由字段会明确区分"靶点本身不在疾病器官"和"没有 E3 与之共表达"。

---

## 被证伪的承重论据

**TGFBR1 的 P0 立项依据不成立。** v3 dossier 写的是"利用 ASGR1 超过 2,000 倍的肝/心
表达差值，彻底绕开心脏瓣膜毒性"。ASGR1 自身的梯度是真的（肝 408.8 / 心 0.29 TPM），
但**这个梯度不会传递给靶点**：达到的降解容量被两者中较小的一方封顶。

```
TGFBR1  Liver 4.93 TPM   Heart_Left_Ventricle 3.15 TPM
min(TGFBR1, ASGR1)  Liver 4.93   Heart 0.29→3.15 受限于 ASGR1
实测窗口 = +0.74（不是 +8.31）
```

要支撑"绕开瓣膜毒性"，需要的是 TGFBR1 本身肝 ≫ 心，而 GTEx 给的是 4.93 vs 3.15
（log2FC ≈ +0.6）。立项仍可能成立，但依据必须换成肝细胞/星状细胞对瓣膜间质细胞的
**蛋白层**选择性实验，不能引用 ASGR1 的表达比值。

**CSF1R 的 CRBN 脑/肝梯度论据与流水线自己的输出矛盾。** v3 dossier 写"利用 CRBN
脑优于肝的梯度（20.3 vs 9.8 TPM）"，但 v3 流水线把 CSF1R 判为 eTPD 并配了 CI-M6PR，
从未用过 CRBN。v4 用真实表达重算后，CSF1R 的最优受体窗口是 **−1.40**：
CI-M6PR 路由对 CSF1R 而言偏向外周而非脑。这条需要重新论证或撤回。

---

## 第二轮：回原始文献核这两条（2026-12-31 下午）

第一轮只证明了「ASGR1 的梯度不传递给配对」。回文献后两条结论分叉。

### CSF1R：依据可以重建，而且比原来强

问题不是「有没有脑富集的路由」，而是 v3 把**血脑屏障穿透**和**溶酶体路由**当成了一件事。
已发表的脑内 LYTAC 把它们分成两个模块：M6P 做降解臂，Angiopep-2/LRP1 纳米载体做递送臂
（[doi:10.1002/advs.77972](https://doi.org/10.1002/advs.77972)）；BBB 转胞吞受体是
TfR1/LRP1/CD98hc（[doi:10.1186/s12987-026-00812-7](https://doi.org/10.1186/s12987-026-00812-7)）。

换成**靶细胞自己的**内吞受体后，依据成立。GTEx 实测脑/（血·肝·心）log2FC：

| 受体 | 脑/毒性 log2FC | 性质 |
| :--- | ---: | :--- |
| **TREM2** | **+2.84** | 小胶质细胞限定内吞受体 |
| **P2RY12** | +2.65 | 小胶质细胞限定，但是 GPCR，无货物溶酶体路由证据 → 不纳入 |
| **SORT1** | +1.99 | 脑富集溶酶体分选受体（progranulin 路线） |
| SLC3A2 (CD98hc) | +1.05 | BBB 转胞吞，内皮侧 → 不纳入 |
| TFRC | +0.45 | 同上 |
| LRP1 | +0.24 | 同上 |
| IGF2R (CI-M6PR) | **−2.07** | v3 给每个 CNS 胞外靶点配的就是它 |

流水线因此新增 `CNS_UPTAKE_RECEPTORS = ("SORT1", "TREM2")`，仅在 CNS 领域开放。
**CSF1R 从 CNS #3（窗口 −1.40）变成 #1（TREM2，+2.84）**：`min(CSF1R, TREM2)` 脑区 8.5 TPM
vs 血/肝/心 0.3 TPM，而 TREM2 肝脏只有 0.22 TPM——从分子构造上避开 pexidartinib 的肝毒性，
比 v3 的 CRBN 梯度论据更强。配对理由里会明确写出「需要独立的 BBB 模块，本窗口不评转胞吞」。

### TGFBR1：问题比表达比值更深，换个数字修不了

三层，每层都足以单独卡住：

1. **数值层**（第一轮已证）：ASGR1 的 2,000 倍梯度属于受体，实测配对窗口 +0.74。
2. **细胞类型层**：ALK5 抑制剂的抗纤维化药效细胞是**肝星状细胞/肌成纤维细胞**——EW-7197
   的机制研究就做在 LX-2 和原代 HSC 上（[doi:10.1007/s00018-014-1798-6](https://doi.org/10.1007/s00018-014-1798-6)）。
   而瓣膜毒性的载体是**瓣膜间质细胞（VIC）**，其在 TGF-β 下向肌成纤维细胞转分化，正是瓣膜病
   的核心病理（[doi:10.1111/cpr.13435](https://doi.org/10.1111/cpr.13435)、
   [doi:10.1371/journal.pone.0270227](https://doi.org/10.1371/journal.pone.0270227)、
   [doi:10.1152/ajpcell.00977.2024](https://doi.org/10.1152/ajpcell.00977.2024)）。
   **药效细胞和毒性细胞是同一类肌成纤维细胞，器官选择性解决不了细胞层面的同构性。**
3. **递送层**：GalNAc/ASGPR 降解剂只在 ASGPR 阳性**肝细胞**内起作用
   （[doi:10.1021/acscentsci.6c01416](https://doi.org/10.1021/acscentsci.6c01416)）。
   已发表的肝纤维化 LYTAC 正好证明了这个边界：降解臂只能清肝细胞里的靶点，为了作用于 HSC
   作者不得不在同一分子上额外保留一个拮抗臂（[doi:10.1021/jacs.5c13607](https://doi.org/10.1021/jacs.5c13607)）。
   目前没有已验证的肝星状细胞定向摄取受体。

TGFBR1 在两个领域仍排 #1（靶点属性确实好），但立项文档已从「选择性论证」改为
「递送可行性论证」，杀死实验的第一道闸门变成「HSC 定向路由是否存在」。

### 顺带修正的两条规则

**肝细胞受体按细胞类型准入，不按器官标签。** `hepatic_pairing_mode()` 区分两种用法：

- `plasma-sink`——靶点是**分泌蛋白**，降解剂在循环里抓住它再拖去肝细胞，合成器官无所谓：
  硬化蛋白 LYTAC 归巢到骨、经肝细胞 ASGPR 清除（[doi:10.1021/jacsau.5c00827](https://doi.org/10.1021/jacsau.5c00827)），
  GalNAc PCSK9 LYTAC 在高脂血症小鼠体内清除循环 PCSK9（[doi:10.1021/acschembio.6c00029](https://doi.org/10.1021/acschembio.6c00029)）。
  **这条路线不进排名**：它的限速量是清除动力学，不是组织共表达，本图谱测不了，所以只在配对理由里
  标注「可用但未排名」（当前 10 行）。
- `tissue-selective`——靶点是**膜锚定/胞内**蛋白，承载它的细胞必须本身就是 ASGPR 阳性肝细胞。
  体相 GTEx 分辨不了细胞类型，退而要求肝脏是该靶点的主导表达器官。TGFBR1 不满足。

**`is_secreted` 只读 `subcellular_locations`。** 之前还匹配了 `protein_class`，而其中
"Non-enzymatic / Scaffold / Secreted" 这个桶名一次性盖了三种东西，会把 26 个支架蛋白
误标成分泌型并发给它们一条用不了的肝脏路线。

---

## 第三轮：核那条承重毒性本身的一手出处（2026-12-31 晚）

TGFBR1 整条立项架在「系统性 ALK5 抑制有瓣膜毒性」之上。第二轮把问题定位到细胞类型，
但一直没核这条毒性自己的出处。核完有一条结构性发现。

**FDA 方向：不存在可查的毒理文件，而且是结构性的不存在。** galunisertib 从未获批
（Lilly 2020 年 1 月终止开发），所以没有 Drugs@FDA 审评包——审评文件只在批准后产生；
IND 阶段毒理资料不公开。**但有一次可查的 FDA 行动**：首次人体试验被下过临床暂停令。

三份公开材料，按离一手的远近：

1. **[Anderton 等 2011, *Toxicol Pathol* 39:916-24](https://doi.org/10.1177/0192623311416259)**（AstraZeneca）——
   类效应的一手毒理数据。两种不同化学骨架，Han Wistar 大鼠口服 **3–7 天**，出血/炎症/变性/
   **瓣膜间质细胞增生**，**所有动物、所有剂量、四个瓣膜全中**。免疫组化：ALK5 **表达在瓣膜，不在心肌**。
2. **[Herbertz 等 2015, *Drug Des Devel Ther* 9:4479-99](https://doi.org/10.2147/DDDT.S86621)**
   （全部作者为申办方 Lilly）——公开材料中最接近毒理报告的一份。galunisertib 是**因为心血管毒性
   比同类更轻**才被选中的；病变只出现在极高剂量（1 个月连续）或**连续 6 个月**之后；6 个月毒理
   出新毒性 → **临床暂停令** → 补做间歇给药毒理 → 解除。
3. **[Rodón 等 2015, *Invest New Drugs* 33:357-70](https://doi.org/10.1007/s10637-014-0192-4)**——
   首次人体试验 n=79，超声心动/多普勒每两月、肌钙蛋白 I 与 BNP 每月、中心化判读。
   **全程未观察到药物相关心血管毒性**；唯一一例尸检瓣膜无组织病理学改变。

**对 dossier 的三条更正**：「被迫间歇给药」成立且比原文更硬（是 FDA 下的令，不是公司保守）；
「主动脉瘤」删除（galunisertib 资料中无此条）；**「临床中触发严重毒性」是错的**——人体从未观察到。
立项论证因此从「风险已被证实」降级为「风险未被排除」：人体从未做过连续慢性给药，而大鼠
出事的恰恰是连续 6 个月这个方案，也正是纤维化适应症必须采用的方案。

### 这一轮暴露的流水线盲区（GTEx 补不上，只能标注）

Anderton 的免疫组化显示 **ALK5 在瓣膜、不在心肌**。GTEx **没有心脏瓣膜这个组织**，
本图谱心血管领域的毒性器官用的是 `Heart_Left_Ventricle`（心肌）。对这一整类靶点，
**共表达窗口的毒性侧测的是一个毒性并不发生的腔室**。

更一般地说：GTEx 的 54 个组织是按解剖器官切的，而毒性常常发生在器官内部某个
体相取样覆盖不到的腔室或细胞群（瓣膜、血管内皮、特定免疫细胞亚群）。
窗口算得再对，也只在"毒性确实发生在被采样的那个腔室里"时才有意义。
已写入 `tissues.py` 的模块文档，改毒性器官映射时会看到。

---

## 现在由 CI 守住的不变量

`pytest`（全程离线）+ `audit_outputs.py`（对已发布的 CSV 本身）：

- 每个基因的表达谱必须覆盖 54 个组织，且不能"只在一个组织里有值"
- 每个领域的窗口取值数 ≥ 3（v3 是 2）
- 肝细胞受体不得配给非肝适应症且非肝脏合成的靶点
- 榜单里不得出现 `HARD_EXCLUDE` 名单上的基因
- `S_TW_v3` 和 `DPS_v3` 必须能从自身分量精确重算（漂移 < 1e-4）
- 领域内排名必须是 1..n 的稠密序，且与 DPS_v3 同序
- 肝细胞受体不得配给非分泌、且肝脏不是主导表达器官的靶点（TGFBR1 回归测试）
- `plasma-sink` 路线不得进入排名窗口
- CNS 受体只在 CNS 领域开放；TFRC/LRP1/SLC3A2/P2RY12 不得出现在候选受体里
- `DEGRADOME_OFFLINE=1` 时缓存未命中直接报错，CI 不会偷偷依赖网络

---

## 第五轮：候选池重建（2026-12-31）

前四轮都在修**评分**。这一轮修的是**谁有资格被评分**，因为前四轮的结论指向同一处：
评分再细也修不了没进候选池的靶点。

三个缺陷挤在 `prefilter_and_prepare` 的同十五行里，详见
[`docs/competitive_landscape.md`](competitive_landscape.md) 第五节与
[`degradome_atlas/seeds.py`](../degradome_atlas/seeds.py) 的模块文档：

1. `return res[:30]` 硬切，**种子无豁免**——63 个人工种子里 26 个被静默丢弃。
2. 初筛分六成权重在疾病关联度，所以那一刀切的是「最像疾病基因的」而非「最可降解的」。
3. 一个旁系同源家族能吃掉整个配额（18 个 PDE）。

修复过程中我自己引入并修掉的三个：scaffold 判定靠匹配基因名字符串（ERBB3 掉池）；
可降解性打分跨路由类别比较（IL6R 掉池）；已发布承诺被静默撤回，以及把承诺按全局而非
按领域播种（MASH 的 CCR2/GCGR 进了肿瘤学）。

数量：靶点 124 → 170，靶点/领域行 138 → 211，临床降解盲区 16 → 0，PDE 18 → 5。

### 新增 CI 不变量（`tests/test_seeds.py`，24 条）

- 可降解性最差的种子也必须留在池里；种子不占发现配额。
- 未解析的种子必须出现在报告里（`FXI` 现在会被点名，它是 F11 的别名）。
- 任何截断都必须被计数。
- 疾病关联只做准入闸门，不参与排序。
- 拿满本路由类别全部抓手的 eTPD 靶点，得分必须等于拿满全部抓手的 UPS 靶点（均为 1.0）。
- 泛素化证据只对 UPS 靶点加分，对 eTPD 靶点不加也不要求。
- ERBB3 必须被识别为支架，尽管它的名字里没有 "pseudokinase"。
- 一个家族最多 4 个发现成员；家族上限永不作用于种子；家族显式列出，不按前缀推断。
- 已发布承诺（档案或已交付 Top5）在本领域必须有种子；且不得泄漏到其他领域。
