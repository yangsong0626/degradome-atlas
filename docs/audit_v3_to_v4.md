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

## 现在由 CI 守住的不变量

`pytest`（97 项，全程离线）+ `audit_outputs.py`（对已发布的 CSV 本身）：

- 每个基因的表达谱必须覆盖 54 个组织，且不能"只在一个组织里有值"
- 每个领域的窗口取值数 ≥ 3（v3 是 2）
- 肝细胞受体不得配给非肝适应症且非肝脏合成的靶点
- 榜单里不得出现 `HARD_EXCLUDE` 名单上的基因
- `S_TW_v3` 和 `DPS_v3` 必须能从自身分量精确重算（漂移 < 1e-4）
- 领域内排名必须是 1..n 的稠密序，且与 DPS_v3 同序
- `DEGRADOME_OFFLINE=1` 时缓存未命中直接报错，CI 不会偷偷依赖网络
