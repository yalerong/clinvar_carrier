# 消费级基因数据手搓筛查(隐性/致病变异 + 遗传模式)

拿微基因 / 23魔方 / 23andMe 的 **raw genotype 文件**,比对 ClinVar 的致病变异,
再叠加 **遗传模式(AR/AD/XL)** 注释,筛出携带的风险位点并区分
"携带者本人不发病" vs "可能发病"。全程在自己电脑上跑,几秒完成,不需要云/GPU。

> ⚠️ 这是**候选筛查,不是诊断**。任何吓人的命中都要拿去正规实验室 / 遗传咨询复核。
> 消费级单点有 1~2% 判错率;A/T、C/G 位点有链方向歧义;杂合=携带者本人一般不发病。

## 三步跑起来

### 1. 装依赖
```
pip install pandas
```

### 2. 下载数据库(一次即可)
**ClinVar**(致病变异,约 100MB+),GRCh37 = 微基因/23魔方用的 hg19:
```
https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz
```
**CGD**(遗传模式 + 年龄组 + 干预,NHGRI 官方,免费,几 MB):
```
https://research.nhgri.nih.gov/CGD/download/txt/CGD.txt.gz
```
下载后放到本目录,都不用解压。

> 遗传模式源说明:默认用 **CGD**(免费可下,含遗传模式/是否儿童期起病/能否干预)。
> **OMIM** 的 `genemap2.txt` 需注册授权才能下,MedGen 无干净的单文件遗传模式表——
> 所以用 CGD 打底,若你有 OMIM 授权文件,可加 `--omim genemap2.txt` 补充空缺基因。

### 3. 运行
Windows 建议先设 UTF-8 避免控制台中文乱码:
```
set PYTHONUTF8=1
python clinvar_carrier_scan.py --raw 你的rawdata.txt --clinvar variant_summary.txt.gz --cgd CGD.txt.gz --out carrier_report.tsv
```
(可选加 `--omim genemap2.txt` 补充 CGD 未覆盖的基因)

## 输出怎么看

`carrier_report.tsv` 每行是一个"你带了风险等位基因"的位点:

| 列 | 含义 |
|---|---|
| gene | 基因名 |
| genotype | 你在该位点的两个碱基 |
| ref/alt | 正常等位 / 风险等位 |
| **status** | `HOM_ALT`=纯合;`HET`=杂合 |
| **inheritance** | 遗传模式:`AR`隐性 / `AD`显性 / `XL`X连锁 / `AD/AR`两者皆有报道 |
| **interpretation** | 结合合子+遗传模式的一句人话解读(是否本人可能发病) |
| age_group | CGD 年龄组(如 `Pediatric` = 儿童期起病,给宝宝最该关注的) |
| intervention | CGD 干预类别(是否可医疗/监测干预) |
| significance | ClinVar 致病性(Pathogenic / Likely pathogenic) |
| phenotype | 关联表型/疾病 |
| note | `STRAND_AMBIGUOUS` = 链方向存疑,**别轻信**,需人工/临床复核 |

**看报告的顺序**:报告已按风险排序——`HOM_ALT`(纯合)和 `AD+HET`(显性杂合)
是真正"本人可能发病"的,排最前;`AR+HET`(隐性携带者,本人一般不发病)其次;
链方向歧义的沉底。给宝宝,优先看 **status 靠前 + age_group=Pediatric + intervention 非空**
的行——那是"儿童期起病、且有办法干预"的,最该拿去临床复核。

## 已知边界

- **只覆盖芯片测到的固定位点**,罕见变异测不到(漏检)。
- 只处理单碱基替换(SNV),indel 不在芯片 raw data 里,已主动放掉避免误判。
- **隐性 vs 显性**:variant_summary 不带遗传模式,需要时再交叉 ClinVar 的
  `gene_condition_source_id` 或 OMIM/MedGen 补;当前版本按"你携带的致病变异 + 合子状态"输出。
- 不做诊断,只做候选。
