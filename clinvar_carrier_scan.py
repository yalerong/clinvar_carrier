#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
clinvar_carrier_scan.py

把消费级基因检测(微基因 WeGene / 23魔方 / 23andMe 格式)的 raw genotype 文件,
逐位点比对 ClinVar 的"致病 / 可能致病"变异,筛出:
  - 你携带风险等位基因的位点
  - 是"杂合携带者(本人一般不发病)"还是"纯合(需重点关注)"

设计目标:在普通笔记本上几秒跑完,只依赖 pandas。

============================ 重要免责声明 ============================
本脚本是"候选筛查",不是临床诊断:
  1) 消费级芯片单点约 1~2% 判错率 —— 任何吓人的命中都要拿去正规实验室复核。
  2) 只覆盖芯片测到的固定位点,罕见变异测不到(漏检)。
  3) A/T、C/G 这类"模糊 SNP"存在链方向歧义,脚本会标 STRAND_AMBIGUOUS,别轻信。
  4) 杂合 = 携带者,本人通常不发病;是否"以后要注意"取决于配偶是否也携带同一个病。
======================================================================
"""

import argparse
import gzip
import sys
from pathlib import Path

import pandas as pd

# ------------------------------------------------------------------ #
# 1. 读取消费级 raw data(23andMe / WeGene / 23魔方 通用格式)
#    格式:以 # 开头是注释,数据四列 = rsid  chromosome  position  genotype
#    genotype 例:AA / AG / GG / "--"(未测出) / 单字母(线粒体/性染色体)
# ------------------------------------------------------------------ #
def load_raw_genotypes(path: str) -> pd.DataFrame:
    rows = []
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t") if "\t" in line else line.split()
            if len(parts) < 4:
                continue
            rsid, chrom, pos, geno = parts[0], parts[1], parts[2], parts[3]
            if not rsid.startswith("rs"):      # 只留有 dbSNP 编号的位点(便于和 ClinVar join)
                continue
            geno = geno.upper().replace("--", "").replace("00", "")
            if not geno:                       # 未测出的位点跳过
                continue
            rows.append((rsid, chrom, pos, geno))
    df = pd.DataFrame(rows, columns=["rsid", "chrom", "pos", "genotype"])
    df = df.drop_duplicates(subset="rsid", keep="first")
    print(f"[raw] 读到 {len(df):,} 个有 rsID 且测出的位点", file=sys.stderr)
    return df


# ------------------------------------------------------------------ #
# 2. 读取 ClinVar variant_summary.txt.gz
#    下载:https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz
#    只保留:指定 assembly(hg19=GRCh37)+ 致病/可能致病 + 有 RS# 的行
# ------------------------------------------------------------------ #
PATHOGENIC_KEYS = ("pathogenic",)          # 命中 "Pathogenic" / "Likely pathogenic"
BENIGN_ONLY_KEYS = ("benign",)             # 若显著性里只含 benign 则排除

def load_clinvar(path: str, assembly: str = "GRCh37") -> pd.DataFrame:
    usecols = [
        "#AlleleID", "Type", "Name", "GeneSymbol", "ClinicalSignificance",
        "RS# (dbSNP)", "Assembly", "Chromosome", "Start",
        "ReferenceAlleleVCF", "AlternateAlleleVCF", "PhenotypeList",
    ]
    df = pd.read_csv(
        path, sep="\t", dtype=str, usecols=lambda c: c in usecols,
        compression="gzip" if str(path).endswith(".gz") else None,
        low_memory=False,
    )
    df = df[df["Assembly"] == assembly].copy()

    sig = df["ClinicalSignificance"].str.lower().fillna("")
    is_patho = sig.str.contains("pathogenic")
    is_benign_only = sig.str.contains("benign") & ~is_patho
    df = df[is_patho & ~is_benign_only].copy()

    df["rsid"] = "rs" + df["RS# (dbSNP)"].astype(str)
    df = df[df["RS# (dbSNP)"].notna() & (df["RS# (dbSNP)"] != "-1")]
    df = df.rename(columns={
        "ReferenceAlleleVCF": "ref",
        "AlternateAlleleVCF": "alt",
        "GeneSymbol": "gene",
        "ClinicalSignificance": "significance",
        "PhenotypeList": "phenotype",
    })
    df = df[["rsid", "gene", "significance", "ref", "alt", "phenotype", "Name"]]
    # 只处理单碱基替换(SNV);indel 在芯片 raw data 里对不上,直接放掉避免误判
    df = df[(df["ref"].str.len() == 1) & (df["alt"].str.len() == 1)]
    df = df.drop_duplicates(subset=["rsid", "ref", "alt"])
    print(f"[clinvar] {assembly} 致病/可能致病 SNV:{len(df):,} 条", file=sys.stderr)
    return df


# ------------------------------------------------------------------ #
# 3. 核心比对:你的 genotype 是否带 ClinVar 的 alt(风险)等位基因
# ------------------------------------------------------------------ #
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
AMBIGUOUS = {frozenset({"A", "T"}), frozenset({"C", "G"})}  # 链方向歧义对

def comp(base: str) -> str:
    return COMPLEMENT.get(base, base)

def assess(genotype: str, ref: str, alt: str):
    """
    返回 (状态, 备注)。状态取值:
      HOM_ALT   两个都是风险等位  -> 隐性病需重点关注
      HET       一个风险等位      -> 携带者(本人一般不发病)
      HOM_REF   都是正常等位      -> 不携带
      NO_MATCH  genotype 和 ref/alt 对不上(可能链问题/多态)
    """
    alleles = list(genotype)
    note = ""

    # A/T、C/G:正负链无法区分,直接标歧义,交人工/临床判断
    if frozenset({ref, alt}) in AMBIGUOUS:
        note = "STRAND_AMBIGUOUS(A/T或C/G,链方向存疑,需人工复核)"

    def count_alt(r, a):
        if not set(alleles) <= {r, a}:
            return None
        return sum(1 for x in alleles if x == a)

    n = count_alt(ref, alt)
    if n is None:                      # 试互补链
        n = count_alt(comp(ref), comp(alt))
        if n is not None and not note:
            note = "matched_on_complement_strand"

    if n is None:
        return "NO_MATCH", note
    if n == 2:
        return "HOM_ALT", note
    if n == 1:
        return "HET", note
    return "HOM_REF", note


# ------------------------------------------------------------------ #
# 4. 主流程
# ------------------------------------------------------------------ #
def main():
    ap = argparse.ArgumentParser(description="消费级 raw data × ClinVar 致病变异手搓筛查")
    ap.add_argument("--raw", required=True, help="微基因/23魔方/23andMe raw data 文件")
    ap.add_argument("--clinvar", required=True, help="ClinVar variant_summary.txt.gz 路径")
    ap.add_argument("--assembly", default="GRCh37", choices=["GRCh37", "GRCh38"],
                    help="微基因/23魔方 = GRCh37(hg19),默认即可")
    ap.add_argument("--out", default="carrier_report.tsv", help="输出报告 TSV")
    args = ap.parse_args()

    raw = load_raw_genotypes(args.raw)
    clin = load_clinvar(args.clinvar, args.assembly)

    merged = raw.merge(clin, on="rsid", how="inner")
    print(f"[merge] raw 与 ClinVar 交集位点:{len(merged):,}", file=sys.stderr)

    records = []
    for _, r in merged.iterrows():
        status, note = assess(r["genotype"], r["ref"], r["alt"])
        if status in ("HOM_ALT", "HET"):        # 只留"你带了风险等位"的
            records.append({
                "rsid": r["rsid"],
                "gene": r["gene"],
                "genotype": r["genotype"],
                "ref/alt": f'{r["ref"]}/{r["alt"]}',
                "status": status,
                "significance": r["significance"],
                "phenotype": r["phenotype"],
                "note": note,
            })

    out = pd.DataFrame(records)
    if len(out):
        # 纯合排前面(更需关注),其次杂合;歧义的沉底
        order = {"HOM_ALT": 0, "HET": 1}
        out["_o"] = out["status"].map(order)
        out["_amb"] = out["note"].str.contains("AMBIGUOUS").astype(int)
        out = out.sort_values(["_amb", "_o", "gene"]).drop(columns=["_o", "_amb"])
    out.to_csv(args.out, sep="\t", index=False)

    # ---- 控制台摘要 ----
    n_hom = (out["status"] == "HOM_ALT").sum() if len(out) else 0
    n_het = (out["status"] == "HET").sum() if len(out) else 0
    print("\n===================== 摘要 =====================")
    print(f"命中致病/可能致病位点:{len(out)}")
    print(f"  纯合(HOM_ALT,重点关注):{n_hom}")
    print(f"  杂合携带者(HET):        {n_het}")
    print(f"报告已写入:{Path(args.out).resolve()}")
    print("提醒:这是候选筛查,不是诊断。任何 HOM_ALT 或你在意的命中,")
    print("      务必拿去正规实验室 / 遗传咨询复核;标 STRAND_AMBIGUOUS 的尤其别轻信。")
    print("================================================")


if __name__ == "__main__":
    main()
