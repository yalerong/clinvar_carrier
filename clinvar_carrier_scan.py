#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
clinvar_carrier_scan.py

把消费级基因检测(微基因 WeGene / 23魔方 / 23andMe 格式)的 raw genotype 文件,
逐位点比对 ClinVar 的"致病 / 可能致病"变异,并叠加遗传模式(AR/AD/XL)注释,筛出:
  - 你携带风险等位基因的位点
  - 是"杂合携带者"还是"纯合"
  - 结合遗传模式给出"本人一般不发病 / 需关注发病风险"的解读

遗传模式来源:
  - 默认 CGD(Clinical Genomic Database,NHGRI 官方,免费可下,含遗传模式+年龄组+干预)
  - 可选 --omim genemap2.txt(需 OMIM 授权)

设计目标:在普通笔记本上几秒跑完,只依赖 pandas。

============================ 重要免责声明 ============================
本脚本是"候选筛查",不是临床诊断:
  1) 消费级芯片单点约 1~2% 判错率 —— 任何吓人的命中都要拿去正规实验室复核。
  2) 只覆盖芯片测到的固定位点,罕见变异测不到(漏检)。
  3) A/T、C/G 这类"模糊 SNP"存在链方向歧义,脚本会标 STRAND_AMBIGUOUS,别轻信。
  4) 遗传模式是"基因级"注释;同一基因可有多种模式,解读仅供参考,以临床/遗传咨询为准。
======================================================================
"""

import argparse
import gzip
import re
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
# 2b. 遗传模式注释:基因 -> {inheritance, age_group, intervention}
# ------------------------------------------------------------------ #
def _classify_inheritance(raw: str) -> str:
    """把各种写法归一成标签集合,如 'AR' / 'AD' / 'AD/AR' / 'XL'。"""
    if not raw:
        return ""
    s = raw.upper()
    tags = []
    # CGD 用 AD/AR/XL/XLR/XLD/YL/Maternal 等;OMIM 用整句英文
    if "AR" in re.split(r"[^A-Z]", s) or "AUTOSOMAL RECESSIVE" in s or "RECESSIVE" in s:
        tags.append("AR")
    if "AD" in re.split(r"[^A-Z]", s) or "AUTOSOMAL DOMINANT" in s or "DOMINANT" in s:
        tags.append("AD")
    if s.startswith("XL") or "X-LINKED" in s or "X LINKED" in s or "XLR" in s or "XLD" in s:
        tags.append("XL")
    if not tags:
        return "OTHER"
    return "/".join(dict.fromkeys(tags))   # 去重保序


def load_cgd(path: str) -> pd.DataFrame:
    """
    CGD.txt(.gz) 官方下载:
      https://research.nhgri.nih.gov/CGD/download/txt/CGD.txt.gz
    关键列:GENE / INHERITANCE / AGE GROUP / INTERVENTION CATEGORIES
    """
    df = pd.read_csv(
        path, sep="\t", dtype=str,
        compression="gzip" if str(path).endswith(".gz") else None,
        low_memory=False,
    )
    df.columns = [c.strip().lstrip("#").upper() for c in df.columns]
    gene_col = "GENE" if "GENE" in df.columns else df.columns[0]
    out = pd.DataFrame({
        "gene": df[gene_col].astype(str),
        "inheritance": df.get("INHERITANCE", "").astype(str).map(_classify_inheritance),
        "age_group": df.get("AGE GROUP", "").astype(str),
        "intervention": df.get("INTERVENTION CATEGORIES", "").astype(str),
    })
    out = out[out["gene"] != ""].drop_duplicates(subset="gene", keep="first")
    print(f"[cgd] 基因遗传模式注释:{len(out):,} 个基因", file=sys.stderr)
    return out


def load_omim_genemap2(path: str) -> pd.DataFrame:
    """
    可选:OMIM genemap2.txt(需 OMIM 授权下载)。
    从 Phenotypes 字段里正则抽遗传模式(Autosomal recessive / dominant / X-linked)。
    """
    rows = []
    with open(path, "rt", encoding="utf-8", errors="ignore") as fh:
        header = None
        for line in fh:
            if line.startswith("# Chromosome") or line.startswith("#Chromosome"):
                header = [c.strip().lstrip("#").strip() for c in line.rstrip("\n").split("\t")]
                continue
            if line.startswith("#") or not line.strip():
                continue
            if header is None:
                continue
            cols = line.rstrip("\n").split("\t")
            rec = dict(zip(header, cols))
            sym = (rec.get("Approved Gene Symbol")
                   or rec.get("Approved Symbol") or "").strip()
            phen = rec.get("Phenotypes", "") or ""
            if sym and phen:
                rows.append((sym, _classify_inheritance(phen)))
    out = pd.DataFrame(rows, columns=["gene", "inheritance"])
    out = out[out["gene"] != ""].drop_duplicates(subset="gene", keep="first")
    out["age_group"] = ""
    out["intervention"] = ""
    print(f"[omim] 基因遗传模式注释:{len(out):,} 个基因", file=sys.stderr)
    return out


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
      HOM_ALT / HET / HOM_REF / NO_MATCH
    """
    alleles = list(genotype)
    note = ""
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


def interpret(status: str, inheritance: str) -> str:
    """结合合子状态 + 遗传模式,给一句人话解读。"""
    inh = inheritance or ""
    ar, ad, xl = "AR" in inh, "AD" in inh, "XL" in inh
    if status == "HOM_ALT":
        if ar and not ad:
            return "纯合隐性:双拷贝受累,重点关注(需临床确认)"
        if ad:
            return "纯合(显性病基因):需关注(需临床确认)"
        return "纯合:需关注(遗传模式待定)"
    # HET
    if ad and not ar:
        return "杂合即可能发病(显性),需关注"
    if ad and ar:
        return "该基因显/隐性均有报道,需结合表型与临床判断"
    if xl and not (ar or ad):
        return "X连锁:男性可能发病、女性多为携带,取决于性别"
    if ar:
        return "携带者,本人一般不发病(隐性);关注配偶是否同为携带者"
    return "杂合,遗传模式未知,需人工/临床判断"


# ------------------------------------------------------------------ #
# 4. 主流程
# ------------------------------------------------------------------ #
def main():
    ap = argparse.ArgumentParser(description="消费级 raw data × ClinVar × 遗传模式 手搓筛查")
    ap.add_argument("--raw", required=True, help="微基因/23魔方/23andMe raw data 文件")
    ap.add_argument("--clinvar", required=True, help="ClinVar variant_summary.txt.gz 路径")
    ap.add_argument("--assembly", default="GRCh37", choices=["GRCh37", "GRCh38"],
                    help="微基因/23魔方 = GRCh37(hg19),默认即可")
    ap.add_argument("--cgd", default=None,
                    help="CGD.txt(.gz) 路径,提供遗传模式/年龄组/干预注释(推荐)")
    ap.add_argument("--omim", default=None,
                    help="可选:OMIM genemap2.txt(需授权),作为遗传模式补充源")
    ap.add_argument("--out", default="carrier_report.tsv", help="输出报告 TSV")
    args = ap.parse_args()

    raw = load_raw_genotypes(args.raw)
    clin = load_clinvar(args.clinvar, args.assembly)

    # 遗传模式:CGD 优先,OMIM 补空缺
    inh = None
    if args.cgd:
        inh = load_cgd(args.cgd)
    if args.omim:
        omim = load_omim_genemap2(args.omim)
        if inh is None:
            inh = omim
        else:
            missing = omim[~omim["gene"].isin(inh["gene"])]
            inh = pd.concat([inh, missing], ignore_index=True)
    if inh is None:
        print("[warn] 未提供 --cgd/--omim,遗传模式列留空", file=sys.stderr)
        inh = pd.DataFrame(columns=["gene", "inheritance", "age_group", "intervention"])

    merged = raw.merge(clin, on="rsid", how="inner")
    merged = merged.merge(inh, on="gene", how="left")
    print(f"[merge] raw × ClinVar 交集位点:{len(merged):,}", file=sys.stderr)

    records = []
    for _, r in merged.iterrows():
        status, note = assess(r["genotype"], r["ref"], r["alt"])
        if status in ("HOM_ALT", "HET"):
            inh_val = r.get("inheritance") if pd.notna(r.get("inheritance")) else ""
            records.append({
                "rsid": r["rsid"],
                "gene": r["gene"],
                "genotype": r["genotype"],
                "ref/alt": f'{r["ref"]}/{r["alt"]}',
                "status": status,
                "inheritance": inh_val,
                "interpretation": interpret(status, inh_val),
                "age_group": r.get("age_group") if pd.notna(r.get("age_group")) else "",
                "intervention": r.get("intervention") if pd.notna(r.get("intervention")) else "",
                "significance": r["significance"],
                "phenotype": r["phenotype"],
                "note": note,
            })

    out = pd.DataFrame(records)
    if len(out):
        # 排序:真正可能"发病"的排最前(纯合、或显性杂合),隐性携带者其次,歧义沉底
        def priority(row):
            inh = row["inheritance"] or ""
            if row["status"] == "HOM_ALT":
                return 0
            if "AD" in inh and "AR" not in inh:   # 显性杂合
                return 1
            if "AR" in inh:                       # 隐性携带者
                return 3
            return 2                              # 模式未知的杂合
        out["_p"] = out.apply(priority, axis=1)
        out["_amb"] = out["note"].str.contains("AMBIGUOUS").astype(int)
        out = out.sort_values(["_amb", "_p", "gene"]).drop(columns=["_p", "_amb"])
    out.to_csv(args.out, sep="\t", index=False)

    # ---- 控制台摘要 ----
    def cnt(mask):
        return int(mask.sum()) if len(out) else 0
    n_hom = cnt(out["status"] == "HOM_ALT") if len(out) else 0
    n_ad_het = cnt((out["status"] == "HET") & out["inheritance"].str.contains("AD", na=False)) if len(out) else 0
    n_ar_het = cnt((out["status"] == "HET") & out["inheritance"].str.contains("AR", na=False)) if len(out) else 0
    print("\n===================== 摘要 =====================")
    print(f"命中致病/可能致病位点:{len(out)}")
    print(f"  纯合(HOM_ALT,重点关注):              {n_hom}")
    print(f"  显性杂合(AD+HET,可能发病,需关注):    {n_ad_het}")
    print(f"  隐性携带者(AR+HET,本人一般不发病):    {n_ar_het}")
    print(f"报告已写入:{Path(args.out).resolve()}")
    print("提醒:候选筛查,非诊断。HOM_ALT / 显性杂合务必临床复核;")
    print("      遗传模式是基因级注释,仅供参考,以遗传咨询为准。")
    print("================================================")


if __name__ == "__main__":
    main()
