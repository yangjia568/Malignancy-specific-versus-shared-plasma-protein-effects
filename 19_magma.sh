#!/bin/bash
# G1 增强模块 19：三套结局 GWAS → MAGMA 基因水平 z（seismic 输入）
# 窗口 35 kb 上游 / 10 kb 下游（与 seismic 原文一致），LD 参考 1000G EUR，SNP 按 rsID 对齐（参考为 hg19）
set -e
M=/tmp/tmr/magma; O=/tmp/tmr/outcome; REF=/opt/refdata/mr/ld-1kg-v3/EUR
cd $M
[ -f eur.genes.annot ] || magma --annotate window=35,10 --snp-loc $REF.bim --gene-loc NCBI37.3.gene.loc --out eur
for g in GCST90627758 GCST90627763 GCST90627740; do   # v2：ThC 用 763
  [ -f $g.pval ] || zcat $O/$g.h.tsv.gz | awk -F'\t' 'NR>1 && $10 ~ /^rs/ && $8!="NA" && $11!="NA" && $11!="" && !s[$10]++ {print $10"\t"$8"\t"$11}' \
      | (echo -e "SNP\tP\tN"; cat) > $g.pval
  [ -f $g.genes.out ] || magma --bfile $REF --pval $g.pval use=SNP,P ncol=N --gene-annot eur.genes.annot --out $g &
done
wait; echo MAGMA_DONE

# 阳性对照 P0'：TSH（Zhou 2020，hg19 无 rsID）按 chr:pos + 等位基因（不分方向）对到 EUR.bim 的 rsID
T=/tmp/tmr/tsh/tsh_zhou2020.txt   # v2：与 10_tsh_iv.py 同一文件
if [ -f $T ] && [ ! -f $T.aria2 ] && [ ! -f TSH_Zhou2020.genes.out ]; then
  awk -F'\t' 'NR==FNR{k=$1":"$4; a[k]=$2; al[k]=$5$6; next}
      FNR>1{k=$1":"$2; A=toupper($3); B=toupper($4); if((k in a) && (al[k]==A B || al[k]==B A) && !s[a[k]]++) print a[k]"\t"$9"\t"$6}' $REF.bim $T \
      | (echo -e "SNP\tP\tN"; cat) > TSH_Zhou2020.pval
  magma --bfile $REF --pval TSH_Zhou2020.pval use=SNP,P ncol=N --gene-annot eur.genes.annot --out TSH_Zhou2020
  echo TSH_DONE
fi
