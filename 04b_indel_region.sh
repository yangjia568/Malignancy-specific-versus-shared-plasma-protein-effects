#!/bin/bash
# 04b：结局中缺失、旧代理未补齐的工具（普通缺失/插入，及不在 EUR.bim 或无 r²≥0.8 代理的 SNV）从 1000G 高覆盖面板（GRCh38，含 INDEL）远程取 ±100kb EUR 基因型，plink 算 r²
# 输入 /tmp/tmr/res/indel_iv.tsv（source protein chr pos ea oa）；输出 /tmp/tmr/indel/<chr>_<pos>.ld
I=/tmp/tmr/indel; U=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV
one() { c=$1; p=$2; o=$I/${c}_$p; [ -s $o.ld ] && return
  cd $I; bcftools view -r chr$c:$((p>100000?p-100000:1))-$((p+100000)) -S $I/eur.txt --force-samples -m2 -M2 -v snps,indels -Ou \
    $U/1kGP_high_coverage_Illumina.chr$c.filtered.SNV_INDEL_SV_phased_panel.vcf.gz 2>/dev/null | bcftools view -q 0.01:minor -Ou | bcftools annotate --set-id "%CHROM:%POS:%REF:%ALT" -Ob -o $o.bcf || return
  plink1.9 --bcf $o.bcf --double-id --allow-extra-chr --make-bed --out $o >/dev/null 2>&1
  awk -v p=$p '$4>=p-1 && $4<=p+1{print $2}' $o.bim > $o.idx
  [ -s $o.idx ] && plink1.9 --bfile $o --ld-snp-list $o.idx --r2 in-phase --ld-window-kb 100 --ld-window 99999 --ld-window-r2 0.8 --out $o >/dev/null 2>&1
  [ -s $o.ld ] || touch $o.ld; rm -f $o.bcf $o.bed $o.fam $o.nosex $o.log
}
export -f one; export I U
tail -n +2 /tmp/tmr/res/indel_iv.tsv | cut -f3,4 | sort -u | xargs -P 8 -n 2 bash -c 'one $0 $1'
echo INDEL_LD_DONE $(ls $I/*.ld | wc -l)
