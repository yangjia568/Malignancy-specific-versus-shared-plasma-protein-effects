#!/bin/bash
# 04a：为缺失工具变量（按 1000G rsID）计算 ±500 kb、r²≥0.8 的代理 SNP（plink1.9，in-phase 输出供 04 映射等位基因）
R=/tmp/tmr/res
cat $R/missing_*.tsv | python3 -c "
import sys,pandas as pd,io
t=sys.stdin.read().split('\n'); h=t[0].split('\t'); i=h.index('rsid_ld')
s={l.split('\t')[i] for l in t[1:] if l and l.split('\t')[0]!='source' and len(l.split('\t'))>i}
print('\n'.join(x for x in s if x.startswith('rs')))" > $R/miss_rs.txt
wc -l $R/miss_rs.txt
plink1.9 --bfile /opt/refdata/mr/ld-1kg-v3/EUR --ld-snp-list $R/miss_rs.txt --r2 in-phase --ld-window-kb 500 --ld-window 99999 --ld-window-r2 0.8 --out $R/proxy > /dev/null
wc -l $R/proxy.ld
