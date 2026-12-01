#!/bin/bash
# SMR/HEIDI：GTEx V10 甲状腺 cis-eQTL × 三套结局，1000G EUR 作 LD 参考
SMR=/tmp/tmr/bin/smr-1.4.3-linux-x86_64/squashfs-root/AppRun
for k in "$@"; do
  for c in $(seq 1 22); do
    $SMR --bfile /opt/refdata/mr/ld-1kg-v3/EUR --gwas-summary /tmp/tmr/outcome/$k.ma \
      --beqtl-summary /tmp/tmr/eqtl/Thyroid.v10.eQTL.cis_qtl_pairs.$c \
      --diff-freq-prop 0.2 --thread-num 4 --out /tmp/tmr/res/smr/${k}_chr$c > /tmp/tmr/res/smr/${k}_chr$c.log 2>&1
  done
  echo "$k done"
done
