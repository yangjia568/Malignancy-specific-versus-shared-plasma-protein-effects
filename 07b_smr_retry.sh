#!/bin/bash
# 07b：补跑 07 中被系统终止（内存不足）的染色体；已有 .smr 的跳过，最多重试 3 轮
SMR=/tmp/tmr/bin/smr-1.4.3-linux-x86_64/squashfs-root/AppRun
for r in 1 2 3; do
  for k in cc thc bng; do for c in $(seq 1 22); do
    [ -s /tmp/tmr/res/smr/${k}_chr$c.smr ] && continue
    $SMR --bfile /opt/refdata/mr/ld-1kg-v3/EUR --gwas-summary /tmp/tmr/outcome/$k.ma \
      --beqtl-summary /tmp/tmr/eqtl/Thyroid.v10.eQTL.cis_qtl_pairs.$c \
      --diff-freq-prop 0.2 --thread-num 4 --out /tmp/tmr/res/smr/${k}_chr$c > /tmp/tmr/res/smr/${k}_chr$c.log 2>&1
  done; done
done
echo "缺失: $(for k in cc thc bng; do for c in $(seq 1 22); do [ -s /tmp/tmr/res/smr/${k}_chr$c.smr ] || echo -n "${k}_$c "; done; done)"
