E=/tmp/tmr/ldscenv/bin
cd /tmp/tmr/ldstd
for k in thc bng cc; do $E/python -u $E/munge_sumstats.py --sumstats $k.txt --merge-alleles eur_w_ld_chr/w_hm3.snplist --signed-sumstats Z,0 --chunksize 500000 --out m_$k > m_$k.out 2>&1 & done; wait
$E/python $E/ldsc.py --rg m_thc.sumstats.gz,m_bng.sumstats.gz,m_cc.sumstats.gz --ref-ld-chr eur_w_ld_chr/ --w-ld-chr eur_w_ld_chr/ --out rg_thc > rg1.out 2>&1 &
$E/python $E/ldsc.py --rg m_bng.sumstats.gz,m_cc.sumstats.gz --ref-ld-chr eur_w_ld_chr/ --w-ld-chr eur_w_ld_chr/ --out rg_bng > rg2.out 2>&1 &
wait; echo DONE > done.flag
