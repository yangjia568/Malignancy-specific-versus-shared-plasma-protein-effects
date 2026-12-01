# 指示事件偏倚校正准备：BNG(发病) 与 case-case(进展) 合并，按 BNG P 值 clumping (r2<0.1, 250kb)
import pandas as pd, subprocess
O = '/tmp/tmr/outcome/'
b = pd.read_csv(O + 'bng.ma', sep=' '); c = pd.read_csv(O + 'cc.ma', sep=' ')
m = b.merge(c, on='SNP', suffixes=('_x', '_y'))
same = (m.A1_x == m.A1_y) & (m.A2_x == m.A2_y); flip = (m.A1_x == m.A2_y) & (m.A2_x == m.A1_y)
m.loc[flip, 'b_y'] *= -1
m = m[(same | flip) & m.freq_x.between(0.01, 0.99)]
bim = pd.read_csv('/opt/refdata/mr/ld-1kg-v3/EUR.bim', sep='\t', header=None, usecols=[1])[1]
m = m[m.SNP.isin(set(bim))]
m[['SNP', 'p_x']].rename(columns={'p_x': 'P'}).to_csv('/tmp/tmr/res/sh_p.txt', sep='\t', index=False)
subprocess.run('plink1.9 --bfile /opt/refdata/mr/ld-1kg-v3/EUR --clump /tmp/tmr/res/sh_p.txt --clump-p1 1 --clump-p2 1 --clump-r2 0.1 --clump-kb 250 --threads 8 --out /tmp/tmr/res/sh > /dev/null 2>&1', shell=True)
k = pd.read_csv('/tmp/tmr/res/sh.clumped', sep=r'\s+', usecols=['SNP'])
m = m[m.SNP.isin(k.SNP)]
m[['SNP', 'b_x', 'se_x', 'p_x', 'b_y', 'se_y', 'p_y']].to_csv('/tmp/tmr/res/sh_input.tsv', sep='\t', index=False)
print('合并', len(m), '其中 BNG P<0.001:', (m.p_x < 1e-3).sum())
