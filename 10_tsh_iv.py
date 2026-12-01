# TSH 阳性对照工具变量：Zhou 2020（hg19），P<5e-8，映射 1000G EUR rsID 后 clumping
import pandas as pd, subprocess
t = pd.read_csv('/tmp/tmr/tsh/tsh_zhou2020.txt', sep='\t', dtype={'Chr': str})
t = t[t['P-value'] < 5e-8]
b = pd.read_csv('/opt/refdata/mr/ld-1kg-v3/EUR.bim', sep='\t', header=None, names=['Chr', 'SNP', 'cm', 'Pos', 'a1', 'a2'], dtype={'Chr': str})
m = t.merge(b, on=['Chr', 'Pos'])
m = m[((m.Allele1.str.upper() == m.a1) & (m.Allele2.str.upper() == m.a2)) | ((m.Allele1.str.upper() == m.a2) & (m.Allele2.str.upper() == m.a1))]
m = m.rename(columns={'P-value': 'P'}).drop_duplicates('SNP')
m[['SNP', 'P']].to_csv('/tmp/tmr/tsh/gw.txt', sep='\t', index=False)
subprocess.run('plink1.9 --bfile /opt/refdata/mr/ld-1kg-v3/EUR --clump /tmp/tmr/tsh/gw.txt --clump-p1 5e-8 --clump-r2 0.001 --clump-kb 10000 --out /tmp/tmr/tsh/clump > /dev/null 2>&1', shell=True)
c = pd.read_csv('/tmp/tmr/tsh/clump.clumped', sep=r'\s+')
iv = m[m.SNP.isin(c.SNP)][['SNP', 'Chr', 'Pos', 'Allele1', 'Allele2', 'Freq', 'N', 'Effect', 'SE', 'P']]
iv.to_csv('/tmp/tmr/tsh/tsh_iv.tsv', sep='\t', index=False)
print('GW SNP', len(t), '映射', len(m), '独立 IV', len(iv))
