# 提取 cis-pQTL 工具变量：UKB-PPP (Sun 2023 ST10, 合并队列) 与 deCODE (Ferkingstad 2021 ST02)
import pandas as pd, numpy as np
from scipy.stats import norm
P = '/tmp/tmr/pqtl/'
u = pd.read_excel(P + 'ukbppp_MOESM3.xlsx', sheet_name='ST10', header=4)
u.columns = [str(c).strip() for c in u.columns]
u = u[u['cis/trans'] == 'cis'].copy()
vid = u['Variant ID (CHROM:GENPOS (hg37):A0:A1:imp:v1)'].str.split(':', expand=True)
u = pd.DataFrame({
    'source': 'UKBPPP', 'protein': u['Assay Target'], 'gene': u['cis gene'], 'protein_id': u['UKBPPP ProteinID'],
    'chr': u['CHROM'].astype(str).str.replace('chr', ''), 'pos': u['GENPOS (hg38)'].astype(int),
    'rsid': u['rsID'], 'ea': vid[3], 'oa': vid[2], 'eaf': u['A1FREQ'], 'beta': u['BETA'], 'se': u['SE'],
    'mlog10p': u['log10(p)'], 'mhc': u['MHC'], 'n': 54219})
d = pd.read_excel(P + 'decode_MOESM4.xlsx', sheet_name=1, header=2)
d.columns = [str(c).replace('\n', ' ').replace('  ', ' ').strip() for c in d.columns]
print(d.columns.tolist()[:30])
from scipy.special import ndtri_exp
d = d[d['cis/ trans'] == 'cis'].copy()
logp = -d['-Log10(P) (adj.)'].astype(float) * np.log(10)
z = -ndtri_exp(logp - np.log(2))            # 双侧 P 反推 |z|
maf = d['MAF (%)'].astype(float) / 100
d = pd.DataFrame({
    'source': 'deCODE', 'protein': d['gene (prot.)'] + '|' + d['SeqId'], 'gene': d['gene (prot.)'], 'protein_id': d['SeqId'],
    'chr': d['chr (var.)'].astype(str).str.replace('chr', ''), 'pos': d['pos (var.)'].astype(int),
    'rsid': d['variant'], 'ea': d['Amin'], 'oa': d['Amaj'], 'eaf': maf, 'beta': d['beta (adj.)'].astype(float),
    'se': np.abs(d['beta (adj.)'].astype(float)) / z, 'mlog10p': d['-Log10(P) (adj.)'].astype(float),
    'rank': d['Rank (cond. sign.)'], 'mhc': ((d['chr (var.)'] == 'chr6') & d['pos (var.)'].between(28510120, 33480577)).astype(int),
    'n': 35559})
for x in (u, d):
    x['F'] = (x['beta'] / x['se']) ** 2
    x.to_csv(P + f'{x.source.iloc[0]}_cis.tsv', sep='\t', index=False)
    print(x.source.iloc[0], len(x), 'proteins', x.protein.nunique(), 'minF', round(x.F.min(), 1))
    print(x.head(3).to_string())

# v2（2026-11-27）：给工具变量补 1000G EUR rsID（rsid_ld），供 04 代理查找
#   deCODE 的 variant 字段常为 chr:pos 或逗号连接的多个 rsID，旧版因此无法找代理。这里统一按 hg19 位置 + 等位基因对到 EUR.bim。
#   EUR.bim 只含 SNV，缺失/插入（deCODE 记为 "!"）没有 LD 信息，也不在三套结局中，无法补救，只计入流失表。
import subprocess, os
bim = pd.read_csv('/opt/refdata/mr/ld-1kg-v3/EUR.bim', sep='\t', header=None, usecols=[0, 1, 3, 4, 5], names=['c', 'rs', 'p19', 'a1', 'a2'], dtype={'c': str})
for x in (u, d):
    if x.source.iloc[0] == 'UKBPPP':
        x['pos19'] = vid[1].astype(int).reindex(x.index).values
    else:
        bed = x[['chr', 'pos']].assign(s=x.pos - 1, k=np.arange(len(x)))[['chr', 's', 'pos', 'k']]
        bed.to_csv(P + 'lift_in.bed', sep='\t', header=False, index=False)
        subprocess.run(f'liftOver {P}lift_in.bed /tmp/tmr/GRCh38_to_GRCh37.chain.gz {P}lift_out.bed {P}lift_un.bed', shell=True, check=True)
        lo = pd.read_csv(P + 'lift_out.bed', sep='\t', header=None, names=['c', 's', 'e', 'k']).set_index('k').e
        x['pos19'] = pd.Series(np.arange(len(x))).map(lo).values
    k = x[['chr', 'pos19', 'ea', 'oa']].reset_index().merge(bim, left_on=['chr', 'pos19'], right_on=['c', 'p19'])
    k = k[((k.ea == k.a1) & (k.oa == k.a2)) | ((k.ea == k.a2) & (k.oa == k.a1))].drop_duplicates('index').set_index('index').rs
    x['rsid_ld'] = k.reindex(x.index)
    x.to_csv(P + f'{x.source.iloc[0]}_cis.tsv', sep='\t', index=False)
    print(x.source.iloc[0], 'rsid_ld 覆盖', x.rsid_ld.notna().mean().round(3), '| 缺失/插入', ((x.ea.str.len() > 1) | (x.oa.str.len() > 1) | (x.ea == '!') | (x.oa == '!')).sum())
