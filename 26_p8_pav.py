# 26：候选蛋白补充表——P8 TSH 查表（Williams 2023 GCST90296333，远程 tabix）与 PAV/表位效应标记
#   TSH 介导占比 = |γ_TSH × θ| / |β_SNP→结局|，γ_TSH 为工具 SNP 对 TSH 的效应，θ 为 TSH→结局 IVW（tsh_mr_v2.tsv）
#   PAV：deCODE ST02 'Any PAV same gene'（与工具 LD 的蛋白改变变异）；UKB-PPP ST10 只给领头变异本身的注释后果
import pandas as pd, numpy as np, subprocess, io
D = '/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/v2/'
U = 'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90296001-GCST90297000/GCST90296333/harmonised/GCST90296333.h.tsv.gz'
GENES = ['SIRPA', 'LY9', 'TYMP', 'TGM4', 'OMG', 'GNMT', 'KDELC2', 'SUSD4', 'SDCCAG8', 'ERI1', 'ABO', 'TG']
t = pd.read_csv(D + 'triangulation_v2.tsv', sep='\t'); t = t[t.gene.isin(GENES)]
w = pd.read_csv('/tmp/tmr/res/wald_steiger.tsv', sep='\t', dtype={'chr': str}, low_memory=False)
iv = w.drop_duplicates(['source', 'protein'])[['source', 'protein', 'chr', 'pos', 'ea', 'oa', 'beta']]
tsh = pd.read_csv(D + 'tsh_mr_v2.tsv', sep='\t').query('method == "Inverse variance weighted"').set_index('outcome').b
hdr = subprocess.run(f'curl -s {U} | zcat 2>/dev/null | head -1', shell=True, capture_output=True, text=True).stdout.rstrip('\n').split('\t')
rows = []
for _, r in t.merge(iv, on=['source', 'protein']).iterrows():
    out = subprocess.run(['tabix', U, f'{r.chr}:{r.pos}-{r.pos}'], capture_output=True, text=True).stdout
    g = pd.read_csv(io.StringIO(out), sep='\t', header=None, names=hdr) if out else pd.DataFrame(columns=hdr)
    g = g[((g.effect_allele == r.ea) & (g.other_allele == r.oa)) | ((g.effect_allele == r.oa) & (g.other_allele == r.ea))]
    if len(g):
        s = 1 if g.effect_allele.iloc[0] == r.ea else -1; gb, gp = s * g.beta.iloc[0], g.p_value.iloc[0]
    else: gb, gp = np.nan, np.nan
    share = {k: abs(gb * tsh[k]) / abs(r[f'b_{k}'] * r.beta) for k in ('thc', 'bng', 'cc')}
    rows.append(dict(source=r.source, gene=r.gene, rsid=r.rsid, chr=r.chr, pos=r.pos, cls=r['class'],
                     b_thc=r.b_thc, p_thc=r.p_thc, b_bng=r.b_bng, p_bng=r.p_bng, delta=r.delta, p_delta=r.p_delta, b_cc=r.b_cc, p_cc=r.p_cc,
                     TSH_beta=gb, TSH_p=gp, **{f'TSH_share_{k}': v for k, v in share.items()}))
P = pd.DataFrame(rows)
dc = pd.read_excel('/tmp/tmr/pqtl/decode_MOESM4.xlsx', sheet_name=1, header=2)
dc.columns = [str(c).replace('\n', ' ').replace('  ', ' ').strip() for c in dc.columns]
dc = dc[(dc['cis/ trans'] == 'cis') & (dc['Rank (cond. sign.)'] == 1)]
pav = dict(zip(dc['gene (prot.)'], dc['Any PAV same gene']))
ec = dict(zip(dc['gene (prot.)'], dc['cis-eQTL (e) / coding (c) genes']))
uk = pd.read_excel('/tmp/tmr/pqtl/ukbppp_MOESM3.xlsx', sheet_name='ST10', header=4); uk = uk[uk['cis/trans'] == 'cis']
csq = dict(zip(uk['cis gene'], uk['Annotated gene consequence']))
P['deCODE_PAV_same_gene'] = P.gene.map(pav); P['deCODE_eQTL_coding'] = P.gene.map(ec); P['UKB_lead_consequence'] = P.gene.map(csq)
P.to_csv(D + 'P8_TSH_lookup_PAV.tsv', sep='\t', index=False)
pd.set_option('display.width', 250)
print(P[['source', 'gene', 'cls', 'p_thc', 'p_delta', 'TSH_p', 'TSH_share_thc', 'deCODE_PAV_same_gene', 'UKB_lead_consequence']].to_string(index=False, float_format=lambda v: f'{v:.3g}'))
