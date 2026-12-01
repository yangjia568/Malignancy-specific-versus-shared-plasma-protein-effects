# 29：P5 候选蛋白去领头变异（leave-lead-out）。用同一蛋白的其他独立 cis 信号（与领头工具 r²<0.05，1000G EUR）做 Wald/IVW，看方向与大小是否一致
#   UKB-PPP：ST16 SuSiE 独立信号（发现队列，条件 β）；deCODE：ST02 rank≥2 条件显著信号。与领头近乎不相关时，条件 β ≈ 边际 β
import pandas as pd, numpy as np, subprocess, pyarrow.dataset as ds, pyarrow.compute as pc
from scipy.stats import norm
V = '/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/v2/'; O = '/tmp/tmr/outcome/'; BF = '/opt/refdata/mr/ld-1kg-v3/EUR'
CAND = ['LY9', 'TYMP', 'SDCCAG8', 'SUSD4', 'SIRPA', 'TGM4', 'OMG', 'KDELC2', 'GNMT', 'CEP170']
t = pd.read_csv(V + 'triangulation_v2.tsv', sep='\t'); t = t[t.gene.isin(CAND)]
u = pd.read_excel('/tmp/tmr/pqtl/ukbppp_MOESM3.xlsx', sheet_name='ST16', header=None, skiprows=5).iloc[:, :10]
u.columns = ['pid', 'vid', 'rsid', 'pip', 'lbf', 'beta', 'se', 'mlp', 'freq', 'ct']
u = u[u.ct == 'cis']; u['protein'] = u.pid.str.split(':').str[0]
v = u.vid.str.split(':', expand=True); u['ea'], u['oa'] = v[3], v[2]
d = pd.read_csv('/tmp/tmr/pqtl/deCODE_cis.tsv', sep='\t'); d = d[(d['rank'] >= 2) & d.rsid_ld.notna()]
sec = pd.concat([u.assign(source='UKBPPP')[['source', 'protein', 'rsid', 'ea', 'oa', 'beta', 'se']],
                 d.assign(rsid=d.rsid_ld)[['source', 'protein', 'rsid', 'ea', 'oa', 'beta', 'se']]])
def r2(a, b):
    o = subprocess.run(f'plink1.9 --bfile {BF} --ld {a} {b} --out /tmp/tmr/res/ld_tmp', shell=True, capture_output=True, text=True).stdout
    for l in o.splitlines():
        if 'R-sq' in l: return float(l.split('=')[1].split()[0])
    return np.nan
OUT = {'thc': 'GCST90627763', 'bng': 'GCST90627740', 'cc': 'casecase'}
lead = pd.concat([pd.read_csv(f'/tmp/tmr/pqtl/{p}_cis.tsv', sep='\t') for p in ('UKBPPP', 'deCODE')])
lead = lead[lead['rank'].isna() | (lead['rank'] == 1)].drop_duplicates(['source', 'protein']).set_index(['source', 'protein']).rsid_ld
rows = []
for _, r in t.iterrows():
    L = lead.get((r.source, r.protein), r.rsid)
    s = sec[(sec.source == r.source) & (sec.protein == r.protein)]
    s = s[(s.rsid != L) & s.rsid.astype(str).str.startswith('rs')]
    s = s.assign(r2_lead=[r2(L, x) for x in s.rsid]); s = s[s.r2_lead < 0.05]
    if not len(s): rows.append(dict(source=r.source, gene=r.gene, n_secondary=0)); continue
    res = dict(source=r.source, gene=r.gene, n_secondary=len(s), secondary=','.join(s.rsid))
    for k, f in OUT.items():
        o = ds.dataset(O + f + '.parquet').to_table(filter=pc.field('rsid').isin(s.rsid.tolist())).to_pandas().drop_duplicates('rsid')
        m = s.merge(o, on='rsid'); sg = np.select([(m.ea == m.effect_allele) & (m.oa == m.other_allele), (m.ea == m.other_allele) & (m.oa == m.effect_allele)], [1, -1], 0)
        m = m[sg != 0]; sg = sg[sg != 0]
        if not len(m): continue
        by, bx = sg * m.beta_y, m.beta_x
        wr, ws = by / bx, m.standard_error / bx.abs()
        ivw = (wr / ws**2).sum() / (1 / ws**2).sum(); se = np.sqrt(1 / (1 / ws**2).sum())
        res.update({f'b_{k}_lead': r[f'b_{k}'], f'b_{k}_sec': ivw, f'p_{k}_sec': 2 * norm.sf(abs(ivw / se)), f'n_{k}': len(m)})
    rows.append(res)
T = pd.DataFrame(rows); T.to_csv(V + 'P5_leave_lead_out.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); print(T.drop(columns=['secondary'], errors='ignore').to_string(index=False, float_format=lambda x: f'{x:.3g}'))
