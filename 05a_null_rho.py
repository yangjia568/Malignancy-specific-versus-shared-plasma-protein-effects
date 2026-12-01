# 05a：结局之间零效应 SNP 的 z 相关（Δ 的 SE 与 case-case 基准用），chr1-22 每 20 个取 1 个 SNP
import pandas as pd, numpy as np, pyarrow.dataset as ds, sys
O = '/tmp/tmr/outcome/'
def load(g):
    t = ds.dataset(O + f'{g}.parquet').to_table(columns=['chromosome', 'base_pair_location', 'effect_allele', 'other_allele', 'beta', 'standard_error']).to_pandas()
    t = t[t.base_pair_location % 20 == 0]; t['z'] = t.beta / t.standard_error
    return t.drop_duplicates(['chromosome', 'base_pair_location', 'effect_allele', 'other_allele']).set_index(['chromosome', 'base_pair_location', 'effect_allele', 'other_allele']).z
def rho(a, b, cut=2):
    m = pd.concat([load(a), load(b)], axis=1, join='inner').dropna(); m.columns = ['x', 'y']
    out = {}
    for c in (None, cut):
        k = m if c is None else m[(m.x.abs() < c) & (m.y.abs() < c)]
        out['all' if c is None else f'|z|<{c}'] = round(np.corrcoef(k.x, k.y)[0, 1], 4)
    return len(m), out
for a, b in [x.split(':') for x in sys.argv[1:]]: print(a, b, rho(a, b), flush=True)
