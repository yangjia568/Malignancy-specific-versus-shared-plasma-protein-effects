# 生成 SMR 所需 .ma 格式结局文件（rsID 键）。v2：ThC 用 GCST90627763
import pyarrow.dataset as ds, pyarrow.compute as pc, pyarrow.csv as pcsv, pyarrow as pa
O = '/tmp/tmr/outcome/'
import pandas as pd   # v2：只保留 EUR.bim 中的 SNP（SMR 本就只用 LD 参考内的 SNP），把 SMR 内存从约 5 GB 降下来
BIM = set(pd.read_csv('/opt/refdata/mr/ld-1kg-v3/EUR.bim', sep='\t', header=None, usecols=[1])[1])
for k, n in {'cc': 'casecase', 'thc': 'GCST90627763', 'bng': 'GCST90627740'}.items():
    t = ds.dataset(O + n + '.parquet').to_table(filter=pc.starts_with(pc.field('rsid'), 'rs') & pc.is_valid(pc.field('effect_allele_frequency')))
    t = t.to_pandas()[['rsid', 'effect_allele', 'other_allele', 'effect_allele_frequency', 'beta', 'standard_error', 'p_value', 'n']]
    t = t.drop_duplicates('rsid', keep=False); t = t[t.rsid.isin(BIM)]
    t.columns = ['SNP', 'A1', 'A2', 'freq', 'b', 'se', 'p', 'n']
    t.to_csv(O + f'{k}.ma', sep=' ', index=False)
    print(k, len(t), flush=True)
