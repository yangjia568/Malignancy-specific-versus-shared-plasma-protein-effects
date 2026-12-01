# 三套结局 GWAS 转为精简 parquet（GRCh38），便于按位点快速查询
import pyarrow.csv as pc, pyarrow.parquet as pq, pyarrow as pa, sys
O = '/tmp/tmr/outcome/'
cols = ['chromosome', 'base_pair_location', 'effect_allele', 'other_allele', 'beta', 'standard_error',
        'effect_allele_frequency', 'p_value', 'rsid', 'n']
for g in sys.argv[1:]:
    r = pc.open_csv(O + f'{g}.h.tsv.gz', read_options=pc.ReadOptions(block_size=1 << 26),
                    parse_options=pc.ParseOptions(delimiter='\t'),
                    convert_options=pc.ConvertOptions(include_columns=cols, null_values=['NA', ''],
                        column_types={'chromosome': pa.string(), 'rsid': pa.string()}))
    w = None; n = 0
    for b in r:
        t = pa.Table.from_batches([b])
        w = w or pq.ParquetWriter(O + f'{g}.parquet', t.schema)
        w.write_table(t); n += t.num_rows
    w.close(); print(g, n, flush=True)
