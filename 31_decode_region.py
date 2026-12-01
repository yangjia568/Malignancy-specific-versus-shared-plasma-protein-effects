# 31：P4 从 deCODE 全基因组汇总数据（Ferkingstad 2021，GRCh38）截取候选蛋白领头 cis-pQTL ±500 kb，
#   输出与 GWAS Catalog 协调格式同名的列（hm_*），供 09_coloc.R / 17_susie_coloc.R 直接读取；并核对领头变异的效应方向
import gzip, pandas as pd, sys
F = '/tmp/tmr/decode_full/'; D = '/tmp/tmr/coloc/'
T = {'SIRPA': '5430_66_SIRPA_SHPS1', 'GNMT': '14006_36_GNMT_GNMT', 'KDELC2': '8296_117_KDELC2_KDEL2',
     'TGM4': '18933_4_TGM4_TGM4', 'OMG': '16908_5_OMG_OMGP'}
cis = pd.read_csv('/tmp/tmr/pqtl/deCODE_cis.tsv', sep='\t'); cis = cis[cis['rank'] == 1].set_index('gene')
for g, f in (T.items() if len(sys.argv) < 2 else [(a, T[a]) for a in sys.argv[1:]]):
    L = cis.loc[g]; ch, lo, hi = f'chr{L.chr}', L.pos - 500000, L.pos + 500000
    rows = []
    with gzip.open(F + f + '.txt.gz', 'rt') as h:
        h.readline(); seen = False
        for line in h:
            s = line.rstrip('\n').split('\t')
            if s[0] != ch:
                if seen: break
                continue
            seen = True; p = int(s[1])
            if lo <= p <= hi: rows.append(s)
            elif p > hi: break
    x = pd.DataFrame(rows, columns=['Chrom', 'Pos', 'Name', 'rsids', 'effectAllele', 'otherAllele', 'Beta', 'Pval', 'mlp', 'SE', 'N', 'ImpMAF'])
    x = x[(x.effectAllele.str.len() == 1) & (x.otherAllele.str.len() == 1)]
    o = pd.DataFrame({'hm_chrom': L.chr, 'hm_pos': x.Pos.astype(int), 'hm_rsid': x.rsids.str.split(',').str[0],
                      'hm_effect_allele': x.effectAllele, 'hm_other_allele': x.otherAllele, 'hm_beta': x.Beta.astype(float),
                      'standard_error': x.SE.astype(float), 'p_value': x.Pval.astype(float), 'N': x.N.astype(int), 'ImpMAF': x.ImpMAF.astype(float)})
    o.to_csv(D + f'{g}_deCODE.tsv', sep='\t', index=False)
    k = o[o.hm_pos == L.pos]
    chk = k.apply(lambda r: r.hm_beta if r.hm_effect_allele == L.ea else -r.hm_beta, axis=1).tolist()
    print(g, len(o), '| 领头', L.rsid, 'ST02 β', L.beta, '全文件 β（对齐 ST02 效应等位基因）', chk, '| min P', o.p_value.min(), flush=True)
