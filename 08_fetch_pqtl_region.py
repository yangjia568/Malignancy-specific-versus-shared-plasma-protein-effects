# 流式下载 GWAS Catalog 托管的 INTERVAL/AGES 蛋白全统计，只保留 cis 区段（±500 kb, GRCh38）
import json, gzip, io, urllib.request, sys, csv, os
from concurrent.futures import ThreadPoolExecutor
o = {x[1]: x for x in json.load(open('/tmp/tmr/res/catalog_prot.json'))}
T = [('KDELC2', 11, 108486410, ['GCST90241684', 'GCST90090109']),
     ('SIRPA', 20, 1915642, ['GCST90243222', 'GCST90090497', 'GCST90089033']),
     ('LY9', 1, 160801407, ['GCST90242966', 'GCST90088316']),
     ('TG', 8, 132837410, ['GCST90243017']),
     ('MSRA', 8, 10435366, ['GCST90241943', 'GCST90089685']),
     ('GNMT', 6, 42957194, ['GCST90241293', 'GCST90087711']),
     ('CTSB', 8, 11845085, ['GCST90240619', 'GCST90089981'])]
D = '/tmp/tmr/coloc/'
def fetch(gene, ch, pos, acc):
    out = D + f'{gene}_{acc}.tsv'
    if os.path.exists(out): return out
    base = o[acc][3] + '/harmonised/'
    html = urllib.request.urlopen(base, timeout=120).read().decode()
    import re
    f = [x for x in re.findall(r'href="([^"]+\.h\.tsv\.gz)"', html)][0]
    r = urllib.request.urlopen(base + f, timeout=600)
    g = io.TextIOWrapper(gzip.GzipFile(fileobj=r), encoding='utf-8')
    hdr = g.readline().rstrip('\n').split('\t')
    ci = hdr.index('hm_chrom' if 'hm_chrom' in hdr else 'chromosome')
    pi = hdr.index('hm_pos' if 'hm_pos' in hdr else 'base_pair_location')
    lo, hi, n = pos - 500000, pos + 500000, 0
    with open(out + '.part', 'w') as w:
        w.write('\t'.join(hdr) + '\n')
        for line in g:
            s = line.split('\t', max(ci, pi) + 1)
            if s[ci] == str(ch):
                try: p = int(float(s[pi]))
                except ValueError: continue
                if lo <= p <= hi: w.write(line); n += 1
    os.rename(out + '.part', out); print(gene, acc, n, flush=True); return out
jobs = [(g, c, p, a) for g, c, p, accs in T for a in accs]
with ThreadPoolExecutor(4) as ex:
    for j in jobs: ex.submit(fetch, *j)
