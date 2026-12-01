# 08b：为 Δ 检验新增候选（FAM171A1、TIMP4）流式截取 cis 区段 pQTL 统计
import json, gzip, io, urllib.request, sys, csv, os
from concurrent.futures import ThreadPoolExecutor
o = {x[1]: x for x in json.load(open('/tmp/tmr/res/catalog_prot.json'))}
T = [('FAM171A1', 10, 15254801, ['GCST90089090']), ('TIMP4', 3, 12046948, ['GCST90241923', 'GCST90089442'])]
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
