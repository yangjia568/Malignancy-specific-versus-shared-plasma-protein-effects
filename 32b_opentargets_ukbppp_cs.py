import json, urllib.request, time, pandas as pd
API="https://api.platform.opentargets.org/api/v4/graphql"
def q(query, var):
    for a in range(5):
        try:
            r=urllib.request.Request(API, json.dumps({"query":query,"variables":var}).encode(), {"Content-Type":"application/json"})
            d=json.load(urllib.request.urlopen(r, timeout=120))
            if 'errors' in d: print(d['errors'])
            return d['data']
        except Exception as e: print('retry',e); time.sleep(5)
S={'TYMP':'UKB_PPP_EUR_TYMP_P19971_OID20234_v1','LY9':'UKB_PPP_EUR_LY9_Q9HBG7_OID20670_v1',
   'SDCCAG8':'UKB_PPP_EUR_SDCCAG8_Q86SQ7_OID31423_v1','SUSD4':'UKB_PPP_EUR_SUSD4_Q5VX71_OID31398_v1'}
CSQ="""query($s:String!){ study(studyId:$s){ credibleSets(page:{index:0,size:100}){ count rows {
 studyLocusId studyId chromosome position region beta zScore standardError pValueMantissa pValueExponent
 effectAlleleFrequencyFromSource finemappingMethod credibleSetIndex credibleSetlog10BF purityMeanR2 purityMinR2
 locusStart locusEnd sampleSize confidence isTransQtl qtlGeneId qualityControls variant{id rsIds} } } } }"""
LQ="""query($s:String!,$i:Int!){ credibleSet(studyLocusId:$s){ locus(page:{index:$i,size:1000}){ count rows {
 variant{id} posteriorProbability logBF beta standardError pValueMantissa pValueExponent is95CredibleSet is99CredibleSet r2Overall } } } }"""
CQ="""query($s:String!,$i:Int!){ credibleSet(studyLocusId:$s){ colocalisation(page:{index:$i,size:500}){ count rows {
 colocalisationMethod rightStudyType h3 h4 clpp numberColocalisingVariants betaRatioSignAverage
 otherStudyLocus{ studyLocusId studyId variant{id} study{ projectId traitFromSource studyType diseases{id name} } } } } } }"""
allcs=[]; allloc=[]; allcol=[]
for g,s in S.items():
    cs=q(CSQ,{"s":s})['study']['credibleSets']['rows']
    for r in cs:
        r['leadVariantId']=r['variant']['id']; r['leadRsIds']=';'.join(r['variant']['rsIds'] or []); del r['variant']
        r['qualityControls']=';'.join(r['qualityControls'] or []); r['gene']=g
        rows=[];i=0
        while True:
            d=q(LQ,{"s":r['studyLocusId'],"i":i})['credibleSet']['locus']; rows+=d['rows']; i+=1
            if len(rows)>=d['count'] or not d['rows']: break
        for x in rows: x['variantId']=x.pop('variant')['id']; x['studyLocusId']=r['studyLocusId']; x['gene']=g
        r['nLocusVariants']=len(rows); allloc+=rows
        rows=[];i=0
        while True:
            d=q(CQ,{"s":r['studyLocusId'],"i":i})['credibleSet']['colocalisation']; rows+=d['rows']; i+=1
            if len(rows)>=d['count'] or not d['rows']: break
        for x in rows:
            o=x.pop('otherStudyLocus'); st=o.get('study') or {}
            x.update(dict(studyLocusId=r['studyLocusId'],gene=g,otherStudyLocusId=o['studyLocusId'],otherStudyId=o['studyId'],
              otherLead=(o.get('variant') or {}).get('id'),otherProject=st.get('projectId'),otherTrait=st.get('traitFromSource'),
              otherStudyType=st.get('studyType'),otherDiseases=';'.join(f"{d['id']}:{d['name']}" for d in (st.get('diseases') or []))))
        r['nColoc']=len(rows); allcol+=rows
        print(g,r['studyLocusId'],r['leadVariantId'],r['nLocusVariants'],r['nColoc'],flush=True)
    allcs+=cs
pd.DataFrame(allcs).to_csv('ukbppp_cs_summary.tsv',sep='\t',index=False)
L=pd.DataFrame(allloc); C=pd.DataFrame(allcol); CS=pd.DataFrame(allcs)
C.to_csv('ukbppp_coloc_all.tsv',sep='\t',index=False)
for g in S:
    l=L[L.gene==g].merge(CS[['studyLocusId','leadVariantId','credibleSetIndex','credibleSetlog10BF','isTransQtl','locusStart','locusEnd','finemappingMethod','studyId']],on='studyLocusId')
    l.to_parquet(f'ukbppp_cs_{g}.parquet',index=False); l.to_csv(f'ukbppp_cs_{g}.tsv',sep='\t',index=False)
