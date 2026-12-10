"""Figure 6E and table S6J: matched spatial enrichment tests for App and Aplp2."""
import argparse
import pandas as pd,numpy as np,math
def choose(n,k):
 if k<0 or k>n:return -np.inf
 return math.lgamma(n+1)-math.lgamma(k+1)-math.lgamma(n-k+1)
def test(g,a,b):
 p=np.ones(1);obs=int((a&b).sum());ex=0.
 agg=pd.DataFrame(dict(k=g,hit=a.astype(int),q=b.astype(int))).groupby('k').agg(M=('hit','size'),H=('hit','sum'),K=('q','sum'))
 for M,H,K in agg.loc[agg.K.gt(0)&agg.H.gt(0)].itertuples(index=False,name=None):
  ex+=H*K/M
  m=min(H,K);w=np.zeros(m+1)
  for x in range(max(0,K-M+H),m+1):w[x]=math.exp(choose(H,x)+choose(M-H,K-x)-choose(M,K))
  p=np.convolve(p,w/w.sum())
 assert abs(np.dot(np.arange(len(p)),p)-ex)<1e-5
 return int(b.sum()),obs,ex,float(p[obs:].sum())
def adjust(t):
 o=np.argsort(t);ret=t.copy();ret[o]=np.minimum(1,np.minimum.accumulate((t[o]*len(t)/np.arange(1,len(t)+1))[::-1])[::-1]);return ret
def run(maps,ref,output):
 df=pd.read_table(maps);gold=pd.read_table(ref).set_index('Section')
 rows=[]
 for name,d in df.groupby('section',sort=False):
  assert d.b.nunique()==len(d) and (d['fixed']==(d.dist_fixed==0)).all()
  assert gold.loc[name,'App-201 bins']==d.fixed.sum()
  d=d.assign(bx=d.ix//8,by=d.iy//8)
  for scale in [0,200]:
   near=d.dist_fixed<=scale
   for typ,keys in [('organ-depth',['organ','depth']),('local-400um',['organ','depth','bx','by'])]:
    g=d.groupby(keys,dropna=False).ngroup()
    for form in ['Included','Skipped','Included vs skipped']:
     if 'vs' in form:
      ok=d.Included^d.Skipped; r=test(g[ok],near[ok],d.Included[ok])
     else:
      r=test(g,near,d[form])
      if typ=='organ-depth' and scale==200:
       assert r[0]==gold.loc[name,form+' bins'] and r[1]==gold.loc[name,form+' near'] and abs(r[2]/r[0]-gold.loc[name,form+' matched'])<1e-5,(name,form,r,gold.loc[name,form+' matched'])
     rows.append([name,scale,typ,form,*r])
 a=pd.DataFrame(rows,columns=['Section','Radius_um','Matching','Contrast','Query_bins','Observed','Expected','P_upper'])
 a['BH_q_96']=adjust(a.P_upper.values);a.to_csv(output,sep='\t',index=False,float_format='%.10g')
 print(a.loc[(a.Section=='E16.5-1')|a.BH_q_96.lt(.05)].round(5).to_string(index=False)[:1950]);print(len(a),'tests',sum(a.BH_q_96<.05),'BH positives')
if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("maps", help="Section-level map_bins.tsv.gz")
    parser.add_argument("reference", help="Tables/Table_6G.tsv from the source archive")
    parser.add_argument("output", help="Output TSV with 96 post hoc tests")
    args = parser.parse_args()
    run(args.maps, args.reference, args.output)
