"""Figure 3: quality matching and spatial-block tests for one chromosome shard."""
import numpy as np,pandas as pd,json,hashlib,time,gc,itertools,argparse
from scipy import sparse,special
from pathlib import Path
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--baseline",required=True,type=Path,help="Directory with config.json, inputs/ and baseline features/")
parser.add_argument("--features",required=True,type=Path,help="Updated E, P and N feature shards")
parser.add_argument("--out",required=True,type=Path,help="Parent of the per-series output directories")
parser.add_argument("series",choices=["EP","EN"])
parser.add_argument("chromosome_index",type=int,help="Zero-based config.json chroms index")
args=parser.parse_args()
O=args.baseline;cfg=json.loads((O/'config.json').read_text());main=cfg['main'];sc=args.series
if not 0 <= args.chromosome_index < len(cfg['chroms']):parser.error("Chromosome index out of range")
ch=cfg['chroms'][args.chromosome_index];dir=args.out/sc;dir.mkdir(exist_ok=True,parents=True);prefix=str(dir/ch)
loc=pd.read_csv(O/'inputs/gene_locations.tsv',sep='\t');home=loc.sort_values('chrom').drop_duplicates('gene').set_index('gene').chrom;genes=set(home.index[home.eq(ch)]);actual=set(loc.loc[loc.gene.isin(genes),'chrom'])
ctx=pd.read_csv(O/'inputs/contexts.tsv',sep='\t');ctx=ctx[ctx.gene.isin(genes)]
sel={'dedup':['E18.5','P0'],'old':['E18.5','P0'],'E':['E','P0'],'EP':['E','P'],'EN':['E','N']}[sc]
sources=main[:2]+sel
D=[]
for s in sources:
 pieces=[]
 for c in sorted(actual):
  new=s in ['E','P','N'];base=args.features if new else O/'features'
  if new:assert (base/(s+'__'+c+'.done')).exists(),(s,c)
  for p in sorted(list(base.glob(f'{s}__{c}.pkl.gz'))+list(base.glob(f'{s}__{c}__part*.pkl.gz'))):
   df=pd.read_pickle(p)
   if sc=='dedup' and s in ['E18.5','P0']:
    df['seg']=df.readid.str.partition('|')[2];df['Q6']=df.Q_error_mean.round(6)
    df=df.drop_duplicates('gene isoform tissue x y length aligned_length MAPQ ref_start0 ref_end0 Q6 seg'.split())
   pieces.append(df.loc[df.gene.isin(genes),'gene tissue isoform readid length Q_error_mean MAPQ x y'.split()].copy());del df
 if not pieces:D.append({});continue
 d=pd.concat(pieces,ignore_index=True).drop_duplicates(['gene','readid']);del pieces
 d['block']=(d.x.to_numpy(dtype='int64')//800)*100000+d.y.to_numpy(dtype='int64')//800
 d['q']=d.Q_error_mean.ge(15)&d.MAPQ.ge(20);d['str0']=2*d.Q_error_mean.ge(20).astype(int)+d.MAPQ.ge(30).astype(int)
 dd={}
 for k,g in d.groupby(['gene','tissue'],observed=True,sort=False):
  q=g[g.q];dd[k]=(len(g),q.length.to_numpy(),q.str0.to_numpy(),q.block.to_numpy(),q.isoform.to_numpy(),g.isoform.to_numpy())
 D.append(dd);del d;gc.collect()
print(sc,ch,len(ctx),[len(x) for x in D],flush=True)
t0=time.time();pairs=list(itertools.combinations(range(4),2));aa,cc=np.array(pairs).T;res=[];qc=[];cases=[];grid=np.linspace(0,1,1001)
for gene,tissue in ctx.itertuples(index=False,name=None):
 key=(gene,tissue);records=[x.get(key,(0,[],[],[],[],[])) for x in D];N=np.array([len(x[1]) for x in records]);line=[gene,tissue]+[x[0] for x in records]+list(N)
 if N.min()==0:qc.append(line+['zero_QC_stage',0,0,0,0,1]);continue
 iso=sorted(set().union(*(set(x[4]) for x in records)));ni=len(iso);imap={s:i for i,s in enumerate(iso)}
 ref=np.concatenate([np.quantile(x[1],grid) for x in records]);edges=np.unique(np.quantile(ref,cfg['length_quantiles'][1:-1]));ns=(len(edges)+1)*4
 S=[np.searchsorted(edges,x[1],side='right')*4+x[2] for x in records];tab=np.stack([np.bincount(s,minlength=ns) for s in S]);p=tab/N[:,None];common=tab.min(0)>=5;h=p.min(0)*common;Ovl=h.sum();target=h/Ovl if Ovl>0 else h
 W=np.divide(target,p,out=np.zeros_like(p),where=p>0);ess=[];nc=[];curves=[];ks=1
 for x,s,w in zip(records,S,W):
  w=w[s];mask=w>0;v=w[mask];ess.append(v.sum()**2/(v*v).sum() if len(v) else 0);nc.append(len(np.unique(x[3][mask])))
  if len(v):
   y=x[1][mask];ix=np.argsort(y);cum=np.r_[0,np.cumsum(v[ix])];curves.append((y[ix],cum/cum[-1]))
 if len(curves)==4:
  xx=np.unique(np.concatenate([z[0] for z in curves]));ks=np.ptp(np.array([y[np.searchsorted(x,xx,side='right')] for x,y in curves]),axis=0).max()
 inf=np.array(ess);reason=';'.join(l for l,b in zip(['overlap','ESS','ESS_fraction','blocks','KS'],[Ovl<.5,min(ess)<100,(inf/N).min()<.3,min(nc)<8,ks>.1]) if b) or 'pass'
 qc.append(line+[reason,Ovl,min(ess),(inf/N).min(),min(nc),ks])
 case=gene in ['Nnat','Gnao1','Igf2','Rps24','Tln1','Srrt','Cdc42','Myl6']
 if reason!='pass' and not case:continue
 Bs=[];K=[];G=[];rng=np.random.default_rng(int(hashlib.sha256((gene+'|'+tissue+'|20261030').encode()).hexdigest()[:8],16));nb=399
 for i,(x,s) in enumerate(zip(records,S)):
  lab,uni=pd.factorize(x[3]);g=len(uni);G.append(g)
  code=np.fromiter((imap[a] for a in x[4]),dtype=np.int64);T=sparse.csr_matrix((np.ones(len(s)),(lab,s*ni+code)),shape=(g,ns*ni))
  K.append(np.asarray(T.sum(0)).reshape(ns,ni))
  if reason=='pass':
   b=rng.multinomial(g,np.ones(g)/g,size=nb);Bs.append(np.asarray(T.T@b.T).T.reshape(nb,ns,ni))
 K=np.stack(K);cnt=K.sum(2);theta=(target[None,:,None]*np.divide(K,cnt[:,:,None],out=np.zeros_like(K),where=cnt[:,:,None]>0)).sum(1)
 if case:
  for j,f in enumerate(iso):
   for i,x in enumerate(records):cases.append([gene,tissue,f,main[i],reason,x[0],(x[5]==f).sum()/x[0],N[i],K[i,:,j].sum()/N[i],inf[i],theta[i,j] if Ovl else np.nan])
 if reason!='pass':continue
 Bs=np.stack(Bs,axis=1);cntB=Bs.sum(3);pB=cntB/np.maximum(1,cntB.sum(2))[:,:,None];hB=pB.min(1)*common;OB=hB.sum(1);validB=OB>0;qb=hB/np.maximum(1e-15,OB[:,None]);fracB=np.divide(Bs,cntB[:,:,:,None],out=np.zeros_like(Bs),where=cntB[:,:,:,None]>0);vb=(qb[:,None,:,None]*fracB).sum(2)[validB]
 assert validB.mean()>=.95
 delta=theta[cc]-theta[aa];ne=inf[:,None];reg=(theta*ne+.5)*(ne-theta*ne+.5)/((ne+1)**2*(ne+2));se=np.sqrt(np.maximum((vb[:,cc]-vb[:,aa]).var(axis=0,ddof=1),reg[aa]+reg[cc]));df=(np.minimum(np.array(G)[aa],np.array(G)[cc])-1)[:,None]
 peq=special.stdtr(df,(abs(delta)-.2)/se).max(0);pch=np.minimum(1,12*special.stdtr(df,-abs(delta)/se).min(0));pbig=np.minimum(1,12*special.stdtr(df,(.2-abs(delta))/se).min(0))
 pooled=K.sum((0,1));support=K[:,common,:].sum((0,1));lo,hi=np.quantile(vb,[.00625,.99375],axis=0)
 for j in np.flatnonzero(pooled>=20):
  res.append([gene,tissue,iso[j],int(support[j]),peq[j],pch[j],pbig[j],np.ptp(theta[:,j])]+list(theta[:,j])+list(lo[:,j])+list(hi[:,j]))
for kind,rows,cols in [('qc',qc,'gene tissue raw13 raw16 raw18 rawP qc13 qc16 qc18 qcP reason overlap min_ESS min_frac min_blocks max_KS'),('tests',res,'gene tissue isoform support peq pch pbig span t13 t16 t18 tP lo13 lo16 lo18 loP hi13 hi16 hi18 hiP'),('cases',cases,'gene tissue isoform stage reason raw_n raw_IF qc_n qc_IF ESS weighted_IF')]:
 pd.DataFrame(rows,columns=cols.split()).to_csv(prefix+'_'+kind+'.tsv.gz',index=False,sep='\t')
Path(prefix+'.ok').write_text(str(len(res)));print('DONE',sc,ch,len(res),round(time.time()-t0,1))
