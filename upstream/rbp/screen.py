from common import *
from scipy import sparse
from scipy.special import stdtr
import warnings
warnings.filterwarnings('ignore',category=RuntimeWarning)
T,G=org()
tot=T.sum(axis=0);sel=tot[tot>=20];gs=sel.groupby(level=0).size()
gs=gs[gs>=2].index
iso=T.columns[T.columns.get_level_values(0).isin(gs)&(tot>=20)]
genes=G.columns[G.columns.isin(gs.union(rg))]
nn=[];cc=[];md=[]
for m,tag in zip(mice,tags):
 d=pd.read_table(args.tiles/(tag+'_tile400.tsv.gz'))
 assert d.N.sum()==G.loc[m].values.sum(),m
 idx,uni=pd.factorize(pd.MultiIndex.from_frame(d[['s','x','y']]))
 lib=np.bincount(idx,weights=d.N);a=uni.to_frame(index=False);a.columns=['s','x','y'];a['mouse']=m;a['lib']=lib
 md.append(a)
 def mat(col,n):
  ok=col>=0
  return sparse.csr_matrix((d.N.values[ok],(idx[ok],col[ok])),shape=(len(uni),n),dtype=np.float64)
 nn.append(mat(genes.get_indexer(d.g),len(genes)))
 cc.append(mat(iso.get_indexer(pd.MultiIndex.from_frame(d[['g','iso']])),len(iso)))
 print(m,len(a),d.N.sum())
 del d
z=pd.concat(md,ignore_index=True);save(z,'AJ_units')
N=sparse.vstack(nn).tocsc();C=sparse.vstack(cc).tocsc()
good=np.where(np.asarray((N>=20).sum(axis=0)).ravel()>=40)[0]
subset=iso.get_level_values(0).isin(genes[good])
ix=np.where(subset)[0];g0=iso.get_level_values(0)[ix];i0=iso.get_level_values(1)[ix]
cnt=N[:,genes.get_indexer(g0)].T.toarray()
v=C[:,ix].T.toarray()/np.maximum(cnt,1);v[cnt<20]=np.nan
keep=(np.nansum(v*cnt,1)>=20)&(np.nanstd(v,axis=1)>=.02)&(np.nanmax(v,axis=1)>=.1)
i0=i0[keep].to_numpy();g0=g0[keep].to_numpy();V=v[keep];cnt=cnt[keep];del v
rset=set(ann.index[ann.RBP_SF]); R=np.where(np.isin(g0,list(rset)))[0]
lib=z.lib.values
sec=pd.factorize(z.mouse+'_'+z.s.astype(str))[0];mouse=pd.factorize(z.mouse)[0]
block=pd.factorize(pd.MultiIndex.from_arrays([sec,z.x//2,z.y//2]))[0]
print('features',len(R),len(V),'blocks',block.max()+1)
def residual(x,mask,add=None):
 b=np.c_[np.eye(8)[sec[mask]],np.log1p(lib[mask])]
 if add is not None:b=np.c_[b,np.log1p(add[mask])]
 return x[mask]-b@np.linalg.lstsq(b,x[mask],rcond=1e-9)[0]
def norm(x):
 a=x.astype(float);return np.log1p(a/lib*1e6)
Y=np.zeros_like(V);E=Y.copy();mask=np.isfinite(V)
for j in range(len(V)):
 m=mask[j];Y[j,m]=residual(V[j],m,cnt[j]);E[j,m]=residual(norm(cnt[j]),m)
def tests(A,b,m,k):
 # Cluster score test with one score per 800-um square nested in a section.
 val=A[np.ix_(k,m)]*b[m]
 bi,labels=pd.factorize(block[m])
 mat=sparse.csr_matrix((np.ones(len(bi)),(np.arange(len(bi)),bi)),shape=(len(bi),len(labels)))
 scores=(mat.T@val.T).T
 num=scores.sum(1); sq=(scores*scores).sum(1)
 B=np.asarray((mat.T@mask[np.ix_(k,m)].T)>0).sum(0)
 var=np.maximum(sq-num*num/B,0)*B/(B-1)
 stat=num/np.sqrt(np.maximum(var,1.e-20))
 p=2*stdtr(B-1,-abs(stat));p[(B<15)|(var<1e-20)]=1
 return p,num,B
def process(j,kind):
 if kind=='A':
  name=j;x=N[:,genes.get_loc(j)].toarray().ravel();m=lib>0
  b=residual(norm(x),m);expr=b;rid=name
 else:
  name=g0[j];m=mask[j];b=Y[j];expr=E[j];rid=i0[j]
 mm=mask[:,m];n=mm.sum(1);nm=np.sum(np.stack([mm[:,mouse[m]==a].sum(1)>=5 for a in range(7)]),0)
 k=np.flatnonzero((g0!=name)&(n>=40)&(nm>=2))
 if not len(k):return None
 p,num,bl=tests(Y,b,m,k);den=mask[np.ix_(k,m)]@(b[m]**2)
 beta=num/np.maximum(den,1e-12)
 if kind=='A':
  return pd.DataFrame(dict(reg=name,target=g0[k],t_iso=i0[k],tiles=n[k],mice=nm[k],blocks=bl,p=p,beta=beta))
 gp,_,_=tests(E,expr,m,k)
 # IQR in each matched subset.
 vals=np.where(mm[k],V[j,m],np.nan)
 iqr=np.subtract(*np.nanpercentile(vals,[75,25],axis=1,method="linear"))
 return pd.DataFrame(dict(reg=name,r_iso=rid,target=g0[k],t_iso=i0[k],tiles=n[k],mice=nm[k],blocks=bl,p=p,gene_p=gp,effect=beta*iqr))
A=pd.concat([process(j,'A') for j in rg if j in genes],ignore_index=True)
A['within']=A.groupby(['reg','target']).p.transform('size')
A=A.sort_values('p').drop_duplicates(['reg','target']).copy()
A['q']=bh(np.minimum(A.p*A.within,1));save(A,'A_tests')
print('A',A[A.q<.05].groupby('reg').size())
parts=[]
for ii,j in enumerate(R):
 part=process(j,'J')
 if part is not None:parts.append(part)
 if ii%100==0:print('J',ii,flush=True)
J=pd.concat(parts,ignore_index=True);J['q']=bh(J.p)
gene=J.drop_duplicates(['reg','target']).copy()
gene['gene_q']=bh(gene.gene_p)
J=J.merge(gene[['reg','target','gene_q']],on=['reg','target'],validate='m:1')
hit=J[(J.q<.05)&(J.effect.abs()>=.05)].copy()
save(hit,'J_iso_hits')
pairs=hit.sort_values('q').drop_duplicates(['reg','target'])
save(pairs,'J_pairs');save(pd.DataFrame([[len(J),len(gene),len(hit),len(pairs),int((pairs.gene_q<.05).sum())]],columns=['tests','gene_tests','hits','pairs','both']),'J_summary')
print('J done',len(J),len(hit),len(pairs),sum(pairs.gene_q<.05))
J.to_csv(out/'J_tests.tsv.gz',index=False,sep='\t',float_format='%.7g')
