import numpy as np,pandas as pd
from scipy.stats import spearmanr,t
from pathlib import Path
import argparse

parser = argparse.ArgumentParser(description="Run the pooled Figure 5A,J spatial RBP screen.")
parser.add_argument("--organ-counts", required=True, type=Path, help="Study iso.pkl count matrix")
parser.add_argument("--tiles", required=True, type=Path, help="Directory with the seven *_tile400.tsv.gz count tables")
parser.add_argument("--annotation", required=True, type=Path, help="regulator_annotation_universe.tsv")
parser.add_argument("--out", required=True, type=Path, help="New directory for screen outputs")
args = parser.parse_args()
out = args.out
out.mkdir(parents=True, exist_ok=False)
ann=pd.read_table(args.annotation).drop_duplicates('gene').set_index('gene')
tags=['E11native','E13native','E16main','E16other','E18all4','P0native','P0all5']
mice=['E11.5','E13.5','E16.5-1','E16.5-2','E18.5','P0-1','P0-2']
rg='Elavl2 Elavl3 Celf3 Celf4 Nova1 Nova2 Rbfox1 Ptbp1 Srsf3'.split()
def save(df,name):
 df.to_csv(out/(name+'.tsv'),sep='\t',index=False,float_format='%.10g')
def bh(x):
 a=np.array(x);ix=np.argsort(a);b=np.empty_like(a,dtype=float);b[ix]=np.minimum(1,np.minimum.accumulate((a[ix]*len(a)/np.arange(1,len(a)+1))[::-1])[::-1]);return b
def org():
 T=pd.read_pickle(args.organ_counts).fillna(0)
 T.index=pd.MultiIndex.from_arrays([T.index.get_level_values(0).str.split().str[0],T.index.get_level_values(1)],names=['mouse','organ'])
 T=T.groupby(level=[0,1],sort=False).sum()
 G=T.T.groupby(level=0,sort=False).sum().T
 assert T.index.get_level_values(0).unique().tolist()==mice
 return T,G
