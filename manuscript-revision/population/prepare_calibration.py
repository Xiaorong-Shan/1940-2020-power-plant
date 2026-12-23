"""Restore training fields from the archived raster vectors and check their cell order."""
import argparse
from pathlib import Path
from zipfile import ZipFile
import gzip, re, struct
import numpy as np, pandas as pd
p=argparse.ArgumentParser()
p.add_argument("archives",type=Path)
p.add_argument("dest",type=Path)
args=p.parse_args()
args.dest.mkdir(parents=True,exist_ok=True)
base=args.archives
z5=ZipFile(base/'HyADS_574_Model_R.zip')
zg=ZipFile(base/'HyADS_GAM_R.zip')
def read(z,f):return pd.read_csv(z.open(f))
def out(f,z=zg):return read(z,'outputs/'+f+'.csv')
wx=['temp','rhum','vwnd','uwnd','wspd']
raw=gzip.decompress(zg.read('inputs/model_subset.RData'))
tag=re.escape(struct.pack('>ii',14,10750))
matches=list(re.finditer(tag,raw[:raw.index(b'dats2011.a')]))
assert len(matches)==22
training={}
val=out('validation_pairs_net_plus_baseline')
for i,y in enumerate([2005,2006]):
 layers=['hyads','ref','idwe','temp','apcp','rhum','vwnd','uwnd','wspd','phi','nonegu']
 data={}
 for key,match in zip(layers,matches[11*i:11*i+11]):
  start=match.end()
  name={'ref':'cmaq.ddm'}.get(key,key).encode()
  assert name in raw[start+86000:start+87300]
  data[key]=np.frombuffer(raw,offset=start,count=10750,dtype='>f8').astype(float)
 t=pd.DataFrame(data,index=np.arange(1,10751)).dropna(subset=['hyads','ref',*wx]).sort_index()
 t['H']=t.hyads/1e9
 check=val[(val.year==y)&(val.run==str(4011-y))].set_index('cell').sort_index()
 assert t.index.equals(check.index) and np.allclose(t.H,check.H,atol=1e-10) and np.allclose(t.ref,check.ref,atol=1e-10)
 training[y]=t
 t.rename(columns={'ref':'cmaq.ddm'}).assign(year=y).to_csv(args.dest/f'census_fit_{y}.csv',index_label='cell',float_format='%.17g')
v=out('all_grid_cells_1990',z5).set_index('cell').sort_index()
legacy=out('grids_compare')
g=legacy.join(v[wx],on='cell',validate='many_to_one')
assert len(g)==12742 and not g[wx].isna().any().any()
g.to_csv(args.dest/'paired.csv',index=False,float_format='%.17g')
out('annual_diagnostics').to_csv(args.dest/'archive.csv',index=False)
out('gam_selection').query('chosen == True').to_csv(args.dest/'chosen.csv',index=False)
