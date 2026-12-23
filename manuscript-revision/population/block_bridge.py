"""Aggregate 2010 PL 94-171 block residents onto analysis counties using Census land overlaps."""
import csv, io, sys, hashlib, os
from pathlib import Path
from zipfile import ZipFile
from collections import defaultdict, Counter
from concurrent.futures import ProcessPoolExecutor
import pandas as pd
arg=Path(sys.argv[1])
out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def calculate(st):
    out_file=out/(st+'.csv')
    with ZipFile(arg/(st+'pl.zip'))as z:
        with z.open(next(n for n in z.namelist() if 'geo2010.pl' in n.lower()))as f:
            blocks={}; counties={}
            for row in f:
                sl=row[8:11]
                if sl==b'050':
                    counties[row[27:32]]=int(row[318:327])
                if sl!=b'750':continue
                key=row[27:32]+row[54:60]+row[61:65]
                pop=int(row[318:327])
                assert key not in blocks and key.isdigit() and key[:2].decode()==st
                if pop>0:blocks[key]=pop
    totals=Counter()
    for k,v in blocks.items():totals[k[:5]]+=v
    assert totals==counties,(st,len(counties),len(totals),totals-counties)
    parts=defaultdict(dict)
    with ZipFile(arg/(st+'rel.zip'))as z:
        with z.open(next(x for x in z.namelist() if x.lower().endswith('txt')))as f:
            header=f.readline()
            assert b'AREALAND_INT' in header
            for line in f:
                a=line.rstrip(b'\n\r').split(b'|')
                if a[0]!=a[8] or a[0].decode()!=st:continue
                k=a[0]+a[1]+a[2]+a[3]
                if k not in blocks:continue
                dest=a[8]+a[9]
                land=int(a[16]or 0)
                if land>0:
                    b=parts[k];b[dest]=b.get(dest,0)+land
    bypair=defaultdict(lambda:[0,0.,0,0.])
    gap=[]; split=[]
    for key,count in sorted(blocks.items()):
        src=key[:5];pieces=parts.get(key,{})
        if not pieces:
            gap.append((key.decode(),count))
            pieces={ {b'46113':b'46102',b'51515':b'51019'}.get(src,src):1 }
        total=sum(pieces.values())
        for dst,land in pieces.items():
            part=count*land/total
            a=bypair[src,dst]
            a[0]+=1;a[1]+=part
            if len(pieces)>1:
                a[2]+=1;a[3]+=part
                split.append((key.decode(),count,dst.decode(),land,total,part))
    rows=[(a.decode(),b.decode(),*vals,totals[a],vals[1]/totals[a])for (a,b),vals in sorted(bypair.items())]
    def export(fn,head,rows):
        with fn.open('w',newline='')as f:
            writer=csv.writer(f);writer.writerow(head.split());writer.writerows(rows)
    export(out/(st+'_exceptions.csv'),'block2010 population',gap)
    export(out/(st+'_split.csv'),'block2010 population target part_land total_land allocated',split)
    export(out_file,'source target block_parts allocated split_parts split_population population2010 fraction',rows)
    print(st,len(blocks),sum(blocks.values()),len(gap),sum(x[1]for x in gap),len(split),flush=True)
if __name__=='__main__':
    states=sorted([x.name[:2] for x in arg.glob('??rel.zip') if (arg/(x.name[:2]+'pl.zip')).is_file()])
    with ProcessPoolExecutor(max_workers=3) as pool:
        list(pool.map(calculate,[s for s in states if not (out/(s+'.csv')).exists()]))
    for suf,label in [('', 'bridge'),('_split','split_blocks'),('_exceptions','exceptions')]:
        df=pd.concat([pd.read_csv(out/(s+suf+'.csv'),dtype=str) for s in states])
        df.to_csv(out/(label+'.csv'),index=False)
    print('States',len(states))
