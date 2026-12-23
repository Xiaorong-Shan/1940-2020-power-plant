"""Extract the eight 2020-boundary Connecticut counties, 2017–2021 ACS five-year B17001."""
from pathlib import Path
import sys,pandas as pd
f=Path(sys.argv[1])
ct=pd.read_csv(f,sep='|',usecols=['GEO_ID','B17001_E001','B17001_E002'])
ct=ct[ct.GEO_ID.str.fullmatch(r'0500000US09[0-9]{3}')].copy()
ct['fips']=ct.GEO_ID.str[-5:]
assert len(ct)==8 and ct.fips.is_unique
ct['poverty_rate']=ct.B17001_E002/ct.B17001_E001
ct['hipov1721c']=ct.poverty_rate.ge(.2).astype(int)
ct.to_csv(Path(__file__).resolve().parent/'data/Connecticut_B17001.csv',index=False)
