"""Recalculate Tables S12A–B from the revised training and population checks."""
from pathlib import Path
import pandas as pd
import numpy as np

def compute(data):
    a=pd.read_csv(data/'training.csv')
    assert len(a)==9 and not a.duplicated(['model','training']).any()
    np.testing.assert_allclose(100*(a.pwe1990/a.pwe2000-1),a['pct_change'],atol=1e-9)
    v=pd.read_csv(data/'calibrations.csv')
    rows=[]
    for k in ['Lucas','MM','GAM']:
        values=v[v.model==k].set_index('year')[['contemporary','fixed1970','fixed1980']]
        assert len(values)==6
        rows.append([k,values.loc[1970,'contemporary'],values.loc[1980,'contemporary'],*(values.loc[1980]-values.loc[1970])])
    b=pd.DataFrame(rows,columns=['model','PWE1970','PWE1980','change_contemporary','change_fixed1970','change_fixed1980'])
    np.testing.assert_allclose(v.query('year==1990 and model=="Lucas"').contemporary.item(),a.query('training=="2005" and model=="Lucas"').pwe1990.item())
    return a,b
if __name__=='__main__':
    home=Path(__file__).resolve().parents[1]
    a,b=compute(home/'results')
    print(a.round(4).to_string(index=False))
    print(b.round(4).to_string(index=False))
