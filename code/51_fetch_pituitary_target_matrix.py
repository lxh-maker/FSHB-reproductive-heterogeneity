"""Decode target-gene matrices from the official Sanger CELLxGENE interface.

Wire format follows chanzuckerberg/cellxgene fbs/matrix.fbs (retrieved alongside
these data). Values are the viewer's expression layer, not assumed raw counts.
"""
from pathlib import Path
import sys,json,struct,time
sys.path.insert(0,'analysis_cache/python_libs')
import flatbuffers.table,flatbuffers.number_types as nt
import requests,numpy as np,pandas as pd

root=Path('analysis_cache/strengthening')
base='https://hormonecellatlas.cellgeni.sanger.ac.uk/pituitary/api/v0.2/'

def typed(table,kind):
    off=table.Offset(4)
    start=table.Vector(off); n=table.VectorLen(off)
    if kind==5:return json.loads(bytes(table.Bytes[start:start+n]).decode())
    dtype={1:'<f4',2:'<i4',3:'<u4',4:'<f8'}[kind]
    return np.frombuffer(table.Bytes,dtype=dtype,count=n,offset=start).copy()

def union(table,type_slot,value_slot):
    off=table.Offset(type_slot)
    if not off:return None
    kind=table.Get(nt.Uint8Flags,table.Pos+off)
    if not kind:return None
    off=table.Offset(value_slot)
    return typed(flatbuffers.table.Table(table.Bytes,table.Indirect(table.Pos+off)),kind)

def decode(data):
    tab=flatbuffers.table.Table(data,struct.unpack_from('<I',data)[0])
    off=tab.Offset(8); start=tab.Vector(off); n=tab.VectorLen(off)
    cols=[]
    for i in range(n):
        c=flatbuffers.table.Table(data,tab.Indirect(start+4*i))
        cols.append(union(c,4,6))
    names=union(tab,10,12); idx=union(tab,14,16)
    return pd.DataFrame({str(names[i]) if names is not None else str(i):z for i,z in enumerate(cols)},index=idx)

def get(name,params):
    p=root/name
    if p.exists() and p.stat().st_size>100:return p.read_bytes()
    for i in range(3):
        try:
            r=requests.get(base+params,headers={'Accept':'application/octet-stream'},timeout=40)
            r.raise_for_status()
            p.write_bytes(r.content)
            print('FETCHED',name,len(r.content),flush=True)
            return r.content
        except Exception as e:
            print(type(e).__name__,str(e)[:150],flush=True)
            if i==2:raise
            time.sleep(1)

fields=['donor_id','celltype_level1','sex','study','disease_status','age_detail','name_0']
from urllib.parse import urlencode
obs=decode(get('pituitary_obs.fbs','annotations/obs?'+urlencode([('annotation-name',f) for f in fields])))
obs.to_csv(root/'human_pituitary_cell_metadata.csv',index=False)
genes=['FSHB','LHB','CGA','GNRHR','NR5A1','GH1','PRL','TSHB','POMC','FSHR','LHCGR','CYP19A1']
expr=[]
for g in genes:
    d=decode(get('pituitary_'+g+'.fbs','data/var?'+urlencode({'var:name_0':g})))
    assert len(d)==len(obs) and d.shape[1]==1,(g,d.shape,len(obs))
    expr.append(pd.Series(d.iloc[:,0].to_numpy(),name=g))
pd.concat(expr,axis=1).to_csv(root/'human_pituitary_target_expression.csv.gz',index=False,compression='gzip')
print('COMPLETE',len(obs),obs.donor_id.nunique(),'donors',obs.celltype_level1.value_counts().to_dict(),flush=True)
