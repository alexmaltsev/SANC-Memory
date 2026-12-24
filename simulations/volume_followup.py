"""Observe the six illustrative volume variants beyond the 10-s primary endpoint."""
from verify_cell import *
def extended():
 settings=list(csv.DictReader(open('results/volume_example_adaptive.csv')))
 rows=[]
 for r in settings:
  v=float(r['volume']);params=dict(vol=v,p=P0/v)
  warm=segment(initial[:29].copy(),15000,**params)
  drive=segment(warm[-1],10000,20.,**params)
  recovery=segment(drive[-1],40000,**params)
  hits=np.asarray(up(recovery))
  control=segment(warm[-1],50000,**params)
  rec=dict(key=3355,volume=v,control_APs=len(up(control)),AP_0_10=int((hits<10000).sum()),AP_10_20=int(((hits>=10000)&(hits<20000)).sum()),AP_20_30=int(((hits>=20000)&(hits<30000)).sum()),AP_30_40=int((hits>=30000).sum()),time_last_AP_s=hits[-1]*.001 if len(hits) else None,CaNSR_40s=recovery[-1,10])
  assert rec['AP_0_10']==int(r['post'])
  print(rec,flush=True);rows.append(rec)
 write('results/volume_example_extended.csv',rows)
if __name__=='__main__':extended()
