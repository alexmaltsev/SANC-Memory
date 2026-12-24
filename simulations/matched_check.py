"""Denominators, matched AP changes, and a stricter control-voltage cutoff for the parameter tests."""
from screen_analysis import *
def intervals(x):
 if not len(x):return dict(median='',q1='',q3='',mean='')
 return dict(median=np.median(x),q1=np.percentile(x,25),q3=np.percentile(x,75),mean=np.mean(x))
def calculate():
 tab=list(csv.DictReader(open('results/matched_raw.csv')))
 summary=list(csv.DictReader(open('results/matched_summary.csv')))
 tags=list(dict.fromkeys(r['arm'] for r in tab))
 assert len(tab)==6132 and len(tags)==28
 assert tags==[x['arm'] for x in summary]
 v=summarize('matched_ref')
 assert len(v['flags'])==len(tab)
 for i,r in enumerate(tab):
  r['max_control_mV']=v['vmax'][i,5:].max()
  assert (int(r['valid']) and r['max_control_mV']<0)==int(r['eligible'])
 by={tag:[r for r in tab if r['arm']==tag] for tag in tags}
 root=by['reference'];keys=[v['key'] for v in root]
 assert keys==[i['key'] for i in csv.DictReader(open('results/single_controls.csv'))]
 for group in by.values():assert [v['key'] for v in group]==keys
 def valid(q,c):return int(q['valid']) and q['max_control_mV']<c
 def stim(q,c):return valid(q,c) and int(q['stim_APs'])>0
 rows=[];strength=[];comp=[]
 for th in [0,-20]:
  for key in tags:
   arr=by[key]
   allowed=[j for j,q in enumerate(root) if valid(q,th)]
   subset=[arr[j] for j in allowed]
   quiet=[q for q in subset if valid(q,th)]
   fixed=[j for j in allowed if stim(arr[j],th)]
   resp=[j for j in fixed if int(arr[j]['post_APs'])>=2]
   diffs=[int(arr[j]['post_APs'])-int(root[j]['post_APs']) for j in fixed]
   row=dict(arm=key,control_below_mV=th,n=len(allowed),valid=sum(int(q['valid']) for q in subset),quiet=len(quiet),activated=len(fixed),response=len(resp),after250=sum(int(arr[j]['delayed_APs'])>=2 for j in fixed),
    more=sum(x>0 for x in diffs),fewer=sum(x<0 for x in diffs),equal=diffs.count(0),**intervals(diffs))
   rows.append(row)
   if th==0:
    primary=next(q for q in summary if q['arm']==key)
    assert [row[k] for k in ('valid','quiet','activated','response','more','fewer','equal')]==[int(primary[k]) for k in ('valid','quiet','stim_eligible','memory','more_APs','fewer_APs','ties')]
   for col in ['stim_APs','post_APs','delayed_APs','delta_nsr','delta_free_nsr_amount_fmol']:
    strength.append(dict(arm=key,control_below_mV=th,variable=col,n=len(fixed),**intervals([float(arr[j][col]) for j in fixed])))
  for a,b in [('V2','V0.5'),('Vfixed2','Vfixed0.5'),('V2','Vfixed2'),('V0.5','Vfixed0.5'),('gCaL1.2','gCaL0.8'),('Pup1.2','Pup0.8')]:
   ids=[j for j in allowed if stim(by[a][j],th) and stim(by[b][j],th)]
   diffs=[int(by[a][j]['post_APs'])-int(by[b][j]['post_APs']) for j in ids]
   comp.append(dict(first=a,second=b,control_below_mV=th,n=len(ids),more=sum(x>0 for x in diffs),fewer=sum(x<0 for x in diffs),equal=diffs.count(0),**intervals(diffs)))
 write('results/matched_stability.csv',rows)
 write('results/matched_strength.csv',strength)
 write('results/matched_differences.csv',comp)
 write('results/matched_peaks.csv',[dict(arm=r['arm'],key=r['key'],max_control_mV=r['max_control_mV']) for r in tab])
 print('Matched follow-up comparisons',comp[:4],flush=True)
if __name__=='__main__':calculate()
