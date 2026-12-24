from pathlib import Path
import csv, numpy as np
w=Path(__file__).resolve().parent
def rows(path):
 with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def report(root):
 r=root/'results'; c=root/'common_pool_extension'/'results';s=w/'sr_check'
 off=rows(s/'counts_100.csv');on=rows(s/'intact_100.csv');fine=rows(s/'counts_200.csv');ex=rows(s/'original_8110_200.csv')
 assert len(off)==438 and len(on)==len(fine)==219
 assert all(int(row['guard'])==0 for row in off+on+fine+ex)
 assert (s/'step.h').read_text().replace('0.; /* SR release disabled */','250000.0;').strip()==(w/'step.h').read_text().strip()
 z=np.load(s/'starting.npz')
 assert np.array_equal(z['p'][:219],z['p'][219:]) and np.all(z['p'][:,2:8]==0)
 assert np.all(z['x'][:219,30]*1.2==z['x'][219:,30])
 assert np.all(np.delete(z['x'][:219],30,axis=1)==np.delete(z['x'][219:],30,axis=1))
 ref=rows(r/'matched_raw.csv')
 out=[]
 for factor,arm in [(1,'reference'),(1.2,'gCaL1.2')]:
  src={rr['key']:int(rr['baseline_APs'])+int(rr['sham_APs']) for rr in ref if rr['arm']==arm}
  assert len(src)==219
  if factor>1:assert src=={x['key']:int(x['AP_5_35']) for x in on}
  for state,n in [('intact',sum(v>0 for v in src.values())),('off',sum(int(x['AP_5_35'])>0 for x in off if float(x['factor'])==factor))]:
   out.append(['Figure 12B follow-up',f'gCaL x {factor}, SR {state}',0.01,'APs during 5 to 35 s > 0',n,219])
 assert [x[-2]for x in out]==[0,1,204,0]
 assert sum(int(x['AP_5_35']) for x in fine)==0
 assert len(ex)==1 and int(ex[0]['AP_5_35'])==51
 assert [(x['key'],x['AP_5_35']) for x in off if int(x['AP_5_35'])>0]==[('8110','51')]
 out.append(['Figure 12B follow-up','gCaL x 1.2, SR off',0.005,'APs during 5 to 35 s > 0',0,219])
 pairs=rows(c/'at_offset.csv')
 for dt in ['0.01','0.005']:
  subset=[x for x in pairs if x['dt']==dt]
  a={x['key'] for x in subset if x['during']==x['after']=='5' and int(x['post'])>=2}
  b={x['key'] for x in subset if x['during']==x['after']=='10' and int(x['post'])>=2}
  assert len(a-b)==13
  for before in ['5','10']:
   for after in ['5','10']:
    group=[x for x in subset if x['during']==before and x['after']==after and x['key'] in a-b]
    assert len(group)==13 and all(int(x['control_APs'])==0 for x in group)
    for field,label in [('post','APs from 0 to 10 s >= 2'),('delayed','APs from 0.25 to 10 s >= 2')]:
     n=sum(int(x[field])>=2 for x in group)
     assert n==((13 if field=='post' else 9) if after=='5' else 0)
     out.append(['Figure 9D-E',f'{before} to {after} pA',dt,label,n,13])
 with (w/'additional_controls.csv').open('w',newline='') as f:
  wr=csv.writer(f);wr.writerow(['Study','Condition','Step_ms','Criterion','Cells_meeting_criterion','Cells_tested']);wr.writerows(out)
 print('Verified',len(out),'comparisons')
if __name__=='__main__':report(w.parent)
