"""Recompute the paired classifications and AP counts for Table 3 and Figure 11."""
import csv
from pathlib import Path
here=Path(__file__).resolve().parent
def rows(n):
 with (here/'results'/(n+'.csv')).open(encoding='utf8') as f:return list(csv.DictReader(f))
ep={(r['arch'],r['key']):r for r in rows('endpoint_checks')}
au={(r['arch'],r['key']):r for r in rows('adaptive_controls')}
with (here/'paired_exchange/paired_counts.tsv').open(encoding='utf8') as f:
 tab={(r['model'],r['key']):r for r in csv.DictReader(f,delimiter='\t')}
assert len(tab)==687
def counts(a):
 return (len(a),*[sum(int(u[k])>=2 for u in a) for k in ['network_reset','reset','transfer']],sum(int(u['transfer'])>int(u['post']) for u in a))
for ar,n,test in [('minimal','','219 3 5 95 1'),('minus3','_minus3','399 0 0 323 5'),('full','_full','69 16 16 53 50')]:
 group=rows('single_controls'+n)
 assert counts(group)==tuple(map(int,test.split()))
 print(ar,counts(group))
 for u in group:
  k=(ar,u['key']); a=tab[k]
  for col,s in [('post','post_APs'),('network_reset','network_reset_APs'),('reset','combined_reset_APs'),('transfer','transfer_APs')]:assert u[col]==a[s]
  assert ep[k]['control_peak_mV']==a['max_unstimulated_mV']
  assert int(a['control_below_minus20mV'])==(float(ep[k]['control_peak_mV'])< -20.)
  assert int(u['eligible'])==1
 if ar=='full':
  sub=[u for u in group if float(ep[(ar,u['key'])]['control_peak_mV'])< -20.]
  assert counts(sub)==(53,0,0,53,50)
  assert all(ep[ar,u['key']]['one_AP_each_cycle']=='1' for u in sub)
  assert all(int(u['reset'])==0 and int(u['transfer'])>=4 for u in sub)
  assert sum(int(u['delayed'])>=2 for u in sub)==38 and all(int(u['delayed_transfer'])>=2 for u in sub)
  for p in ['coarse_','fine_','']:
   matched=[au[ar,u['key']] for u in sub]
   changes=[int(v[p+'transfer'])-int(v[p+'post']) for v in matched]
   assert sum(v>0 for v in changes)==50 and changes.count(0)==3
with (here/'paired_exchange/voltage_key2667.tsv').open() as f:
 data=list(csv.reader(f,delimiter='\t'))[1:]
assert len(data)==10001
def events(j):
 t=-1e6;count=0
 for a,b in zip(data,data[1:]):
  if float(a[j])<=0<float(b[j]) and float(a[0])-t>=100:
   t=float(a[0]);count+=1
 return count
assert [events(j) for j in range(1,5)]==[5,0,0,30]
print('Figure 11 and Table 3 verified.')
