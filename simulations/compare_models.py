"""Cross-architecture summaries. Rows are deterministic grid points, never independent cells from animals."""
from screen_analysis import *
groups=['minimal','minus3','full']
def summarize_grids():
 all_data={};cases=[];summaries=[]
 for arch in groups:
  res=json.loads(Path(f'results/screen_{arch}.json').read_text())
  src=list(csv.DictReader(open(f'results/screen_{arch}.csv')))
  assert [int(x['key']) for x in src]==list(range(10000))
  positive=[x for x in src if x['response']=='1']
  assert len(positive)==res['response']
  # Classify the reason for numerical exclusion by the first triggered guard.
  xx=readx('sine_'+arch,'end')
  bad=invalid('sine_'+arch)>0
  res['nonpositive_Ca']=np.sum((xx[:,9:13]<=0).any(1)&bad)
  res['voltage_outside']=np.sum(((xx[:,0]<-160.)|(xx[:,0]>100.))&bad)
  res['excluded_after_stimulus_start']=bad.sum()
  res['raw_lower_threshold_agreement_10mV']=sum(int(x['post_AP_minus10'])>=2 for x in positive)
  res['raw_lower_threshold_agreement_20mV']=sum(int(x['post_AP_minus20'])>=2 for x in positive)
  res['n_responders_Evoked20']=sum(int(x['stim_AP'])>=20 for x in positive)
  res['median_post_AP']=float(np.median([int(x['post_AP']) for x in positive])) if positive else None
  res['end_load_greater']=sum(float(x['delta_store'])>0 for x in positive)
  if positive:
   res['pre_voltage_median']=np.median([float(x['pre_min_Vm']) for x in positive])
   res['stim_load_median']=np.median([float(x['end_stim_store']) for x in positive])
   res['matched_load_median']=np.median([float(x['matched_sham_store']) for x in positive])
   res['delta_load_median']=np.median([float(x['delta_store']) for x in positive])
   res['max_post_AP']=max(int(x['post_AP']) for x in positive)
  summaries.append(res)
  all_data[arch]=dict(valid=np.array([x['valid']=='1' and x.get('excluded')!='1' for x in src]),pre=np.array([x['eligible']=='1' for x in src]),activated=np.array([x['excluded']=='0' and int(x['stim_AP'])>=1 for x in src]),response=np.array([x['response']=='1' for x in src]),robust=np.array([x['robust']=='1' for x in src]))
  for j,(var,values) in enumerate([('gCaL',.464),('gKr',.08113973),('NCX',187.5),('Pup',12.)]):
   for k in range(10):
    per=[x for x in src if (int(x['key'])//(10**(3-j)))%10==k]
    assert len(per)==1000
    cases.append(dict(model=arch,variable=var,scale=(k+1)/5,value=round((k+1)*values/5,9),grid=len(per),
     quiet=sum(x['eligible']=='1' for x in per),excluded=sum(x['excluded']=='1' for x in per),
     activated=sum(x['excluded']=='0' and int(x['stim_AP'])>=1 for x in per),memory=sum(x['response']=='1' for x in per),
     strong=sum(x['robust']=='1' for x in per),transient=sum(x['transient']=='1' for x in per)))
 pairs=[]
 for i in range(len(groups)):
  for j in range(i+1,len(groups)):
   x,y=groups[i],groups[j]
   a,b=all_data[x],all_data[y]
   keep=a['activated']&b['activated']
   pairs.append(dict(model1=x,model2=y,both_activated_and_quiet=keep.sum(),both_respond=(a['response']&b['response']).sum(),response_model1_only=(keep&a['response']&~b['response']).sum(),
          response_model2_only=(keep&b['response']&~a['response']).sum(),responses1_lost_eligibility_2=(a['response']&~b['pre']).sum(),
          responses2_lost_eligibility_1=(b['response']&~a['pre']).sum()))
 write('results/parameter_summary.csv',cases);write('results/architecture_pairs.csv',pairs)
 dump('results/architecture_summary.json',summaries)
 for z in summaries:print(z)
 print(pairs)
if __name__=='__main__':summarize_grids()
