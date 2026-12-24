from trial import *
def change(arg):
 r,spm=arg
 p=params(r);x,_=initial_ref(r,spm)
 outputs=[]
 for bias in [5,10]:
  p[9]=bias
  a,l=run(x,p,30,spm)
  c,s=run(a,p,10,spm)
  q=p.copy();q[10]=20
  b,d=run(a,q,10,spm)
  for post in [5,10]:
   pp=p.copy();pp[9]=post
   _,rec=run(b,pp,10,spm);_,sham=run(c,pp,10,spm)
   res=dict(key=int(r['key']),dt=1/spm,during=bias,after=post,stim_NSR=b[10],sham_NSR=c[10],control_APs=counts(s,sham)[2],**dict(zip(['evoked','every','post','delayed','last_ms'],counts(d,rec))))
   assert res['every']==1
   outputs.append(res)
   if int(r['key'])==3876 and spm==200:np.savez_compressed(D/f'swap_{bias}_{post}.npz',drive=d,rec=rec,sham=sham)
 return outputs
if __name__=='__main__':
 cases=[r['key'] for r in rows(D/'three_hz.csv') if r['arch']=='full' and r['bias']=='5' and r['dormant']=='1']
 assert len(cases)==15
 ls=[(r,spm) for spm in [100,200] for r in cohort() if r['arch']=='full' and r['key'] in cases]
 rs=[]
 with ThreadPoolExecutor(10) as pool:
  for o in pool.map(change,ls):
   rs+=o;print(len(rs),flush=True);write(D/'at_offset.csv',rs)
 r=next(r for r in cohort() if r['key']=='2686')
 write(D/'borderline.csv',[test(r,10,400,initial_ref(r,400))])
