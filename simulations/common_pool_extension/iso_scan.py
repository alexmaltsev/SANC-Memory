from isotrial import *
def simple(args):
 frac,mode,spm=args
 r=next(x for x in cohort() if x['key']=='2667')
 r['frac']=frac
 p=params(r);x,pre=initial_ref(r,spm)
 if not mode:x[30]=float(r['gCaL'])
 p[9]=mode
 a,l=run(x,p,30,spm)
 c,s=run(a,p,10,spm);_,sh=run(c,p,10,spm)
 m=max(l[-10001:,0].max(),s[:,0].max(),sh[:,0].max())
 q=p.copy();q[10]=20
 b,d=run(a,q,10,spm);_,rec=run(b,p,10,spm)
 output=dict(frac=frac,bias=mode,dt=1/spm,reference_AP=len(events(pre[:,0])),max_control_mV=m,dormant=int(m<0),control_AP=len(events(np.r_[l[-10001:-1,0],s[:-1,0],sh[:,0]])),sham_NSR=c[10],stim_NSR=b[10],**dict(zip(['evoked','every','post','delayed','last_ms'],counts(d,rec))))
 c1=b.copy();c1[10]=c[10];_,reset=run(c1,p,10,spm)
 output['reset_nsr']=counts(d,reset)[2]
 return output
if __name__=='__main__':
 ls=[(i/10,j,100) for i in range(11) for j in [0,5,10]]
 rs=[]
 with ThreadPoolExecutor(6) as pool:
  for r in pool.map(simple,ls):
   print(r,flush=True);rs.append(r);write(D/'isoforms.csv',rs)
