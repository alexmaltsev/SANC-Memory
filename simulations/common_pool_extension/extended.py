from trial import *
def more(arg):
 key,mode,vol,hz,spm=arg
 if key==4444:
  r=dict(arch='full',key=4444,Pup=12,gCaL=.2784,kr=1,ncx=1)
 else:r=next(q for q in cohort() if int(q['key'])==key)
 p=params(r);p[8]=vol
 x,pre=run(initial(.464,float(r['Pup'])/vol),p,35,spm)
 pre=pre[-10001:]
 if not mode:x[30]=float(r['gCaL'])
 p[9]=mode;p[11]=hz
 a,l=run(x,p,30,spm);c,s=run(a,p,10,spm);_,sh=run(c,p,40,spm)
 m=max(l[-10001:,0].max(),s[:,0].max(),sh[:,0].max())
 q=p.copy();q[10]=20.
 b,d=run(a,q,10,spm);_,rec=run(b,p,40,spm)
 output=dict(arch=r['arch'],key=key,mode=mode,volume=vol,Hz=hz,dt=1/spm,reference_AP=len(events(pre[:,0])),max_control_mV=m,dormant=int(m<0),control_AP=len(events(np.r_[l[-10001:-1,0],s[:-1,0],sh[:,0]])),sham_NSR=c[10],stim_NSR=b[10],**dict(zip(['evoked','every','post','delayed','last_ms'],counts(d,rec,hz))))
 rt=events(np.r_[d[:-1,0],rec[:,0]])-10000
 output.update(after10=sum(rt>=10000),after30=sum(rt>=30000),last40=max(rt,default=-1))
 def branch(y,other,k,before):
  z=y.copy();z[k]=other[k];_,v=run(z,p,10,spm)
  return v,counts(before,v,hz)[2]
 n,output['reset_nsr']=branch(b,c,[10],d)
 reset,output['reset_both']=branch(b,c,[5,9,10],d)
 transfer,output['transfer']=branch(c,b,[5,9,10],s)
 o=a.copy();o[31]=0
 ob,od=run(o,q,10,spm);_,orec=run(ob,p,10,spm)
 output['off_evoked'],output['off_every'],output['off_post']=counts(od,orec,hz)[:3]
 np.savez_compressed(D/f"extended_{key}_{mode}_{vol}_{hz}_{spm}.npz",pre=pre,lower=l,sham=s,sham_post=sh,drive=d,post=rec,reset_nsr=n,reset_both=reset,transfer=transfer,off_drive=od,off_post=orec)
 print(arg,output['dormant'],output['evoked'],output['post'],output['after30'],output['reset_nsr'],flush=True)
 return output
if __name__=='__main__':
 args=[(key,mode,1,3,200) for key,mode in [(2667,0),(2667,5),(2667,10),(3355,0),(3089,0),(3876,5),(2575,10),(4444,5),(4444,10),(3896,5)]]
 args+=[(3355,0,v,3,200) for v in [.5,2]]+[(key,0,1,4,100) for key in [3355,3089,2667]]
 with ThreadPoolExecutor(5) as pool:
  rs=[]
  for r in pool.map(more,args):
   rs.append(r);write(D/'extended.csv',rs)
