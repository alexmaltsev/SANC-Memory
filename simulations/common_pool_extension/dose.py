from array_test import *
def work(setup):
 spm,N,F,fg,fp,fk,fn=setup
 rad,adj,ref=grid(N);fc=rad<=F//2
 p=np.array([settings('full',fk,fn) if h else settings('full',1.4,1.4) for h in fc])
 y,tr=prep(fg,fp,fk,fn,spm);z,d=prep(.27840000000000004,21.6,1.4,1.4,spm)
 rr,control=run(z,settings('full',1.4,1.4),10,spm)
 assert max(d[5000:,0].max(),control[:,0].max())<0
 start,pre=run(np.where(fc[:,None],y,z),p,10,spm,adj,.6/32)
 np.savez_compressed(D/f'isolation_{N}.npz',FC=tr,DC=d,control=control)
 out=[];save={}
 for dose in [.0,.05,.075,.1,.125,.15,.2,.3,1,10]:
  for tag in ['control','restored','network','isolated']:
   x=start.copy();x[fc,32]=dose
   if tag=='isolated':x[fc,:]=y;x[fc,32]=dose;x[~fc,:]=rr
   for ix in ([5,9,10] if tag=='restored' else [10] if tag=='network' else []):x[~fc,ix]=rr[ix]
   c,trace=run(x,p,4,spm,adj,0 if tag=='isolated' else .6/32)
   if dose in (.1,10):
    save[tag+'_'+str(dose)]=trace
   counts=[]
   for i in range(len(fc)):
    prefix=pre[:-1,i,0] if tag!='isolated' else (tr[:-1,0] if fc[i] else control[:-1,0])
    t=events(np.r_[prefix,trace[:,i,0]])-len(prefix)
    counts.append([sum(t>=0),sum(t>=250)])
   a=np.array(counts)[ref];f=fc[ref]
   out.append(dict(N=N,F=F,dt=1/spm,ach=dose,arm=tag,FC_min=a[f,0].min(),FC_max=a[f,0].max(),DC_min=a[~f,0].min(),DC_max=a[~f,0].max(),FC_after250_max=a[f,1].max(),DC_after250_max=a[~f,1].max()))
   print(out[-1],flush=True)
   write(D/f'dose_{N}.csv',out)
 np.savez_compressed(D/f'dose_{N}.npz',**save)
if __name__=='__main__':
 with ThreadPoolExecutor(2) as pool:list(pool.map(work,[(200,5,3,.5568,12,1.4,1.4),(200,7,5,.464,12,1.,1.)]))
