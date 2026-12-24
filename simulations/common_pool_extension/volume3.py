from trial import *
def check(args):
 vol,spm=args
 x=initial(.464*(3/5+.2),14.4/vol)
 p=settings('minimal',.8,1.2,vol)
 a,r=run(x,p,15,spm)
 _,ctrl=run(a,p,20,spm)
 p[10]=20
 b,d=run(a,p,10,spm)
 p[10]=0
 _,post=run(b,p,10,spm)
 rec=np.vstack([d[:-1],post])
 t=events(rec[:,0])-10000
 count=counts(d,post)
 print(vol,spm,'max_control',max(r[5000:,0].max(),ctrl[:,0].max()),count,'NSR',rec[:,1].max(),'v',rec[:,0].min(),rec[:,0].max(),flush=True)
 np.savez_compressed(D/f'vol_{vol}_{spm}.npz',trace=rec,events_ms=t,control=ctrl,pre=r)
with ThreadPoolExecutor(6) as pool:list(pool.map(check,[(i,j) for i in [.5,1,2] for j in [100,200]]))
