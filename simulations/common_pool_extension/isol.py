from array_test import *
def iso(v):
 g,pu,k,n=v
 y,tr=prep(g,pu,k,n,100)
 p=settings('full',k,n)
 d=dict(g=g,pu=pu,kr=k,ncx=n,baseline=len(events(tr[5000:,0])))
 for a in [.03,.1,.3,1,10]:
  b=y.copy();b[32]=a
  _,h=run(b,p,5)
  d[str(a)]=len(history(h[:,0],.25))
 print(d,flush=True)
 return d
if __name__=='__main__':
 with ThreadPoolExecutor(6) as pool:
  write(D/'isolated.csv',list(pool.map(iso,[(g,pu,k,n) for g in [.464,.5568,.7424] for pu,k,n in [(12,1.,1.),(19.2,1.4,1.4),(16.8,1.8,1.4),(12,1.4,1.4),(7.2,1.,1.)]])))
