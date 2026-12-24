from trial import *
def fine(r):
 bas=initial_ref(r,200)
 return [test(r,mode,200,bas) for mode in (0,5,10)]
if __name__=='__main__':
 out=[]
 with ThreadPoolExecutor(10) as pool:
  for x in pool.map(fine,[r for r in cohort() if r['arch']=='full']):
   out.extend(x);write(D/'fine_full.csv',out);print(len(out),flush=True)
