from array_test import *
def profile(k):
 name,N,F,g,d,offset,spm,full=k
 q=protocol(spec(N,F,g,d,.5568,12,1.4,1.4),spm=spm,save=name,full=full,offset=offset,extra=True)
 print(name,[q[tag+'_min'] for tag in ['normal_pre','normal','no_pump_pre','no_pump','normal_wash','no_pump_wash','restored','acute','sham']],q['disconnected_fc'],q['disconnected_dc'],q['isolated_fc'],flush=True)
 return dict(name=name,full=int(full),**q)
if __name__=='__main__':
 pool=ThreadPoolExecutor(6)
 rs=[]
 ls=[('square',5,3,.6,.1,0,200,False),('strong',5,3,.6,10,0,200,False),('quarter',5,3,.6,.1,.075,200,False),('middle',5,3,.6,.1,.15,200,False),('late',5,3,.6,.1,.225,200,False),('map',5,3,.6,.1,0,200,True),('finer',5,3,.6,.1,0,400,False)]
 for q in pool.map(profile,ls):
  rs.append(q);write(D/'confirm.csv',rs)
