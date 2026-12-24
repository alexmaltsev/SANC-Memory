from array_test import *
def run2(arg):
 i,(g,d)=arg
 z=protocol(spec(7,5,g,d,.464,12,1,1),spm=200,save='native'+str(i),extra=True)
 print(i,z['normal_min'],z['no_pump_pre_min'],z['no_pump_min'],z['isolated_fc'],z['restored_max'],z['disconnected_dc'],flush=True)
 return dict(case=i,**z)
if __name__=='__main__':
 with ThreadPoolExecutor(4) as pool:
  write(D/'second.csv',list(pool.map(run2,enumerate([(.6,.1),(1.,.1),(.6,10),(.6,.125)]))))
