"""Single-cell runs for the model comparison. Same common-pool equations as the sheet.
x and p are in cell-major order on host. State is transposed on device."""
from prepare import *
import csv,subprocess,sys
pnames=['kr','ncx','other','cat','gf','bna','bca','st','volume','bias','amplitude','freq']
def boot(g=.464,p=12.,s=1.):
 x=x0.copy();x[30]=g;x[31]=p/1000.
 if s is not None:
  x[9]=x[10]=s;x[5]=.534*s/(.445+.534*s)
 return x
def knobs(model='full',**fields):
 v=np.array([1.]*9+[0.,0.,4.])
 if model=='minus3': v[5:8]=0
 elif model=='minimal':v[2:8]=0
 elif model=='minimal_If':v[2:8]=0;v[4]=1
 elif model!='full':raise ValueError(model)
 for key,value in fields.items(): v[pnames.index(key)]=value
 return v
def path(name):return ROOT/'runs'/name
def launch(name,x,p,labels,dur,drive=0,us=10,rec=1000):
 work=path(name);work.mkdir(exist_ok=True,parents=True)
 n=len(x);x=np.asarray(x,dtype='<f8');p=np.asarray(p,dtype='<f8')
 assert 0<n<=60000 and x.shape==(n,33) and p.shape==(n,12) and len(labels)==n
 assert np.isfinite(x).all() and np.isfinite(p).all() and (x[:,32]==0.).all()
 assert np.max(np.abs(x[:,25:29].sum(1)-1))<1e-7
 assert np.min(x[:,9:13])>0
 xb=np.ascontiguousarray(x.T);xhash=hashlib.sha256(xb).hexdigest(); phash=hashlib.sha256(np.ascontiguousarray(p)).hexdigest()
 cfg=dict(n=n,seconds=dur,stim_s=drive,step_us=us,record_us=rec,slots=slots,pnames=pnames,sha256_x=xhash,sha256_p=phash,source=H)
 if (work/'end.bin').exists():
  assert json.loads((work/'run.json').read_text())==cfg
  print(name,'already run',n,flush=True);return
 xb.tofile(work/'input.bin');p.tofile(work/'stim.bin')
 (work/'params.txt').write_text(f'{n} {dur} {us} {drive} {rec}\n')
 (work/'run.json').write_text(json.dumps(cfg,indent=2)+'\n')
 with open(work/'cases.csv','w',newline='') as stream:
  w=csv.DictWriter(stream,fieldnames=list(labels[0]));w.writeheader();w.writerows(labels)
 print(name,n,'cells for',dur,'s, drive',drive,flush=True)
 with open(work/'run.log','w') as f:
  subprocess.run([str(Path('build/cells.exe').resolve()),name],check=True,stdout=f,stderr=subprocess.STDOUT)
 print('Finished',name,flush=True)
def config(name):return json.loads((path(name)/'run.json').read_text())
def readx(name,t):
 n=config(name)['n']
 return np.fromfile(path(name)/((f'snapshot{t}' if isinstance(t,int) else t)+'.bin'),'<f8').reshape(33,n).T.copy()
def readp(name):return np.fromfile(path(name)/'stim.bin','<f8').reshape(-1,len(pnames))
def readcases(name):
 with open(path(name)/'cases.csv') as stream:return list(csv.DictReader(stream))
def invalid(name):return np.fromfile(path(name)/'errors.bin','<i4')
def eachsec(name,kind='vm'):
 cfg=config(name)
 for i in range(cfg['seconds']):
  z=np.fromfile(path(name)/(kind+str(i)+'.bin'),'<f4')
  yield z.reshape(-1,cfg['n']) if kind=='vm' else z.reshape(-1,3,cfg['n'])
def screen(arch):
 name='grid_'+arch
 g,kr,ncx,pup=np.indices((10,10,10,10)).reshape(4,-1)/5.+.2
 n=len(g)
 x=np.tile(boot(),(n,1));x[:,30]=.464*g;x[:,31]=.012*pup
 p=np.tile(knobs(arch),(n,1));p[:,0]=kr;p[:,1]=ncx
 lab=[dict(key=i,arch=arch,gCaL=x[i,30],Pup=x[i,31]*1000,Kr_ratio=kr[i],NCX_ratio=ncx[i]) for i in range(n)]
 launch(name,x,p,lab,35)
 # The first 5 s are discarded, the next 10 s are the pre-stimulus
 # interval, and the last 20 s serve as the time-matched no-stimulus control.
 hi=np.full((35,n),np.nan)
 for k,v in enumerate(eachsec(name)):
  hi[k]=np.max(v,axis=0)
 valid=(invalid(name)==0)&np.isfinite(hi).all(0)
 assert valid.sum()>.8*n
 silent=valid&(hi[5:,:].max(axis=0)<0.)
 np.savez_compressed(path(name)/'selection.npz',maxima=hi,valid=valid,silent=silent)
 tested=np.where(silent)[0]
 print(name,'valid',valid.sum(),'silent',len(tested),flush=True)
 if tested.size:
  d=p[tested].copy();d[:,10]=20.;d[:,11]=4.
  launch('sine_'+arch,readx(name,15)[tested],d,[lab[i] for i in tested],20,drive=10)
def benchmark():
 # Compare full model to the independent production run in isolation before
 # varying model architecture. No background channels are altered here.
 base=Path('reference/frontiers_iso')
 x=np.fromfile(base/'states.bin','<f8').reshape(-1,33)
 launch('cell_validation',x,np.tile(knobs(),(len(x),1)),[dict(i=i) for i in range(len(x))],1,us=5,rec=500)
 v=next(eachsec('cell_validation'))
 ref=np.fromfile(base/'voltage.bin','<f4').reshape(v.shape)
 err=float(abs(v-ref).max())
 print('validation',err,flush=True)
 assert err<1.e-4
 (Path('checks')/'cell_validation.json').write_text(json.dumps(dict(n=len(x),timepoints=len(v),max_error_mV=err)))
if __name__=='__main__':
 args=sys.argv[1:]
 if not args or any(a not in ('validation','minimal','minus3','full') for a in args):
  print('Usage: python -B cell_batch.py [validation] minimal minus3 full')
  print('Run validation to compare 2,500 isolated cells with the reference traces. See GRID.md.')
  sys.exit(0 if args==['--help'] else 2)
 if 'validation' in args and not all(Path('reference/frontiers_iso',n).is_file() for n in ['states.bin','voltage.bin']):
  sys.exit('Reference files not found in reference/frontiers_iso. Check the checkout with verify_files.py.')
 for a in args:
  if a=='validation':benchmark()
  else:screen(a)
