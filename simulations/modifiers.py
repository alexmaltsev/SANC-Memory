"""Balanced 4x3x3x3 slice of the common-pool grid. Fixed before reading post-stimulus results."""
from cell_batch import *
from itertools import product
import subprocess,sys
def run():
 variants=[
 ('minimum','minimal',{},1.),
 ('NSR_0.5','minimal',{'volume':.5},1.),
 ('NSR_2','minimal',{'volume':2.},1.),
 ('NSR_0.5_equal_total','minimal',{'volume':.5},2.),
 ('NSR_2_equal_total','minimal',{'volume':2.},.5),
 ('If_0.5','minimal',{'gf':.5},1.),
 ('If_1','minimal',{'gf':1},1.),
 ('If_2','minimal',{'gf':2},1.),
 ('IbNa_0.5','minimal',{'bna':.5},1.),
 ('IbNa_1','minimal',{'bna':1},1.),
 ('IbNa_2','minimal',{'bna':2},1.),
 ('IbCa_1','minimal',{'bca':1},1.),
 ('Ist_1','minimal',{'st':1},1.),
 ('three_restored','minimal',{'bna':1.,'bca':1.,'st':1.},1.),
 ('minus3','minus3',{},1.),
 ('full','full',{},1.)]
 # Reuse the exact grid values to avoid numerical changes in matched comparisons.
 a=readx('grid_minimal','input');m=readp('grid_minimal')
 xs=[];ps=[];lab=[]
 for tag,arch,extra,pfactor in variants:
  for gi,ki,ni,pi in product([1,2,3,4],[2,4,6],[2,4,6],[2,4,6]):
   key=1000*gi+100*ki+10*ni+pi
   x=a[key].copy();x[31]*=pfactor
   y=knobs(arch,kr=m[key,0],ncx=m[key,1],**extra)
   xs.append(x);ps.append(y)
   lab.append(dict(variant=tag,key=key,gCaL=x[30],Pup=x[31]*1000,Kr_ratio=y[0],NCX_ratio=y[1],volume=y[8]))
 for arch in ['full','minus3','minimal']:
  for g,bias in [(.2784,0.),(.464,5.),(.464,0.)]:
   for pump in [12.,14.]:
    x=boot(g,pump);y=knobs(arch,bias=bias)
    xs.append(x);ps.append(y)
    lab.append(dict(variant=arch+'_anchor'+str(bias),key=-1,gCaL=x[30],Pup=x[31]*1000,Kr_ratio=y[0],NCX_ratio=y[1],volume=y[8]))
 launch('mod_sham',xs,ps,lab,35)
 parent=readx('mod_sham',15)
 ix=invalid('mod_sham')==0
 p=np.array(ps)[ix];p[:,10]=20.;p[:,11]=4.
 launch('mod_drive',parent[ix],p,[v for i,v in enumerate(lab) if ix[i]],20,drive=10)
if __name__=='__main__':run()
