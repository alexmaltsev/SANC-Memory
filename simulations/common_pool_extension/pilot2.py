from array_test import *
if __name__=='__main__':
 ls=[spec(N,F,g,ach,fg,pu,k,n,dg,dp,dk,dn) for N,F in [(5,3),(7,5),(7,3)] for dg,dp,dk,dn in [(.2784,21.6,1.4,1.4),(.3712,16.8,1.8,1.4)] for fg,pu,k,n,ach in [(.464,12,1,1,.1),(.464,16.8,1.8,1.4,.03),(.5568,12,1.4,1.4,.1),(.464,19.2,1.4,1.4,.15)] for g in [.3,.6,1.,2.]]
 screening(ls,'pilot2',10)
