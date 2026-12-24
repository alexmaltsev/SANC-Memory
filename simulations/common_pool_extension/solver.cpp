#define _USE_MATH_DEFINES
#include <cmath>
#include <algorithm>
#include <vector>
using namespace std;
struct Parameters {double kr,ncx,other,cat,gf,bna,bca,st,volume,bias,amplitude,freq;};
#include "step.h"
extern "C" __declspec(dllexport) int solve(int n,double* state,Parameters* ps,int* neigh,double coef,int spm,int ms,double* out) {
 const double step=1./spm;
 vector<double> volts(n);
 int bad=0;
 for(int j=0;j<=ms*spm;j++){
   for(int i=0;i<n;i++)volts[i]=state[33*i];
   if(j%spm==0){
    for(int i=0;i<n;i++){
      *out++=volts[i];*out++=state[33*i+10];*out++=state[33*i+9];
    }
   }
   if(j==ms*spm)break;
   for(int i=0;i<n;i++){
     double *x=state+33*i;const auto &p=ps[i];
     x[29]=p.bias;
     if(p.amplitude!=0)x[29]-=p.amplitude*sin((2.*M_PI/1000.*p.freq)*(j*step));
     double dv=0;
     if(coef!=0){for(int k=0;k<4;k++){int u=neigh[4*i+k];if(u>=0)dv+=volts[u]-volts[i];}}
     step_cell(x,step,dv*coef,bad,p);
     if(bad||!(x[9]>0&&x[10]>0&&x[11]>0&&x[12]>0&&x[0]>=-160&&x[0]<=100))return j+1;
   }
 }
 for(int i=0;i<n;i++){
    state[33*i+29]=ps[i].bias;
    double sum=0;
    for(int k=0;k<33;k++)if(!isfinite(state[33*i+k]))return -1;
    for(int k=25;k<29;k++)sum+=state[33*i+k];
    if(abs(sum-1)>1.e-7)return -2;
 }
 return 0;
}