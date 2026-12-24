// Reproduce the seven branches of the selected cell using the same equations on a CPU.
// Generated headers are supplied by one_cell.py. The archived CUDA file stays untouched.
#define _USE_MATH_DEFINES
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
using namespace std;
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
struct Parameters { double kr,ncx,other,cat,gf,bna,bca,st,volume,bias,amplitude,freq; };
using Cell=array<double,33>;
#include "build/one_cell.h"
constexpr int per_ms=100, sec=1000*per_ms, phase=10*sec;
constexpr double dt=1./per_ms;
double current(int j){return 20.*sin((2.*M_PI/1000.*4.)*(j*dt));}
inline void advance(Cell& x,double injection=0,const Parameters& prm=settings){
 int problem=0;
 x[29]=-injection;
 step_cell(x.data(),dt,0.,problem,prm);
 if(problem||x[0]<-160.||x[0]>100.||x[9]<=0.||x[10]<=0.||x[11]<=0.||x[12]<=0.) throw runtime_error("Numerical guard");
}
int main(){
 Cell x=start_values;
 for(int j=0;j<5*sec;j++) advance(x);
 // Control, sine, pump off, complete reset, reciprocal transfer, network reset, junctional reset.
 array<Cell,7> arms;
 arms.fill(x);
 ofstream out("build/one_cell.csv");
 out<<"time_s,drive_pA";
 for(const auto* suff:{"_mV","_CaNSR_mM"})
  for(const auto* arm:{"control","sine","uptake_off","reset_SR","transfer_SR","reset_nsr","reset_jsr"})out<<","<<arm<<suff;
 out<<"\n"<<setprecision(14);
 for(int t=0;t<=3*phase;t++){
  if(t==phase)arms[2][31]=0.;
  if(t==2*phase){
   for(int k:{5,9,10}){
    arms[3][k]=arms[0][k];arms[4][k]=arms[1][k];
    if(k==10)arms[5][k]=arms[0][k];else arms[6][k]=arms[0][k];
   }
  }
  double i=(t>=phase&&t<2*phase)?current(t-phase):0.;
  if(t%per_ms==0){
   out<<double(t)/sec<<','<<i;
   for(int k:{0,10})for(const auto& cell:arms)out<<','<<cell[k];
   out<<'\n';
  }
  if(t==3*phase)break;
  if(t<phase){
   advance(arms[0]);
   arms.fill(arms[0]);
  }else if(t<2*phase){
   advance(arms[0]);advance(arms[1],i);advance(arms[2],i);
   arms[3]=arms[5]=arms[6]=arms[1];arms[4]=arms[0];
  }else{
   for(auto& cell:arms)advance(cell);
  }
 }
 out.close();
 if(!out)return 1;
 // Half and double network SR volume, adjusting Pup inversely from the start.
 array<Cell,2> resized{start_values,start_values};
 array<Parameters,2> par{settings,settings};
 for(int k=0;k<2;k++){
  par[k].volume=k==0?.5:2.;
  resized[k][31]/=par[k].volume;
 }
 ofstream sizeout("build/one_cell_volume.csv");
 sizeout<<"time_s,V0.5_mV,V2_mV,V0.5_mM,V2_mM\n"<<setprecision(15);
 for(int j=-5*sec;j<=3*phase;j++){
  if(j>=0 && j%per_ms==0)
   sizeout<<double(j)/sec<<','<<resized[0][0]<<','<<resized[1][0]<<','<<resized[0][10]<<','<<resized[1][10]<<'\n';
  if(j==3*phase)break;
  double a=(j>=phase&&j<2*phase)?current(j-phase):0.;
  for(int k=0;k<2;k++)advance(resized[k],a,par[k]);
 }
 sizeout.close();
 return sizeout?0:1;
}
