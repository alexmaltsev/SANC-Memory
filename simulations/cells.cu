// Matched tissues of the 2009 common-pool model. One synchronized block per sheet.
// Batch input contains 33 x n x 625 values, in order of original vectorAdd.cu.
#include <cuda_runtime.h>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <vector>
#include <algorithm>
#include <chrono>
#include <string>
#include <cstdlib>
#include <iomanip>
using namespace std;
#define M_PI 3.14159265358979323846
struct Parameters { double kr,ncx,other,cat,gf,bna,bca,st,volume,bias,amplitude,freq; };
static_assert(sizeof(Parameters)==12*sizeof(double),"layout");
#include "build/cells.cuh"
#define CK(expr) do{cudaError_t status=(expr);if(status!=cudaSuccess){cerr<<"Line "<<__LINE__<<" "<<cudaGetErrorString(status)<<endl;exit(2);}}while(0)
constexpr int L=25,P=L*L;
constexpr double coef=1.e3*16*M_PI/(1.e4*32*70);
using Clock=chrono::steady_clock;
double seconds(Clock::time_point t){return chrono::duration<double>(Clock::now()-t).count();}
template<class T>T* allocate(size_t n){T* p=nullptr;CK(cudaMalloc(&p,n*sizeof(T)));CK(cudaMemset(p,0,sizeof(T)*n));return p;}
template<class T>void dump(string path,T* p,size_t n){
 vector<T> values(n);CK(cudaMemcpy(values.data(),p,n*sizeof(T),cudaMemcpyDeviceToHost));
 ofstream out(path,ios::binary);out.write((char*)values.data(),n*sizeof(T));out.close();if(!out)exit(4);
}
double* input(string path,size_t n){
 vector<double> h(n); ifstream f(path,ios::binary);f.read((char*)h.data(),n*sizeof(double)); if(!f||f.peek()!=EOF)exit(7);
 double* d=allocate<double>(n);CK(cudaMemcpy(d,h.data(),n*sizeof(double),cudaMemcpyHostToDevice));return d;
}
__device__ __forceinline__ double devuniform(unsigned long long t){
 // SplitMix64, order-independent for each time/cell/seed triple.
 t+=0x9e3779b97f4a7c15ULL;t=(t^(t>>30))*0xbf58476d1ce4e5b9ULL;t=(t^(t>>27))*0x94d049bb133111ebULL;
 t^=t>>31;return (t>>11)*0x1.0p-53;
}

__global__ void evolve(double* state,const Parameters* prm,float* vm,float* calcium,int begin,
                       int end,int spm,double dt,int *errors,int n,int pulse_end,int sample_us){
 int id=blockIdx.x*blockDim.x+threadIdx.x;
 if(id>=n)return;
 Parameters p=prm[id];
 double x[33];
 #pragma unroll
 for(int i=0;i<33;i++)x[i]=state[i*n+id];
 int flags=errors[id];
 if(flags)return;
 int fault=0; int per_sec=1000*spm;
 #pragma unroll 1
 for(int j=begin;j<end;j++){
  const int tick=j%per_sec;
  if(tick%sample_us==0)vm[(tick/sample_us)*n+id]=(float)x[0];
  if(tick%(10*spm)==0){
    int i=tick/(10*spm);
    calcium[(3*i)*n+id]=(float)x[10];
    calcium[(3*i+1)*n+id]=(float)x[9];
    calcium[(3*i+2)*n+id]=(float)x[12];
  }
  x[29]=p.bias;
  if(j<pulse_end && p.amplitude!=0.) x[29]-=p.amplitude*sin((2.*M_PI/1000.*p.freq)*(j*dt));
  step_cell(x,dt,0.,fault,p);
  if(fault || x[9]<=0 || x[10]<=0 || x[11]<=0 || x[12]<=0 || x[0]<-160. || x[0]>100.){
    flags=fault?1:2; break;
  }
 }
 if(end>=pulse_end)x[29]=p.bias;
 #pragma unroll
 for(int k=0;k<33;k++){state[k*n+id]=x[k]; if(!isfinite(x[k]))flags=3;}
 errors[id]=flags;
}
int main(int argc,char**argv){
 if(argc!=2)return 1;
 string folder=string("runs/")+argv[1]+"/";
 int n=0,dur=0,us=0,pulse_seconds=0,rec_us=0;
 ifstream cfg(folder+"params.txt");cfg>>n>>dur>>us>>pulse_seconds>>rec_us;
 if(!cfg||n<1||n>60000||us<=0||dur<1||dur>120||1000%us||rec_us%us||1000000%rec_us||pulse_seconds>dur)return 3;
 cudaDeviceProp dp;CK(cudaGetDeviceProperties(&dp,0));
 int spm=1000/us,steps=spm*1000,nframe=1000000/rec_us;
 double dt=us*.001;
 cout<<dp.name<<" runtime="<<CUDART_VERSION<<" ; n="<<n<<" dt_ms="<<dt<<" sample_us="<<rec_us<<" drive_s="<<pulse_seconds<<" total_s="<<dur<<endl;
 auto state=input(folder+"input.bin",size_t(n)*33);
 auto param=reinterpret_cast<Parameters*>(input(folder+"stim.bin",size_t(n)*12));
 auto err=allocate<int>(n);
 auto vm=allocate<float>(size_t(n)*nframe);
 auto ca=allocate<float>(size_t(n)*300);
 int lo,hi;CK(cudaDeviceGetStreamPriorityRange(&lo,&hi));cudaStream_t stream;
 CK(cudaStreamCreateWithPriority(&stream,cudaStreamNonBlocking,lo));
 auto st=Clock::now();
 int chunk=n<=512?4000:(n<=4096?1000:400);
 for(int sec=0;sec<dur;sec++){
  CK(cudaMemsetAsync(vm,0xff,n*nframe*sizeof(float),stream));
  CK(cudaMemsetAsync(ca,0xff,n*300*sizeof(float),stream));
  auto t=Clock::now();
  int group=0;
  for(int offset=0;offset<steps;offset+=chunk){
   int a=sec*steps+offset;
   evolve<<<(n+63)/64,64,0,stream>>>(state,param,vm,ca,a,min(a+chunk,(sec+1)*steps),spm,dt,err,n,pulse_seconds*steps,rec_us/us);
   CK(cudaGetLastError());
   if(++group%12==0)CK(cudaStreamSynchronize(stream));
  }
  CK(cudaStreamSynchronize(stream)); vector<int> e(n);
  CK(cudaMemcpy(e.data(),err,n*sizeof(int),cudaMemcpyDeviceToHost));
  int fail=0;for(int v:e)fail+=(v!=0);
  dump(folder+"vm"+to_string(sec)+".bin",vm,size_t(n)*nframe);
  dump(folder+"ca"+to_string(sec)+".bin",ca,size_t(n)*300);
  if(sec+1==pulse_seconds||(sec+1)%5==0)dump(folder+"snapshot"+to_string(sec+1)+".bin",state,size_t(33)*n);
  cout<<sec+1<<" of "<<dur<<" s | excluded "<<fail<<" | sec_wall "<<seconds(t)<<" | wall "<<seconds(st)<<endl;
 }
 dump(folder+"end.bin",state,size_t(33)*n);
 dump(folder+"errors.bin",err,n);
 cout<<"complete_s "<<seconds(st)<<endl;
 return 0;
}
