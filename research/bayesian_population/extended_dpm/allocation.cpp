// Sampler-only acceleration. SciPy's installed Gamma P/Q kernels are passed
// through their checked Cython C API. No replacement MTI numerical engine/RNG.
#include <cmath>
#include <vector>
#include <algorithm>
#include <limits>
using GammaFn=double(*)(double,double,int);

static double lm(double n,double s,double t,double g,const double*p,GammaFn P,GammaFn Q){
  if(n==0)return 0;
  double k=p[0]+n,a=p[1]+n/2,mean=s/n,ss=n<=1?0:t-s*mean;
  if(ss < -128*std::numeric_limits<double>::epsilon()*std::max(1.,std::abs(t)))return NAN;
  double b=p[2]+std::max(0.,ss)/2+p[0]*n*(mean-g)*(mean-g)/(2*k);
  double lo=b/p[4],hi=b/p[3],pl=P(a,lo,0);
  double z=pl<.5?P(a,hi,0)-pl:Q(a,lo,0)-Q(a,hi,0);
  if(!(z>0))return NAN;
  return -n*.5*std::log(2*std::acos(-1.))+.5*std::log(p[0]/k)+p[1]*std::log(p[2])-std::lgamma(p[1])+std::lgamma(a)-a*std::log(b)+std::log(z)-p[6];
}

extern "C" int edpm_sweep(int N,const double*x,int*labels,double*n,double*s,double*t,double g,const double*p,const int*order,const double*u,GammaFn P,GammaFn Q){
  if(N<2||!P||!Q)return 1;
  std::vector<int>ids;std::vector<double>lp;ids.reserve(N);lp.reserve(N);
  for(int a=0;a<N;a++){
    int i=order[a],old=labels[i];if(i<0||i>=N||old<0||old>=N)return 2;
    double y=x[i];n[old]--;s[old]-=y;t[old]-=y*y;
    if(n[old]==0)s[old]=t[old]=0;
    else if(n[old]==1){
      bool found=false;
      for(int k=0;k<N;k++)if(k!=i && labels[k]==old){s[old]=x[k];t[old]=x[k]*x[k];found=true;break;}
      if(!found)return 2;
    }
    ids.clear();lp.clear();int fresh=-1;
    for(int k=0;k<N;k++){if(n[k]>0)ids.push_back(k);else if(fresh<0)fresh=k;}
    if(fresh<0)return 2;
    ids.push_back(fresh);
    double top=-INFINITY;
    for(int k:ids){
      double v=std::log(n[k]>0?n[k]:p[5])+lm(n[k]+1,s[k]+y,t[k]+y*y,g,p,P,Q)-lm(n[k],s[k],t[k],g,p,P,Q);
      if(!std::isfinite(v))return 3;
      lp.push_back(v);top=std::max(top,v);
    }
    double sum=0;for(double &v:lp){v=std::exp(v-top);sum+=v;}
    double threshold=u[a]*sum,acc=0;int chosen=-1;
    for(unsigned k=0;k<ids.size();k++){acc+=lp[k];if(threshold<acc){chosen=ids[k];break;}}
    if(chosen<0)return 4;
    labels[i]=chosen;n[chosen]++;s[chosen]+=y;t[chosen]+=y*y;
  }
  return 0;
}

extern "C" int edpm_split(int N,const double*x,int M,const int*members,int i,int j,double g,const double*p,const double*u,int*sides,double*out,GammaFn P,GammaFn Q){
  if(N<2||i==j||i<0||j<0||i>=N||j>=N)return 1;
  double n[2]={1,1},s[2]={x[i],x[j]},t[2]={x[i]*x[i],x[j]*x[j]},logq=0;
  sides[i]=0;sides[j]=1;
  for(int k=0;k<M;k++){
    int id=members[k];if(id==i||id==j)continue;
    double y=x[id],lp[2];
    for(int a=0;a<2;a++)lp[a]=std::log(n[a])+lm(n[a]+1,s[a]+y,t[a]+y*y,g,p,P,Q)-lm(n[a],s[a],t[a],g,p,P,Q);
    double top=std::max(lp[0],lp[1]);double normal=top+std::log(std::exp(lp[0]-top)+std::exp(lp[1]-top));lp[0]-=normal;lp[1]-=normal;
    if(!std::isfinite(normal))return 3;
    int side=sides[id];if(side<0)side=u[id]>=std::exp(lp[0]);if(side>1)return 2;
    logq+=lp[side];sides[id]=side;n[side]++;s[side]+=y;t[side]+=y*y;
  }
  *out=logq;return 0;
}

extern "C" double edpm_logm(double n,double s,double t,double g,const double*p,GammaFn P,GammaFn Q){return lm(n,s,t,g,p,P,Q);}
