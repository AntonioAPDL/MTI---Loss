#include <algorithm>
#include <cmath>
#include <random>
#include <vector>
using namespace std;
struct Atom{double x,w;int id;};
struct Fit{
 double l=0,u=0,w=INFINITY,d=INFINITY,lo=0,hi=0;
 void test(double x,double y,double a,double b,double e){
  if(a>e+1e-12||b< -e-1e-12)return;
  double t=max(a,min(0.,b));
  if(y-x<w||(y-x==w&&(x<l||(x==l&&abs(t)<abs(d))))){l=x;u=y;w=y-x;d=t;lo=max(-e,a);hi=min(b,e);}
 }
};
struct Workspace{
 vector<Atom> z;vector<int> ix;vector<double>P,M;
 void solve(int n,double c,double e,double*o,int*diff){
  int m=z.size();P.resize(m+1);M.resize(m+1);ix.resize(n);
  double v=0;
  for(int j=0;j<m;j++){
   auto a=z[j];P[j+1]=P[j]+a.w;M[j+1]=M[j]+a.w*a.x;v+=a.w*a.x*a.x;
   if(a.id>=0)ix[a.id]=j;
  }
  double T=P[m],q=T*c,mu=M[m]/T,s=sqrt(v/T-mu*mu);
  Fit f,g,h;
  int i=0,j=lower_bound(P.begin()+1,P.end(),q-1e-14*T)-P.begin()-1;
  while(i<m && j<m){
   double a=max(P[i],P[j]-q),b=min(P[i+1],P[j+1]-q);
   if(b>a+1e-14*T||(abs(P[i]+q-P[j+1])<1e-14*T&&min(z[i].w,z[j].w)>1e-13*T)){
    double x=z[i].x,y=z[j].x;
    auto disp=[&](double t){return ((M[j]-M[i]+(t+q-P[j])*y-(t-P[i])*x)/q-mu)/s;};
    double A=disp(a),B=disp(b);
    f.test(x,y,A,B,e);g.test(x,y,A,B,0);h.test(x,y,A,B,INFINITY);
   }
   if(P[i+1]<=P[j+1]-q+1e-14*T)++i;else ++j;
  }
  double ans[]={f.l,f.u,f.w,f.d,g.l,g.u,g.w,h.w,double(f.w>h.w),mu,s,f.lo,f.hi};
  copy(ans,ans+13,o);
  if(!diff)return;
  int mass=0,lower=n,hi=n;
  for(int a=0;a<n-1;a++){
   int l=ix[a];if(T-P[l]<q-1e-13*T)break;
   mass=max(mass,a+1);
   while(mass<n && P[ix[mass]+1]-P[l]<q-1e-13*T)++mass;
   if(mass==n)break;
   // moving either endpoint right increases the truncated mean.
   while(lower>mass){
    int r=ix[lower-1]+1;
    if(M[r]-M[l]<(mu-e*s)*(P[r]-P[l])-1e-13*s*T)break;
    --lower;
   }
   while(hi>mass){
    int r=ix[hi-1]+1;
    if(M[r]-M[l]<=(mu+e*s)*(P[r]-P[l])+1e-13*s*T)break;
    --hi;
   }
   int low=max(mass,lower);
   if(low<hi){diff[a*(n+1)+low]++;diff[a*(n+1)+hi]--;}
  }
 }
};
extern "C" void profile(int check,int n,double*x,double*w,double c,double e,double*o,int*D){
 Workspace a;for(int i=0;i<n;i++)a.z.push_back({x[i],w[i],i});a.solve(n,c,e,o,check?D:nullptr);
}
extern "C" double draw(int n,double*x,int B,unsigned long long seed,double alpha,double theta,double c,double e,double*o,int*D){
 mt19937_64 gen(seed),base(seed^0xa6c33d21c92cbf41ULL);
 exponential_distribution<double>E;normal_distribution<double>Z;uniform_real_distribution<double>U;
 gamma_distribution<double>G(alpha>0?alpha:1);
 Workspace a;vector<Atom>obs(n),extra;int K=n*(n+1);double rem=0;
 for(int b=0;b<2*B;b++){
  for(int j=0;j<n;j++)obs[j]={x[j],E(gen),j};
  a.z=obs;a.solve(n,c,e,o+b*13,D+K*(b>=B));
  if(alpha==0)continue;
  double loc=theta+Z(base)/sqrt(n+.01),r=G(base);extra.clear();
  for(int j=0;j<2000&&r>1e-15;j++){
   double w=r*(-expm1(log1p(-U(base))/alpha));r-=w;
   extra.push_back({exp(loc+Z(base)),w,-1});
  }
  rem=max(rem,r);auto lt=[](Atom x,Atom y){return x.x<y.x;};
  sort(extra.begin(),extra.end(),lt);a.z.resize(n+extra.size());
  merge(obs.begin(),obs.end(),extra.begin(),extra.end(),a.z.begin(),lt);
  a.solve(n,c,e,o+(2*B+b)*13,D+K*(2+(b>=B)));
 }
 return rem;
}
