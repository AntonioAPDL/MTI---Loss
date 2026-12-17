#include <random>
#include <cmath>
#include <algorithm>
using namespace std;
// x sorted positive. Candidate grid consists of first h order statistics and m upper endpoints.
// Family 0 BB, 1 DP(1, lognormal), 2 separated tail with threshold 10.
extern "C" void simulate(const double*x,int n,const double*u,int m,int h,int B,unsigned long long seed,int family,double shape,double*post,int*out){
 mt19937_64 gen(seed),extra(seed^0xabc11111ULL);
 exponential_distribution<double>E;normal_distribution<double>Z;
 int nb=lower_bound(x,x+n,10.)-x,k=n-nb;
 double loc=0;for(int i=0;i<n;i++)loc+=log(x[i]);loc/=(n+.01);
 gamma_distribution<double> G1(shape+k),G2(50-shape+nb);
 int len=family==2?nb:n;
 double P[501],M[501],p[100],y[100];
 P[0]=M[0]=0;
 int idx[100];for(int j=0;j<m;j++)idx[j]=upper_bound(x,x+len,u[j])-x;
 for(int b=0;b<2*B;b++){
  double S=0;
  for(int i=0;i<len;i++){
   double w=E(gen);P[i+1]=P[i]+w;M[i+1]=M[i]+w*x[i];S+=w*x[i]*x[i];
  }
  double total=P[len],A=M[len],R=0;
  for(int j=0;j<m;j++){p[j]=P[idx[j]];y[j]=M[idx[j]];}
  if(family==1){
   double r=E(extra),theta=loc+Z(extra)/sqrt(n+.01);total+=r;
   while(r>1.e-15){
    double w=r*(-expm1(-E(extra)));r-=w;
    double v=exp(theta+Z(extra));S+=w*v*v;A+=w*v;
    for(int j=lower_bound(u,u+m,v)-u;j<m;j++){p[j]+=w;y[j]+=w*v;}
    int start=upper_bound(x,x+h,v)-x;
    for(int i=start;i<h;i++){P[i]+=w;M[i]+=w*v;}
   }
  }
  if(family==2){
   double a=G1(extra),z=G2(extra),w=total*a/z;R=a/(a+z);
   double mx=k?min(x[nb],200.):200.;
   double t=k?mx+log1p(generate_canonical<double,53>(extra)*expm1(-k*(mx-10.)))/k:10+190*generate_canonical<double,53>(extra);
   total+=w;A+=w*(t+1);S+=w*(t*t+2*t+2);
   for(int j=0;j<m;j++)if(u[j]>t){
    double f=exp(t-u[j]);p[j]+=w*(1-f);y[j]+=w*((t+1)-(u[j]+1)*f);
   }
  }
  double mu=A/total,sd=sqrt(max(0.,S/total-mu*mu));
  post[3*b]=mu;post[3*b+1]=sd;post[3*b+2]=R;
  int mass=0,ml=m,hi=m;
  for(int i=0;i<h;i++){
   while(mass<m && p[mass]-P[i]<.9*total)mass++;
   if(mass==m)break;
   while(ml>mass && y[ml-1]-M[i]>=(mu-.1*sd)*(p[ml-1]-P[i]))ml--;
   int low=max(ml,mass);
   // first upper beyond the allowed mean moves left as i increases

   while(hi>mass && y[hi-1]-M[i]>(mu+.1*sd)*(p[hi-1]-P[i]))hi--;
   for(int j=low;j<hi;j++)out[((b>=B)*h+i)*m+j]++;
  }
  P[0]=M[0]=0;
 }
}