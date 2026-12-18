// Pure C++17 opt-in numeric kernel. No RNG, callbacks, fast-math or globals.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <queue>
#include <stdexcept>
#include <string>
#include <vector>
using ld=long double;
static constexpr ld pi=3.141592653589793238462643383279502884L;
static ld Phi(ld z){return .5L*std::erfc(-z/std::sqrt(2.L));}
static ld phi(ld z){return std::isfinite(z)?std::exp(-z*z/2)/std::sqrt(2*pi):0;}
static ld mass(ld a,ld b){return a>=0 ? .5L*(std::erfc(a/std::sqrt(2.L))-std::erfc(b/std::sqrt(2.L))) : Phi(b)-Phi(a);}
static ld normq(ld p){ // Bracketed scalar inverse; no approximate special function.
 ld a=-40,b=40;
 for(int j=0;j<64;++j){ld m=(a+b)/2;ld e=p>.5L?(1-p)-Phi(-m):Phi(m)-p;if(e<0)a=m;else b=m;}
 return (a+b)/2;
}
struct Q{ld x,lo,hi;};
struct Node{Q L,U;ld w,lower,upper;};
struct Cell{ld lower;double a,b;bool operator<(const Cell& o)const{return lower>o.lower;}};
class Solver{
 public:
 int K,domain,certificate;double c;ld mu,sd,tol;int cap;long eval=0,hits=0,prunes=0,quantiles=0,budget_start=0;
 std::vector<ld>w,m,v,s;std::map<double,Node>cache;bool have_mode=false;double u_mode=0;ld root_error=0,mode_error=0;
 Solver(int k,const double*ww,const double*mm,const double*vv,int dd,double cc,double sig,double rel,int budget):K(k),domain(dd),c(cc),sd(sig),tol(rel*sig),cap(budget){
  if(k<1||k>100000||dd<0||dd>1||!(cc>0&&cc<1)||!(sig>0)||!std::isfinite(sig)||!(rel>0)||!std::isfinite(rel)||budget<3)throw std::runtime_error("controls");
  ld total=0;for(int i=0;i<K;++i){if(!std::isfinite(ww[i])||!std::isfinite(mm[i])||!std::isfinite(vv[i])||ww[i]<0||vv[i]<=0)throw std::runtime_error("parameters");total+=ww[i];}
  if(std::abs(total-1)>1e-12L)throw std::runtime_error("weights");
  for(int i=0;i<K;++i)if(ww[i]>0){w.push_back(ww[i]/total);m.push_back(mm[i]);v.push_back(vv[i]);s.push_back(std::sqrt(vv[i]));}
  K=int(w.size());mu=0;
  for(int i=0;i<K;++i)mu+=w[i]*(domain?std::exp(m[i]+v[i]/2):m[i]);
  if(!std::isfinite(mu))throw std::runtime_error("moment overflow");
  bool samev=true,samem=true;ld low=m[0],high=m[0];
  for(int i=0;i<K;++i){samev= samev&&(v[i]==v[0]);samem=samem&&(m[i]==m[0]);low=std::min(low,m[i]);high=std::max(high,m[i]);}
  certificate=K==1?1:((samev&&high-low<2*s[0]-64*std::numeric_limits<ld>::epsilon()*(1+std::abs(high)+std::abs(low)+s[0]))?2:((!domain&&samem)?3:0));
 }
 ld density_part(ld x,int i){
  if(!std::isfinite(x)||(domain&&x<=0))return 0;
  ld z=domain?std::log(x):x;ld a=(z-m[i])/s[i];
  return std::exp(-a*a/2-std::log(s[i])-.5L*std::log(2*pi)-(domain?z:0));
 }
 ld density(ld x){ld f=0;for(int i=0;i<K;++i)f+=w[i]*density_part(x,i);return f;}
 Q quantile(double pp){
  ++quantiles;ld p=pp;
  if(pp==0)return {domain?0:-INFINITY,domain?0:-INFINITY,domain?0:-INFINITY};
  if(pp==1)return {INFINITY,INFINITY,INFINITY};
  if(!(pp>0&&pp<1))throw std::runtime_error("probability");
  ld nq=normq(p),a=INFINITY,b=-INFINITY,z=0;
  for(int i=0;i<K;++i){ld q=m[i]+s[i]*nq;a=std::min(a,q);b=std::max(b,q);z+=w[i]*q;}
  if(K==1){ld x=domain?std::exp(a):a;if(!std::isfinite(x))throw std::runtime_error("quantile overflow");return{x,x,x};}
  auto error=[&](ld t){ld F=0;for(int i=0;i<K;++i)F+=w[i]*Phi((p>.5L?-1:1)*(t-m[i])/s[i]);return p>.5L?(1-p)-F:F-p;};
  bool done=false;
  for(int j=0;j<160;++j){
   ld e=error(z),f=0;for(int i=0;i<K;++i)f+=w[i]*phi((z-m[i])/s[i])/s[i];
   if(e<0)a=z;else b=z;
   ld step=f>0?e/f:INFINITY;
   // Local numerical bracket must pass actual monotone CDF/SF checks.
   ld dz=2e-14L*(1+std::abs(z));
   if(std::abs(step)<dz){ld left=z-dz,right=z+dz;if(error(left)<=0&&error(right)>=0){a=left;b=right;done=true;break;}}
   if(b-a<=2e-14L*(1+std::abs(z))){done=true;break;}
   ld proposal=z-step;z=(proposal>a&&proposal<b&&std::isfinite(proposal))?proposal:(a+b)/2;
  }
  if(!done)throw std::runtime_error("quantile unresolved");
  ld lo=domain?std::exp(a):a,hi=domain?std::exp(b):b;
  if(!std::isfinite(lo)||!std::isfinite(hi))throw std::runtime_error("quantile overflow");
  return {(lo+hi)/2,lo,hi};
 }
 Node node(double u){
  auto it=cache.find(u);if(it!=cache.end()){++hits;return it->second;}
  if(eval-budget_start>=cap)throw std::runtime_error("evaluation budget exhausted");
  Q l=quantile(u),r=quantile(std::min(1.,u+c));Node n{l,r,r.x-l.x,r.lo-l.hi,r.hi-l.lo};cache.emplace(u,n);++eval;return n;
 }
 ld interval(ld L,ld U,int order){
  ld out=0;
  for(int i=0;i<K;++i){
   ld l=domain?(L>0?std::log(L):-INFINITY):L,r=domain?(U>0?std::log(U):-INFINITY):U;
   ld a=(l-m[i])/s[i],b=(r-m[i])/s[i];
   ld q=mass(a,b);
   if(order==1)q=domain?std::exp(m[i]+v[i]/2)*mass(a-s[i],b-s[i]):m[i]*q+s[i]*(phi(a)-phi(b));
   if(order==2){
    if(domain)q=std::exp(2*m[i]+2*v[i])*mass(a-2*s[i],b-2*s[i]);
    else q=(m[i]*m[i]+v[i])*q+2*m[i]*s[i]*(phi(a)-phi(b))+v[i]*((std::isfinite(a)?a*phi(a):0)-(std::isfinite(b)?b*phi(b):0));
   }
   out+=w[i]*q;
  }
  if(!std::isfinite(out))throw std::runtime_error("interval overflow");
  return out;
 }
 ld displacement(double u){Node n=node(u);return interval(n.L.x,n.U.x,1)/c-mu;}
 double root(ld target){
  double a=0,b=1-c;ld da=displacement(a),db=displacement(b);
  if(target<=da)return a;
  if(target>=db)return b;
  double u=(a+b)/2;
  for(int j=0;j<120;++j){ld d=displacement(u)-target;
   if(std::abs(d)<=2e-13L*sd){
    double radius=1e-13;
    for(int k=0;k<8;++k,radius*=.25){
     double left=std::max(a,u-radius),right=std::min(b,u+radius);
     if(left<right&&displacement(left)<=target&&displacement(right)>=target){
      Node A=node(left),B=node(right);ld variation=B.U.hi-A.U.lo+B.L.hi-A.L.lo;
      if(variation<=.05L*tol){root_error=std::max(root_error,variation);return u;}
     }
    }
   }
   if(d<0)a=u;else b=u;
   ld proposal=u-c*d/node(u).w;
   u=proposal>a&&proposal<b&&std::isfinite(proposal)?double(proposal):(a+b)/2;
  }
  throw std::runtime_error("shift unresolved");
 }
 std::pair<ld,ld> bounds(ld a,ld b){
  ld low=0,high=0;
  for(int i=0;i<K;++i){ld va=density_part(a,i),vb=density_part(b,i),mode=domain?std::exp(m[i]-v[i]):m[i];
   ld vm=density_part(std::clamp(mode,a,b),i);low+=w[i]*std::min(va,vb);high+=w[i]*std::max({va,vb,vm});}
  return {low*(1-1e-12L),high*(1+1e-12L)};
 }
 ld bound(double a,double b){
  Node A=node(a),B=node(b);ld lower=std::max(0.L,A.U.lo-B.L.hi);
  auto fl=bounds(A.L.lo,B.L.hi),fu=bounds(A.U.lo,B.U.hi);
  if(fl.first>fu.second){++prunes;return A.lower;}
  if(fl.second<fu.first){++prunes;return B.lower;}
  if(fl.first>0&&fu.first>0){ld dlo=1/fu.second-1/fl.first,dhi=1/fu.first-1/fl.second;
   lower=std::max({lower,A.lower+std::min(0.L,dlo*(b-a)),B.lower-std::max(0.L,dhi*(b-a))});}
  return lower;
 }
 void solve(double eta,double*out){
  if(std::isnan(eta)||eta<0)throw std::runtime_error("allowance");
  budget_start=eval;root_error=0;ld allow=eta*sd;double a=std::isinf(eta)?0:root(-allow),b=std::isinf(eta)?1-c:root(allow),start=a;
  ld best=node(a).upper,gap=0;
  if(a!=b&&certificate){
   if(!have_mode){double l=0,r=1-c;for(int j=0;j<60;++j){double u=(l+r)/2;Node n=node(u);if(density(n.L.x)<density(n.U.x))l=u;else r=u;}u_mode=(l+r)/2;Node A=node(l),B=node(r);mode_error=B.U.hi-A.U.lo+B.L.hi-A.L.lo;have_mode=true;}
   start=std::clamp(u_mode,a,b);Node n=node(start);best=n.upper;gap=std::max(0.L,n.upper-n.lower)+mode_error;
  }else if(a!=b){
   std::priority_queue<Cell>heap;
   for(int j=0;j<=16;++j){double u=a+(b-a)*j/16;Node n=node(u);if(n.upper<best){best=n.upper;start=u;}}
   for(int j=0;j<16;++j){double l=a+(b-a)*j/16,r=a+(b-a)*(j+1)/16;heap.push({bound(l,r),l,r});}
   int count=0;
   while(!heap.empty()&&best-heap.top().lower>.8L*tol&&count<cap){Cell cell=heap.top();heap.pop();if(cell.lower>=best-.8L*tol)continue;
    double mid=(cell.a+cell.b)/2;if(mid==cell.a||mid==cell.b)throw std::runtime_error("cell resolution exhausted");
    Node n=node(mid);if(n.upper<best){best=n.upper;start=mid;}
    heap.push({bound(cell.a,mid),cell.a,mid});heap.push({bound(mid,cell.b),mid,cell.b});++count;
   }
   gap=heap.empty()?tol:std::max(0.L,best-heap.top().lower);
  }
  gap+=root_error;Node n=node(start);ld d=displacement(start),p=interval(n.L.x,n.U.x,0);
  if(!std::isfinite(n.w)||n.w<0||std::abs(d)>allow+1e-8L*sd)throw std::runtime_error("candidate feasibility");
  ld values[]={n.L.x,n.U.x,n.w,start,d,p,gap,ld(eval),ld(hits),ld(prunes),ld(quantiles),ld(certificate),gap<=tol?0.L:1.L,n.upper-n.lower};
  for(int j=0;j<14;++j){out[j]=double(values[j]);if(!std::isfinite(out[j]))throw std::runtime_error("output overflow");}
 }
};
static int error_code(const std::exception& e){
 std::string msg=e.what();if(msg.find("budget")!=std::string::npos)return 4;if(msg.find("overflow")!=std::string::npos)return 5;
 if(msg.find("unresolved")!=std::string::npos||msg.find("feasibility")!=std::string::npos)return 3;
 return 2;
}
extern "C" int mti_path_v1(int K,const double*w,const double*m,const double*v,int domain,double c,double sigma,double tolerance,int cap,int E,const double*eta,double*out){
 try{if(!w||!m||!v||!eta||!out||E<1||E>10000)return 2;Solver solver(K,w,m,v,domain,c,sigma,tolerance,cap);for(int j=0;j<E;++j)solver.solve(eta[j],out+14*j);return 0;}
 catch(const std::exception& e){return error_code(e);}catch(...){return 3;}
}
extern "C" int mti_path_v2(int K,const double*w,const double*m,const double*v,int domain,double c,double sigma,double tolerance,int cap,int E,const double*eta,double*out){
 try{if(!w||!m||!v||!eta||!out||E<1||E>10000)return 2;Solver solver(K,w,m,v,domain,c,sigma,tolerance,cap);for(int j=0;j<E;++j){solver.solve(eta[j],out+16*j);out[16*j+14]=double(solver.root_error);out[16*j+15]=double(solver.mode_error);}return 0;}
 catch(const std::exception& e){return error_code(e);}catch(...){return 3;}
}
extern "C" int mti_queries_v1(int K,const double*w,const double*m,const double*v,int domain,int N,const double*x,double*out){
 try{if(!x||!out||!w||!m||!v||N<1||N>1000000)return 2;Solver solver(K,w,m,v,domain,.9,1,1e-6,65536);
  for(int j=0;j<N;++j){if(std::isnan(x[j]))return 2;ld p=solver.interval(-INFINITY,x[j],0),sf=solver.interval(x[j],INFINITY,0),h=solver.interval(-INFINITY,x[j],1),h2=solver.interval(-INFINITY,x[j],2),f=solver.density(x[j]);
   ld values[]={p,sf,h,h2,f};for(int k=0;k<5;++k){out[5*j+k]=double(values[k]);if(!std::isfinite(out[5*j+k]))return 2;}}
  return 0;}catch(...){return 2;}
}
extern "C" int mti_quantiles_v1(int K,const double*w,const double*m,const double*v,int domain,int N,const double*p,double*out){
 try{if(!p||!out||!w||!m||!v||N<1||N>1000000)return 2;Solver solver(K,w,m,v,domain,.9,1,1e-6,65536);
  for(int j=0;j<N;++j){Q q=solver.quantile(p[j]);ld residual=p[j]>.5?(1-p[j])-solver.interval(q.x,INFINITY,0):solver.interval(-INFINITY,q.x,0)-p[j];
   ld values[]={q.x,q.lo,q.hi,residual};for(int k=0;k<4;++k)out[4*j+k]=double(values[k]);}
  return 0;}catch(...){return 2;}
}
#ifdef MTI_SELF_TEST
int main(){
 double w[]={.4,.6},m[]={-2,2},v[]={.1,.2},eta[]={INFINITY,0,.1},a[42],b[48];
 for(int domain=0;domain<2;++domain){
  int rc=mti_path_v1(2,w,m,v,domain,.9,2.1,1e-6,65536,3,eta,a);if(rc)return rc;
  rc=mti_path_v2(2,w,m,v,domain,.9,2.1,1e-6,65536,3,eta,b);if(rc)return rc;
  for(int j=0;j<3;++j)for(int k=0;k<14;++k)if(a[j*14+k]!=b[j*16+k])return 4;
  double x[]={-INFINITY,0,1,10,INFINITY},q[]={0,1e-300,.5,1-1e-12,1},values[25],quantiles[20];
  if(mti_queries_v1(2,w,m,v,domain,5,x,values))return 5;
  if(mti_quantiles_v1(2,w,m,v,domain,5,q,quantiles))return 6;
  if(mti_path_v2(0,w,m,v,domain,.9,2.1,1e-6,65536,3,eta,b)==0)return 7;
 }
 return 0;
}
#endif
