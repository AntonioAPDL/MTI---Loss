#include "engine.cpp"
// Same coefficient and tie arithmetic as Workspace. Reuse breakpoints across allowances.
extern "C" void batch(int n,int B,double*x,double*W,double*eta,double*O){
 vector<double>P(n+1),M(n+1);
 for(int r=0;r<B;r++,W+=n,O+=156){
  Fit f[12];double v=0;
  for(int j=0;j<n;j++){P[j+1]=P[j]+W[j];M[j+1]=M[j]+W[j]*x[j];v+=W[j]*x[j]*x[j];}
  double T=P[n],q=T*.9,mu=M[n]/T,s=sqrt(v/T-mu*mu);
  int i=0,j=lower_bound(P.begin()+1,P.end(),q-1e-14*T)-P.begin()-1;
  while(i<n && j<n){
   double a=max(P[i],P[j]-q),b=min(P[i+1],P[j+1]-q);
   if(b>a+1e-14*T||(abs(P[i]+q-P[j+1])<1e-14*T&&min(W[i],W[j])>1e-13*T)){
    auto disp=[&](double t){return ((M[j]-M[i]+(t+q-P[j])*x[j]-(t-P[i])*x[i])/q-mu)/s;};
    double A=disp(a),D=disp(b);
    for(int k=0;k<12;k++){
     if(x[j]-x[i]>f[k].w)break;
     f[k].test(x[i],x[j],A,D,eta[k]);
    }
   }
   if(P[i+1]<=P[j+1]-q+1e-14*T)++i;else ++j;
  }
  for(int k=0;k<12;k++){
   auto &a=f[k];double z[]={a.l,a.u,a.w,a.d,f[0].l,f[0].u,f[0].w,f[11].w,double(a.w>f[11].w),mu,s,a.lo,a.hi};
   copy(z,z+13,O+13*k);
  }
 }
}
