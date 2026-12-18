#include "/home/jaguir26/projects/interval-coverage/MTI-Jerez/repos/MTI-STAGE16/run16/engine.cpp"
#include <cassert>
int main(){double x[]={0,.1,.3,.7,1},w[]={.1,.2,.3,.2,.2},o[13];int D[5]={};for(double c:{.5,.9})for(double e:{0.,.1,.5}){profile(0,5,x,w,c,e,o,D);for(int j=0;j<13;j++)assert(std::isfinite(o[j]));}return 0;}
