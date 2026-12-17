// C++ broad seed finder. Integrate in each Levi-Civita chart from a
// symmetry hit backwards to the first neck, intersect the two loci.
#include "lc.cpp"
#include <cstdio>
#include <vector>
#include <algorithm>
#include <cstdlib>
using namespace std;
U rk(U x,double c,double m,double h){
 U a=x.f(c,m),b=x.add(a,h/2).f(c,m),d=x.add(b,h/2).f(c,m),e=x.add(d,h).f(c,m);
 return x.add(a,h/6).add(b,h/3).add(d,h/3).add(e,h/6);
}
double pos(U z){return z.a*z.a-z.b*z.b;}
double col(double m,int j){
 double lo=j==0?-2:j==1?0:1,hi=j==0?0:j==1?1:3;
 for(int i=0;i<56;i++){
  double x=(lo+hi)/2;
  double g=x-m-(1-m)/(x*abs(x))-m/((x-1)*abs(x-1));
  if(g>0)hi=x;else lo=x;
 }
 return (lo+hi)*.5;
}
double pot(double m,double x){return (x-m)*(x-m)+2*(1-m)/abs(x)+2*m/abs(x-1);}
struct loc{int k=0;double y,w,t;};
loc leg(double m,double c,double l,double x3,int kind,double r){
 double x=kind?r*r:-r*r,h=-.035;
 double b2=(pot(m,x)-c)*r*r/4;
 if(b2<=0)return {};
 U z=kind?U{r,0,0,sqrt(b2)*(kind==1?1:-1),0}:U{0,r,-sqrt(b2),0,0};
 int k=kind?0:1;
 for(int j=0;j<1060;j++){
  U u=rk(z,c,m,h);
  if(pos(u)<x3||u.a*u.a+u.b*u.b>1.2)return {};
  if(z.a*u.a<0){
   if(z.b*z.p>=0)return {};
   k+=2;
  }
  if(pos(u)>l){
   if(!k||k>10)return {};
   double dt=h*(l-pos(z))/(pos(u)-pos(z));
   for(int i=0;i<4;i++){u=rk(z,c,m,dt);dt-=(pos(u)-l)/(2*(u.a*u.p-u.b*u.q));}
   if(!(dt<=0&&dt>=h))return {};
   return {k,2*u.a*u.b,2*(u.a*u.q+u.b*u.p)/(u.a*u.a+u.b*u.b),-j*h-dt};
  }
  z=u;
 }
 return {};
}
struct line{loc x,y;};
vector<line> arc(double m,double c,int N,bool rev){
 double x3=col(m,0),l=col(m,1);
 vector<line> L;
 for(int k=0;k<3;k++){
  loc prev;
  for(int i=0;i<N;i++){
   auto a=leg(m,c,l,x3,k,sqrt(k?l:-x3)*(i+.5)/N);
   if(rev)a.w*=-1;
   if(a.k&&prev.k==a.k&&abs(a.t-prev.t)<.45&&abs(a.y-prev.y)<.04&&abs(a.w-prev.w)<.12)L.push_back({prev,a});
   prev=a;
  }
 }
 return L;
}
int main(int argc,char**argv){
 double m=atof(argv[1]),v=atof(argv[2]);int N=atoi(argv[3]);
 double l=col(m,1),C1=pot(m,l),c=v;
 if(v<0){int j=int(-v);c=pot(m,col(m,j-1))-(-v-j);}
 if(c>=C1)return 0;
 auto L=arc(m,c,N,0),R=arc(1-m,c,N,1);
 for(auto a:L)for(auto b:R){
  double y=b.x.y-a.x.y,w=b.x.w-a.x.w,dy=a.y.y-a.x.y,dw=a.y.w-a.x.w,uy=b.y.y-b.x.y,uw=b.y.w-b.x.w;
  if(abs(y)>abs(dy)+abs(uy)||abs(w)>abs(dw)+abs(uw))continue;
  double D=dy*uw-dw*uy,t=(y*uw-w*uy)/D,s=(y*dw-w*dy)/D;
  if(!(t>=0&&t<=1&&s>=0&&s<=1))continue;
  printf("%.15g %.15g %d %d %.15g %.15g %.15g %.15g %.15g %.15g\n",m,v,a.x.k,b.x.k,l-m,a.x.w+t*dw,c,a.x.t+t*(a.y.t-a.x.t),b.x.t+s*(b.y.t-b.x.t),a.x.y+t*dy);
 }
}
