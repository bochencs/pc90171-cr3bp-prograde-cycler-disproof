// ODE in PROOF.md, Eq. 1.  Fixed-step DOP853, optional sampled trajectory.
#include <cmath>
#include "table.h"
struct U {
 double a,b,p,q,t;
 U add(U v,double k)const{return {a+k*v.a,b+k*v.b,p+k*v.p,q+k*v.q,t+k*v.t};}
 U f(double C,double m)const{
  double z=a*a-b*b,R=a*a+b*b,D=1-2*z+R*R,W=1/(D*sqrt(D));
  double h=(3*R*R+m*m-C+2*m*((1-2*z)*W-z))*.25,j=.5*m*R*(W-1);
  return {p,q,2*R*q+a*(h+j),-2*R*p+b*(h-j),R};
 }
 U step(double C,double m,double dt)const{
  U K[12],u=*this;
  for(int i=0;i<12;i++){
   U s=*this;
   for(int j=0;j<i;j++) if(A[i][j]) s=s.add(K[j],A[i][j]*dt);
   K[i]=s.f(C,m);
   if(B[i])u=u.add(K[i],dt*B[i]);
  }
  return u;
 }
};
extern "C" int shoot(U*out,double X,double Y,double w,double C,double T,double m,int n,int sample){
 double d=X+m,r=hypot(d,Y),a=sqrt((r+d)*.5),b=Y/(2*a);
 double v=-sqrt(X*X+Y*Y+2*(1-m)/r+2*m/hypot(1-d,Y)-C-w*w);
 U u={a,b,(v*a+w*b)*.5,(w*a-v*b)*.5,0};
 for(int i=0;i<n;i++){
  if(sample)*out++=u;
  u=u.step(C,m,T/n);
  if(!(u.a*u.a+u.b*u.b<4))return 0;
 }
 *out=u;return 1;
}
