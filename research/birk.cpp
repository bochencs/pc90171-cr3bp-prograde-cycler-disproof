// Numerics only. Two-centre Birkhoff regularization z=d+cosh(u+iv)/2.
// "state" is (u,v,p,q) and five first variations, then elapsed physical time.
#include <cmath>
#include "table.h"
struct state{
 double y[4][6],t;
 void axpy(double a,const state& b){
  for(int i=0;i<4;i++)for(int j=0;j<6;j++)y[i][j]+=a*b.y[i][j];
  t+=a*b.t;
 }
 // E = |z'|^2 - K here z' denotes regularized-coordinate velocity
 double rhs(double d,double C,state& f,double *de=nullptr)const{
  double a=cosh(y[0][0]),b=cos(y[1][0]),s=sinh(y[0][0]),r=-sin(y[1][0]),p=y[2][0],q=y[3][0];
  double R=(a*a-b*b)*.25,H=(a*a+b*b-1)*.25+d*a*b+d*d-C;
  double Ha=.5*a+d*b,Hb=.5*b+d*a,Ka=.5*a*H+R*Ha+1,Kb=-.5*b*H+R*Hb-2*d;
  double u=.5*a*s,v=-.5*b*r;
  double Kuu=(.5*H+a*Ha+.5*R)*s*s+Ka*a,Kvv=(-.5*H-b*Hb+.5*R)*r*r-Kb*b;
  double Kuv=(.5*(a*Hb-b*Ha)+R*d)*s*r;
  f.t=R;
  f.y[0][0]=p;f.y[1][0]=q;f.y[2][0]=.5*Ka*s+2*R*q;f.y[3][0]=.5*Kb*r-2*R*p;
  for(int j=1;j<6;j++){
   double x=y[0][j],y1=y[1][j],P=y[2][j],Q=y[3][j],w=2*(u*x+v*y1);
   f.y[0][j]=P;f.y[1][j]=Q;
   f.y[2][j]=.5*(Kuu*x+Kuv*y1-u*(j==5))+w*q+2*R*Q;
   f.y[3][j]=.5*(Kuv*x+Kvv*y1-v*(j==5))-w*p-2*R*P;
   if(de)de[j-1]=-Ka*s*x-Kb*r*y1+2*p*P+2*q*Q+R*(j==5);
  }
  return p*p+q*q-(R*H+a-2*d*b);
 }
 void step(double d,double C,double h){
  state k[12],next=*this;
  for(int i=0;i<12;i++){
   state z=*this;
   for(int j=0;j<i;j++)if(A[i][j])z.axpy(A[i][j]*h,k[j]);
   z.rhs(d,C,k[i]);
   if(B[i])next.axpy(B[i]*h,k[i]);
  }
  *this=next;
 }
};
extern "C" double flow(double m,double C,double T,int n,int sub,const double *in,double *out,double *J,double*eg,double*path){
 double d=.5-m,Time=0;
 for(int i=0;i<=n;i++,eg+=6,in+=4){
  state y={},f;
  for(int j=0;j<4;j++){y.y[j][0]=in[j];y.y[j][j+1]=1;}
  *eg=y.rhs(d,C,f,eg+1);
  if(i==n)break;
  for(int z=0;z<sub;z++){
   if(path){for(auto& row:y.y)*path++=row[0];*path++=Time+y.t;}
   y.step(d,C,T/(n*sub));
  }
  Time+=y.t;
  y.rhs(d,C,f);
  for(int j=0;j<4;j++){
   *out++=y.y[j][0];
   for(int h=1;h<6;h++)*J++=y.y[j][h];
   *J++=f.y[j][0]/n;
  }
 }
 return Time;
}
