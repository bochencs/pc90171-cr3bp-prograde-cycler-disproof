// Physical-time check of both crossings using GNU binary128. Numerical only.
// Start at x=0, y=h/2, vy=0 and vary vy at fixed h,C. No impact on vx to first order.
#include <quadmath.h>
#include <algorithm>
#include <array>
#include <stdexcept>
#include <cstdio>
using Q=__float128;
struct D{
 Q x,v;
 D(Q a=0,Q b=0):x(a),v(b){}
 D operator+(D a)const{return {x+a.x,v+a.v};}
 D operator-(D a)const{return {x-a.x,v-a.v};}
 D operator*(D a)const{return {x*a.x,v*a.x+x*a.v};}
 D operator/(D a)const{return {x/a.x,(v-x/a.x*a.v)/a.x};}
};
constexpr int K=30;
using A=std::array<D,K+1>;
using V=std::array<Q,3>;
D prod(const A& a,const A& b,int k){
 D z;
 for(int i=0;i<=k;i++)z=z+a[i]*b[k-i];
 return z;
}
struct Gravity{
 A X,S,R;
 // S=(x-shift)^2+y^2, R=S^(-3/2). Use S R'=(-3/2) R S'.
 void apply(const A& x,const A& y,int j,Q shift,D& fx,D& fy){
  X[j]=x[j];if(j==0)X[j]=X[j]-shift;
  S[j]=prod(X,X,j)+prod(y,y,j);
  if(!j){
   Q a=1/(S[0].x*sqrtq(S[0].x));
   R[0]=D(a,-1.5*a*S[0].v/S[0].x);
  }else{
   D d;
   for(int i=1;i<=j;i++)d=d-S[i]*R[j-i]*(j+.5*i);
   R[j]=d/(S[0]*j);
  }
  fx=fx-prod(X,R,j)*.5;fy=fy-prod(y,R,j)*.5;
 }
};
D eval(const A& a,Q dt){
 D z=a[K];for(int j=K-1;j>=0;j--)z=z*dt+a[j];return z;
}
V flight(V m,int sign){
 Q h=m[0],c=m[1],t=m[2];
 A x,y,u,v;
 x[0]=0;y[0]=h/2;u[0]=sign*sqrtq(h*h/4+4/sqrtq(1+h*h)-c);v[0]=D(0,1);
 Gravity l,r;
 for(int n=0;n<12000;n++){
  Q dt=0;
  for(int j=0;j<K;j++){
   D fx=x[j]+v[j]*2,fy=y[j]-u[j]*2;
   l.apply(x,y,j,-.5,fx,fy);r.apply(x,y,j,.5,fx,fy);
   if(!j){
    if(t==0)return {y[0].x,u[0].x,u[0].v-fx.x*y[0].v/v[0].x};
    Q s=std::min(l.S[0].x,r.S[0].x);
    dt=std::min(t,sqrtq(s*sqrtq(s))/12);
   }
   x[j+1]=u[j]/(j+1);y[j+1]=v[j]/(j+1);
   u[j+1]=fx/(j+1);v[j+1]=fy/(j+1);
  }
  x[0]=eval(x,dt);y[0]=eval(y,dt);u[0]=eval(u,dt);v[0]=eval(v,dt);t-=dt;
 }
 throw std::runtime_error("step limit");
}
void solve(V z,int sgn){
 for(int k=0;k<6;k++){
  V f=flight(z,sgn);
  Q err=std::max({fabsq(f[0]),fabsq(f[1]),fabsq(f[2])});
  printf("h %.16g C %.16g P %.16g max residual %.5g\n",double(z[0]),double(z[1]),double(4*z[2]),double(err));
  if(err<1.e-19)return;
  Q J[3][3]={},step=1.e-15;
  for(int j=0;j<3;j++){
   V p=z;p[j]+=step;auto g=flight(p,sgn);
   for(int i=0;i<3;i++)J[i][j]=(g[i]-f[i])/step;
  }
  for(int i=0;i<3;i++)for(int j=0;j<3;j++)if(i!=j){
   Q d=J[j][i]/J[i][i];
   f[j]-=d*f[i];for(int l=0;l<3;l++)J[j][l]-=d*J[i][l];
  }
  for(int i=0;i<3;i++)z[i]-=f[i]/J[i][i];
 }
 throw std::runtime_error("root");
}
int main(){
 solve({.16139291154,3.9474427174,14.963462414/4},-1);
 solve({.32761594964,3.827875425,15.130743855/4},1);
 puts("Cartesian numerical check passed");
}
