#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <array>
#include <vector>
#include <stdexcept>
using namespace std;
// state (cosh u,sinh u,cos v,sin v,p,q), even then odd in W, W^2=D.
// z=(D,e,f,T,C), cos v0=W, p0=W e.
const int N=256,K=18;
template<class T,int L>using V=array<T,L>;
template<class T>using X=V<T,12>;
template<class T>using Z=V<T,5>;
using dX=X<double>;using dZ=Z<double>;
template<class B>struct J{
 B g[15]; // value and 14 first derivatives
 J()=default;
 J(double v):g{}{g[0]=v;}
 J operator+(const J& y)const{J t;for(int i=0;i<15;i++)t.g[i]=g[i]+y.g[i];return t;}
 J operator-(const J& y)const{J t;for(int i=0;i<15;i++)t.g[i]=g[i]-y.g[i];return t;}
 J operator*(const J& y)const{J t;t.g[0]=g[0]*y.g[0];for(int i=1;i<15;i++)t.g[i]=g[0]*y.g[i]+g[i]*y.g[0];return t;}
 J operator*(double y)const{J t;for(int i=0;i<15;i++)t.g[i]=g[i]*y;return t;}
};
template<class T>struct P{T a,b;
 P operator+(const P& y)const{return {a+y.a,b+y.b};}
 P operator-(const P& y)const{return {a-y.a,b-y.b};}
 P operator*(double x)const{return {a*x,b*x};}
 P mul(const P& y,const T&D)const{return {a*y.a+(b*y.b)*D,a*y.b+b*y.a};}
};
template<class T>struct jet{
 P<T> v[K+1];
 P<T> prod(const jet&y,int k,const T&D)const{
  T a=v[0].a*y.v[k].a,b=v[0].b*y.v[k].b,c=v[0].a*y.v[k].b+v[0].b*y.v[k].a;
  for(int i=1;i<=k;i++){auto& x=v[i];auto& z=y.v[k-i]; a=a+x.a*z.a;b=b+x.b*z.b;c=c+(x.a*z.b+x.b*z.a);}
  return {a+b*D,c};
 }
};
template<class T>struct Taylor{
 jet<T> a,s,b,r,p,q,H,L,M;
 jet<T>* list(int i){return i==0?&a:i==1?&s:i==2?&b:i==3?&r:i==4?&p:&q;}
 void run(const X<T>&x,T D,T C,int n){
  for(int i=0;i<6;i++)list(i)->v[0]={x[i],x[i+6]};
  for(int j=0;j<n;j++){
   auto A=a.prod(a,j,D),B=b.prod(b,j,D);
   H.v[j]=(A-B)*.5;
   L.v[j]=A*.125;M.v[j]=B*.125;
   if(!j){L.v[j].a=L.v[j].a-(C*.25+T(.0625));M.v[j].a=M.v[j].a-(C*.25+T(.0625));}
   // store A * (2 A^2-1-4C)/16 + 1/2 and B * (2 B^2-1-4C)/16
   U.v[j]=a.prod(L,j,D);Vv.v[j]=b.prod(M,j,D);
   if(!j)U.v[j].a=U.v[j].a+T(.5);
   a.v[j+1]=over(s.prod(p,j,D),j+1);s.v[j+1]=over(a.prod(p,j,D),j+1);
   b.v[j+1]=over(r.prod(q,j,D),-j-1);r.v[j+1]=over(b.prod(q,j,D),j+1);
   p.v[j+1]=over(s.prod(U,j,D)+H.prod(q,j,D),j+1);
   q.v[j+1]=over(r.prod(Vv,j,D)-H.prod(p,j,D),j+1);
  }
 }
 jet<T> U,Vv;
 X<T> coeff(int j){X<T> t;for(int i=0;i<6;i++){auto u=list(i)->v[j];t[i]=u.a;t[i+6]=u.b;}return t;}
};
template<class T>P<T> over(P<T>x,int j){return {x.a*(1./j),x.b*(1./j)};}
template<class T>X<T> init(T h,Z<T> z){
 T d=z[0];return {sqrt(1+h*h),h,0,sqrt(1-d),0,z[2],0,0,1,0,z[1],0};
}
template<class T>T energy(T h,Z<T> z){
 T A2=1+h*h,D=z[0];
 return (z[2]*z[2]+D*z[1]*z[1])-((A2-D)*(A2+D-1-4*z[4])*.0625+sqrt(A2));
}
constexpr int rows[]={1,5,7,11};
dZ shoot(double h,dZ z, dX *path=nullptr){
 Taylor<double> t;
 auto x=init(h,z);
 for(int i=0;i<N;i++){
  if(path)path[i]=x;
  t.run(x,z[0],z[4],12);
  dX u={};
  for(int j=12;j>=0;j--){
   dX v=t.coeff(j);
   for(int k=0;k<12;k++)u[k]=v[k]+u[k]*(z[3]/N);
  }
  x=u;
 }
 if(path)path[N]=x;
 return {x[1],x[5],x[7],x[11],energy(h,z)};
}
using Mat=V<dZ,5>;
Mat invert(Mat f){
 Mat b={};
 for(int j=0;j<5;j++)b[j][j]=1;
 for(int j=0;j<5;j++){
  int p=j;
  for(int k=j+1;k<5;k++)if(abs(f[k][j])>abs(f[p][j]))p=k;
  swap(f[p],f[j]);swap(b[p],b[j]);
  double s=f[j][j];
  for(int k=0;k<5;k++){b[j][k]/=s;f[j][k]/=s;}
  for(int k=0;k<5;k++)if(j!=k){
   s=f[k][j];
   for(int l=0;l<5;l++){b[k][l]-=s*b[j][l];f[k][l]-=s*f[j][l];}
  }
 }
 return b;
}
dZ refine(double h,dZ z){
 for(int it=0;it<12;it++){
  dZ f=shoot(h,z);
  double e=0;
  for(double v:f){if(!isfinite(v))throw runtime_error("seed");e=max(e,abs(v));}
  if(e<5e-12)return z;
  Mat M;
  for(int j=0;j<5;j++){
   auto v=z;double step=1e-7;
   v[j]+=step;
   auto g=shoot(h,v);
   for(int k=0;k<5;k++)M[k][j]=(g[k]-f[k])/step;
  }
  M=invert(M);
  for(int j=0;j<5;j++)for(int k=0;k<5;k++)z[j]-=M[j][k]*f[k];
 }
 throw runtime_error("newton");
}
#ifdef SEEDS
int main(){
 dZ z={.0004,-.787,.04175,17.027,3.94};
 for(double h=.178;h>=.160-1e-8;h-=.001)z=refine(h,z);
 for(int i=0;i<=172;i++){
  double h=(160+i)*.001;
  z=refine(h,z);
  printf("%g",h);for(double x:z)printf(" %.17g",x);
  dX y[N+1];shoot(h,z,y); double r=0;
  for(auto& a:y)for(double t:a)r=max(r,abs(t));
  printf(" %.5g\n",r);fflush(stdout);
 }
}
#endif
