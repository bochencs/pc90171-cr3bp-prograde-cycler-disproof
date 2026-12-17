#include<cstdio>
#include<cmath>
#include<cstdlib>
#include<algorithm>
using namespace std;
struct U{
double a,b,p,q,t;
U operator+(U v) const {return {a+v.a,b+v.b,p+v.p,q+v.q,t+v.t};}
U operator*(double c) const {return {a*c,b*c,p*c,q*c,t*c};}
double x() const{return a*a-b*b-.5;}
U f(double C) const {
double X=x(),Y=2*a*b,R=a*a+b*b,S=1/sqrt((X-.5)*(X-.5)+Y*Y),Q=(X*X+Y*Y+S-C)*.25,H=.5*S*S*S,FX=X-H*(X-.5),FY=Y*(1-H);
return {p,q,2*R*q+.5*R*(a*FX+b*FY)+a*Q,-2*R*p+.5*R*(a*FY-b*FX)+b*Q,R};}
U step(double h,double C)const{
U k1=f(C),k2=(*this+k1*(.5*h)).f(C),k3=(*this+k2*(.5*h)).f(C),k4=(*this+k3*h).f(C);
return *this+(k1+k2*2+k3*2+k4)*(h/6);}
};
struct Event{int code; double z,w,v,s;};
int compute(Event *out,double C,double y,double h=.025,double vy=0){
double R=hypot(.5,y),a=sqrt(.5*(R+.5)),b=.5*y/a,vx2=y*y+2/R-C-vy*vy;
if(vx2<=0)return 0;
double vx=-sqrt(vx2);
U u={a,b,.5*(vx*a+vy*b),.5*(vy*a-vx*b),0};
int n=0, k=0;
for(int i=0; i*h<45;i++){
U v=u.step(h,C);
if(v.x()>=0||v.x()<-1.19840614455492||fabs(v.b)>1.6)return n;
bool o=u.a*v.a<=0, j=u.b*v.b<=0&&i>0;
if(o||j){
if(o&&j)return n;
double lo=0,hi=h;
for(int z=0;z<3;z++){
double r=.5*(hi+lo);
U t=u.step(r,C);
if((o?t.a*u.a:t.b*u.b)>0) lo=r; else hi=r;
}
double d=.5*(hi+lo);
for(int z=0;z<3;z++){U t=u.step(d,C);d-=o?t.a/t.p:t.b/t.q;}
U t=u.step(d,C);
if(o&&t.b*t.p>=0)return n;
if(o)k++;
out[n]={2*k-int(o),o?t.q:t.p,o?t.b:t.a,o?t.p:t.q,i*h+d}; n++;
if(n==16)return n;
}
u=v;
}
return n;}
extern "C" int run(Event*out,double C,double y,double h,double vy){return compute(out,C,y,h,vy);}
int main(int argc,char**argv){
int N=atoi(argv[1]);
double y=atof(argv[2]);
Event out[16],old[16];int m=0;
for(int i=0;i<=N;i++){
double C=2.75+1.25*i/N;
int n=compute(out,C,y,.01);
for(int j=0;j<min(m,n);j++){
if(out[j].code!=old[j].code)break;
if(out[j].z*old[j].z<0&&fabs(out[j].s-old[j].s)<.2&&out[j].code>0)
printf("%.12g %d %d %.8g %.8g %.8g %.8g %.8g\n",C,j,out[j].code,out[j].z,old[j].z,out[j].w,out[j].v,out[j].s);}
m=n;copy(out,out+n,old);
}}
