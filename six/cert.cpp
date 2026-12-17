#include <cfenv>
// interval tests, binary64 midpoint-radius balls. Compile without reassociation or contraction.
#include <limits>
#include "six.cpp"
constexpr double eps=0x1p-50,tiny=0x1p-900,inc=1+0x1p-46;
struct I{
 double x,r;
 I()=default;
 I(double x,double r=0):x(x),r(r){}
 double hi()const{return x+r;}
 double lo()const{return x-r;}
 double mag()const{return (abs(x)+r)*inc+tiny;}
 I operator+(I y)const{double c=x+y.x;return {c,inc*(r+y.r+eps*abs(c))+tiny};}
 I operator-(I y)const{double c=x-y.x;return {c,inc*(r+y.r+eps*abs(c))+tiny};}
 I operator*(I y)const{double c=x*y.x;return {c,inc*((abs(x)+r)*y.r+r*abs(y.x)+eps*abs(c))+tiny};}
 I operator*(double y)const{double c=x*y;return {c,inc*(abs(y)*r+eps*abs(c))+tiny};}
 I operator/(I y)const{double c=x/y.x; if(!(abs(y.x)-y.r>1e-9))throw runtime_error("div");
  return {c,inc*((r+abs(c)*y.r+tiny)/(abs(y.x)-y.r)+eps*abs(c))+tiny};}
};
I operator*(double y,I a){return a*y;}
I operator-(double y,I a){return I(y)-a;}
I operator+(double y,I a){return I(y)+a;}
I sqrt(I b){
 if(!(b.x-b.r>1e-6))throw runtime_error("sqrt");
 double c=sqrt(b.x);return {c,inc*(b.r/c+eps*c)+tiny};
}
using B=J<I>;
template<> P<I> over(P<I>x,int j){return {x.a/I(j),x.b/I(j)};}
template<> P<B> over(P<B>x,int j){
 I h=I(1)/I(j);
 for(int i=0;i<15;i++){x.a.g[i]=x.a.g[i]*h;x.b.g[i]=x.b.g[i]*h;}return x;
}
using iX=X<I>;using iZ=Z<I>;
template<class T>void tube(Taylor<T>&t,X<T>&x,T D,T C,I h,int n){
 X<T> y=x;
 for(int j=0;j<20;j++){
  t.run(y,D,C,1);
  auto d=t.coeff(1);
  bool inside=true;
  auto test=[&](I&v,I a,I b){
   I g=a+b*I(h.hi()*.5,h.hi()*.5+eps*h.mag());
   if(!((g-I(v.x)).mag()<v.r)){
    inside=false;v.r=max(v.r,(g-I(v.x)).mag()*1.25+1e-14);
   }
  };
  for(int i=0;i<12;i++){
   if constexpr(is_same<T,I>::value)test(y[i],x[i],d[i]);
   else for(int l=0;l<15;l++)test(y[i].g[l],x[i].g[l],d[i].g[l]);
  }
  if(inside){
   t.run(y,D,C,n);
   return;
  }
 }
 throw runtime_error("tube");
}
struct Linear{
 I M[12][15]; // x, D, C, T
 iX r;
};
#include "geo.inc"
void local(Linear&L,dX x,dX next,dX radius,dZ z,dZ rz){
 Taylor<B> b;
 X<B> u;
 B D(z[0]),C(z[4]);D.g[0].r=rz[0];C.g[0].r=rz[4];D.g[13]=C.g[14]=1;
 I h=I(z[3],rz[3])*(1./N);
 for(int i=0;i<12;i++){u[i]=B(x[i]);u[i].g[0].r=radius[i];u[i].g[i+1]=1;}
 tube(b,u,D,C,h,K);
 auto v=b.coeff(K);
 b.run(u,D,C,K-1);
 geometry(b,v,D.g[0],h);
 for(int j=K-1;j>=0;j--){
  auto a=b.coeff(j);
  for(int i=0;i<12;i++)for(int k=0;k<15;k++)v[i].g[k]=v[i].g[k]*h+a[i].g[k];
 }
 for(int i=0;i<12;i++){
  for(int l=0;l<14;l++)L.M[i][l]=v[i].g[l+1];
  u[i]=v[i].g[0].x;u[i].g[0]=v[i].g[0];
 }
 Taylor<I> p;
 iX xx;
 for(int i=0;i<12;i++)xx[i]=u[i].g[0];
 p.run(xx,D.g[0],C.g[0],1);
 auto f=p.coeff(1);
 for(int i=0;i<12;i++)L.M[i][14]=f[i]*(1./N);
 // central residual, recomputed on a point tube
 for(int i=0;i<12;i++)xx[i]=x[i];
 p.run(xx,z[0],z[4],K-1);
 // fresh point tube
 Taylor<I> pt;
 I dt=I(z[3])*(1./N);
 tube(pt,xx,I(z[0]),I(z[4]),dt,K);
 auto a=pt.coeff(K);
 for(int j=K-1;j>=0;j--){
  auto w=p.coeff(j);
  for(int i=0;i<12;i++)a[i]=a[i]*dt+w[i];
 }
 for(int i=0;i<12;i++)L.r[i]=a[i]-I(next[i]);
}
// One square system: initial, matching, terminal, energy. Full multiple shooting.
struct Point { dZ z;dX x[N+1]; };

constexpr double safe=1.00000001;
constexpr int ids[3]={0,4,3};
constexpr int width=16;
struct Panel {
 Point b,l,r,rad,margin;
 Linear L[N];
 double h,dx;
 double ratio=0,qlip=0;
 bool narrow=false;
 I slope[5];
 I E; V<I,6>g; I a,beta;
 dZ U[N+1][12];Mat inv;
 void setup(){
  // Centre and interval data
  I H(h,dx),D(b.z[0],rad.z[0]),e(b.z[1],rad.z[1]),f(b.z[2],rad.z[2]),C(b.z[4],rad.z[4]);
  a=H/sqrt(1+H*H);beta=I(-.5)/sqrt(1-D);
  I A=1+H*H;
  g={e*e+(D*2.-1-C*4.)*.0625,D*e*2.,f*2.,0,(A-D)*.25,
    (H*(A*2.-1-C*4.))*(-.125)-a};
  iZ z;for(int i=0;i<5;i++)z[i]=I(b.z[i]);
  E=energy(I(h),z);
  for(int i=0;i<N;i++)stepno=i,local(L[i],b.x[i],b.x[i+1],rad.x[i],b.z,rad.z);
  // point factors to seed the adjoint; no correctness assumption
  for(int i=0;i<12;i++)U[0][i]={};
  U[0][3][0]=beta.x;U[0][10][1]=1;U[0][5][2]=1;
  for(int i=0;i<N;i++)for(int j=0;j<12;j++){
   auto&c=U[i+1][j];c={};
   for(int k=0;k<12;k++)for(int y=0;y<5;y++)c[y]+=L[i].M[j][k].x*U[i][k][y];
   for(int k=0;k<3;k++)c[ids[k]]+=L[i].M[j][12+k].x;
  }
  Mat m;
  for(int k=0;k<4;k++)m[k]=U[N][rows[k]];
  for(int j=0;j<5;j++)m[4][j]=g[j].x;
  inv=invert(m);
 }
 // Simultaneously construct 'width' rows of a dyadic linear operator.
 void bound(){
  double defect[N][12],res[N][12],A[N][12][15];
  for(int i=0;i<N;i++)for(int j=0;j<12;j++){
   double dr=0;
   for(int k=0;k<15;k++){
    I m=L[i].M[j][k];A[i][j][k]=m.x;
    double R=k<12?rad.x[i][k]:rad.z[ids[k-12]];
    // dot-product rounding and deviations
    dr+=(m.r+1.e-12*abs(m.x))*R;
    if(!(isfinite(m.x)&&isfinite(m.r)&&m.r>=0&&m.mag()<1e5&&isfinite(R)&&R>0&&R<1.))throw runtime_error("data");
   }
   res[i][j]=L[i].r[j].mag();defect[i][j]=safe*dr+1e-200;
  }
  iZ z;for(int i=0;i<5;i++)z[i]=b.z[i];
  auto y=init(I(h),z);
  for(int t=0;t<5+12*(N+1);t+=width){
   using Row=double[width];
   Row W[5]={},G[12]={},error={},rem={},col[3]={},cost[3]={};
   int count=min(width,5+12*(N+1)-t);
   for(int i=0;i<count;i++){
    int u=t+i-5;
    for(int k=0;k<5;k++){
     if(u<0)W[k][i]=inv[i+t][k];
     else for(int j=0;j<5;j++)W[k][i]+=U[u/12][u%12][j]*inv[j][k];
    }
    for(int k=0;k<4;k++)G[rows[k]][i]=-W[k][i];
   }
   for(int n=N;n>=0;n--){
    // G_n multiplies equation x_n - flow_{n-1} (initial if n=0)
    int s=5+12*n-t;
    for(int i=max(s,0);i<min(s+12,count);i++){
     error[i]+=1.e-13*(1+abs(G[i-s][i]))*rad.x[n][i-s];
     G[i-s][i]+=1.;
    }
    if(!n)break;
    Row Pm[12]={};
    for(int j=0;j<12;j++){
     auto m=A[n-1][j];
     for(int i=0;i<width;i++){
      error[i]+=abs(G[j][i])*defect[n-1][j];
      rem[i]+=abs(G[j][i])*res[n-1][j];
     }
     for(int k=0;k<3;k++)for(int i=0;i<width;i++){
      col[k][i]-=G[j][i]*m[12+k];cost[k][i]+=abs(G[j][i]*m[12+k]);
     }
     for(int k=0;k<12;k++)for(int i=0;i<width;i++)Pm[k][i]+=G[j][i]*m[k];
    }
    for(int j=0;j<12;j++)for(int i=0;i<width;i++)G[j][i]=Pm[j][i];
   }
   for(int i=0;i<count;i++){
    int u=t+i-5;
    auto pick=[&](Point& p){return u<0?p.z[u+5]:p.x[u/12][u%12];};
    for(int j=0;j<5;j++)check(abs(W[j][i])<1e12,"weights");
    I WE(W[4][i]);
    I dh=a*G[0][i]+I(G[1][i])-g[5]*WE;
    I er(error[i]*safe+1e-180),rr(rem[i]*safe+1e-180);
    rr=rr+I(E.mag())*abs(WE.x);
    for(int j=0;j<4;j++)rr=rr+I(abs(W[j][i]))*abs(b.x[N][rows[j]]);
    for(int j=0;j<12;j++)rr=rr+I((y[j]-I(b.x[0][j])).mag())*abs(G[j][i]);
    iZ c={beta*(-G[3][i]),-G[10][i],-G[5][i],0,0};
    for(int k=0;k<3;k++)c[ids[k]]=c[ids[k]]+I(col[k][i],cost[k][i]*1e-11+1e-180);
    for(int k=0;k<5;k++)er=er+I((c[k]+WE*g[k]-I(t+i==k?1:0)).mag())*rad.z[k];
    for(int j=0;j<12;j++)check(abs(G[j][i])<1e12,"adjoint");
    double d=er.mag(),w=rr.mag(),R=pick(rad),base=pick(b),s0=pick(margin);
    if(narrow)check(w<.015*R,"center");
    if(!(R>0&&isfinite(d)&&isfinite(w)&&isfinite(dh.mag())&&s0>0))throw runtime_error("bad bound");
    qlip=max(qlip,d/R);
    I deriv=dh+I(0,d)/I(dx);
    if(u<0)slope[u+5]=deriv;
    // displacement at each edge relative to its common seam anchor
    double end=max((I(base)-I(pick(l))-dh*dx).mag(),(I(base)-I(pick(r))+dh*dx).mag());
    double check=max((w+d+end)/s0,(w+d+dh.mag()*dx)/R);
    ratio=max(ratio,check);
   }
  }
 }
 void prepare(){
  double weights[12]={1,2,3,4,2,3,10,16,50,65,16,48};
  double par[5]={.035,3.,.28,2.,.12};
  for(int k=0;k<5+12*(N+1);k++){
   int u=k-5;
   auto get=[&](Point& p)->double&{return u<0?p.z[k]:p.x[u/12][u%12];};
   double c=get(b),err=max(abs(get(l)-c),abs(get(r)-c));
   get(margin)=(u<0?par[k]:weights[u%12])*dx;
   get(rad)=((err+get(margin))*1.001+1e-15);
   check(abs(c)<100&&get(rad)<.02&&get(rad)>1e-14&&
         max((I(c)-I(get(l))).mag(),(I(c)-I(get(r))).mag())+get(margin)<.9999*get(rad),"seam");
  }
 }
};
static dZ seeds[173];
void readseed(){
 FILE*f=fopen("seed","r");
 if(!f)throw runtime_error("seed missing");
 for(auto& s:seeds){
  double t;
  if(fscanf(f,"%lf",&t)!=1)throw runtime_error("seed");
  for(double&y:s)if(fscanf(f,"%lf",&y)!=1)throw runtime_error("seed");
  if(fscanf(f,"%lf",&t)!=1)throw runtime_error("seed");
 }
 fclose(f);
}
void anchor(Point&b,double h){
 b.z=refine(h,seeds[int(h*1000+.5)-160]);shoot(h,b.z,b.x);
}
void panel(int index){
 double dx=0x1p-18,h=(2*index+1)*dx;
 auto& p=*new Panel;
 p.h=h;p.dx=dx;
 anchor(p.l,h-dx);anchor(p.r,h+dx);anchor(p.b,h);
 critical=(h>.161&&h<.162);
 p.prepare();p.setup();p.bound();
 check(p.qlip<.98&&p.ratio<.98,"contraction");
 check(p.slope[4].hi()<-.3,"energy");
 auto z=p.b.z,r=p.rad.z;
 I D(z[0],r[0]),C(z[4],r[4]);
 check(C.lo()>3.82&&C.hi()<3.95&&D.hi()<.001&&D.lo()>-.001,"range");
 check(z[3]-r[3]>16&&z[3]+r[3]<18&&z[1]+r[1]<-.1,"parameters");
 if(h<.161 || h>.328)check(D.hi()<0,"outside");
 else if(h>.162 && h<.327)check(D.lo()>0,"inside");
 else if(h<.162)check(p.slope[0].lo()>.005,"upper root slope");
 else check(p.slope[0].hi()<-.001,"lower root slope");
 if(D.lo()<=0&&D.hi()>=0){
  if(h<.162)check(critical&&C.lo()>3.9473&&C.hi()<3.9476&&h+dx<.162,"top C");
  else check(C.lo()>3.8275&&C.hi()<3.8283,"bottom C");
 }
 check(!fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW),"float");
 printf("%d %.9g %.9g %.9g %.9g %.12g %.12g %.9g %.9g\n",index,p.ratio,p.qlip,D.lo(),D.hi(),C.lo(),C.hi(),p.slope[4].hi(),p.slope[0].x);
 fflush(stdout);
 delete &p;
}
#include "parent.inc"
int main(int argc,char**argv){
 static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
 check(fegetround()==FE_TONEAREST,"rounding");
 readseed();
 if(argc==1){
  parent(21154);parent(42941);
  puts("PARENT PASS");return 0;
 }
 check(argc==4&&atoi(argv[3])>0,"arguments");
 for(int i=atoi(argv[1]);i<=atoi(argv[2]);i+=atoi(argv[3])){
  try{
   feclearexcept(FE_ALL_EXCEPT);
   panel(i);
   check(!fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW),"float");
  }catch(const exception&e){fprintf(stderr,"FAIL %d step %d %s\n",i,stepno,e.what());fflush(stderr);return 1;}
 }
}
