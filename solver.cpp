#include <cmath>
#include <algorithm>
#include <vector>
#include <array>
// Strict J ledger; approximate multidimensional target projection, exact debit certificate.
using V=std::array<double,3>;
static double R=1.0499; extern "C" void set_R(double r){R=r;}
static double ds(V a,V b){double x=a[0]-b[0],y=a[1]-b[1],z=a[2]-b[2];return x*x+y*y+z*z;}
static V load(const double*x){return {x[0],x[1],x[2]};}
static V ordered(V a){for(double& x:a)x=std::clamp(x,0.,1.);std::sort(a.begin(),a.end(),std::greater<double>());return a;}
static std::array<V,35> grid(){std::array<V,35> g;int n=0;for(int a=0;a<=4;a++)for(int b=0;b<=a;b++)for(int c=0;c<=b;c++)g[n++]={a*.25,b*.25,c*.25};return g;}
static const auto Y=grid();
// Stable exact segment clipping; base is J and target ordered. Cap in mean squared loss units.
static V radial(V j,V z,const double*l,double cap){
 V w;for(int k=0;k<3;k++)w[k]=z[k]-j[k];double A=ds(j,z),t=1.;
 if(A>0)for(int y=0;y<35;y++){
  double H=0;for(int k=0;k<3;k++)H+=(j[k]-Y[y][k])*w[k];
  double room=3*cap+(R-1)*l[y];
  if(A+2*H>room){
   double root=std::sqrt(std::max(0.,H*H+A*room));double x=H>0?room/(root+H):(root-H)/A;
   t=std::min(t,std::max(0.,x));
  }
 }
 V p;for(int k=0;k<3;k++)p[k]=j[k]+t*w[k];return p;
}
static double debit(V p,const double*l){double d=0;for(int y=0;y<35;y++)d=std::max(d,(ds(p,Y[y])-R*l[y])/3.);return d;}
static V coordinate(V p,V z,const double*l,double cap,int rev){
 for(int x=0;x<6;x++){
  int k=rev?2-x%3:x%3;double low=k==2?0:p[k+1],high=k==0?1:p[k-1];
  for(int y=0;y<35;y++){
   double diff=R*l[y]+3*cap;
   for(int u=0;u<3;u++)if(u!=k){double d=p[u]-Y[y][u];diff-=d*d;}
   double rad=std::sqrt(std::max(0.,diff));low=std::max(low,Y[y][k]-rad);high=std::min(high,Y[y][k]+rad);
  }
  if(low<=high)p[k]=std::clamp(z[k],low,high);
 }
 return p;
}
static V project(V j,V z,const double*l,double cap,int mode,double &radgap){
 V r=radial(j,z,l,cap),best=r;double b=ds(r,z);radgap=b;
 if(mode==0)return r;
 auto consider=[&](V p){
  // Sorting and clipping cannot increase distance to any ordered in-box grid point.
  p=radial(j,ordered(p),l,cap);double g=ds(p,z);
  if(g<b){best=p;b=g;}
 };
 if(b<1e-28)return r;
 // Alternating farthest-violated ball projection. Not claimed to be exact projection.
 V p=z;
 for(int t=0;t<8;t++){
  int id=-1;double maxv=1e-15,rr=0,dist=0;
  for(int y=0;y<35;y++){
   double s=ds(p,Y[y]),rad2=R*l[y]+3*cap,v=s-rad2;
   if(v>maxv){id=y;maxv=v;dist=s;rr=rad2;}
  }
  if(id<0)break;
  double fac=std::sqrt(std::max(0.,rr)/dist);
  for(int k=0;k<3;k++)p[k]=Y[id][k]+fac*(p[k]-Y[id][k]);
 }
 consider(p);
 // Feasible coordinate improvements with exact one-dimensional ball intervals.
 if(mode>=2){V a=coordinate(best,z,l,cap,0),b2=coordinate(best,z,l,cap,1);consider(a);consider(b2);}
 return best;
}
extern "C" int multi_guard(int n,const double*j,const double*z,const unsigned char*active,
 const double*lower,const int*missing,const double*share,const double*avail,int mode,double reserve,double*out,double*diag){
 std::vector<double> queue(n+7,0.);
 double C=0,avgDebit=0.;
 for(int i=0;i<n;i++){
  C+=queue[i];V base=load(j+3*i),target=load(z+3*i);double *D=diag+12*i;
  D[5]=std::max(0.,C);
  if(!active[i]){for(int k=0;k<3;k++)out[3*i+k]=base[k];D[1]=C;continue;}
  double L[35];for(int y=0;y<35;y++)L[y]=ds(base,Y[y]);
  double c=std::max(0.,C),s=std::clamp(share[i],0.,1.);
  // Adaptive liquidity floor: if reserve>0, preserve reserve * EMA prior per-active debit.
  // Predicted availability controls additional proportional cap, not certificate.
  if(reserve>0)s*=.25+.75*std::clamp(avail[i],0.,1.);
  double cap=std::min(c*s,std::max(0.,c-reserve*avgDebit)),rg=0.;
  V p=project(base,target,L,cap,mode,rg);
  double d=debit(p,L);
  // Extra exact check and fallback, roundoff tolerance only.
  if(d>cap+1e-10){p=radial(base,p,L,cap);d=debit(p,L);}
  if(d>cap+1e-8||d>c+1e-8)return i+1;
  double u=-1e300;V lo=load(lower+3*i);
  for(int y=0;y<35;y++){
   if(Y[y][0]>missing[i]*.25)continue;
   V yy={lo[0]+Y[y][0],lo[1]+Y[y][1],lo[2]+Y[y][2]};
   u=std::max(u,(ds(p,yy)-R*ds(base,yy))/3.);
  }
  if(missing[i])u=std::max(0.,u);
  C-=d;if(C<-1e-8||u>d+1e-8)return i+1;
  queue[i+7]=std::max(0.,d-u);
  avgDebit=.98*avgDebit+.02*d;
  for(int k=0;k<3;k++)out[i*3+k]=p[k];
  D[0]=d;D[1]=C;D[2]=u;D[3]=ds(p,target)/3.;D[4]=rg/3.;D[6]=cap;D[7]=queue[i+7];D[8]=avgDebit;D[9]=s;D[10]=std::max(0.,rg-ds(p,target))/3.;D[11]=missing[i];
 }
 return 0;
}
// Verify pointwise projection separately; no verification inputs.
extern "C" void project_many(int n,const double*j,const double*z,const double*cap,int mode,double*out){
 for(int i=0;i<n;i++){V a=load(j+3*i),b=load(z+3*i);double L[35];for(int y=0;y<35;y++)L[y]=ds(a,Y[y]);double rg;V p=project(a,b,L,cap[i],mode,rg);for(int k=0;k<3;k++)out[3*i+k]=p[k];}
}
// Coordinate ascent of concave Lagrangian dual; primal repaired independently.
static V dualproj(V j,V z,const double*l,double cap,double &lower,double &rg){
 V best=project(j,z,l,cap,2,rg);double b=ds(best,z);lower=0.;
 if(b<1e-28)return best;
 double lam[35]={},sum=1.; V mass=z;
 // All radii positive except singleton constraints. Handle those directly.
 for(int y=0;y<35;y++)if(R*l[y]+3*cap<=1e-30){lower=ds(j,z);return j;}
 for(int sweep=0;sweep<5;sweep++){
  for(int y=0;y<35;y++){
   double d=sum-lam[y]; V u=Y[y],other;
   for(int k=0;k<3;k++)other[k]=mass[k]-lam[y]*u[k]-d*u[k];
   double next=std::max(0.,std::sqrt(ds(other,V{})/(R*l[y]+3*cap))-d);
   if(!std::isfinite(next)||next>1e14)continue;
   double diff=next-lam[y];sum+=diff;lam[y]=next;
   for(int k=0;k<3;k++)mass[k]+=diff*u[k];
  }
  V x;for(int k=0;k<3;k++)x[k]=mass[k]/sum;
  // Evaluate dual in stable form: min_x f(x) + sum lambda*g_y(x).
  // x is analytic minimizer; subtract small numerical allowance in diagnostics.
  double g=ds(x,z);
  for(int y=0;y<35;y++)g+=lam[y]*(ds(x,Y[y])-R*l[y]-3*cap);
  lower=std::max(lower,g-1e-10*(1+sum));
  V p=radial(j,ordered(x),l,cap);double f=ds(p,z);
  if(f<b){best=p;b=f;}
 }
 return best;
}
extern "C" void dual_many(int n,const double*j,const double*z,const double*cap,double*out,double*gap){
 for(int i=0;i<n;i++){V a=load(j+3*i),b=load(z+3*i);double L[35];for(int y=0;y<35;y++)L[y]=ds(a,Y[y]);double lb,rg;V p=dualproj(a,b,L,cap[i],lb,rg);for(int k=0;k<3;k++)out[3*i+k]=p[k];gap[2*i]=lb/3.;gap[2*i+1]=(ds(p,b)-lb)/3.;}
}
extern "C" int decision_guard(int n,const double*j,const double*z,const unsigned char*active,const double*lower,const int*missing,const double*share,const double*avail,double lambda,double reserve,double*out,double*diag){
 std::vector<double> queue(n+7,0.);double C=0,avgDebit=0.;
 for(int i=0;i<n;i++){
  C+=queue[i];V base=load(j+3*i),target=load(z+3*i);double *D=diag+16*i;D[5]=std::max(0.,C);
  if(!active[i]){for(int k=0;k<3;k++)out[3*i+k]=base[k];D[1]=C;continue;}
  double L[35];for(int y=0;y<35;y++)L[y]=ds(base,Y[y]);
  double c=std::max(0.,C),a=std::clamp(avail[i],0.,1.),s=std::clamp(share[i],0.,1.)*(.25+.75*a);
  double cap=std::min(c*s,std::max(0.,c-reserve*avgDebit));
  V p=base;double best=0.,chosenCap=0.,rg=ds(base,target),lb=0.,gg=0.;
  // lambda < 0 => full-cap dual-only control, no exposure selection.
  double fractions[]={0.,.25,.5,1.};
  for(int k=(lambda<0?3:0);k<4;k++){
   if(k>0&&cap<1e-18&&lambda>=0)break;
   double cc=cap*fractions[k],lbb,rr;V x=dualproj(base,target,L,cc,lbb,rr);
   double d=debit(x,L),delta=(ds(x,target)-ds(base,target))/3.;
   double obj=delta+std::max(0.,lambda)*(a*delta+(1-a)*d);
   if(lambda<0||obj<best){p=x;best=obj;chosenCap=cc;rg=rr;lb=lbb;gg=(ds(x,target)-lbb)/3.;}
  }
  double d=debit(p,L);if(d>chosenCap+1e-10){p=radial(base,p,L,chosenCap);d=debit(p,L);}
  if(d>chosenCap+1e-8||d>c+1e-8)return i+1;
  double u=-1e300;V lo=load(lower+3*i);
  for(int y=0;y<35;y++){if(Y[y][0]>missing[i]*.25)continue;V yy={lo[0]+Y[y][0],lo[1]+Y[y][1],lo[2]+Y[y][2]};u=std::max(u,(ds(p,yy)-R*ds(base,yy))/3.);}
  if(missing[i])u=std::max(0.,u);
  C-=d;if(C<-1e-8||u>d+1e-8)return i+1;queue[i+7]=std::max(0.,d-u);avgDebit=.98*avgDebit+.02*d;
  for(int k=0;k<3;k++)out[i*3+k]=p[k];
  D[0]=d;D[1]=C;D[2]=u;D[3]=ds(p,target)/3.;D[4]=rg/3.;D[6]=chosenCap;D[7]=queue[i+7];D[8]=avgDebit;D[9]=s;D[10]=std::max(0.,rg-ds(p,target))/3.;D[11]=missing[i];D[12]=cap;D[13]=lb/3.;D[14]=gg;D[15]=best;
 }
 return 0;
}
static V add(V a,V b){return {a[0]+b[0],a[1]+b[1],a[2]+b[2]};}
static V diff(V a,V b){return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
static V mul(V a,double t){return {a[0]*t,a[1]*t,a[2]*t};}
static double dot3(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
static V cross(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
static double norm(V a){return std::sqrt(dot3(a,a));}
static V subsetproj(V j,V z,const double*r2,const std::vector<int>&S){
 V best=j;double bv=ds(j,z);
 auto consider=[&](V p){
  for(int i:S)if(ds(p,Y[i])>r2[i]+2e-12)return;
  double g=ds(p,z);if(g<bv){best=p;bv=g;}
 };
 consider(z);
 if(bv<1e-28)return best;
 for(int a:S){V v=diff(z,Y[a]);double d=norm(v);if(d>1e-15)consider(add(Y[a],mul(v,std::sqrt(r2[a])/d)));}
 for(int ii=0;ii<(int)S.size();ii++)for(int jj=ii+1;jj<(int)S.size();jj++){
  int a=S[ii],b=S[jj];V u=diff(Y[b],Y[a]);double d=norm(u);u=mul(u,1./d);
  double l=(r2[a]-r2[b]+d*d)/(2*d),sq=r2[a]-l*l;
  if(sq>=-2e-12){V c=add(Y[a],mul(u,l));V w=diff(z,c);w=diff(w,mul(u,dot3(w,u)));double q=norm(w);
   if(q<1e-14){V axis=std::abs(u[0])<.8?V{1,0,0}:V{0,1,0};w=cross(u,axis);q=norm(w);}
   consider(add(c,mul(w,std::sqrt(std::max(0.,sq))/q)));
  }
  for(int kk=jj+1;kk<(int)S.size();kk++){
   int c=S[kk];V v=diff(Y[c],Y[a]);double x=dot3(v,u);V vv=diff(v,mul(u,x));double h=norm(vv);if(h<1e-12)continue;
   V w=mul(vv,1./h),n=cross(u,w);
   double l2=(r2[a]-r2[c]+dot3(v,v)-2*x*l)/(2*h);
   double rad=r2[a]-l*l-l2*l2;if(rad<-2e-12)continue;
   V center=add(add(Y[a],mul(u,l)),mul(w,l2));double zz=std::sqrt(std::max(0.,rad));consider(add(center,mul(n,zz)));consider(add(center,mul(n,-zz)));
  }
 }
 return best;
}
static V exactproj(V j,V z,const double*L,double cap,double&subdist,int&iters){
 double radii[35];for(int k=0;k<35;k++){radii[k]=R*L[k]+3*cap;if(radii[k]<=1e-30){subdist=ds(j,z);iters=0;return j;}}
 std::vector<int>S;V p=z;iters=0;
 for(int t=0;t<=35;t++){
  int worst=-1;double mx=2e-12;for(int k=0;k<35;k++){double v=ds(p,Y[k])-radii[k];if(v>mx){worst=k;mx=v;}}
  if(worst<0)break;
  if(std::find(S.begin(),S.end(),worst)!=S.end())break;
  S.push_back(worst);p=subsetproj(j,z,radii,S);iters=S.size();
 }
 subdist=ds(p,z);
 // Exact math solution feasible and ordered; independent repair protects against tolerance.
 p=radial(j,ordered(p),L,cap);
 // Old dual feasible candidate is fallback only if numerical repair loses precision.
 // No reliance on a numerical analytic-candidate completeness certificate.
 double lb,rg;V old=dualproj(j,z,L,cap,lb,rg);if(ds(old,z)<ds(p,z))p=old;
 return p;
}
extern "C" void egp_many(int n,const double*j,const double*z,const double*cap,double*out,double*diag){
 for(int i=0;i<n;i++){V a=load(j+3*i),b=load(z+3*i);double L[35];for(int k=0;k<35;k++)L[k]=ds(a,Y[k]);double sd;int it;V p=exactproj(a,b,L,cap[i],sd,it);for(int k=0;k<3;k++)out[3*i+k]=p[k];diag[3*i]=ds(p,b)/3;diag[3*i+1]=sd/3;diag[3*i+2]=it;}
}
extern "C" int egp_guard(int n,const double*j,const double*z,const unsigned char*active,const double*lower,const int*missing,const double*share,const double*avail,double*out,double*diag){
 std::vector<double> queue(n+7,0.);double C=0;
 for(int i=0;i<n;i++){
  C+=queue[i];V base=load(j+3*i),target=load(z+3*i);double *D=diag+20*i;D[5]=std::max(0.,C);
  if(!active[i]){for(int k=0;k<3;k++)out[3*i+k]=base[k];D[1]=C;continue;}
  double L[35];for(int y=0;y<35;y++)L[y]=ds(base,Y[y]);
  double cap=std::max(0.,C)*std::clamp(share[i],0.,1.)*(.25+.75*avail[i]),sd;int it;V p=exactproj(base,target,L,cap,sd,it);
  double d=debit(p,L),u=-1e300;V lo=load(lower+3*i);
  for(int y=0;y<35;y++)if(Y[y][0]<=missing[i]*.25){V yy=add(lo,Y[y]);u=std::max(u,(ds(p,yy)-R*ds(base,yy))/3.);}
  if(missing[i])u=std::max(0.,u);
  if(d>cap+1e-8||d>C+1e-8||u>d+1e-8)return i+1;
  C-=d;queue[i+7]=std::max(0.,d-u);if(C<-1e-8)return i+1;
  for(int k=0;k<3;k++)out[3*i+k]=p[k];D[0]=d;D[1]=C;D[2]=u;D[3]=ds(p,target)/3.;D[6]=cap;D[7]=queue[i+7];D[13]=sd/3.;D[14]=it;D[15]=D[3]-D[13];
 }return 0;
}
