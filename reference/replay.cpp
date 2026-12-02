// Independent forward replay in inertial equinoctial elements p, ex, ey, normalized mass, time.
#include <cstdio>
#include <cmath>
#include <algorithm>
#include <vector>
#include <array>
using namespace std;
using Y=array<double,5>;
extern "C" int propagate(int n,int deg,const double *th,const double *cr,const double *ct,const double *u,double A,double c,double limit,double initial_throttle,double burn_rate,double k_minus_one,const double* C,const double* B,const double* K,double* out,const double* origin){
 Y y, comp={0,0,0,0,0};copy_n(origin,5,y.begin());copy(y.begin(),y.end(),out);
 for(int i=0;i<n;i++){
   double dtot=th[i+1]-th[i];int steps=max(1,int(ceil(dtot/limit)));double h=dtot/steps;
   for(int sub=0;sub<steps;sub++){
     Y stage[12];
     for(int j=0;j<12;j++){
       Y s=y;
       for(int l=0;l<j;l++)if(K[12*j+l]!=0)for(int k=0;k<5;k++)s[k]+=h*K[12*j+l]*stage[l][k];
       double frac=(sub+C[j])/steps,theta=th[i]+dtot*frac,co=cos(theta),si=sin(theta),g=2*frac-1;
       double w=1+s[1]*co+s[2]*si,p=s[0],root=sqrt(p),dt=p*root/(w*w);
       // Transfer the archived always-on steering with a prescribed throttle as a
       // function of flight time. Mass remains a separately integrated state.
       double fuel_fraction=1-burn_rate*s[4];
       if(fuel_fraction<=0)return -2;
       double throttle=u[i]*initial_throttle*pow(fuel_fraction,k_minus_one);
       if(throttle<0 || throttle>1.0000000001)return -3;
       double ar=0,at=0;
       if(u[i]!=0){
         double r1=0,r2=0,t1=0,t2=0;
         for(int l=deg-1;l>0;l--){double rr=2*g*r1-r2+cr[i*deg+l],tt=2*g*t1-t2+ct[i*deg+l];r2=r1;r1=rr;t2=t1;t1=tt;}
         ar=g*r1-r2+cr[i*deg];at=g*t1-t2+ct[i*deg];double scale=A*throttle/(s[3]*hypot(ar,at));ar*=scale;at*=scale;
       }
       stage[j]={dt*2*p*root*at/w,dt*root*(ar*si+((w+1)*co+s[1])*at/w),dt*root*(-ar*co+((w+1)*si+s[2])*at/w),-dt*A*throttle/c,dt};
     }
     for(int k=0;k<5;k++){
       double inc=0;for(int j=0;j<12;j++)inc+=B[j]*stage[j][k];
       double adj=inc*h-comp[k],next=y[k]+adj;comp[k]=(next-y[k])-adj;y[k]=next;
     }
     if(!isfinite(y[0])||!isfinite(y[4])||y[0]<=0)return -1;
   }
   copy(y.begin(),y.end(),out+5*(i+1));
 }
 return 0;
}
