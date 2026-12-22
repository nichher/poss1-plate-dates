
#include <math.h>
#define RE 6378.137
/* flag points (local plate frame l, plate index g) placed on geometry of plate perm[g]; for nalt radii; accumulate counts per group key */
static const double AU=1.495978707e8;
void flags(int n,const double*l,const int*g,const int*perm,const double*F,const double*O,const double*S,int na,const double*RG,unsigned char*out){
 double al=(696000.0-RE)/AU;
 for(int k=0;k<n;k++){int p=perm[g[k]];const double*f=F+9*p,*o=O+3*p,*s=S+3*p;const double*q=l+3*k;double U[3];
  for(int j=0;j<3;j++)U[j]=q[0]*f[j]+q[1]*f[3+j]+q[2]*f[6+j];
  double b=U[0]*o[0]+U[1]*o[1]+U[2]*o[2],oo=o[0]*o[0]+o[1]*o[1]+o[2]*o[2],us=U[0]*s[0]+U[1]*s[1]+U[2]*s[2],os=o[0]*s[0]+o[1]*s[1]+o[2]*s[2];
  for(int a=0;a<na;a++){double r2=RG[a]*RG[a],d=-b+sqrt(b*b-oo+r2),x=-(os+d*us),t=RE-x*al,pp=r2-x*x;out[(long)k*na+a]=(x>0&&t>0&&pp<t*t);}}
}
/* swap null: sums per plate-swap: res[r][m][a] += flag where mask m (nm masks, bitfield) */
void swaps(int n,const double*l,const int*g,int np,const int*perms,int nr,const double*F,const double*O,const double*S,int na,const double*RG,int nm,const unsigned*mask,double*res){
 double al=(696000.0-RE)/AU;
 for(int r=0;r<nr;r++){const int*perm=perms+(long)r*np;double*R=res+(long)r*nm*na;
 for(int k=0;k<n;k++){int p=perm[g[k]];if(p<0)continue;const double*f=F+9*p,*o=O+3*p,*s=S+3*p;const double*q=l+3*k;double U[3];
  for(int j=0;j<3;j++)U[j]=q[0]*f[j]+q[1]*f[3+j]+q[2]*f[6+j];
  double us=U[0]*s[0]+U[1]*s[1]+U[2]*s[2]; if(us>0.7)continue;
  double b=U[0]*o[0]+U[1]*o[1]+U[2]*o[2],oo=o[0]*o[0]+o[1]*o[1]+o[2]*o[2],os=o[0]*s[0]+o[1]*s[1]+o[2]*s[2];unsigned mk=mask[k];
  for(int a=0;a<na;a++){double r2=RG[a]*RG[a],d=-b+sqrt(b*b-oo+r2),x=-(os+d*us),t=RE-x*al,pp=r2-x*x;
   if(x>0&&t>0&&pp<t*t)for(int m=0;m<nm;m++)if(mk>>m&1)R[m*na+a]+=1;}}}
}
