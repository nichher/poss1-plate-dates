#include <math.h>
#include <stdint.h>
#include <string.h>
#define RE 6378.137
static const double AU=1.495978707e8;
/* K[i][j][a]: points of pattern i in the umbra at altitude a when pattern sits on plate j. pts of pattern i are l[st[i]..st[i+1]) */
void kmat(int np,const int*st,const double*l,const double*F,const double*O,const double*S,int na,const double*RG,int nj,const int*js,uint16_t*K){
 double al=(696000.0-RE)/AU;
 for(int i=0;i<np;i++)for(int jj=0;jj<nj;jj++){int j=js[jj];const double*f=F+9*j,*o=O+3*j,*s=S+3*j;uint16_t*R=K+((long)i*nj+jj)*na;
  double oo=o[0]*o[0]+o[1]*o[1]+o[2]*o[2],os=o[0]*s[0]+o[1]*s[1]+o[2]*s[2];
  double uc=f[6]*s[0]+f[7]*s[1]+f[8]*s[2]; if(uc>0.8)continue;
  for(int k=st[i];k<st[i+1];k++){const double*q=l+3*k;double U[3];for(int c=0;c<3;c++)U[c]=q[0]*f[c]+q[1]*f[3+c]+q[2]*f[6+c];
   double b=U[0]*o[0]+U[1]*o[1]+U[2]*o[2],us=U[0]*s[0]+U[1]*s[1]+U[2]*s[2];if(us>0.7)continue;
   for(int a=0;a<na;a++){double r2=RG[a]*RG[a],d=-b+sqrt(b*b-oo+r2),x=-(os+d*us),t=RE-x*al,pp=r2-x*x;R[a]+=(x>0&&t>0&&pp<t*t);}}}
}
/* flags for points on their own plate */
void flags(int n,const double*l,const int*g,const double*F,const double*O,const double*S,int na,const double*RG,uint8_t*out){
 double al=(696000.0-RE)/AU;
 for(int k=0;k<n;k++){int p=g[k];const double*f=F+9*p,*o=O+3*p,*s=S+3*p,*q=l+3*k;double U[3];for(int j=0;j<3;j++)U[j]=q[0]*f[j]+q[1]*f[3+j]+q[2]*f[6+j];
  double b=U[0]*o[0]+U[1]*o[1]+U[2]*o[2],oo=o[0]*o[0]+o[1]*o[1]+o[2]*o[2],us=U[0]*s[0]+U[1]*s[1]+U[2]*s[2],os=o[0]*s[0]+o[1]*s[1]+o[2]*s[2];
  for(int a=0;a<na;a++){double r2=RG[a]*RG[a],d=-b+sqrt(b*b-oo+r2),x=-(os+d*us),t=RE-x*al,pp=r2-x*x;out[(long)k*na+a]=(x>0&&t>0&&pp<t*t);}}
}
static uint64_t s0,s1;static inline uint64_t rn(void){uint64_t a=s0,b=s1;s0=b;a^=a<<23;s1=a^b^(a>>17)^(b>>26);return s1+b;}
/* nr swaps within strata. pos: n plate positions (index into the j axis); src: pattern currently at each position; strata given as contiguous blocks bs[0..nb] over positions.
   out[r][a] = sum K[src[tau(p)]][pos p][a] */
void swaps(int n,const int*jpos,const int*src,int nb,const int*bs,int nr,int na,int nj,const uint16_t*K,uint64_t seed,int32_t*out){
 s0=seed*0x9E3779B97F4A7C15ULL+1;s1=seed^0xD1B54A32D192ED03ULL;for(int i=0;i<20;i++)rn();
 int p[1024];for(int i=0;i<n;i++)p[i]=src[i];
 for(int r=0;r<nr;r++){int32_t*o=out+(long)r*na;memset(o,0,na*sizeof(int32_t));
  for(int b=0;b<nb;b++)for(int i=bs[b+1]-1;i>bs[b];i--){int m=i-bs[b]+1;int k=bs[b]+(int)(((rn()>>32)*(uint64_t)m)>>32);int t=p[i];p[i]=p[k];p[k]=t;}
  for(int i=0;i<n;i++){const uint16_t*q=K+((long)p[i]*nj+jpos[i])*na;for(int a=0;a<na;a++)o[a]+=q[a];}}
}
