/* Query the original interval lower bound on boxes containing specified poses.
   Intended only for comparison with the separate exact clipping routine.
   The production verifier never calls this code. */
#define NO_MAIN
#include "verify.c"

int main(void){
  FILE *fp=fopen("side27.txt","r");
  char tag[16]; int side,mesh; long long denom;
  if(!fp || fscanf(fp,"%15s%d%d%lld",tag,&side,&mesh,&denom)!=4 ||
     strcmp(tag,"FINITE") || side!=27 || mesh!=24 || denom!=(1LL<<32)) return 1;
  SC=1LL<<32; N=KK=27; NJ=14;
  if(load_finite(fp)!=9) return 2;
  fclose(fp); tables(); UMAX=isqrt2();
  long long x,y,u;
  while(scanf("%lld%lld%lld",&x,&y,&u)==3){
    if(x<=0 || y<=0 || x>=312*ONE || y>=312*ONE || u<=0 || u>UMAX)return 3;
    int a=x>>F, b=y>>F, j=u>>(M-6);
    Box z={(i64)a<<F,(i64)(a+1)<<F,(i64)b<<F,(i64)(b+1)<<F,
           (i64)j<<(M-6),min64(UMAX,(i64)(j+1)<<(M-6))};
    first_tilt=(j==0);
    int seen=0; i64 best=FAIL;
    for(int k=0;k<110;k++){
      if(z.X0>x || z.X1<x || z.Y0>y || z.Y1<y || z.U0>u || z.U1<u || outside(&z))return 4;
      int kind; i64 w[3]={0}; i64 t=bound(&z,w,&kind);
      if(t>0){seen++; if(t>best)best=t;}
      if(seen>=7)break;
      /* Cyclic bisection. Only follow the child containing this pose. */
      int d=k%3; Box l,h; halve(&z,d,&l,&h);
      z=(d==0?x<=l.X1:(d==1?y<=l.Y1:u<=l.U1))?l:h;
    }
    printf("%lld %d\n",(long long)best,seen);
  }
  return 0;
}
