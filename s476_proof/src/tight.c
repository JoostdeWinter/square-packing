/* Optional test data generator. Independently visit the prefix trees by
   recursion, retaining the tightest leaf of each rule in each column. */
#define TEST_ONLY
#include "replay.c"
typedef struct { i64 low; int id; Box b; } Worst;
static void walk(const unsigned char **p, const unsigned char *end, int id,
                 Box b, int depth, Worst *w) {
  if(*p>=end || depth>150)die("truncated or deep tree");
  int op=*(*p)++;
  if(op=='Q') {
    if(!outside(&b))die("outside");
    return;
  }
  if(op=='x'||op=='y'||op=='u'){
    Box a,c;
    halve(&b,op=='x'?0:op=='y'?1:2,&a,&c);
    walk(p,end,id,a,depth+1,w);
    walk(p,end,id,c,depth+1,w);
    return;
  }
  if(op!='T' && op!='P')die("opcode");
  Ctx k;
  if(!prepare(&b,&k))die("preparation");
  i64 tmp[3]={0,0,0};
  i64 lb=op=='T'?sat(first_order(&k,tmp)):paired(&b,&k);
  if(lb<=0)die("uncertified leaf");
  int j=op=='T'?0:1;
  if(lb<w[j].low)w[j]=(Worst){lb,id,b};
}
int main(int argc,char **argv){
  if(argc!=4)die("usage: tight certificate guide output");
  init(argv[1]);
  unsigned char *data=read_guide(argv[2]);
  FILE *f=fopen(argv[3],"wb");
  if(!f)die("output");
  Worst *mins=calloc(COLUMN*2,sizeof(Worst));
  if(!mins)die("allocation");
  fprintf(f,"rule root ticks x0 x1 y0 y1 u0 u1\n");
  for(int col=0;col<NJ;col++){
    #pragma omp parallel for schedule(dynamic,8)
    for(int q0=0;q0<COLUMN;q0++){
      int id=col*COLUMN+q0;
      const unsigned char *p=line[id],*end=line[id+1]-1;
      Worst *w=mins+2*q0;
      w[0].low=w[1].low=INT64_MAX;
      walk(&p,end,id,root(id),0,w);
      if(p!=end)die("trailing data");
    }
    for(int j=0;j<2;j++) {
      Worst m={.low=INT64_MAX};
      for(int q0=0;q0<COLUMN;q0++) if(mins[2*q0+j].low<m.low)m=mins[2*q0+j];
      if(m.low==INT64_MAX)die("missing rule");
      Box b=m.b;
      fprintf(f,"%c %d %lld %lld %lld %lld %lld %lld %lld\n","TP"[j],m.id,(long long)m.low,
        (long long)b.X0,(long long)b.X1,(long long)b.Y0,(long long)b.Y1,(long long)b.U0,(long long)b.U1);
      fflush(f);
    }
  }
  free(mins);
  free(data);
  if(fclose(f))die("output close");
  puts("Tightest examples written.");
  return 0;
}
