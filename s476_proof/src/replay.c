/* Guided replay. The guide contains no numerical values. All inequalities,
   symmetries and subdomain endpoints are recomputed. See ../PROOF.md. */
#include "cover.h"

typedef struct {i64 split,first,pair,skip,low;} Stats;
static const unsigned char *line[ROOTS+1];

/* Index exactly one nonempty, newline-terminated prefix tree per root. */
static unsigned char *read_guide(const char *file) {
  FILE *f=fopen(file,"rb");
  if(!f || fseek(f,0,SEEK_END)) die("guide open");
  long size=ftell(f);
  if(size<2*ROOTS || size>128L*1024*1024 || fseek(f,0,SEEK_SET)) die("guide size");
  unsigned char *data=malloc((size_t)size);
  if(!data || fread(data,1,(size_t)size,f)!=(size_t)size || fgetc(f)!=EOF || ferror(f))
    die("guide read");
  fclose(f);
  const unsigned char *p=data,*end=data+size;
  for(int id=0;id<ROOTS;id++){
    line[id]=p;
    const unsigned char *nl=memchr(p,'\n',(size_t)(end-p));
    if(!nl || nl==p)die("missing or empty tree");
    p=nl+1;
  }
  if(p!=end)die("extra data after last tree");
  line[ROOTS]=end;
  return data;
}

static Stats replay(int id,const unsigned char *p,const unsigned char *end) {
  Box pending[160];
  int sp=0;
  Stats s={0,0,0,0,INT64_MAX};
  pending[sp++]=root(id);
  while(sp){
    if(p>=end)die("incomplete tree");
    Box b=pending[--sp];
    unsigned char op=*p++;
    if(op=='x'||op=='y'||op=='u'){
      int d=op=='x'?0:op=='y'?1:2;
      i64 width=d==0?b.X1-b.X0:d==1?b.Y1-b.Y0:b.U1-b.U0;
      if(width<512 || sp+2>160)die("split too deep");
      halve(&b,d,&pending[sp+1],&pending[sp]);
      sp+=2;
      s.split++;
    }else if(op=='Q'){
      if(!outside(&b))die("false symmetry exclusion");
      s.skip++;
    }else if(op=='T'||op=='P'){
      Ctx k;
      if(!prepare(&b,&k))die("invalid geometric neighbourhood");
      i64 unused[3]={0,0,0};
      i128 v=op=='T'?first_order(&k,unused):paired(&b,&k);
      if(v<=0){
        fprintf(stderr,"root %d, rule %c, lower estimate %lld ticks\n",
                id,op,(long long)sat(v));
        die("uncertified leaf");
      }
      s.low=min64(s.low,sat(v));
      if(op=='T')s.first++;else s.pair++;
    }else die("unknown guide token");
  }
  if(p!=end)die("trailing tokens");
  if(s.split+1!=s.first+s.pair+s.skip)die("leaf count");
  return s;
}

#ifndef TEST_ONLY
int main(int argc,char **argv){
  if(argc!=3)die("usage: replay certificate guide");
  init(argv[1]);
  unsigned char *data=read_guide(argv[2]);
  i64 low=INT64_MAX,first=0,pair=0,skip=0,split=0;
  for(int col=0;col<NJ;col++){
    #pragma omp parallel for schedule(dynamic,8) reduction(+:first,pair,skip,split) reduction(min:low)
    for(int id=col*COLUMN;id<(col+1)*COLUMN;id++){
      Stats s=replay(id,line[id],line[id+1]-1);
      low=min64(low,s.low);
      first+=s.first;pair+=s.pair;skip+=s.skip;split+=s.split;
    }
    printf("column %2d/11  certified %lld  outside %lld\n",
      col+1,(long long)(first+pair),(long long)skip);
    fflush(stdout);
  }
  free(data);
  if(first+pair+skip!=ROOTS+split || low<=0 || low==INT64_MAX)die("coverage");
  printf("roots %d splits %lld first %lld paired %lld outside %lld open 0 minimum %lld\n",
    ROOTS,(long long)split,(long long)first,(long long)pair,(long long)skip,(long long)low);
  puts("PASS: s(476) = 22");
  return 0;
}
#endif
