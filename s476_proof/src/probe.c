/* Diagnostics only. Nothing here can certify all roots. */
#define TEST_ONLY
#include "replay.c"

int main(int argc,char **argv){
  if(argc!=3)die("usage: probe certificate action");
  init(argv[1]);
  if(!strcmp(argv[2],"tree")){
    unsigned char buf[65536];
    if(!fgets((char *)buf,sizeof(buf),stdin))die("test input");
    size_t n0=strcspn((const char *)buf,"\r\n");
    Stats s=replay(0,buf,buf+n0);
    printf("accepted first tree only, minimum %lld\n",(long long)s.low);
  }else if(!strcmp(argv[2],"check")){
    char op;
    long long x,y,u,X,Y,U;
    while(scanf(" %c %lld %lld %lld %lld %lld %lld",&op,&x,&X,&y,&Y,&u,&U)==7){
      Box b={x,X,y,Y,u,U};
      if(x<0||x>=X||X>132*ONE||y<0||y>=Y||Y>132*ONE||u<0||u>=U||U>UMAX)
        die("test box");
      Ctx k;
      if(!prepare(&b,&k))die("probe preparation");
      i64 w[3]={0,0,0};
      if(op!='T' && op!='P')die("test rule");
      i128 v=op=='T'?first_order(&k,w):paired(&b,&k);
      printf("margin %lld\n",(long long)sat(v));
    }
  }else if(!strcmp(argv[2],"file")){
    unsigned char *data=read_guide("bad.txt");
    free(data);
    puts("guide framing valid");
  }else die("test action");
  return 0;
}
