// Fast input path for strips. Coverage and grid validation are unchanged.
#define PACKED_ANGLES
#include "batch_split.cpp"

struct Node { I a,b; int depth; };
static bool read_compact(std::istream &in, int ix, bool dump) {
  char edge;
  int j,depth;
  I a,b,c,d,mid;
  if (!(in>>edge>>j>>depth>>a>>b>>c>>d>>mid) ||
      (edge!='x' && edge!='y') || j<0 || j>=84 || depth<1 || depth>8 ||
      b<1 || d<1 || b>1000000000000000LL || d>1000000000000000LL ||
      mid<1 || mid>12*G) return false;
  std::vector<Node> queue{{j,200,0}};
  angles.clear();
  directions.clear();
  nodes=leaves=clips=changes=0;
  maxdepth=0;
  least=std::numeric_limits<I>::max();
  for(size_t i=0;i<queue.size();i++) {
    auto t=queue[i];
    I u=t.a,v=t.b;
    if(v>1312200 || u<0 || u>v/2) return false;
    int start=int(queue.size());
    if(t.depth<depth){
      for(I z=3*u-1;z<=3*u+1;z++){
        I w=2*z-1+6*v;
        if(z>=0 && w*w<72*v*v) queue.push_back({z,3*v,t.depth+1});
      }
      if(int(queue.size())==start) return false;
    }
    int count=int(queue.size())-start;
    I p=std::max(I(0),2*u-1), q=2*v;
    I num=q*q+2*p*q-p*p, den=2*(q*q+p*p);
    W lower=W(a)*den+W(G)*num*b;
    if(lower<0) return false;
    W lo=lower/(W(b)*den);
    p=2*u+1;
    if((p+q)*(p+q)>=2*q*q){num=707107;den=1000000;}
    else {num=q*q+2*p*q-p*p;den=2*(q*q+p*p);}
    W upper=W(c)*den+W(G)*num*d;
    if(upper<0) return false;
    W limit=std::min(W(mid),(upper+W(d)*den-1)/(W(d)*den));
    if(lo>limit) return false;
    I x=edge=='x'?I(limit):mid, y=edge=='y'?I(limit):mid;
    angles.push_back({v*v-u*u,2*u*v,v*v+u*u,(AQ+v-1)/v,I(lo),I(lo),x,start,count,y});
  }
  if(angles.empty() || angles.size()>200000) return false;
  if(dump){
    std::cout<<angles.size()<<'\n';
    for(auto h:angles)
      std::cout<<h.C<<' '<<h.H<<' '<<h.E<<' '<<G/2<<" 0 "<<h.lo<<' '<<h.bottom<<' '<<h.hi<<' '<<h.top<<' '<<h.num<<' '<<h.start<<' '<<h.count<<'\n';
    return true;
  }
  directions.resize(angles.size());
  auto h=angles.front();
  Box box;
  box.x0=h.lo;box.y0=h.bottom;box.x1=h.hi;box.y1=h.top;
  select_direction(0);
  if(!decide(box,all_rectangles,0,0)) return false;
  std::cout<<"PASS "<<ix<<" "<<nodes<<" "<<leaves<<" "<<clips<<" "<<maxdepth<<" "<<least<<" "<<changes<<"\n";
  return true;
}
int main(int argc,char** argv){
  if(argc!=5 || std::string(argv[1])!="--compact")return one_tree(argc,argv);
  bool dump=std::string(argv[4])=="dump";
  if(!dump && std::string(argv[4])!="strip")return 2;
  strip_mode=true;cap=30000000;
  std::ifstream grid(argv[2]), in(argv[3]);
  int count;
  if(!grid_input(grid)||!(in>>count)||count<1||count>168)return 2;
  for(int i=0;i<count;i++)if(!read_compact(in,i,dump))return 1;
  std::string extra;
  return (in>>extra)?2:0;
}
