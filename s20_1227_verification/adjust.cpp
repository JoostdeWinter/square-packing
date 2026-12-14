// Some v3 hints do not end at exactly the first contradiction in this
// implementation. Generate alternate direct proofs and verify from zero.
#define main verification_main
#include "geometry.cpp"
#undef main
int main(int argc,char**argv){
 auto a=lines("spec/v3/assignments.txt"),p=lines("spec/v3/proofs.txt");
 for(int k=1;k<argc;k++){
  int id=stoi(argv[k]);auto text=p.at(id-1);
  Input in(a.at(id-1));Reader r(id,text);
  int g=r.num(32,256),target=r.num(0,19);State st(in,g);
  const Grid& d=grid(g);
  vector<int> ops,original;int cmd;
  while(r.s>>cmd)original.push_back(cmd);
  require(r.s.eof(),"unexpected command");
  auto use=[&](int op){
   if(st.dead())return;
   if(op<400){
    int i=op%20,j=op/20;require(op>=0&&i!=j);
    if(!Profile(d,st.t[j]).apply(d,st.t[i]))return;
   }else if(op==400||op==401){if(!st.lines(op==401))return;}
   else if(op==404){if(!st.moves())return;}
   else throw runtime_error("expected direct proof");
   ops.push_back(op);
  };
  for(int op:original)use(op);
  int before=ops.size(),empty=-1;
  for(int j=0;j<12&&!st.dead();j++){
   use(400);if(j%2)use(401);
   for(int f=0;f<20;f++)for(int i=0;i<20;i++)if(in.nb[i][f])use(20*f+i);
   if(j%3==0)use(404);
  }
  for(int i=0;i<20;i++)if(!live(st.t[i])){empty=i;break;}
  require(empty>=0,"inconclusive");
  string proof=to_string(g)+" "+to_string(empty);for(int op:ops)proof+=" "+to_string(op);
  Reader verify(id,proof);verify.solve(in,true);
  cout<<id<<" "<<original.size()<<" "<<before<<" "<<ops.size()<<" "<<proof<<"\n";
 }
}
