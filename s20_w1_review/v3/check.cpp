// One line of input = mask pair, 20 blue indices, comparison label,
// then bin count, tile to eliminate and proof operations. See PROOF.md.
#include "path.hpp"
#include "gap.hpp"
#include "moved.hpp"
using namespace geo;
#ifdef TRACE
#include "trace.hpp"
#endif
void need(bool ok,const char* why){if(!ok)throw runtime_error(why);}
int number(istringstream& s,int hi){
    int x=-1;need(bool(s>>x)&&x>=0&&x<=hi,"invalid number");return x;
}
int replay(const string& line){
    istringstream f(line);
    int a=number(f,(1<<22)-1);need(f.get()=='_', "separator");
    int b=number(f,(1<<22)-1);
    need(__builtin_popcount(a)==20 && __builtin_popcount(b)==20,"mask");
    vector<pair<int,int>> pairs;int seen=0;
    for(int i=0;i<22;i++)if(a>>i&1){
        int j=number(f,21);seen|=1<<j;pairs.emplace_back(i,j);
    }
    need(seen==b,"bijection");
    int label=number(f,2); // used solely for reporting
    int g=number(f,256);need(g==32||g==40||g==64||g==128||g==240||g==256,"grid");
    Grid grid(g);vector<Tile> t;
    for(auto [i,j]:pairs)t.emplace_back(grid,i,j,a,b);
    int steps=0;
    function<void(vector<Tile>,int)> branch=[&](vector<Tile> t,int depth){
        need(depth<=1,"too many splits");
        int target=number(f,22),last=-1;
        unique_ptr<Source> src;
        auto dead=[&](){for(int i=0;i<20;i++)if(t[i].dead())return i;return -1;};
        while(dead()==-1){
            need(++steps<=60000,"length");
            int op=number(f,405);
            if(op==404){
                need(moveTest(grid,t),"ineffective displaced mark");
                last=-1;
                continue;
            }
            if(op==405){
                need(target==22,"gap target");
                Gap g;g.axis=number(f,1);
                int seen=0;
                for(int& i:g.group){
                    i=number(f,19);seen|=1<<i;
                }
                need(__builtin_popcount(seen)==5,"gap indices");
                for(auto [i,j,l,r]:g.pairs(grid,t)){
                    #ifdef TRACE
                    cerr<<"Gap "<<i<<" "<<j<<" left max "<<l<<" right min "<<r<<"\n";
                    #endif
                    auto u=t;
                    g.restrictTo(grid,u,i,j,l,r);
                    branch(move(u),depth+1);
                }
                return;
            }
            if(op==403){
                need(target==21,"split target");
                int id=number(f,19),axis=number(f,1),cut=number(f,L);
                #ifdef TRACE
                cerr<<"Split tile "<<id<<" axis "<<axis<<" cut "<<cut<<"\n";
                #endif
                for(Z sign:{-1,1}){
                    auto u=t;
                    V v{sign*(1-axis),sign*axis};
                    for(auto& p:u[id].c)narrow(p,{{v,sign*cut}});
                    branch(move(u),depth+1);
                }
                return;
            }
            if(op==402){
                need(target==20,"path target");
                int count=number(f,2);need(count>0,"empty path list");
                int code=-1;
                for(int k=0;k<count;k++){
                    Path p;
                    p.axis=number(f,1);p.level=number(f,4);
                    need(bool(f>>p.sign)&&p.sign>=-1&&p.sign<=1,"sign");
                    p.split=number(f,4);
                    for(auto& j:p.id)j=number(f,19);
                    int c=View(grid,t,p.axis).test(p);
                    #ifdef TRACE
                    tracePath(View(grid,t,p.axis),p);
                    #endif
                    if(count==1)need(c==400,"unforced path");
                    else{
                        need(p.axis==k && c>=0 && c<400 && (!k||c==code),"incompatible paths");
                        code=c;
                    }
                }
                return;
            }
            if(op==401){need(slices(grid,t),"ineffective slice");last=-1;}else if(op==400){
                need(chords(grid,t),"ineffective chord operation");last=-1;
            }else{
                int from=op/20,to=op%20;
                need(from!=to,"self constraint");
                if(from!=last)src=make_unique<Source>(grid,t[from]);
                last=from;
                need(src->apply(grid,t[to]),"ineffective separation operation");
            }
        }
        need(dead()==target,"target is not empty");
        #ifdef TRACE
        cerr<<"Empty tile "<<target<<"\n";
        #endif
    };
    branch(move(t),0);
    need((f>>ws).peek()==EOF,"trailing input");
    return label;
}
int main(){
    vector<string> rows;string row;
    while(getline(cin,row))rows.push_back(row);
    if(rows.empty()){cerr<<"empty input\n";return 1;}
    vector<int> result(rows.size());vector<string> errors(rows.size());
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<(int)rows.size();i++){
        try{result[i]=replay(rows[i]);}
        catch(const exception& e){errors[i]=e.what();}
    }
    int counts[3]={};
    for(size_t i=0;i<rows.size();i++){
        if(!errors[i].empty()){
            cerr<<"REJECT record "<<i+1<<": "<<errors[i]<<"\n";return 1;
        }
        counts[result[i]]++;
    }
    cout<<"PASS "<<rows.size()<<" assignments eliminated. By comparison label: "
        <<counts[2]<<" first screen, "<<counts[1]<<" second, "<<counts[0]<<" later.\n";
}
