// One line of input = mask pair, 20 blue indices, comparison label,
// then bin count, tile to eliminate and proof operations. See PROOF.md.
#include "kernel.hpp"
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
int replay(const string& line,ostream* gridOutput){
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
    int g=number(f,256);need(g==64||g==120||g==128||g==240||g==256,"grid");
    Grid grid(g);vector<Tile> t;
    for(auto [i,j]:pairs)t.emplace_back(grid,i,j,a,b);
    int steps=0;
    function<void(vector<Tile>,int,const Grid&)> branch=[&](vector<Tile> t,int depth,const Grid& grid){
        need(depth<=8,"too many splits");
        for(;;){
            need(++steps<=5000,"length");
            string op;need(bool(f>>op),"missing operation");
            if(op=="E"){
                need(emptyTile(t)>=0,"no contradiction");
                return;
            }
            if(op=="R"){
                int rounds=number(f,100);need(rounds>0,"rounds");
                propagate(grid,t,rounds);
                continue;
            }
            need(emptyTile(t)<0,"only E allowed on empty state");
            if(op=="M"){
                int i=number(f,19),axis=number(f,2),cut=number(f,axis==2?grid.g:L);
                int rounds=number(f,50);need(rounds>0,"rounds");
                combine(grid,t,i,axis,cut,rounds);
                continue;
            }
            if(op=="A"){
                int i=number(f,19),lo=number(f,grid.g),hi=number(f,grid.g),rounds=number(f,50);
                need(lo<hi && rounds>0,"angle interval");
                window(grid,t,i,lo,hi,rounds);
                continue;
            }
            if(op=="T"){
                int i=number(f,19),n=number(f,grid.g);
                need(n>=2,"angle partition");
                vector<int> v{0};
                for(int k=1;k<n;k++){
                    int x=number(f,grid.g-1);
                    need(x>v.back(),"partition order");
                    v.push_back(x);
                }
                v.push_back(grid.g);
                for(int a=0;a<n;a++){
                    Board u=t;
                    for(int k=0;k<grid.g;k++)if(k<v[a]||k>=v[a+1])u[i].c[k].clear();
                    branch(move(u),depth+1,grid);
                }
                return;
            }
            if(op=="Q"){
                need((grid.g==120||grid.g==240) && gridOutput,"grid terminal");
                *gridOutput<<grid.g<<" 20 10000000\n";
                for(auto& d:t)for(auto& p:d.c){
                    *gridOutput<<p.size();
                    if(p.size()){
                        for(V n:{V{1,0},V{-1,0},V{0,1},V{0,-1}})
                            *gridOutput<<" "<<mn(p,n);
                    }
                    *gridOutput<<"\n";
                }
                return;
            }
            if(op=="B"){
                need(grid.g==120 && number(f,256)==256,"rebin");
                Grid next(256);
                regrid(grid,next,t);
                branch(move(t),depth+1,next);
                return;
            }
            if(op=="F"){
                need(grid.g==256||grid.g==240||grid.g==120||grid.g==64||grid.g==128,"unsupported refinement");
                Grid next(grid.g*2);
                refine(grid,next,t);
                branch(move(t),depth+1,next);
                return;
            }
            if(op=="G"){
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
                    branch(move(u),depth+1,grid);
                }
                return;
            }
            if(op=="S"){
                int id=number(f,19),axis=number(f,1),cut=number(f,L);
                #ifdef TRACE
                cerr<<"Split tile "<<id<<" axis "<<axis<<" cut "<<cut<<"\n";
                #endif
                for(Z sign:{-1,1}){
                    auto u=t;
                    V v{sign*(1-axis),sign*axis};
                    for(auto& p:u[id].c)narrow(p,{{v,sign*cut}});
                    branch(move(u),depth+1,grid);
                }
                return;
            }
            if(op=="P"){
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
            throw runtime_error("unrecognized operation");
        }
    };
    branch(move(t),0,grid);
    need((f>>ws).peek()==EOF,"trailing input");
    return label;
}
int main(int argc,char** argv){
    vector<string> rows;string row;
    while(getline(cin,row))rows.push_back(row);
    if(rows.empty()){cerr<<"empty input\n";return 1;}
    ofstream output;
    if(argc>1){
        if(argc!=2||rows.size()!=1)return 1;
        output.open(argv[1]);if(!output)return 1;
    }
    vector<int> result(rows.size());vector<string> errors(rows.size());
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<(int)rows.size();i++){
        try{result[i]=replay(rows[i],argc==2?&output:nullptr);}
        catch(const exception& e){errors[i]=e.what();}
    }
    int counts[3]={};
    for(size_t i=0;i<rows.size();i++){
        if(!errors[i].empty()){
            cerr<<"REJECT record "<<i+1<<": "<<errors[i]<<"\n";return 1;
        }
        counts[result[i]]++;
    }
    if(argc==2){
        if(output.tellp()<=0)return 1;
        output.close();if(!output)return 1;
        cout<<"Enclosure reconstructed. Grid verification pending.\n";
        return 0;
    }
    cout<<"PASS "<<rows.size()<<" assignment eliminations.\n";
}
