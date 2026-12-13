#include "suggest.hpp"
#include <omp.h>
#include "moved.hpp"
#include "choose.hpp"
using namespace geo;
string attempt(const Grid& grid,string line,int rounds,int mode){
    istringstream f(line);int a,b;char sep;f>>a>>sep>>b;
    vector<Tile> t;vector<pair<int,int>> marks;
    for(int i=0;i<22;i++)if(a>>i&1){
        int j;f>>j;marks.emplace_back(i,j);t.emplace_back(grid,i,j,a,b);
    }
    function<string(vector<Tile>,int,bool)> run=[&](vector<Tile> t,int rounds,bool split)->string{
    vector<string> history;
    auto done=[&](int i){
        ostringstream s;s<<i;
        for(auto& h:history)s<<' '<<h;
        return s.str();
    };
    for(int i=0;i<20;i++)if(t[i].dead())return done(i);
    auto near=[](V a,V b,Z radius){V d=a-b;return dot(d,d)<=radius*radius;};
    for(int it=0;it<rounds;it++){
        bool changed=chords(grid,t);
        if(changed)history.push_back("400");
        for(int i=0;i<20;i++)if(t[i].dead())return done(i);
        if(it%2==1 && slices(grid,t)){changed=true;history.push_back("401");}
        for(int i=0;i<20;i++)if(t[i].dead())return done(i);
        for(int j=0;j<20;j++){
            Source S(grid,t[j]);
            for(int i=0;i<20;i++)if(i!=j && near(t[i].r,t[j].r,20*U/10) && near(t[i].b,t[j].b,20*U/10)){
                if(S.apply(grid,t[i])){
                    history.push_back(to_string(j*20+i));changed=true;
                    if(t[i].dead())return done(i);
                }
            }
        }
        if(mode&&it%3==0){if(moveTest(grid,t)){changed=true;history.push_back("404");}for(int i=0;i<20;i++)if(t[i].dead())return done(i);}
        if(!changed&&(!mode||it>=3))break;
    }
    auto h=searchPaths(grid,t);
    if(!h.empty())return done(20)+ " 402"+h;
    if(split && mode==0 && a==2097119 && b==3145725 && grid.g>=128){
        const int i=13;
        const Z cut=25040000;
        auto half=[&](Z sign){
            auto u=t;
            for(auto& p:u[i].c)narrow(p,{{{sign,0},sign*cut}});
            return run(move(u),9,false);
        };
        auto l=half(-1),r=half(1);
        if(l!="-"&&r!="-")return done(21)+" 403 13 0 "+to_string(cut)+" "+l+" "+r;
        cerr<<"split failures "<<(l=="-")<<" "<<(r=="-")<<"\n";
    }
    if(split&&mode==3){
        auto cuts=candidates(grid,t);
        for(auto c:cuts){
            int i=c.tile,axis=c.axis;
            Z cut=c.bound;
            auto half=[&](Z sign){
                auto u=t;
                for(auto& p:u[i].c)narrow(p,{{{sign*(1-axis),sign*axis},sign*cut}});
                if(!u[i].dead()){
                    auto hit=searchPaths(grid,u);
                    if(!hit.empty())return string("20 402")+hit;
                }
                return run(move(u),13,false);
            };
            auto l=half(-1);
            if(l=="-")continue;
            auto r=half(1);
            if(r!="-")return done(21)+" 403 "+to_string(i)+" "+to_string(axis)+" "+to_string(cut)+" "+l+" "+r;
        }
    }
    if(split&&mode==2){
        Gap g=bestGap(grid,t);
        auto pairs=g.pairs(grid,t);
        if(pairs.size()>7)return "-";
        string out=done(22)+" 405 "+to_string(g.axis);
        for(int i:g.group)out+=" "+to_string(i);
        for(auto [i,j,l,r]:pairs){
            auto u=t;
            g.restrictTo(grid,u,i,j,l,r);
            auto proof=run(move(u),16,false);
            if(proof=="-")return "-";
            out+=" "+proof;
        }
        return out;
    }
    return "-";
    };
    string out=run(move(t),rounds,true);
    return out=="-"?out:to_string(grid.g)+" "+out;
}
int main(int argc,char** argv){
    if(argc!=4)return 2;
    int g=atoi(argv[1]),rounds=atoi(argv[2]),mode=atoi(argv[3]);
    if(!(g==32||g==40||g==64||g==128||g==240||g==256)||rounds<1||rounds>44||mode<0||mode>3)return 2;
    Grid grid(g);
    vector<string> cases;string s;while(getline(cin,s))cases.push_back(s);
    vector<string> proofs(cases.size());
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<(int)cases.size();i++)proofs[i]=attempt(grid,cases[i],rounds,mode);
    int ok=0;
    for(auto& p:proofs){cout<<p<<"\n";ok+=p!="-";}
    cerr<<grid.g<<" bins: "<<ok<<" of "<<cases.size()<<"\n";
}
