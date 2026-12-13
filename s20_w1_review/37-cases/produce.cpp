#include "kernel.hpp"
#include "choose.hpp"
#include "pathsearch.hpp"
#include <omp.h>
using namespace geo;
string run(const Grid& g,Board t,int count,int rounds,int mode){
    string out;
    auto done=[&](string z){return out+z;};
    set<pair<int,int>> used;
    for(int it=0;it<=count;it++){
        if(emptyTile(t)>=0)return done(" E");
        auto h=searchPaths(g,t);
        if(!h.empty())return done(" P"+h);
        if(it==count)break;
        View v(g,t,0);Z score=-1,cut=0;int id=0,axis=0;
        for(int i=0;i<20;i++)for(int a:{0,1}){
            if(used.count({i,a}))continue;
            auto w=a?v.y[i]:v.x[i];
            Z m=(w.lo+w.hi)/2,s=(w.hi-w.lo)*(min(m,L-m)+14*U/10);
            if(s>score){score=s;cut=m;id=i;axis=a;}
        }
        if(score<0)break;
        used.insert({id,axis});
        out+=" M "+to_string(id)+" "+to_string(axis)+" "+to_string(cut)+" "+to_string(rounds);
        if(!combine(g,t,id,axis,cut,rounds))return done(" E");
        out+=" R 4";
        if(!propagate(g,t,4))return done(" E");
    }
    if(mode>=2)for(int pass=0;pass<2;pass++){
        int boundary=0;
        while(boundary<g.g&&g.bins[boundary].b.v.x>=g.bins[boundary].b.v.y)boundary++;
        vector<pair<int,int>> keys;
        for(int i=0;i<20;i++){
            int n=0;for(auto& p:t[i].c)if(!p.empty())n++;
            keys.push_back({-n,i});
        }
        sort(keys.begin(),keys.end());
        for(auto [unused,i]:keys){
            for(int side:{0,1}){
                vector<int> bins;
                for(int k=0;k<g.g;k++)if((k>boundary)==bool(side)&&!t[i].c[k].empty()&&View::slope(g.bins[k])>=900)bins.push_back(k);
                if(bins.empty())continue;
                if(!side)reverse(bins.begin(),bins.end());
                bins.resize((bins.size()+pass)/(1+pass));
                auto [a,b]=minmax_element(bins.begin(),bins.end());
                out+=" A "+to_string(i)+" "+to_string(*a)+" "+to_string(*b+1)+" 12";
                if(!window(g,t,i,*a,*b+1,12))return done(" E");
            }
            out+=" R 4";
            if(!propagate(g,t,4))return done(" E");
            auto h=searchPaths(g,t);
            if(!h.empty())return done(" P"+h);
        }
    }
    if(mode==3){
        Grid big(g.g*2);
        refine(g,big,t);
        propagate(big,t,25);
        auto h=run(big,t,0,9,0);
        if(h!="-")return out+" F R 25"+h;
        return "-";
    }
    if(mode==1){
        auto b=bestGap(g,t);auto pairs=b.pairs(g,t);
        if(pairs.size()>7)return "-";
        out+=" G "+to_string(b.axis);
        for(int j:b.group)out+=" "+to_string(j);
        for(auto [i,j,l,r]:pairs){
            auto u=t;
            b.restrictTo(g,u,i,j,l,r);
            propagate(g,u,17);
            auto proof=run(g,move(u),0,9,0);
            if(proof=="-")return "-";
            out+=" R 17"+proof;
        }
        return out;
    }
    return "-";
}
string attempt(const string& row,int bins,int mode){
    if(mode==0)return "-";
    Grid g(bins);
    istringstream f(row);int a,b;char sep;f>>a>>sep>>b;
    Board t;
    for(int i=0;i<22;i++)if(a>>i&1){
        int j;f>>j;t.emplace_back(g,i,j,a,b);
    }
    if(mode>=4){
        propagate(g,t,27);
        Gap h;
        if(mode==4)h={0,{11,12,13,14,15}};
        else h={0,{4,5,6,7,8}};
        string out=to_string(g.g)+" R 27 G "+to_string(h.axis);
        for(int id:h.group)out+=" "+to_string(id);
        for(auto [i,j,l,r]:h.pairs(g,t)){
            auto u=t;h.restrictTo(g,u,i,j,l,r);propagate(g,u,21);
            auto proof=run(g,move(u),9,10,0);
            if(proof=="-")return "-";
            out+=" R 21"+proof;
        }
        return out;
    }
    propagate(g,t,24);
    auto h=run(g,move(t),bins==64?12:13,9,mode);
    return h=="-"?h:to_string(g.g)+" R 24"+h;
}
int main(){
    vector<string> rows;vector<int> modes,bins;string s;
    int g,m;
    while(cin>>g>>m && getline(cin,s)){
        if((g!=64&&g!=120)||m<0||m>5)return 2;
        rows.push_back(s);modes.push_back(m);bins.push_back(g);
    }
    vector<string> output(rows.size());
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<(int)rows.size();i++)output[i]=attempt(rows[i],bins[i],modes[i]);
    for(auto& line:output)cout<<line<<"\n";
}
