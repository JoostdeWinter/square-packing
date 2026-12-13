#pragma once
#include "moved.hpp"
#include "path.hpp"
#include "gap.hpp"
namespace geo {
using Board=vector<Tile>;
int emptyTile(const Board& t){
    for(int i=0;i<20;i++)if(t[i].dead())return i;
    return -1;
}
bool near(V a,V b){return dot(a-b,a-b)<=4*U*U;}
bool propagate(const Grid& g,Board& t,int rounds){
    if(emptyTile(t)>=0)return false;
    for(int it=0;it<rounds;it++){
        bool changed=chords(g,t);
        if(emptyTile(t)>=0)return false;
        if(it%2==1)changed|=slices(g,t);
        if(emptyTile(t)>=0)return false;
        for(int j=0;j<20;j++){
            Source source(g,t[j]);
            for(int i=0;i<20;i++)if(i!=j && near(t[i].r,t[j].r)&&near(t[i].b,t[j].b)){
                changed|=source.apply(g,t[i]);
                if(t[i].dead())return false;
            }
        }
        if(it%3==0)changed|=moveTest(g,t);
        if(emptyTile(t)>=0)return false;
        if(!changed&&it>=3)break;
    }
    return true;
}
void unite(Board& a,const Board& b){
    for(int i=0;i<20;i++)for(size_t k=0;k<a[i].c.size();k++){
        Poly& p=a[i].c[k];auto& q=b[i].c[k];
        if(q.empty()||p==q)continue;
        if(p.empty()){p=q;continue;}
        p.insert(p.end(),q.begin(),q.end());p=hull(move(p));
    }
}
bool combine(const Grid& g,Board& t,int id,int axis,Z cut,int rounds){
    Board out;
    for(Z s:{-1,1}){
        auto u=t;
        if(axis<2){
            for(auto& p:u[id].c)narrow(p,{{{s*(1-axis),s*axis},s*cut}});
        }else{
            for(int k=0;k<g.g;k++)if((s<0)==(k>=cut))u[id].c[k].clear();
        }
        if(propagate(g,u,rounds)){
            if(out.empty())out=move(u);
            else unite(out,u);
        }
    }
    if(out.empty()){t[0].c=State(g.g);return false;}
    t=move(out);return true;
}
}
namespace geo {
// Test only a consecutive block of angles of one tile. Other tiles
// receive no conditional information.
bool window(const Grid& g,Board& t,int id,int lo,int hi,int rounds){
    Board u=t;
    for(int k=0;k<g.g;k++)if(k<lo||k>=hi)u[id].c[k].clear();
    bool ok=propagate(g,u,rounds);
    for(int k=lo;k<hi;k++){
        if(ok)t[id].c[k]=move(u[id].c[k]);else t[id].c[k].clear();
    }
    return !t[id].dead();
}
bool refine(const Grid& g,const Grid& next,Board& t){
    int factor=next.g/g.g;
    for(auto& a:t){
        State out(next.g);
        for(int k=0;k<next.g;k++){
            auto& p=out[k];p=a.c[k/factor];if(p.empty())continue;
            auto& b=next.bins[k];Z h=b.wall;
            for(V n:{V{1,0},V{0,1}}){
                narrow(p,{{n,h}});narrow(p,{{{-n.x,-n.y},h-L}});
            }
            if(!p.empty()&&b.anchor(p,a.r))b.anchor(p,a.b);
        }
        a.c=move(out);
    }
    return emptyTile(t)<0;
}
}
namespace geo {
void regrid(const Grid& g,const Grid& next,Board& t){
    // Compare rays via cross multiplication. Adjacent closed bins meet
    // at a shared ray. The old bounds hold at both endpoints.
    for(auto& tile:t){
        State state(next.g);
        for(int k=0;k<next.g;k++){
            auto& p=state[k];auto& b=next.bins[k];
            for(int j=0;j<g.g;j++){
                auto& a=g.bins[j];
                if(dot(a.a.v.rot(),b.b.v)<=0||dot(b.a.v.rot(),a.b.v)<=0)continue;
                auto& q=tile.c[j];p.insert(p.end(),q.begin(),q.end());
            }
            if(p.empty())continue;
            p=hull(move(p));
            for(V n:{V{1,0},V{0,1}}){
                narrow(p,{{n,b.wall}});narrow(p,{{{-n.x,-n.y},b.wall-L}});
            }
            if(!p.empty()&&b.anchor(p,tile.r))b.anchor(p,tile.b);
        }
        tile.c=move(state);
    }
}
}
