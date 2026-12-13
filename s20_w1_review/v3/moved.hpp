#pragma once
#include "geometry.hpp"
namespace geo {
Poly moved(V anchor,int color){
    Poly out;
    if(color)anchor={anchor.y,L-anchor.x};
    if(anchor.x!=H && anchor.x!=L-H)return out;
    for(V offset:Poly{{5000000,0},{4500000,-500000},{4500000,500000},{4000000,-1000000},{4000000,1000000},{1215000,-1215000},{1215000,1215000}}){
        V q{anchor.x+((anchor.x==H)?offset.x:-offset.x),anchor.y+offset.y};
        out.push_back(color?V{L-q.y,q.x}:q);
    }
    return out;
}
bool moveTest(const Grid& grid,vector<Tile>& t){
    bool changed=false;
    for(int col=0;col<2;col++){
        Poly holes;
        for(int j=0;j<22;j++){
            V q=mark(22*col+j);
            if(none_of(t.begin(),t.end(),[&](const Tile& a){return (col?a.b:a.r)==q;}))holes.push_back(q);
        }
        for(int i=0;i<20;i++){
            auto& a=t[i];V q=col?a.b:a.r;
            auto moves=moved(q,col);if(moves.empty())continue;
            bool forced=true;
            for(int k=0;k<grid.g;k++){
                Poly& p=a.c[k];if(p.empty())continue;
                auto& b=grid.bins[k];Poly parts;
                for(auto h:holes){
                    Poly v=p;if(b.anchor(v,h)){parts.insert(parts.end(),v.begin(),v.end());forced=false;}
                }
                Poly y=p;
                for(auto m:moves)if(!b.anchor(y,m))break;
                parts.insert(parts.end(),y.begin(),y.end());
                parts=hull(move(parts));
                if(parts!=p){changed=true;p=move(parts);}
            }
            if(a.dead())return true;
            if(forced)for(int j=0;j<20;j++)if(i!=j){
                for(auto m:moves){
                    if(dot(m-t[j].r,m-t[j].r)>2*U*U||dot(m-t[j].b,m-t[j].b)>2*U*U)continue;
                    for(int k=0;k<grid.g;k++){
                        auto& p=t[j].c[k];if(p.empty())continue;
                        vector<Cut> h;auto& b=grid.bins[k];
                        for(V n:{b.a.v,b.b.v}){
                            Z w=b.radial(n);
                            for(int l=0;l<4;l++,n=n.rot())h.push_back({n,dot(n,m)+w});
                        }
                        changed|=narrow(p,h);
                    }
                }
                if(t[j].dead())return true;
            }
        }
    }
    return changed;
}
}
