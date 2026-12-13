// Planar cuts for strict side-five packings. Units are 10^-7.
#pragma once
#include <bits/stdc++.h>
namespace geo {
using namespace std;
using Z=long long;
using W=__int128_t;
constexpr Z U=10000000,H=U/2,L=5*U;
struct V {
    Z x,y;
    V rot()const{return {-y,x};}
    V operator-(V b)const{return {x-b.x,y-b.y};}
    bool operator<(V b)const{return tie(x,y)<tie(b.x,b.y);}
    bool operator==(V b)const{return x==b.x && y==b.y;}
};
Z dot(V a,V b){return a.x*b.x+a.y*b.y;}
using Poly=vector<V>;
Poly hull(Poly a){
    sort(a.begin(),a.end());a.erase(unique(a.begin(),a.end()),a.end());
    if(a.size()<3)return a;
    Poly p;
    for(int pass=0;pass<2;pass++){
        size_t start=p.size();
        for(V v:a){
            while(p.size()>=start+2 && dot((p.back()-p[p.size()-2]).rot(),v-p.back())<=0)p.pop_back();
            p.push_back(v);
        }
        p.pop_back();reverse(a.begin(),a.end());
    }
    return p;
}
struct Cut {V n;Z b;}; // n dot x >= b
// Add the corners of the outward integer box at a rational crossing.
void crossBox(Poly& out,V a,V b,Z s,Z t){
    Z d=s+t;
    W x=W(a.x)*t+W(b.x)*s,y=W(a.y)*t+W(b.y)*s;
    Z i=x/d,j=y/d;
    out.push_back({i,j});
    if(x%d)out.push_back({i+1,j});
    if(y%d)out.push_back({i,j+1});
    if(x%d && y%d)out.push_back({i+1,j+1});
}
// Replace by an outer hull of the points satisfying ANY one of the cuts.
bool narrow(Poly& p,const vector<Cut>& cuts){
    if(p.empty())return false;
    // On a partially kept edge it suffices to retain its extreme
    // feasible point and the kept endpoint. Compare fractions exactly.
    auto good=[&](V v){
        for(const auto& h:cuts)if(dot(h.n,v)>=h.b)return true;
        return false;
    };
    if(all_of(p.begin(),p.end(),good))return false;
    Poly out;
    V a=p.back();bool x=good(a);
    for(V b:p){
        bool y=good(b);
        if(y)out.push_back(b);
        if(x!=y){
            V l=x?b:a,r=x?a:b;
            Z f=1,t=0;
            for(const auto& h:cuts){
                Z z=dot(h.n,r)-h.b;
                if(z<=0)continue;
                Z u=h.b-dot(h.n,l);
                if(W(u)*t<W(f)*z){f=u;t=z;}
            }
            if(t)crossBox(out,l,r,f,t);
        }
        a=b;x=y;
    }
    out=hull(move(out));if(out==p)return false;p.swap(out);return true;
}
Z mn(const Poly& p,V n){
    Z z=LLONG_MAX;for(V v:p)z=min(z,dot(v,n));return z;
}
struct Ray{
    V v;Z d;
    Ray(int k,int g,bool curved){
        if(curved){
            int z=min(k,g-k);
            int y=min(z,g/6)+2*max(0,min(z,g/3)-g/6)+9*max(0,z-g/3);
            k=k<=g/2?y:4*g-y;g*=4;
        }
        v={g*g-k*k,2*g*k};d=g*g+k*k;
    }
    Z span(V n)const{return abs(dot(v,n))+abs(dot(v.rot(),n));}
};
struct Sector {
    Ray a,b,m;
    Z wall,outer,rho;
    Sector(int k,int g,bool curved):a(k,g,curved),b(k+1,g,curved),m(2*k+1,2*g,curved){
        auto radius=[](Ray q){
            return Z((W(H)*(q.v.x+q.v.y)*q.d-W(U)*q.v.x*q.v.y)/(W(q.d)*q.d));
        };
        rho=a.v.x>=a.v.y && b.v.x<=b.v.y ? 2071067 : min(radius(a),radius(b));
        wall=min(H*(a.v.x+a.v.y)/a.d,H*(b.v.x+b.v.y)/b.d);
        outer=max((W(H)*a.span(m.v)+a.d-1)/a.d,(W(H)*b.span(m.v)+b.d-1)/b.d);
    }
    bool anchor(Poly& p,V q)const{
        V n=m.v;
        for(int i=0;i<4;i++,n=n.rot()){
            Z t=dot(n,q)-outer;
            if(mn(p,n)<t)narrow(p,{{n,t}});
            if(p.empty())return false;
        }
        return true;
    }
    Z radial(V n)const{return W(H)*dot(n,m.v)/m.d;}
};
struct Grid{
    int g;
    vector<Sector> bins;
    vector<vector<Z>> threshold;
    Grid(int g):g(g),threshold(2*g,vector<Z>(g)){
        for(int k=0;k<g;k++)bins.emplace_back(k,g,g==240||g==120||g==480);
        for(int k=0;k<g;k++)for(int e=0;e<2;e++){
            auto& A=bins[k];V n=(e?A.b:A.a).v;
            for(int j=0;j<g;j++){
                auto& B=bins[j];
                Z other=min(W(H)*B.a.span(n)/B.a.d,W(H)*B.b.span(n)/B.b.d);
                threshold[2*k+e][j]=A.radial(n)+(k==j?A.radial(n):other);
            }
        }
    }
};
V mark(int i){
    static const Poly red=[](){
        Poly a;
        for(int j=0;j<5;j++)for(int x=10-5*(j%2);x<50;x+=10)
            a.push_back({x*(U/10),(9+8*j)*(U/10)});
        sort(a.begin(),a.end());return a;
    }();
    if(i<22)return red.at(i);
    V a=red.at(i-22);return {L-a.y,a.x};
}
using State=vector<Poly>;
struct Tile{
    V r,b;
    State c;
    // A competing mark q has some maximizing face v. Compare
    // v.(q-x) with all four signed components of the assigned point.
    static void nearest(Poly& p,const Sector& t,V owner,V q){
        Poly joined;
        V a=t.a.v,b=t.b.v;
        for(int d=0;d<4;d++,a=a.rot(),b=b.rot()){
            if(max(dot(a,q-owner),dot(b,q-owner))<0)continue;
            Poly part=p;
            V x=a,y=b;
            for(int z=1;z<4 && !part.empty();z++){
                x=x.rot();y=y.rot();
                narrow(part,{{x-a,dot(x,owner)-dot(a,q)},{y-b,dot(y,owner)-dot(b,q)}});
            }
            if(part==p)return;
            joined.insert(joined.end(),part.begin(),part.end());
        }
        p=hull(move(joined));
    }
    Tile(const Grid& grid,int i,int j,int ma,int mb):r(mark(i)),b(mark(22+j)),c(grid.g){
        // A selected mark of another tile must be strictly outside.
        // Only nearby marks need be used. Omitting a cut is always allowed.
        vector<V> blocked;vector<pair<V,V>> competitors;
        for(int id=0;id<44;id++){
            if(id==i||id==j+22)continue;
            V q=mark(id);
            if(dot(q-r,q-r)<=2*U*U && dot(q-b,q-b)<=2*U*U){
                if(((id<22?ma:mb)>>(id%22))&1)blocked.push_back(q);
                else competitors.push_back({id<22?r:b,q});
            }
        }
        using Key=tuple<int,int,int,vector<V>>;
        static thread_local map<Key,State> cache;
        auto key=Key{grid.g,i,j,blocked};
        auto it=cache.find(key);
        if(it!=cache.end()){c=it->second;return;}
        const int SUB=grid.g>96?2:6;
        for(int k=0;k<grid.g;k++){
            Poly all;
            for(int m=0;m<SUB;m++){
                Sector t(k*SUB+m,grid.g*SUB,grid.g==240||grid.g==120);
                Z a=t.wall,z=L-a;
                Poly p={{a,a},{z,a},{z,z},{a,z}};
                if(!t.anchor(p,r)||!t.anchor(p,b))continue;
                for(V q:blocked){
                    vector<Cut> h;
                    for(V n:{t.a.v,t.b.v}){
                        Z w=t.radial(n);
                        for(int l=0;l<4;l++,n=n.rot())h.push_back({n,dot(n,q)+w});
                    }
                    narrow(p,h);
                    if(p.empty())break;
                }
                for(auto [u,q]:competitors)if(!p.empty())nearest(p,t,u,q);
                all.insert(all.end(),p.begin(),p.end());
            }
            c[k]=hull(move(all));
        }
        if(cache.size()<2500)cache.emplace(move(key),c);
    }
    bool dead()const{for(auto& p:c)if(!p.empty())return false;return true;}
    pair<Z,Z> interval(const Grid& grid,V n)const{
        Z lo=0,hi=L;
        for(int k=0;k<grid.g;k++)for(V v:c[k]){
            lo=max(lo,dot(n,v)-grid.bins[k].rho);
            hi=min(hi,dot(n,v)+grid.bins[k].rho);
        }
        return {lo,hi};
    }
    bool strip(const Grid& grid,V n,Z lo,Z hi){
        if(lo>hi)return false;
        bool change=false;
        for(int k=0;k<grid.g;k++)if(!c[k].empty()){
            Z w=grid.bins[k].rho;
            change|=narrow(c[k],{{n,hi+w},{{-n.x,-n.y},w-lo}});
        }
        return change;
    }
};
bool chords(const Grid& grid,vector<Tile>& t){
    bool changed=false;
    for(V n:{V{1,0},V{0,1}}){
        vector<pair<Z,Z>> iv;
        for(auto& a:t)iv.push_back(a.interval(grid,n));
        for(auto [lo,hi]:iv)if(lo<=hi){
            unsigned bits=0;Z end=L;
            for(int i=0;i<20;i++)if(iv[i].first<=lo&&iv[i].second>=lo){
                bits|=1u<<i;end=min(end,iv[i].second);
            }
            if(__builtin_popcount(bits)>=5){
                t[0].c=State(grid.g);return true;
            }
            if(__builtin_popcount(bits)==4)
                for(int i=0;i<20;i++)if(!(bits>>i&1)){
                    changed|=t[i].strip(grid,n,lo,end);
                    if(t[i].dead())return true;
                }
        }
    }
    return changed;
}
// Exact lower chord bounds as a function of distance. The worst
// angular orientation is an endpoint or the diagonal.
struct Length {
    struct End{Z h,p;};
    End e[3];Z plateau;
    Length(const Sector& t){
        auto make=[](Ray q){
            return End{H*(q.v.x+q.v.y)/q.d,Z((W(U)*q.v.x*q.v.y+q.d*q.d-1)/(q.d*q.d))};
        };
        auto flat=[](Ray q){return U*q.d/max(q.v.x,q.v.y);};
        plateau=min(flat(t.a),flat(t.b));
        e[0]=make(t.a);e[1]=make(t.b);
        e[2]=(t.a.v.x>=t.a.v.y && t.b.v.x<=t.b.v.y)?End{7071067,H}:e[0];
    }
    Z dist(Z len)const{
        Z ans=U;
        for(auto f:e)ans=min(ans,f.h-(f.p*len+U-1)/U);
        return ans;
    }
    Z chord(Z d)const{
        Z z=plateau;
        for(auto f:e){
            if(d>=f.h)return 0;
            if(f.p)z=min(z,U*(f.h-d)/f.p);
        }
        return z;
    }
};
bool slices(const Grid& grid,vector<Tile>& t){
    vector<Length> lens;for(auto& x:grid.bins)lens.emplace_back(x);
    bool changed=false;
    for(V n:{V{1,0},V{0,1}}){
        vector<Z> levels;
        for(int u=1;u<50;u++)levels.push_back(u*(U/10));
        struct Box{int k;Z a,b;};
        vector<Box> boxes[20];
        for(int i=0;i<20;i++){
            auto [l,r]=t[i].interval(grid,n);
            if(l<=r){levels.push_back(l);levels.push_back(r);}
            for(int k=0;k<grid.g;k++){
                auto& p=t[i].c[k];
                if(!p.empty())boxes[i].push_back({k,mn(p,n),-mn(p,{-n.x,-n.y})});
            }
        }
        sort(levels.begin(),levels.end());levels.erase(unique(levels.begin(),levels.end()),levels.end());
        for(Z x:levels){
            Z guarantee[20],total=0;
            for(int i=0;i<20;i++){
                Z bound=2*U;
                for(auto b:boxes[i]){
                    bound=min(bound,lens[b.k].chord(max(x-b.a,b.b-x)));
                    if(!bound)break;
                }
                guarantee[i]=bound;total+=bound;
            }
            if(total>=L){t[0].c=State(grid.g);return true;}
            if(total<L-14142136)continue;
            for(int i=0;i<20;i++){
                Z room=L-total+guarantee[i];if(room>14142136)continue;
                for(auto b:boxes[i]){
                    auto& f=lens[b.k];if(f.plateau<room)continue;
                    Z r=f.dist(room);
                    if(r<=0||b.b<=x-r||b.a>=x+r)continue;
                    changed|=narrow(t[i].c[b.k],{{n,x+r},{{-n.x,-n.y},r-x}});
                }
                if(t[i].dead())return true;
            }
        }
    }
    return changed;
}
struct Source {
    struct Axis{V n;int id;Z lo;};
    vector<Axis> own,other;
    vector<int> live;
    Source(const Grid& grid,const Tile& t){
        for(int j=0;j<grid.g;j++)if(!t.c[j].empty())live.push_back(j);
        for(int k=0;k<grid.g;k++)for(int e=0;e<2;e++){
            auto& A=grid.bins[k];V n=(e?A.b:A.a).v;
            int id=2*k+e;
            for(int l=0;l<4;l++,n=n.rot()){
                Z z=LLONG_MAX;
                for(int j:live){
                    Z w=mn(t.c[j],n);
                    if(j==k)other.push_back({n,id,w});
                    z=min(z,w+grid.threshold[id][j]);
                }
                own.push_back({n,id,z});
            }
        }
    }
    bool apply(const Grid& grid,Tile& t)const{
        bool change=false;
        vector<Cut> h;
        for(int k=0;k<grid.g;k++)if(!t.c[k].empty()){
            Poly& p=t.c[k];h.clear();
            auto allowed=[&](V v){
                for(int a=8*k;a<8*k+8;a++)if(dot(v,own[a].n)>=own[a].lo)return true;
                for(auto& a:other)if(dot(v,a.n)>=a.lo+grid.threshold[a.id][k])return true;
                return false;
            };
            if(all_of(p.begin(),p.end(),allowed))continue;
            auto add=[&](V n,Z z){
                Z lo=LLONG_MAX,hi=LLONG_MIN;
                for(V v:p){Z d=dot(v,n);lo=min(lo,d);hi=max(hi,d);}
                if(lo>=z)return false;
                if(hi>=z)h.push_back({n,z});
                return true;
            };
            bool needed=true;
            for(int a=8*k;a<8*k+8 && needed;a++)needed=add(own[a].n,own[a].lo);
            if(!needed)continue;
            for(auto& a:other)if(!add(a.n,a.lo+grid.threshold[a.id][k])){needed=false;break;}
            if(needed)change|=narrow(p,h);
        }
        return change;
    }
};
}
