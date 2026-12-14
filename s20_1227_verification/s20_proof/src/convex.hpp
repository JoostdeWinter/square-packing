// Integer plane operations for the side-five audit. Coordinates in microunits.
#pragma once
#include <bits/stdc++.h>
using namespace std;
using I = long long;
using W = __int128;
struct Point {
    I x=0,y=0;
    bool operator<(const Point& b)const {return tie(x,y)<tie(b.x,b.y);}
    bool operator==(const Point& b)const {return x==b.x&&y==b.y;}
    Point operator-(Point b)const {return {x-b.x,y-b.y};}
    Point operator+(Point b)const {return {x+b.x,y+b.y};}
};
using P = vector<Point>;
struct HP { I a=0,b=0,k=0; };
struct Bound { I l=0,r=0,b=0,t=0; };
using Walls = vector<HP>;
struct Ban {Walls p;Bound b;};
inline I fl(W x,W y){
    if (!y) throw domain_error("zero denominator");
    W r=x%y;
    return (I)(x/y)-(r && ((r<0)!=(y<0)));
}
inline I dot(const HP& f,Point v){return v.x*f.a+v.y*f.b;}
inline I eval(HP f,Point p){return dot(f,p)-f.k;}
inline I cross(Point a,Point b,Point c){
    Point u=b-a,v=c-a;
    return u.x*v.y-v.x*u.y;
}
inline I mx(const P& p,HP f){
    I ans=LLONG_MIN;
    for(auto x:p) ans=max(ans,dot(f,x));
    return ans;
}
inline I mn(const P& p,HP f){return -mx(p,{-f.a,-f.b,0});}
inline Bound bbox(const P& p){
    auto a=p.at(0);Bound r{a.x,a.x,a.y,a.y};
    for(Point x:p){r.l=min(r.l,x.x);r.r=max(r.r,x.x);r.b=min(r.b,x.y);r.t=max(r.t,x.y);}
    return r;
}
inline P hull(P pts){
    // Construct two monotone chains with opposite curvature.
    if(pts.size()<2)return pts;
    if(pts.size()==2){
        if(pts[1]<pts[0])swap(pts[0],pts[1]);
        if(pts[0]==pts[1])pts.pop_back();
        return pts;
    }
    sort(pts.begin(),pts.end());
    if(pts.front()==pts.back())return P{pts.front()};
    // Build both monotone chains in one workspace; same vertex order as
    // appending the reverse of the upper chain with endpoints removed.
    // Allow up to two complete copies during construction, including
    // the repeated initial vertex during the walk. Reuse the input storage.
    static thread_local Point local[129];
    unique_ptr<Point[]> extra;
    Point* down=local;
    if(pts.size()>64){extra.reset(new Point[2*pts.size()+1]);down=extra.get();}
    size_t n=0;
    for(auto x:pts){
        if(n&&x==down[n-1])continue;
        while(n>1&&cross(down[n-2],down[n-1],x)<=0)--n;
        down[n++]=x;
    }
    size_t bottom=n;
    for(auto it=pts.rbegin();it!=pts.rend();++it){
        if(*it==down[n-1])continue;
        while(n>bottom&&cross(down[n-2],down[n-1],*it)<=0)--n;
        down[n++]=*it;
    }
    pts.assign(down,down+n-1);
    return pts;
}
inline Walls facets(const P& p){
    Walls f;
    if(p.size()<3)return f;
    f.reserve(p.size());
    for(size_t j=0;j<p.size();++j){
        auto e=p[j]-p[j?j-1:p.size()-1];
        f.push_back({e.y,-e.x,e.y*p[j].x-e.x*p[j].y});
    }
    return f;
}
// Add all corners of the smallest integer box enclosing the rational crossing.
inline void enclose(P& v,Point a,Point b,I ga,I gb){
    W den=(W)ga-gb;
    W x=(W)b.x*ga-(W)a.x*gb, y=(W)b.y*ga-(W)a.y*gb;
    I X=fl(x,den),Y=fl(y,den);
    bool dx=x%den!=0,dy=y%den!=0;
    v.push_back({X,Y});
    if(dx)v.push_back({X+1,Y});
    if(dy)v.push_back({X,Y+1});
    if(dx&&dy)v.push_back({X+1,Y+1});
}
inline P cut(const P& p,HP f){
    if(p.empty() || mn(p,f)>f.k)return {};
    if(mx(p,f)<=f.k)return p;
    P ans; ans.reserve(p.size()+8);
    Point a=p.back(); I u=eval(f,a);
    for(Point b:p){
        I v=eval(f,b);
        if(u<=0)ans.push_back(a);
        if((u<0&&v>0)||(u>0&&v<0))enclose(ans,a,b,u,v);
        a=b;u=v;
    }
    return hull(move(ans));
}
inline bool meets(const P& a,const P& b){
    auto apart=[](const P& s,const P& t){
        for(size_t i=0,j=s.size()-1;i<s.size();j=i++)
            if(all_of(t.begin(),t.end(),[&](Point r){return cross(s[j],s[i],r)<0;}))return true;
        return false;
    };
    return min(a.size(),b.size())>=3&&!apart(a,b)&&!apart(b,a);
}
inline Ban add(const P& a,const Walls& A,const P& b,const Walls& B){
    auto u=bbox(a),v=bbox(b);
    Ban result{{},{u.l+v.l,u.r+v.r,u.b+v.b,u.t+v.t}};
    result.p.reserve(A.size()+B.size());
    auto append=[&](const Walls& ff,const P& s){
        for(auto f:ff){f.k+=mx(s,f);result.p.push_back(f);}
    };
    append(A,b);append(B,a);return result;
}
// Only vertices of p and exits along its edges are needed for conv(p minus int(obstacle)).
inline bool apart_box(const Bound& b,const HP& f){
    return (f.a>=0?b.l:b.r)*f.a+(f.b>=0?b.b:b.t)*f.b>=f.k;
}
inline P noninterior_hull(P p,const Walls& planes,const Bound* known_box=nullptr){
    if(planes.empty()||p.empty())return p;
    auto outside=[&](Point z){
        for(const auto& f:planes)if(dot(f,z)>=f.k)return true;
        return false;
    };
    // A separating plane for the entire polygon is a cheap exact exit.
    // Probe a few directions, then fall back to the full vertex test.
    if(planes.size()>=4){
        for(size_t h : {size_t(0),planes.size()/2,planes.size()/4,3*planes.size()/4}){
            const auto& f=planes[h];
            if(known_box?apart_box(*known_box,f):(dot(f,p.front())>=f.k&&mn(p,f)>=f.k))return p;
        }
    }
    size_t i=0;
    while(i<p.size()&&outside(p[i]))++i;
    if(i==p.size())return p;
    P ans; ans.reserve(p.size()+8);
    auto crossing=[&](Point a,Point b){ // a inside, b outside
        I best=1,other=0;
        for(HP f:planes){
            I w=eval(f,b);
            if(w<=0)continue;
            I z=-eval(f,a);
            if(W(w)*best>W(z)*other){best=z;other=w;}
        }
        if(other)enclose(ans,a,b,-best,other);
    };
    bool prev=false;Point a=p[i];
    size_t k=i;
    for(size_t j=1;j<=p.size();++j){
        if(++k==p.size())k=0;
        Point b=p[k];bool now=(j<p.size()&&outside(b));
        if(now)ans.push_back(b);
        if(now!=prev){if(now)crossing(a,b);else crossing(b,a);}
        prev=now;a=b;
    }
    return hull(move(ans));
}
inline P remove_forbidden(const P& p,const Ban& ban){
    if(p.empty()||ban.p.empty())return p;
    auto v=bbox(p),w=ban.b;
    if(v.l>=w.r||v.r<=w.l||v.b>=w.t||v.t<=w.b)return p;
    return noninterior_hull(p,ban.p);
}
// An approximate intersection only suggests lattice points. Every accepted
// point is inside the board and passes every input half-plane in integers.
inline P safe_uncached(const Walls& w,I U){
    struct FloatPoint{double x,y;};
    double L=U;vector<FloatPoint> one{{0,0},{L,0},{L,L},{0,L}},two;
    one.reserve(24);two.reserve(24);
    for(auto f:w){
        if(one.empty())return {};
        auto h=[&](FloatPoint p){return f.a*p.x+f.b*p.y-f.k;};
        // An inactive inequality leaves the vertex order unchanged.
        if(all_of(one.begin(),one.end(),[&](FloatPoint p){return h(p)<=0;}))continue;
        two.clear();auto x=one.back();double u=h(x);
        for(auto y:one){
            double v=h(y);
            if((u<0&&v>0)||(v<0&&u>0)){
                double b=v/(v-u);
                two.push_back({b*x.x+(1-b)*y.x,b*x.y+(1-b)*y.y});
            }
            if(v<=0)two.push_back(y);
            u=v;x=y;
        }
        one.swap(two);
    }
    if(one.empty())return {};
    FloatPoint o{};
    for(auto z:one){o.x+=z.x;o.y+=z.y;}
    o.x/=one.size();o.y/=one.size();
    P ans;ans.reserve(2*one.size()+4);
    auto insert=[&](double x,double y){
        if(!(x>=-2&&y>=-2&&x<=L+2&&y<=L+2))return false;
        // Test the four lattice corners together. For a face (a,b,k)
        // their dot products differ from the first by 0, b, a and a+b.
        I X=floor(x),Y=floor(y);
        unsigned mask=15;
        if(X<0||X>U)mask&=12;
        if(Y<0||Y>U)mask&=10;
        if(X+1<0||X+1>U)mask&=3;
        if(Y+1<0||Y+1>U)mask&=5;
        if(!mask)return false;
        for(const auto& f:w){
            I slack=f.k-dot(f,{X,Y});
            if(slack>=max(I(0),f.a)+max(I(0),f.b))continue;
            unsigned hits=(slack>=0) | (unsigned(slack>=f.b)<<1)
                        | (unsigned(slack>=f.a)<<2) | (unsigned(slack>=f.a+f.b)<<3);
            mask&=hits;
            if(!mask)return false;
        }
        while(mask){
            int d=__builtin_ctz(mask);mask&=mask-1;
            ans.push_back({X+(d>>1),Y+(d&1)});
        }
        return true;
    };
    for(auto z:one){
        if(insert(z.x,z.y))continue;
        double r=max(abs(o.x-z.x),abs(o.y-z.y));
        for(double dist:{2.,8.,64.,2048.,1e8}){
            double a=dist>=r?1.:dist/r;
            if(insert(z.x+a*(o.x-z.x),z.y+a*(o.y-z.y))||a==1)break;
        }
    }
    return hull(move(ans));
}


// Cache only exact repeats of the full, ordered integer inequality list.
// The index selects a candidate. A hit requires byte equality and equal U.
inline P safe(const Walls& w,I U){
    if(w.size()<12 || w.size()>2048)return safe_uncached(w,U);
    static_assert(is_trivially_copyable_v<HP> && sizeof(HP)==3*sizeof(I));
    struct Item{Walls walls; I side=0; P points;};
    static thread_local array<Item,512> memo;
    auto n=w.size();
    uint64_t h=uint64_t(w.front().k)*131+uint64_t(w[n/2].k)*1777+uint64_t(w.back().k)*7+n;
    auto& x=memo[(h*11400714819323198485ull)>>55];
    if(x.side==U&&x.walls.size()==n&&!memcmp(x.walls.data(),w.data(),n*sizeof(HP)))return x.points;
    auto points=safe_uncached(w,U);
    x.side=U;x.walls=w;x.points=points;
    return points;
}
