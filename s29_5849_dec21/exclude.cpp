// Integer exclusion of assigned-square cases. Build with GCC or Clang, C++17.
// The geometric method is based on the pair lemma and marker inequalities
// in FFMeat's packing-28-unit-squares, PROOF.md section 3. See the paper.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using Z = int64_t;
using Big = __int128;
using Set = uint32_t;
constexpr int countMarks = 32, unit = 4000000, halfUnit = unit/2;
constexpr int side = 5849000, wall = 2*side;
constexpr int Q = 1024;
constexpr Z infinityZ = Z(1)<<59;
constexpr int K = 48;
static_assert(K>3 && K<64);
void require(bool ok) {
    if (!ok) throw runtime_error("invalid input or calculation");
}
struct Vec { int x,y; };
Vec operator-(Vec a, Vec b) { return {a.x-b.x,a.y-b.y}; }
Vec flip(Vec a) { return {-a.x,-a.y}; }
Vec perp(Vec a) { return {-a.y,a.x}; }
Z proj(Vec a, Vec b) { return Z(a.x)*b.x+Z(a.y)*b.y; }
Z det(Vec a, Vec b) { return Z(a.x)*b.y-Z(a.y)*b.x; }
bool operator==(Vec a, Vec b) { return a.x==b.x && a.y==b.y; }
bool operator<(Vec a, Vec b) { return a.x==b.x ? a.y<b.y : a.x<b.x; }
struct Test {
    Vec dir;
    Z level;
    Z slack(Vec x) const { return proj(dir,x)-level; }
};
using Rule = vector<Test>;  // alternatives, at least one must hold
using Vertices = vector<Vec>;
struct Bounds {
    int l=wall,r=-wall,b=wall,t=-wall;
    void add(Vec p) {
        l=min(l,p.x); r=max(r,p.x); b=min(b,p.y); t=max(t,p.y);
    }
    bool distant(const Bounds &q) const {
        Z x=max({0,l-q.r,q.l-r}), y=max({0,b-q.t,q.b-t});
        return x*x+y*y>=2*Z(unit)*unit;
    }
};
void convex(Vertices &v,Vertices &h) {
    sort(v.begin(),v.end());
    v.erase(unique(v.begin(),v.end()),v.end());
    h.clear();
    if(v.size()<=2) { h=v; return; }
    h.reserve(v.size()*2);
    for(int pass=0;pass<2;pass++) {
        size_t first=h.size();
        for(Vec x:v) {
            while(h.size()>=first+2) {
                Vec u=h[h.size()-2],w=h.back();
                if(det(w-u,x-u)>0) break;
                h.pop_back();
            }
            h.push_back(x);
        }
        h.pop_back();
        reverse(v.begin(),v.end());
    }
}
// Enclose the point (a*(v-u)+b*u)/v in its smallest integer rectangle.
void enclose(Vertices &dst, Vec a, Vec b, Z u, Z v) {
    require(0<u && u<=v);
    auto ends=[&](int i,int j) {
        Big m=Big(i)*(v-u)+Big(j)*u;
        int n=int(m/v);
        Z rem=Z(m-Big(n)*v);
        return pair<int,int>{n-(rem<0),n+(rem>0)};
    };
    auto x=ends(a.x,b.x), y=ends(a.y,b.y);
    for(int i=x.first;i<=x.second;++i)
        for(int j=y.first;j<=y.second;++j) dst.push_back({i,j});
}
// These margins only decide whether to skip a cut. Accepted points and
// edge crossings always use the exact, unshifted integer inequalities.
constexpr Z coarse = Z(Q)*Q*50000, fine = Z(Q)*Q*14000;
Z threshold=fine;
struct Region {
    int index;
    Vertices poly;
    Bounds box;
    void fit() {
        box=Bounds{};
        for(Vec v:poly) box.add(v);
    }
    bool clip(const Rule &rule, Z margin=threshold) {
        if(poly.empty()) return false;
        if(rule.empty()) {poly.clear(); return true;}
        // A cheap sufficient reason to leave a polygon unchanged.
        if(rule.size()<10) for(const Test &f:rule) {
            Vec d=f.dir;
            Vec low={d.x>=0?box.l:box.r,d.y>=0?box.b:box.t};
            if(proj(d,low)>=f.level-margin) return false;
        }
        int n=int(poly.size());
        require(n<=1024);
        bool in[1024];
        int accept=0;
        bool deep=false;
        for(int j=0;j<n;++j) {
            Z best=-infinityZ;
            for(const Test &f:rule) {
                best=max(best,f.slack(poly[j]));
                if(best>=0)break;
            }
            deep|=best < -margin;
            in[j]=best>=0;
            accept+=in[j];
        }
        if(!accept) {poly.clear();return true;}
        if(!deep) return false;
        static Vertices cand; cand.clear();
        cand.reserve(accept+12);
        for(int j=0;j<n;++j) if(in[j]) {
            cand.push_back(poly[j]);
            for(int k:{(j+n-1)%n,(j+1)%n}) if(!in[k]) {
                // Furthest accepted point from j along the edge to k.
                Z u=0,v=1;
                for(const Test &f:rule) {
                    Z d=f.slack(poly[j]);
                    if(d<=0) continue;
                    Z e=d-f.slack(poly[k]);
                    if(Big(d)*v>Big(u)*e) {u=d; v=e;}
                }
                if(u) enclose(cand,poly[j],poly[k],u,v);
            }
        }
        static Vertices h;
        convex(cand,h);
        if(h==poly) return false;
        poly.swap(h);
        fit();
        return true;
    }
};

Vec normals[4*K], mark[countMarks];
Z length[K], offset[K][K];
int bound[K];
Z minimumWidth[K];
bool incident(int a,int k) { return k==a || k==(a+1)%K; }
int ray(int a,int axis,int end) { return (a+K*axis+end)%(4*K); }

void angles() {
    int got=0;
    cin>>got;
    require(cin && got==K);

    int s[K+1]{};
    for(int a=0;a<=K;++a) {
        cin>>s[a];
        require(cin && s[a]>=0 && s[a]<=Q && (!a || s[a-1]<s[a]));
        if(a<K) {
            int k=s[a];
            length[a]=Q*Q+k*k;
            normals[a]={Q*Q-k*k,2*k*Q};
            for(int i=1;i<4;i++) normals[a+i*K]=perp(normals[a+(i-1)*K]);
        }
    }
    require(s[0]==0 && s[K]==Q);
    for(int a=0;a<K;a++) {
        int b=(a+1)%K;
        auto support=[&](int h,Vec g) {
            Z total=abs(proj(g,normals[h]))+abs(det(g,normals[h]));
            return Z(Big(halfUnit)*total/length[h]);
        };
        Vec ex{1,0};
        bound[a]=wall-int(min(support(a,ex),support(b,ex)));
        for(int k=0;k<K;k++) {
            Z d=s[a+1]-s[a];
            if(incident(a,k))
                offset[a][k]=Z(Big(halfUnit)*length[k]*(2*Q*Q-d*d)/(2*Q*Q));
            else
                offset[a][k]=min(support(a,normals[k]),support(b,normals[k]));
        }
    }
    for(int k=0;k<K;k++) {
        minimumWidth[k]=infinityZ;
        for(int a=0;a<K;a++)minimumWidth[k]=min(minimumWidth[k],offset[a][k]);
    }
}
// For u < v < w in a quadrant, v = (B*u + C*w)/A. Certify the
// target contribution of every possible shortcut using the integer table.
// Outside [u,w) the middle ray cannot be an endpoint of target bin a.
// Endpoints u,w can only have their source thresholds lowered by taking
// all source bins. The retained allowance of 1 accounts for rounding.
void checkShortcuts() {
    for(int u=0;u<K;u++) for(int v=u+1;v<K;v++) for(int w=v+1;w<K;w++) {
        Z A=det(normals[u],normals[w]), B=det(normals[v],normals[w]);
        Z C=det(normals[u],normals[v]);
        require(A>0 && B>0 && C>0);
        for(int a=0;a<K;a++) if(a<u || a>=w) {
            require(!incident(a,v));
            require(Big(offset[a][v]+1)*A >=
                    Big(offset[a][u])*B + Big(offset[a][w])*C);
        }
    }
}
struct Domain {
    vector<Region> parts;
    Bounds box;
    bool refresh() {
        parts.erase(remove_if(parts.begin(),parts.end(),
                    [](const Region &r){return r.poly.empty();}),parts.end());
        box=Bounds{};
        for(auto &r:parts) {
            box.add({r.box.l,r.box.b});
            box.add({r.box.r,r.box.t});
        }
        return !parts.empty();
    }
};
constexpr Set bit(int i) { return Set(1)<<i; }
Set local[countMarks]{};
struct Profile {
    vector<vector<Rule>> tests;
    Domain initial;
    void reduce(Region &r,int rounds) const {
        if(r.poly.empty())return;
        for(int k=0;k<rounds;k++) {
            bool diff=false;
            for(auto &v:tests[r.index]) {
                diff|=r.clip(v);
                if(r.poly.empty()) return;
            }
            if(!diff) return;
        }
    }
    Profile(int i,Set missing):tests(K) {
        Vec m=mark[i];
        for(int a=0;a<K;a++) {
            auto &list=tests[a];
            for(int u=0;u<4;u++) {
                Rule own;
                for(int end:{0,1}) {
                    int r=ray(a,u,end);
                    Vec g=normals[r];
                    own.push_back({g,proj(g,m)-halfUnit*length[r%K]});
                }
                list.push_back(move(own));
            }
            for(int j=0;j<countMarks;j++) if(local[i]&bit(j)) {
                Vec p=mark[j];
                if(missing&bit(j)) {
                    for(int u=0;u<4;u++) {
                        Rule near;
                        for(int end:{0,1}) {
                            Vec g=normals[ray(a,u,end)];
                            if(proj(g,m-p)<=0) {near.clear(); break;}
                            Vec f=g;
                            for(int z=0;z<3;z++) {
                                f=perp(f);
                                near.push_back({g-f,proj(g,m)-proj(f,p)});
                            }
                        }
                        if(!near.empty()) list.push_back(move(near));
                    }
                } else {
                    Rule avoid;
                    for(int u=0;u<4;u++) for(int end:{0,1}) {
                        int r=ray(a,u,end);
                        Vec g=normals[r];
                        avoid.push_back({g,proj(g,p)+offset[a][r%K]});
                    }
                    list.push_back(move(avoid));
                }
            }
            constexpr int reach=2840000;
            int w=bound[a],l=max(m.x-reach,-w),b=max(m.y-reach,-w);
            int h=min(m.x+reach,w),t=min(m.y+reach,w);
            if(l>h || b>t) continue;
            Region r{a,{{l,b},{h,b},{h,t},{l,t}},{l,h,b,t}};
            reduce(r,3);
            if(!r.poly.empty()) initial.parts.push_back(move(r));
        }
        initial.refresh();
    }
};
map<Set,Profile> store[countMarks];
const Profile *profile[countMarks];
using State=array<Domain,countMarks>;
vector<int> active;

// One source tile supplies necessary conditions for all the others.
using Mask=uint64_t;
inline int first(Mask n) {return __builtin_ctzll(n);}
inline Mask flag(int i){return Mask(1)<<i;}
struct Separation {
    Z any[4*K],endOnly[4*K];
    Mask keep[4],restore[K][4],ready;
    const Domain *origin;
    // The extrema of two perpendicular projections give all four signs.
    void put(Z *v,const Region &r,int k) {
        Vec n=normals[k];
        Z low=infinityZ,high=-infinityZ,bot=infinityZ,top=-infinityZ;
        for(Vec x:r.poly) {
            Z p=proj(n,x),q=det(n,x);
            low=min(low,p); high=max(high,p);
            bot=min(bot,q); top=max(top,q);
        }
        Z w=offset[r.index][k];
        v[k]=min(v[k],low+w);
        v[k+K]=min(v[k+K],bot+w);
        v[k+2*K]=min(v[k+2*K],w-high);
        v[k+3*K]=min(v[k+3*K],w-top);
    }
    void need(int k) {
        if(ready&flag(k)) return;
        ready|=flag(k);
        for(auto &r:origin->parts) put(any,r,k);
    }
    void update(const Domain &src) {
        origin=&src;
        ready=0;
        fill_n(any,4*K,infinityZ);
        fill_n(endOnly,4*K,infinityZ);
        for(auto &r:src.parts) {
            put(endOnly,r,r.index);
            put(endOnly,r,(r.index+1)%K);
        }
#ifdef ALL_RAYS
        for(int q=0;q<4;q++) {
            keep[q]=flag(K)-1;
            for(int a=0;a<K;a++) restore[a][q]=0;
        }
#else
        // If a non-endpoint alternative follows from the failure of both
        // outer tests, suppress it except across a target axis.
        for(int i=0;i<K;i++) for(int q=0;q<4;q++) restore[i][q]=0;
        for(int q=0;q<4;q++) {
            int st[K],s=0;
            Mask live=0;
            for(int j=0;j<K;j++) {
                int w=q*K+j;
                if(endOnly[w]==infinityZ) continue;
                while(s>=2) {
                    int u=st[s-2],v=st[s-1];
                    Vec a=normals[u],b=normals[v],c=normals[w];
                    if(Big(endOnly[v]-1)*det(a,c) <
                       Big(endOnly[u])*det(b,c)+Big(endOnly[w])*det(a,b)) break;
                    --s;
                    Mask b0=flag(v-q*K);
                    live&=~b0;
                    for(int i=u-q*K;i<j;++i) restore[i][q]|=b0;
                }
                st[s++]=w;
                live|=flag(j);
            }
            keep[q]=live;
        }
#endif
    }
    Mask live[4];
    // If even the most favorable box corner and smallest width
    // fail a ray, it cannot help any part of this target. Target
    // endpoints are always handled separately with the all-bin minimum.
    void prepare(const Bounds &box) {
        for(int q=0;q<4;++q) {
            Vec hi={(q==1||q==2)?box.l:box.r,q<2?box.t:box.b};
            Mask m=0;
            for(int k=0;k<K;k++) {
                int d=q*K+k;
                if(proj(normals[d],hi)>=endOnly[d]+minimumWidth[k])m|=flag(k);
            }
            live[q]=m;
        }
    }
    Rule tests;
    bool cut(Region &r) {
        int a=r.index,b=(a+1)%K;
        const Bounds &box=r.box;
        tests.clear();
        // Keep only directions which can intersect this region.
        for(int e:{a,b}) {
            need(e);
            for(int q=0;q<4;q++) {
                int d=q*K+e;
                Z u=any[d]+offset[a][e];
                Vec n=normals[d];
                Vec hi={n.x<0?box.l:box.r,n.y<0?box.b:box.t};
                if(proj(n,hi)<u) continue;
                Vec lo={n.x<0?box.r:box.l,n.y<0?box.t:box.b};
                if(proj(n,lo)>=u-threshold) return false;
                tests.push_back({n,u});
            }
        }
        for(int q=0;q<4;q++) {
            Vec hi={(q==1||q==2)?box.l:box.r,q<2?box.t:box.b};
            Vec lo={(q==1||q==2)?box.r:box.l,q<2?box.b:box.t};
            Mask m=live[q]&(keep[q]|restore[a][q]) & ~(flag(a)|flag(b));
            for(;m;m&=m-1) {
                int k=first(m),d=q*K+k;
                Z u=endOnly[d]+offset[a][k];
                Vec n=normals[d];
                if(proj(n,hi)<u) continue;
                if(proj(n,lo)>=u-threshold) return false;
                tests.push_back({n,u});
            }
        }
        return r.clip(tests);
    }
};
Separation sep;
int nodes,depthSeen,limit;
// Scheduling can only omit necessary conditions. It never certifies
// emptiness. Revisit a source when its box has contracted appreciably.
constexpr int sweeps=10, movement=50000;
bool search(State &s,Set changes,int depth) {
    if(nodes>=limit || depth>60) return false;
    ++nodes; depthSeen=max(depthSeen,depth);
    Mask dirty[32]{};
    Bounds prev[32];
    for(int pass=0;pass<sweeps && changes;pass++) {
        threshold=(depth==0 && pass<3)?coarse:fine;
        for(int i:active) if(changes&bit(i)) {
            changes &= ~bit(i);
            // Batch static tests on changed angle bins before their next use.
            if(dirty[i]) {
                for(auto &r:s[i].parts)
                    if(dirty[i]&flag(r.index)) profile[i]->reduce(r,1);
                if(!s[i].refresh())return true;
                dirty[i]=0;
            }
            const Domain &src=s[i];
            prev[i]=src.box;
            sep.update(src);
            for(int j:active) if(j!=i && !src.box.distant(s[j].box)) {
                sep.prepare(s[j].box);
                bool edit=false;
                for(auto &r:s[j].parts) {
                    if(src.box.distant(r.box)) continue;
                    if(sep.cut(r)) {
                        edit=true;
                        dirty[j]|=flag(r.index);
                    }
                }
                if(edit) {
                    if(!s[j].refresh()) return true;
                    Bounds a=prev[j],b=s[j].box;
                    if(a.l==wall || (a.r-b.r)+(a.t-b.t)+(b.l-a.l)+(b.b-a.b)>movement)
                        changes|=bit(j);
                }
            }
        }
    }
    threshold=fine;
    int pick=-1,span=1,mid=0;
    Vec axis{};
    for(int j:active) {
        Bounds q=s[j].box;
        int sx=q.r-q.l,sy=q.t-q.b;
        // Tie-breaking and weights affect only the choice of a valid split.
        if(j>=11 && j<21) { sx=sx*13/10; sy=sy*13/10; }
        if(sx>span) {
            span=sx; mid=q.l+(q.r-q.l)/2; axis={1,0}; pick=j;
        }
        if(sy>span) {
            span=sy; mid=q.b+(q.t-q.b)/2; axis={0,1}; pick=j;
        }
    }
    if(pick<0 || nodes>=limit) return false;
    auto child=[&](State &t,Test f) {
        Rule branch{f};
        for(auto &r:t[pick].parts)
            if(r.clip(branch,0)) profile[pick]->reduce(r,2);
        if(!t[pick].refresh()) return true;
        return search(t,bit(pick),depth+1);
    };
    {
        State copy=s;
        if(!child(copy,{axis,mid})) return false;
    }
    return child(s,{flip(axis),-mid});
}
bool checkCase(Set missing,bool control) {
    threshold=fine;
    nodes=depthSeen=0;
    State s;
    active.clear();
    for(int i=0;i<countMarks;i++) if(!(missing&bit(i))) {
        Set key=local[i]&missing;
        auto it=store[i].try_emplace(key,i,key).first;
        profile[i]=&it->second;
        s[i]=profile[i]->initial;
        if(s[i].parts.empty()) { nodes=1; return true; }
        active.push_back(i);
    }
    require(active.size()==(control?28u:29u));
    return search(s,~missing,0);
}
int main(int argc,char **argv) try {
    bool control=argc==2 && string(argv[1])=="--feasible-control";
    require(argc==1 || control);
    static_assert(sizeof(int)==4 && sizeof(Z)==8);
    for(auto &p:mark) {
        cin>>p.x>>p.y;
        require(cin && abs(Z(p.x))<3000000 && abs(Z(p.y))<3000000);
        p.x*=4; p.y*=4;
    }
    for(int i=0;i<countMarks;i++) for(int j=0;j<countMarks;j++) if(i!=j) {
        Vec v=mark[i]-mark[j];
        if(proj(v,v)<=2*Z(unit)*unit) local[i]|=bit(j);
    }
    angles();
#ifndef ALL_RAYS
    checkShortcuts();
#endif
    int n=0;
    cin>>limit>>n;
    require(cin && 0<limit && limit<=100000 && n>0 && n<=4960);
    for(int k=0;k<n;k++) {
        int a,b,c;
        cin>>a>>b>>c;
        require(cin && a>=0 && a<b && b<c && c<countMarks);
        Set missing=bit(a)|bit(b)|bit(c);
        if(control) {
            int d=-1;
            cin>>d;
            require(cin && c<d && d<countMarks);
            missing|=bit(d);
        }
        bool excluded=checkCase(missing,control);
        cout<<a<<' '<<b<<' '<<c<<' '<<(excluded?(control?"CONTROL_FAILURE":"EMPTY"):"OPEN")<<' '
            <<nodes<<' '<<depthSeen<<endl;
        require(bool(cout));
    }
    cin>>ws;
    require(cin.eof() && !cin.bad());
    return 0;
} catch(const exception &e) {
    cerr<<"Stopped: "<<e.what()<<endl;
    return 1;
}
