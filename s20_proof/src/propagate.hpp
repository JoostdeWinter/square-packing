#pragma once
#include "angle.hpp"
#include "slices.inc"
#include "endpoint_chords.inc"

#ifdef EXPANDED_HALF
static_assert(500000 < EXPANDED_HALF && EXPANDED_HALF<=550000);
constexpr I contact_half=EXPANDED_HALF;
#else
constexpr I contact_half=halfunit;
#endif
namespace contacts {
constexpr I faraway=1LL<<60;
struct Grid {
    int g;
    Walls ray;
    vector<int> bin;
    vector<array<int,8>> faces;
    vector<array<I,8>> norm;
    vector<vector<I>> allowance;
    explicit Grid(const vector<Row>& R){
        g=R.at(0).gi;
        map<int,int> number;
        for(auto& row:R){
            if(row.gi!=g)throw invalid_argument("nonuniform charts");
            bin.push_back(row.ki);
            for(int t=0;t<8;++t)number[(row.ki+(t&1)+(t/2)*g)%(4*g)]=0;
        }
        for(auto& item:number){
            int d=item.first;
            auto p=axis(cs(d%g,g));
            for(int j=0;j<d/g;j++)p=quarter(p);
            I q=gcd(p.x,p.y);
            item.second=ray.size();ray.push_back({p.x/q,p.y/q,0});
        }
        for(int k:bin){
            auto a=cs(k,g),b=cs(k+1,g),mid=cs(2*k+1,2*g);
            faces.emplace_back();norm.emplace_back();allowance.emplace_back();
            auto& arr=allowance.back();arr.reserve(ray.size());
            for(int h=0;h<8;h++){
                int id=number.at((k+(h&1)+(h/2)*g)%(4*g));
                faces.back()[h]=id;
                Point u=axis(mid);
                for(int r=0;r<h/2;r++)u=quarter(u);
                norm.back()[h]=fl(W(contact_half)*dot(ray[id],u),mid.d);
            }
            // The projected support is a concave sinusoid between successive
            // grid rays (the vertex attaining it is fixed there).
            for(auto n:ray){
                auto support=[&](Dir h){
                    auto z=axis(h);
                    return fl(W(contact_half)*(abs(dot(n,z))+abs(dot(n,quarter(z)))),h.d);
                };
                arr.push_back(min(support(a),support(b)));
            }
        }
    }
};
inline I turn(const HP& f,const HP& h){return f.a*h.b-f.b*h.a;}
inline bool implied(HP a,HP b,HP c){
    I u=turn(a,b),v=turn(b,c),d=turn(a,c);
    return min({u,v,d})>0 && W(d)*b.k>=W(u)*c.k+W(v)*a.k;
}
inline void push(Walls& out,HP f){
    while(out.size()>1&&implied(out[out.size()-2],out.back(),f))out.pop_back();
    out.push_back(f);
}
// For each orientation of the moving tile, build a convex set of centers
// incompatible with every still possible orientation of one other tile.
inline void forbid(const Grid& grid,const vector<int>& active,const vector<vector<P>>& cell,
                   int j,vector<Walls>& obstacles){
    int n=grid.ray.size(),m=cell.size();
    vector<I> all(n,faraway),owner(n,faraway);
    vector<array<I,8>> same(m);
    // Only the endpoint normals of live charts can be inspected below.
    vector<int> used;
    for(int k:active)for(int d:grid.faces[k])if(all[d]==faraway){used.push_back(d);all[d]=0;}
    sort(used.begin(),used.end());
    if(used.size()%2)throw logic_error("incomplete ray set");
    for(size_t i=0;i<used.size()/2;++i){
        auto p=grid.ray[used[i]],q=grid.ray[used[i+used.size()/2]];
        if(p.a!=-q.a||p.b!=-q.b)throw logic_error("opposite ray mismatch");
    }
    for(int d:used)all[d]=faraway;
    for(int k=0;k<m;k++){
        auto& p=cell[k][j];if(p.empty())continue;
        // The directions occur in antipodal pairs in sorted angular order.
        // On the opposite ray the minimum is minus the maximum.
        int half=used.size()/2;
        for(int t=0;t<half;++t){
            int d=used[t],opp=used[t+half];
            auto f=grid.ray[d];
            I lo=LLONG_MAX,hi=LLONG_MIN;
            for(auto z:p){I s=dot(f,z);lo=min(lo,s);hi=max(hi,s);}
            all[d]=min(all[d],lo+grid.allowance[k][d]);
            all[opp]=min(all[opp],-hi+grid.allowance[k][opp]);
        }
        for(int l=0;l<8;++l){
            int d=grid.faces[k][l];
            I c=mn(p,grid.ray[d]),r=grid.norm[k][l];
            same[k][l]=c+2*r;
            owner[d]=min(owner[d],c+r);
        }
    }
    vector<I> rhs(n);
    for(int k:active){
        auto& out=obstacles[k];out.reserve(24);
        for(int d:used)rhs[d]=owner[d]+grid.allowance[k][d];
        for(int l=0;l<8;++l){
            int d=grid.faces[k][l];
            rhs[d]=min(rhs[d],all[d]+grid.norm[k][l]);
            if(!cell[k][j].empty())rhs[d]=min(rhs[d],same[k][l]);
        }
        for(int d:used)if(rhs[d]<faraway/2){
            auto f=grid.ray[d];f.k=rhs[d];push(out,f);
        }
        size_t first=0;
        while(out.size()>first+2){
            if(implied(out[out.size()-2],out.back(),out[first]))out.pop_back();
            else if(implied(out.back(),out[first],out[first+1]))first++;
            else break;
        }
        out.erase(out.begin(),out.begin()+first);
    }
}
}
inline int Engine::run(const vector<int>& ids,int limit,int& offender,int& iterations){
    if constexpr(contact_half>halfunit){
        for(int k=0;k<B;k++){
            I a=fl(W(contact_half)*wall(rows[k].ki,rows[k].gi),halfunit);
            HP walls[]={{1,0,U-a},{-1,0,-a},{0,1,U-a},{0,-1,-a}};
            for(int j:ids)for(auto f:walls){
                auto& v=init[k][j];
                if(!v.empty()&&mx(v,f)>f.k)v=cut(v,f);
            }
        }
    }
    // Angular grid data are immutable for this call and independent of the domains.
    static thread_local unique_ptr<contacts::Grid> cache;
    if(!cache||cache->g!=rows.front().gi||cache->bin.size()!=rows.size()||
       !equal(rows.begin(),rows.end(),cache->bin.begin(),[](const Row& x,int k){return x.ki==k;}))
        cache=make_unique<contacts::Grid>(rows);
    // A row's core is fixed. An obstacle changes only when its tile's
    // certified seed changes. Construct it lazily for overlapping boxes.
    vector<Bound> core_box;core_box.reserve(B);
    for(const auto& r:rows)core_box.push_back(bbox(r.core));
    vector<vector<Ban>> known(Z);
    vector<P> saved(Z);vector<Walls> seed_planes(Z);vector<Bound> seed_box(Z);
    for(iterations=0;iterations<limit;++iterations){
        if(iterations==0||iterations%5==4){
            if(!strict_five_chords(ids,rows,init,U,D)||!slice_filter(ids,rows,init,seed,U,D,offender))return 7;
        }
        vector<int> active;
        for(int k=0;k<B;k++)if(any_of(ids.begin(),ids.end(),[&](int i){return !init[k][i].empty();}))active.push_back(k);

        vector<vector<Walls>> clash(Z);
        const bool pairwise=iterations%4==0;
        for(int j:ids){
            if(seed[j].size()>2){
                // Expansion by delta on each tile gives the Minkowski sum
                // of both unit cores and a closed disk of radius 2 delta.
                P anchored=seed[j];
                if constexpr(contact_half>halfunit){
                    constexpr I d=2*(contact_half-halfunit),q=7*d/10;
                    P ring{{d,0},{q,q},{0,d},{-q,q},{-d,0},{-q,-q},{0,-d},{q,-q}};
                    anchored.clear();
                    for(auto a:seed[j])for(auto t:ring)anchored.push_back(a+t);
                    anchored=hull(move(anchored));
                }
                if(saved[j]!=anchored){
                    saved[j]=move(anchored);
                    seed_box[j]=bbox(saved[j]);seed_planes[j]=facets(saved[j]);
                    known[j].resize(B);
                    for(auto& q:known[j])q.p.clear();
                }
            }else if(!saved[j].empty()){saved[j].clear();seed_planes[j].clear();}
            if(pairwise){
                clash[j].resize(B);
                contacts::forbid(*cache,active,init,j,clash[j]);
            }
        }
        bool again=false;
        for(int i:ids){
            offender=i;
            Walls w; w.reserve(active.size()*8);
            for(int k:active){
                auto& domain=init[k][i];if(domain.empty())continue;
                auto& r=rows[k];
                P temp=domain;
                for(auto f:r.axes){
                    f.k+=mn(seed[i],f);
                    if(!temp.empty()&&mx(temp,f)>f.k){
                        temp=cut(temp,f);
                    }
                }
                Bound b;if(!temp.empty())b=bbox(temp);
                auto u=core_box[k];
                for(int j:ids)if(j!=i&&!temp.empty()&&!saved[j].empty()){
                    auto v=seed_box[j];
                    if(b.l<v.r+u.r&&b.r>v.l+u.l&&b.b<v.t+u.t&&b.t>v.b+u.b){
                        auto& block=known[j][k];
                        if(block.p.empty())block=add(saved[j],seed_planes[j],rows[k].core,rows[k].fac);
                        temp=noninterior_hull(move(temp),block.p,&b);
                        if(!temp.empty())b=bbox(temp);
                    }
                }
                if(pairwise)for(int j:ids)if(j!=i&&!temp.empty()){
                    // Removing an open obstacle and rounding intersections
                    // inside integer endpoint boxes cannot enlarge the box.
                    temp=noninterior_hull(move(temp),clash[j][k],&b);
                }
                if(domain!=temp){again=true;domain.swap(temp);}
                if(!domain.empty())for(auto f:r.fac){
                    f.k+=mn(domain,f);w.push_back(f);
                }
            }
            if(w.empty())return 1;
            P interior=safe(w,U);
            interior.insert(interior.end(),seed[i].begin(),seed[i].end());
            interior=hull(move(interior));
            if(interior!=seed[i]){seed[i].swap(interior);again=true;}
            for(int j:ids)if(j!=i&&meets(seed[i],seed[j]))return 2;
        }
        if(!again)break;
    }
    return 0;
}

