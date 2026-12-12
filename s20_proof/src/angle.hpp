#pragma once
#include "convex.hpp"
struct Dir{I c,s,d;};
inline Dir cs(I p,I q){return {(q-p)*(q+p),2*p*q,q*q+p*p};}
inline Point quarter(Point v){return {-v.y,v.x};}
inline Point axis(Dir h){return {h.c,h.s};}
inline I scalar(Point a,Point b){return a.x*b.x+a.y*b.y;}
inline I ceiling(W n,W d){return -fl(-n,d);}
constexpr I micron=1000000,halfunit=500000;
inline I wall(int k,int g){
    auto side=[](Dir z){return fl(W(halfunit)*(z.c+z.s),z.d);};
    return min(side(cs(k,g)),side(cs(k+1,g)));
}
inline P keep(const P& v,HP f){
    if(v.empty()||mx(v,f)<=f.k)return v;
    return cut(v,f);
}
struct Row{
    int ki,gi;
    array<HP,4> axes;
    P core;
    Walls fac;
};
// Bound all rotations of the bin in the midpoint frame, both from inside and outside.
inline Row sector(int k,int g){
    if(g<8||g>4096||k<0||k>=g)throw domain_error("bad sector");
    Dir m=cs(2*k+1,2*g); Point z=axis(m);
    I out=0;I radius=halfunit;
    for(Dir e:{cs(k,g),cs(k+1,g)}){
        I L=scalar(z,axis(e))+abs(scalar(quarter(z),axis(e)));
        out=max(out,ceiling(W(halfunit)*L,e.d));
        radius=min(radius,fl(W(halfunit-2)*m.d*e.d,L));
    }
    Row r{};r.ki=k;r.gi=g;
    auto nearest=[&](I n,I p){return fl(W(n)*p+m.d/2,m.d);};
    for(auto& f:r.axes){
        f=HP{z.x,z.y,out};
        Point diag=z+quarter(z);
        r.core.push_back({nearest(radius,diag.x),nearest(radius,diag.y)});
        r.core.push_back({nearest(halfunit-2,z.x),nearest(halfunit-2,z.y)});
        z=quarter(z);
    }
    r.core=hull(move(r.core));r.fac=facets(r.core);
    return r;
}
inline P arena(int k,int g,I L){
    I a=wall(k,g),b=L-a;
    return {{a,a},{b,a},{b,b},{a,b}};
}
// q must be no closer than assigned mark p in the tile infinity norm.
// A face attaining p's distance is common to all these comparisons.
// For a fixed competitor face the test is linear in (cos,sin), hence
// holds at one or both interval endpoints whenever feasible in the interval.
inline P nearest_region(const Row& r,const P& labels,int id,I L){
    auto bound=arena(r.ki,r.gi,L);
    Point p=labels[id];
    for(auto f:r.axes){
        f.k+=dot(f,p);
        bound=keep(bound,f);
        if(bound.empty())return {};
    }
    P result;
    Point a=axis(cs(r.ki,r.gi)),b=axis(cs(r.ki+1,r.gi));
    for(int face=0;face<4;++face,a=quarter(a),b=quarter(b)){
        P v=bound;
        auto at_least_one=[&](const Walls& ff){
            P choices;
            for(auto f:ff){
                if(mx(v,f)<=f.k)return;
                if(mn(v,f)>f.k)continue;
                auto part=cut(v,f);
                choices.insert(choices.end(),part.begin(),part.end());
            }
            v=hull(move(choices));
        };
        // n dot (p-center) >= m dot (p-center)
        Point e=a,h=b;
        for(int step=1;step<4&&!v.empty();++step){
            e=quarter(e);h=quarter(h);
            auto nx=a-e,ny=b-h;
            at_least_one({{nx.x,nx.y,scalar(nx,p)},{ny.x,ny.y,scalar(ny,p)}});
        }
        // m dot (q-center) >= n dot (p-center) for at least one m
        for(auto q:labels){
            if(v.empty())break;
            if(q==p||scalar(q-p,a)>=0||scalar(q-p,b)>=0)continue;
            Walls faces;
            for(Point n:{a,b}){
                Point m=n;
                for(int l=1;l<4;l++){
                    m=quarter(m);Point f=m-n;
                    faces.push_back({f.x,f.y,scalar(m,q)-scalar(n,p)});
                }
            }
            at_least_one(faces);
        }
        result.insert(result.end(),v.begin(),v.end());
    }
    return hull(move(result));
}
inline P initial(const P& sites,int id,int k,int grid,int resolution,I side){
    P joined;
    for(int t=0;t<resolution;t++){
        Row r=sector(k*resolution+t,grid*resolution);
        auto piece=nearest_region(r,sites,id,side);
        joined.insert(joined.end(),piece.begin(),piece.end());
    }
    return hull(move(joined));
}
struct Engine{
    I U,D=micron;
    int B,Z;
    vector<Row> rows;
    vector<P> seed;
    vector<vector<P>> init;
    explicit Engine(const string& filename){
        ifstream in(filename);
        int resolution;
        if(!(in>>U>>B>>resolution>>Z)||U!=5*micron||Z!=22||B<8||B>256||resolution<1||B*resolution>4096)
            throw invalid_argument("mark file");
        P labels(Z);
        for(auto& p:labels){
            if(!(in>>p.x>>p.y)||min(p.x,p.y)<0||max(p.x,p.y)>U)throw domain_error("marks");
            seed.push_back({p});
        }
        // Optional cache is solely a speedup for repeated processes.
        if(in>>ws&&in.peek()!=EOF){
            for(int k=0;k<B;k++){
                rows.push_back(sector(k,B));init.emplace_back(Z);
                for(P& p:init.back()){
                    int n;if(!(in>>n)||n<0||n>5000)throw runtime_error("cache length");
                    p.resize(n);
                    for(auto& x:p)if(!(in>>x.x>>x.y))throw runtime_error("cache x y");
                }
            }
            if(in>>ws&&in.peek()!=EOF)throw runtime_error("cache tail");
        }else{
            for(int k=0;k<B;k++){
                rows.push_back(sector(k,B));init.emplace_back(Z);
                for(int i=0;i<Z;++i)init.back()[i]=initial(labels,i,k,B,resolution,U);
            }
        }
    }
    int run(const vector<int>&,int,int&,int&);
};
inline bool fine(Engine& a,const vector<int>& active,int by,int cap){
    if(by<=1)return false;
    if(a.B*by>cap||a.rows.front().gi*by>4096)throw domain_error("refinement");
    auto old=move(a.rows);auto cells=move(a.init);
    a.rows.clear();a.init.clear();
    for(int k=0;k<a.B;k++){
        if(none_of(active.begin(),active.end(),[&](int i){return !cells[k][i].empty();}))continue;
        int g=by*old[k].gi;
        for(int t=0;t<by;t++){
            int h=by*old[k].ki+t;
            a.rows.push_back(sector(h,g));
            auto v=cells[k];
            for(auto f:facets(arena(h,g,a.U)))for(int j:active)
                if(!v[j].empty()&&mx(v[j],f)>f.k)v[j]=cut(v[j],f);
            a.init.push_back(move(v));
        }
    }
    if(a.init.empty())throw logic_error("no live sectors");
    a.B=int(a.rows.size());return true;
}

