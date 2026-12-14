// Two descriptions of the same packing. A quarter-turn preserves a square's
// orientation modulo pi/2, so the exact same half-angle bin can be used.
using Mask=uint64_t;
vector<int> ids(Mask m,int z){vector<int> t;for(int i=0;i<z;i++)if(m>>i&1)t.push_back(i);return t;}
P rotate90(const P& p,I u){P q;for(auto z:p)q.push_back({u-z.y,z.x});return hull(move(q));}
void write_poly(ostream& o,const P& p){o<<p.size();for(auto z:p)o<<' '<<z.x<<' '<<z.y;o<<'\n';}
P read_poly(istream& s){int n;s>>n;if(!s||n<0||n>5000)throw runtime_error("profile polygon");P p(n);for(auto& z:p)s>>z.x>>z.y;return p;}
struct Profile {Mask m;vector<int> O;vector<P>h;vector<vector<P>> c;vector<Bound>bb;int B,Z;I U;bool shut=false;
 Profile(string file,bool rotate){ifstream f(file);int rc;f>>U>>B>>Z>>m>>rc;
 if(!f||B<4||B>256||Z>63)throw runtime_error("profile header "+file);O=ids(m,Z);shut=rc!=0;if(shut)return;
 h.resize(Z);bb.resize(Z);c.assign(B,vector<P>(Z));
 for(int i:O){h[i]=read_poly(f);if(rotate)h[i]=rotate90(h[i],U);}
 for(int i:O){P all;for(int k=0;k<B;k++){auto p=read_poly(f);if(rotate)p=rotate90(p,U);all.insert(all.end(),p.begin(),p.end());c[k][i]=move(p);}
 if(all.empty())throw runtime_error("empty live tile");bb[i]=bbox(all);}
 string tail;if(!f||f>>tail)throw runtime_error("profile tail");}
};
bool bmatch(Bound a,Bound b){return a.l<=b.r&&b.l<=a.r&&a.b<=b.t&&b.b<=a.t;}
bool aug(int i,const vector<Mask>& G,vector<int>& own,Mask& seen){Mask t=G[i]&~seen;while(t){int j=__builtin_ctzll(t);t&=t-1;if(seen>>j&1)continue;seen|=Mask(1)<<j;if(own[j]<0||aug(own[j],G,own,seen)){own[j]=i;return true;}}return false;}
bool perfect(const vector<Mask>& G,int skip=-1,int fixed=-1){int n=G.size();vector<int>own(n,-1);for(int i=0;i<n;i++)if(i!=skip){Mask seen=fixed<0?0:Mask(1)<<fixed;if(!aug(i,G,own,seen))return false;}return true;}
P intersect_outer(P p,const P&q){
 if(p.empty()||q.empty())return {};
 auto box=bbox(q);if(!bmatch(bbox(p),box))return {};
 vector<HP> fs=q.size()>=3?facets(q):vector<HP>{{1,0,box.r},{-1,0,-box.l},{0,1,box.t},{0,-1,-box.b}};
 for(auto h:fs){if(mx(p,h)<=h.k)continue;if(mn(p,h)>h.k)return {};p=cut(p,h);if(p.empty())return {};}return p;
}
void merge_vertices(P& dest,const P& q){dest.insert(dest.end(),q.begin(),q.end());}
// Every tile is convex. Its two matched interior marks and every point
// certified from their common centre domain lie strictly inside that tile.
using EdgeDomains=vector<vector<vector<P>>>;
void conflict_filter(Engine& a,Engine& b,const vector<int>& A,const vector<int>& B,
                     const EdgeDomains& pieces,vector<Mask>& graph,vector<vector<P>>& inner) {
    int n=A.size();inner.assign(n,vector<P>(n));vector<vector<Bound>> boxes(n,vector<Bound>(n));
    for(int i=0;i<n;i++){
        Mask available=graph[i];
        while(available){int j=__builtin_ctzll(available);available&=available-1;
            auto &area=inner[i][j];area=a.seed[A[i]];merge_vertices(area,b.seed[B[j]]);
            vector<HP> common;
            for(int k=0;k<a.B;k++)if(!pieces[i][j][k].empty()){
                for(auto h:a.rows[k].fac){h.k+=mn(pieces[i][j][k],h);common.push_back(h);}
            }
            if(common.empty())throw runtime_error("empty matching edge");
            merge_vertices(area,safe(common,a.U));area=hull(move(area));if(area.empty())throw runtime_error("no primary seed");
            boxes[i][j]=bbox(area);
            for(int v=0;v<n;v++){
                if((v!=i && meets(area,a.seed[A[v]])) || (v!=j && meets(area,b.seed[B[v]]))){graph[i]&=~(Mask(1)<<j);break;}
            }
        }
    }
    if(!perfect(graph))return;
    // For each fixed matching edge, every other tile must retain a distinct
    // feasible partner whose certified interior polygon avoids the fixed one.
    for(int i=0;i<n;i++){
        Mask available=graph[i];
        while(available){int j=__builtin_ctzll(available);available&=available-1;
            auto compatible=graph;
            for(int v=0;v<n;v++)if(v!=i){
                Mask w=compatible[v]&~(Mask(1)<<j);
                while(w){int l=__builtin_ctzll(w);w&=w-1;
                    if(bmatch(boxes[i][j],boxes[v][l]) && meets(inner[i][j],inner[v][l]))
                        compatible[v]&=~(Mask(1)<<l);
                }
            }
            if(!perfect(compatible,i,j))graph[i]&=~(Mask(1)<<j);
        }
    }
}
void guaranteed_intersection(P& h,const vector<const P*>& options,I cap) {
    if(options.size()==1){merge_vertices(h,*options.front());h=hull(move(h));return;}
    vector<HP> all;
    for(const P* p:options){if(p->size()<3)return;auto f=facets(*p);all.insert(all.end(),f.begin(),f.end());}
    if(!all.empty()){merge_vertices(h,safe(all,cap));h=hull(move(h));}
}

int pair_filter(Engine& a,Engine& b,const vector<int>& A,const vector<int>& B,const vector<Mask>* allowed=nullptr,vector<Mask>* output=nullptr){
 const int n=A.size();if(B.size()!=n||a.B!=b.B)throw runtime_error("matching shape");
 vector<Mask> graph(n);vector<vector<vector<P>>> pieces(n,vector<vector<P>>(n));
 vector<vector<Bound>> ba(a.B,vector<Bound>(n)),bb(a.B,vector<Bound>(n));
 for(int k=0;k<a.B;k++)for(int i=0;i<n;i++){if(!a.init[k][A[i]].empty())ba[k][i]=bbox(a.init[k][A[i]]);if(!b.init[k][B[i]].empty())bb[k][i]=bbox(b.init[k][B[i]]);}
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){
   if(allowed && !((*allowed)[i]>>j&1))continue;bool exists=false;for(int k=0;k<a.B;k++){
     auto& u=a.init[k][A[i]];auto& v=b.init[k][B[j]];
     if(u.empty()||v.empty()||!bmatch(ba[k][i],bb[k][j]))continue;
     auto p=intersect_outer(u,v);if(p.empty())continue;
     for(int other=0;other<2&&!p.empty();other++){const P& inner=other?a.seed[A[i]]:b.seed[B[j]];
       for(auto ax:a.rows[k].axes){if(inner.empty())continue;ax.k+=mn(inner,ax);if(mx(p,ax)>ax.k)p=cut(p,ax);if(p.empty())break;}}
     if(p.empty())continue;
     if(!exists){pieces[i][j].resize(a.B);exists=true;}pieces[i][j][k]=move(p);
   }
   if(exists)graph[i]|=Mask(1)<<j;
 }
 if(!perfect(graph))return 1;
 vector<vector<P>> edge_shapes;conflict_filter(a,b,A,B,pieces,graph,edge_shapes);if(!perfect(graph))return 1;
 vector<vector<P>> ca(a.B,vector<P>(a.Z)),cb(a.B,vector<P>(b.Z));
 vector<Mask> gi(n),gj(n);
 for(int i=0;i<n;i++){Mask t=graph[i];while(t){int j=__builtin_ctzll(t);t&=t-1;if(!perfect(graph,i,j))continue;
     gi[i]|=Mask(1)<<j;gj[j]|=Mask(1)<<i;
     for(int k=0;k<a.B;k++){merge_vertices(ca[k][A[i]],pieces[i][j][k]);merge_vertices(cb[k][B[j]],pieces[i][j][k]);}
 }}
 for(int v=0;v<n;v++){vector<const P*> lhs,rhs;
       for(int w=0;w<n;w++){if(gi[v]>>w&1)lhs.push_back(&edge_shapes[v][w]);if(gj[v]>>w&1)rhs.push_back(&edge_shapes[w][v]);}
       if(lhs.empty()||rhs.empty())throw runtime_error("empty alternatives");
       guaranteed_intersection(a.seed[A[v]],lhs,a.U);guaranteed_intersection(b.seed[B[v]],rhs,b.U);
    }
 for(int i=0;i<n;i++){
   if(__builtin_popcountll(gi[i])==1){int j=__builtin_ctzll(gi[i]);merge_vertices(a.seed[A[i]],b.seed[B[j]]);a.seed[A[i]]=hull(move(a.seed[A[i]]));}
   if(__builtin_popcountll(gj[i])==1){int j=__builtin_ctzll(gj[i]);merge_vertices(b.seed[B[i]],a.seed[A[j]]);b.seed[B[i]]=hull(move(b.seed[B[i]]));}
   for(int k=0;k<a.B;k++){ca[k][A[i]]=hull(move(ca[k][A[i]]));cb[k][B[i]]=hull(move(cb[k][B[i]]));}
 }
 if(output)*output=gi;a.init=move(ca);b.init=move(cb);return 0;
}
#include <functional>
#include <set>
#include <iomanip>
struct Movement {
    vector<Point> mark;
    vector<P> moves;
    Movement(const string& file,I side) {
        ifstream f(file);int n; I cap; f>>n>>cap;
        if(!f||cap!=side||n!=22)throw runtime_error("bad movement header");
        for(int i=0;i<n;++i) {
            int count;Point p;f>>p.x>>p.y>>count;
            if(!f||count<0||count>150)throw runtime_error("bad move count");
            mark.push_back(p);P q(count);
            for(auto& z:q) {f>>z.x>>z.y;if(!f||min(z.x,z.y)<0||max(z.x,z.y)>side)throw runtime_error("bad move coordinate");}
            moves.push_back(q);
        }
        string extra;if(f>>extra)throw runtime_error("extra movements");
    }
    void rotate(I side){for(auto& p:mark)p={side-p.y,p.x};for(auto& v:moves)for(auto& p:v)p={side-p.y,p.x};}
};
P convex_union(P a,const P& b){merge_vertices(a,b);return hull(move(a));}
// Each certified seed lies in its closed tile. Positive clearance implies the
// convex hulls of two sets of such vertices must be disjoint, including when
// either hull is a segment or point.
bool inside_closed(Point x,const P& p){
    if(p.empty())return false;
    if(p.size()==1)return x==p[0];
    if(p.size()==2){const auto b=bbox(p);return !cross(p[0],p[1],x)&&x.x>=b.l&&x.x<=b.r&&x.y>=b.b&&x.y<=b.t;}
    for(size_t i=0,j=p.size()-1;i<p.size();j=i++)if(cross(p[j],p[i],x)<0)return false;
    return true;
}
bool intersect_closed(const P& a,const P& b){
    if(a.empty()||b.empty()||!bmatch(bbox(a),bbox(b)))return false;
    if(a.size()>=3&&b.size()>=3)return meets(a,b);
    for(const auto& p:a)if(inside_closed(p,b))return true;
    for(const auto& p:b)if(inside_closed(p,a))return true;
    for(size_t i=0;i<a.size();++i)for(size_t j=0;j<b.size();++j){
        Point x=a[i],y=a[(i+1)%a.size()],p=b[j],q=b[(j+1)%b.size()];
        auto ax=cross(x,y,p),ay=cross(x,y,q),bx=cross(p,q,x),by=cross(p,q,y);
        if(((ax<0&&ay>0)||(ax>0&&ay<0))&&((bx<0&&by>0)||(bx>0&&by<0)))return true;
    }
    return false;
}
P restrict_to_anchors(P p,const Row& row,const P& anchors){
    for(auto f:row.axes){
        if(p.empty())break;
        f.k+=mn(anchors,f);
        if(mx(p,f)>f.k)p=cut(p,f);
    }
    return p;
}
P avoid_mark(P p,const Row& row,Point mark){
    if(p.empty())return p;
    auto f=row.fac;for(auto& z:f)z.k+=dot(z,mark);
    return noninterior_hull(p,f);
}
const int N=20;
struct Choices {
    const Movement &red,&blue;
    vector<int> A,B; vector<int> hole[2]; I side;
    Choices(const Movement& a,const Movement& b,vector<int> aIds,vector<int> bIds,I u):
            red(a),blue(b),A(move(aIds)),B(move(bIds)),side(u){
        if(A.size()!=N||B.size()!=N)throw runtime_error("expected twenty");
        for(int c=0;c<2;++c)for(int j=0;j<22;++j){
            const auto& ids=c?B:A;
            if(find(ids.begin(),ids.end(),j)==ids.end())hole[c].push_back(j);
        }
    }
    vector<P> alternatives(int color,int i,const vector<int>& owners)const{
        const auto& sites=color?blue:red;int index=(color?B:A)[i];
        vector<P> out;P hit;
        bool has=false;
        for(int h=0;h<2;++h){
            int owner=owners[2*color+h];auto m=sites.mark[hole[color][h]];
            if(owner==i){hit.push_back(m);has=true;}
        }
        if(has)return {hull(move(hit))};
        P required=sites.moves[index];required.push_back(sites.mark[index]);out.push_back(hull(move(required)));
        for(int h=0;h<2;++h)if(owners[2*color+h]==-2)
            out.push_back({sites.mark[hole[color][h]]});
        return out;
    }
};
bool contract_disjunction(Engine& x,const Choices& records,const vector<int>& owners,int& removed){
    auto old=x.seed;removed=0;
    for(int i=0;i<N;++i){
        int id=records.A[i];
        auto red=records.alternatives(0,i,owners),blue=records.alternatives(1,i,owners);
        vector<P> out(x.B),core_choices;
        for(const auto& r:red)for(const auto& b:blue){
            P req=convex_union(convex_union(x.seed[id],r),b);
            bool impossible=false;
            for(int other:records.A)if(other!=id&&intersect_closed(req,old[other])){impossible=true;break;}
            if(impossible)continue;
            vector<HP> all;all.reserve(8*x.B);
            for(int k=0;k<x.B;++k){
                P p=x.init[k][id];if(p.empty())continue;
                p=restrict_to_anchors(move(p),x.rows[k],req);
                for(int h=0;h<4&&!p.empty();++h){
                    if(owners[h]==-2||owners[h]==i)continue;
                    const auto& rack=h>=2?records.blue:records.red;
                    p=avoid_mark(move(p),x.rows[k],rack.mark[records.hole[h/2][h%2]]);
                }
                if(p.empty())continue;
                for(auto h:x.rows[k].fac){h.k+=mn(p,h);all.push_back(h);}
                merge_vertices(out[k],p);
            }
            if(!all.empty())core_choices.push_back(convex_union(req,safe(all,x.U)));
        }
        if(core_choices.empty())return false;
        vector<const P*> refs;for(auto& p:core_choices)refs.push_back(&p);
        guaranteed_intersection(x.seed[id],refs,x.U);
        for(int k=0;k<x.B;++k){
            if(!x.init[k][id].empty()&&out[k].empty())++removed;
            x.init[k][id]=hull(move(out[k]));
        }
    }
    return true;
}
struct AuxiliarySite {Point p;bool avoider=false;};
using Rack=vector<AuxiliarySite>;
vector<Rack> aux_racks;
void read_extra(I U){
    aux_racks.clear();
    const char* path=getenv("N20_EXTRA_RACKS");
    if(path && *path){
        ifstream in(path);int count;I u;in>>u>>count;
        if(!in||u!=U||count<0||count>100)throw runtime_error("auxiliary rack header");
        for(int i=0;i<count;i++){int n;in>>n;if(!in||n<20||n>60)throw runtime_error("auxiliary rack size");
           Rack r;for(int j=0;j<n;j++){Point p;in>>p.x>>p.y;if(!in||min(p.x,p.y)<0||max(p.x,p.y)>U)throw runtime_error("auxiliary point");r.push_back({p,false});}
           aux_racks.push_back(move(r));}
        string more;if(in>>more)throw runtime_error("trailing auxiliary input");
    }
    if(U%10)throw runtime_error("nonintegral auxiliary grid sites");
    Rack lattice;
    for(int i=1;i<=4;++i)for(int j=1;j<=4;++j)lattice.push_back({{i*(U/5),j*(U/5)},false});
    for(int i=0;i<5;++i)for(int j=0;j<5;++j){
        if((i==0||i==4)&&(j==0||j==4))continue;
        lattice.push_back({{(2*i+1)*(U/10),(2*j+1)*(U/10)},true});
    }
    aux_racks.insert(aux_racks.begin(),move(lattice));
}
bool rectangular_perfect(const vector<Mask>&graph,int sites,int skip=-1,int fixed=-1){
    vector<int> owner(sites,-1);
    for(int i=0;i<(int)graph.size();i++)if(i!=skip){
        Mask seen=fixed<0?0:(Mask(1)<<fixed);
        if(!aug(i,graph,owner,seen))return false;
    }
    return true;
}
I u_upper(const Row& row,I D){
    auto l=cs(row.ki,row.gi),r=cs(row.ki+1,row.gi);
    if(l.c>=l.s && r.c<=r.s)return 1414214;
    return max(-fl(-(W)D*(l.c+l.s),l.d),-fl(-(W)D*(r.c+r.s),r.d));
}
// An endpoint packing is normalized from a side strictly below 5. At any
// quantitative side S < 5 the same argument applies by spreading the centers
// by 5/S. Track each center back in the original chart; its possible capture
// square is smaller by the factor S/5. The 21 open lattice holes are bounded
// using their exact rotated width cos(theta)+sin(theta)-1.
P resource_domain(P p,const Row& row,const AuxiliarySite& site,bool grid,I U,I D){
    I u=site.avoider ? u_upper(row,D)-D : D;
    for(auto f:row.axes){
        W offset=f.k;
        if(grid && (site.avoider || U!=5*D))offset=-fl(-offset*u*U,(W)5*D*D);
        f.k=(I)offset+dot(f,site.p);
        if(p.empty())return {};
        if(mx(p,f)>f.k)p=cut(p,f);
    }
    return p;
}
bool apply_resource(Engine& e,const vector<int>& ids,const Rack& rack,bool grid){
    int n=ids.size(),m=rack.size();vector<Mask> graph(n);
    vector<vector<vector<P>>> opts(n,vector<vector<P>>(m));
    vector<vector<P>> shapes(n,vector<P>(m));
    for(int i=0;i<n;i++){
        int id=ids[i];
        // Distance to a captured point is at most 1/sqrt(2).
        // A hole uses a square of side at most sqrt(2)-1. Round both
        // distances generously outwards, including the coarse-bin slack.
        Bound possible{e.U,0,e.U,0};
        vector<int> live_bins;
        for(int k=0;k<e.B;k++)if(!e.init[k][id].empty()){
            live_bins.push_back(k);
            auto bb=bbox(e.init[k][id]);
            possible.l=min(possible.l,bb.l);possible.r=max(possible.r,bb.r);
            possible.b=min(possible.b,bb.b);possible.t=max(possible.t,bb.t);
        }
        for(int j=0;j<m;j++){
            auto pt=rack[j].p;
            I span=rack[j].avoider?e.D/3:3*e.D/4;
            if(pt.x<possible.l-span || pt.x>possible.r+span ||
               pt.y<possible.b-span || pt.y>possible.t+span)continue;
            P req=convex_union(e.seed[id],{rack[j].p});
            bool forbidden=false;
            for(int q:ids)if(q!=id&&intersect_closed(req,e.seed[q])){forbidden=true;break;}
            if(forbidden)continue;
            vector<P> bins(e.B);vector<HP> common;common.reserve(live_bins.size()*8);
            for(int k:live_bins){
                P p=resource_domain(e.init[k][id],e.rows[k],rack[j],grid,e.U,e.D);
                if(p.empty())continue;
                for(auto f:e.rows[k].fac){f.k+=mn(p,f);common.push_back(f);}
                bins[k]=move(p);
            }
            if(common.empty())continue;
            req=convex_union(req,safe(common,e.U));
            for(int q:ids)if(q!=id&&intersect_closed(req,e.seed[q])){forbidden=true;break;}
            if(forbidden)continue;
            graph[i]|=Mask(1)<<j;opts[i][j]=move(bins);shapes[i][j]=move(req);
        }
        if(!graph[i])return false;
    }
    if(!rectangular_perfect(graph,m))return false;
    for(int i=0;i<n;i++){
        vector<P> merged(e.B);vector<const P*> hulls;auto links=graph[i];
        if((links&(links-1))==0){
            // A perfect matching exists. A vertex of degree one must use
            // this edge. Each per-bin clipped polygon is already convex.
            int j=__builtin_ctzll(links);
            hulls.push_back(&shapes[i][j]);
            guaranteed_intersection(e.seed[ids[i]],hulls,e.U);
            for(int k=0;k<e.B;++k)e.init[k][ids[i]]=move(opts[i][j][k]);
            continue;
        }
        while(links){
            int j=__builtin_ctzll(links);links&=links-1;
            if(!rectangular_perfect(graph,m,i,j))continue;
            hulls.push_back(&shapes[i][j]);
            for(int k=0;k<e.B;k++)merge_vertices(merged[k],opts[i][j][k]);
        }
        if(hulls.empty())return false;
        guaranteed_intersection(e.seed[ids[i]],hulls,e.U);
        for(int k=0;k<e.B;k++)e.init[k][ids[i]]=hull(move(merged[k]));
    }
    return true;
}
bool apply_resources(Engine& e,const vector<int>& ids){
    for(size_t i=0;i<aux_racks.size();i++)if(!apply_resource(e,ids,aux_racks[i],i==0))return false;
    return true;
}

bool propagate(Engine& x,const Choices& data,const vector<int>& owners,int cycles,int rounds,int& reason){
    int w,it,removed;
    for(int j=0;j<cycles;++j){
        if(!apply_resources(x,data.A)){reason=9;return false;}
        if(!contract_disjunction(x,data,owners,removed)){reason=8;return false;}
        if((reason=x.run(data.A,rounds,w,it)))return false;
    }
    return true;
}
void save_state(const Engine& x,const vector<int>& A,const string& filename){
    ofstream f(filename);if(!f)throw runtime_error("state file open");
    f<<x.B<<" "<<x.Z<<" "<<x.U<<"\n";
    for(int id:A){write_poly(f,x.seed[id]);for(int k=0;k<x.B;k++)write_poly(f,x.init[k][id]);}
}
void enumerate_matchings(Engine x,Engine y,const vector<int>& A,const vector<int>& B,int cycles,int rounds,vector<vector<int>>& results,bool ready=false){
    vector<Mask> allowed(N,(Mask(1)<<N)-1),live;int w,it;
    for(int i=0;i<cycles;++i){
        if(!(ready&&i==0)&&(!apply_resources(x,A)||!apply_resources(y,B))){return;}
        if(pair_filter(x,y,A,B,&allowed,&live)){return;}
        allowed=live;
        if(x.run(A,rounds,w,it)||y.run(B,rounds,w,it)){return;}
    }
    if(pair_filter(x,y,A,B,&allowed,&live))return;
    vector<vector<P>> cores(N,vector<P>(N));
    for(int i=0;i<N;++i)for(int j=0;j<N;++j)if(live[i]>>j&1){
        vector<HP> centers;
        for(int k=0;k<x.B;++k){
            P p=intersect_outer(x.init[k][A[i]],y.init[k][B[j]]);
            if(p.empty())continue;
            for(auto h:x.rows[k].fac){h.k+=mn(p,h);centers.push_back(h);}
        }
        cores[i][j]=convex_union(x.seed[A[i]],y.seed[B[j]]);
        if(centers.empty()){live[i]&=~(Mask(1)<<j);continue;}
        cores[i][j]=convex_union(cores[i][j],safe(centers,x.U));
    }
    vector<int>sol(N,-1);
    function<void(vector<Mask>,int)> visit=[&](vector<Mask> opts,int depth){
        
        if(depth==N){
            vector<int> row;for(int j:sol)row.push_back(B[j]);
            results.push_back(move(row));return;
        }
        int row=-1,num=N+1;
        for(int i=0;i<N;++i)if(sol[i]<0&&__builtin_popcountll(opts[i])<num){num=__builtin_popcountll(opts[i]);row=i;}
        if(num==0)return;
        Mask v=opts[row];
        while(v){
            int j=__builtin_ctzll(v);v&=v-1;auto next=opts;next[row]=Mask(1)<<j;
            bool possible=true;
            for(int i=0;i<N&&possible;++i)if(i!=row&&sol[i]<0){
                next[i]&=~(Mask(1)<<j);Mask choices=next[i];
                while(choices){int q=__builtin_ctzll(choices);choices&=choices-1;
                    if(intersect_closed(cores[row][j],cores[i][q]))next[i]&=~(Mask(1)<<q);}
                possible=next[i]!=0;
            }
            if(possible&&perfect(next)){sol[row]=j;visit(move(next),depth+1);sol[row]=-1;}
        }
    };
    visit(live,0);
}
#include "batch.inc"
int main(int argc,char**argv){try{
    if(argc<8)throw runtime_error("mode table profilefolder moves mask-red mask-blue rounds [cycles] [owners] [cuts]");
    string mode=argv[1];Engine base(argv[2]);string dir=argv[3];Movement p(argv[4],base.U),q=p;read_extra(base.U);q.rotate(base.U);
    Mask ma=stoull(argv[5]),mb=stoull(argv[6]);int rounds=stoi(argv[7]),cycles=argc>8?stoi(argv[8]):2;
    if(mode=="batch")return batch(base,dir,p,q,rounds);
    if(mode=="profile"){
        auto A=ids(ma,base.Z);Choices c(p,p,A,A,base.U);vector<int> owners(4,-2);int rc=0;
        bool ok=propagate(base,c,owners,cycles,rounds,rc);
        ofstream out(dir+"/"+to_string(ma));out<<base.U<<" "<<base.B<<" "<<base.Z<<" "<<ma<<" "<<(ok?0:rc)<<"\n";
        if(ok){for(int i:A)write_poly(out,base.seed[i]);for(int i:A)for(int k=0;k<base.B;k++)write_poly(out,base.init[k][i]);}
        cout<<ma<<" "<<(ok?0:rc)<<endl;return 0;
    }
    Profile r(dir+"/"+to_string(ma),false),b(dir+"/"+to_string(mb),true);
    if((r.shut||b.shut)&&mode=="match"){cerr<<"single profile closed\n";return 0;}
    if(r.m!=ma||b.m!=mb||r.U!=base.U||b.U!=base.U||r.B!=base.B||b.B!=base.B||r.shut||b.shut)throw runtime_error("missing or closed profile");
    Engine x=base,y=base;x.init=r.c;x.seed=r.h;y.init=b.c;y.seed=b.h;
    if(mode=="match"){vector<vector<int>> output;enumerate_matchings(move(x),move(y),r.O,b.O,cycles,rounds,output);for(const auto& v:output){for(int i:v)cout<<i<<" ";cout<<endl;}return 0;}
    vector<int> B(N);for(int& j:B)if(!(cin>>j))throw runtime_error("missing matching");
    auto sorted=B;sort(sorted.begin(),sorted.end());if(sorted!=b.O)throw runtime_error("bad matching");
    for(int i=0;i<N;++i){int id=r.O[i],j=B[i];x.seed[id]=convex_union(x.seed[id],y.seed[j]);for(int k=0;k<x.B;++k)x.init[k][id]=intersect_outer(x.init[k][id],y.init[k][j]);}
    Choices data(p,q,r.O,B,x.U);vector<int> owners(4,-2);
    if(argc>9){istringstream s(argv[9]);char sep;for(int i=0;i<4;i++){if(i)s>>sep;if(!(s>>owners[i])||owners[i]<-2||owners[i]>=N)throw runtime_error("owner range");}}
    if(argc>10&&string(argv[10])!="-"){istringstream s(argv[10]);int i,axis,sign;I bound;char sep;
        while(s>>i>>sep>>axis>>sep>>sign>>sep>>bound){if(i<0||i>=N||axis<0||axis>2||(sign!=1&&sign!=-1))throw runtime_error("cut range");
            for(int k=0;k<x.B;++k){auto& a=x.init[k][r.O[i]];if(a.empty())continue;
                if(axis==2){if((sign==1&&x.rows[k].ki>=bound)||(sign==-1&&x.rows[k].ki+1<=bound))a.clear();}
                else{HP h{axis==0?sign:0,axis==1?sign:0,sign*bound};if(mx(a,h)>h.k)a=cut(a,h);}
            }s>>sep;}
    }
    int reason=0;
    if(!propagate(x,data,owners,cycles,rounds,reason)){cout<<"CLOSED "<<reason<<endl;return 0;}
    if(mode!="check")throw runtime_error("unsupported mode");
    if(argc>11)save_state(x,r.O,argv[11]);
    cout<<"OPEN";
    for(int h=0;h<4;h++){
        Mask possible=0;const auto& rack=h>=2?q:p;Point mark=rack.mark[data.hole[h/2][h%2]];
        for(int i=0;i<N;++i){
            auto req=convex_union(x.seed[r.O[i]],{mark});bool bad=false;
            for(int j=0;j<N;++j)if(i!=j&&intersect_closed(req,x.seed[r.O[j]])){bad=true;break;}
            if(bad)continue;
            for(int k=0;k<x.B;++k)if(!restrict_to_anchors(x.init[k][r.O[i]],x.rows[k],req).empty()){possible|=Mask(1)<<i;break;}
        }
        cout<<" "<<possible;
    }
    cout<<endl;return 0;
}catch(exception&e){cerr<<e.what()<<endl;return 2;}}
