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
#include <tuple>
struct DepthTables{
    int grid=0;I board=0;vector<I> base;
    map<tuple<int,I,I>,vector<I>> per_move;
    void load(const char* file,I side){
        if(!file||!*file)return;
        ifstream f(file);int sub;f>>board>>grid>>sub;
        if(!f||board!=side||grid<4||grid>512||sub<1)throw runtime_error("depth table header");
        int i;I x,y;
        while(f>>i>>x>>y){
            vector<I> v(grid);for(auto& a:v){f>>a;if(!f||a<500000||a>1000000)throw runtime_error("depth table entry");}
            if(i==-1)base=move(v);else{auto ret=per_move.emplace(make_tuple(i,x,y),move(v));if(!ret.second)throw runtime_error("duplicate depths");}
        }
        if(base.empty())throw runtime_error("no primary depth grid");
    }
    I bound(const vector<I>* v,const Row& r,bool primary) const {
        I out=1000000;
        if(v&&grid){
            int lo=r.ki*grid/r.gi,hi=((r.ki+1)*grid+r.gi-1)/r.gi;
            out=*max_element(v->begin()+lo,v->begin()+hi);
        }
        // Bentz's primary closed endpoint covering, transferred from 5.
        if(primary&&board>0&&board<=5000000)out=min(out,(board+4)/5);
        return out;
    }
} depth_table;
struct DeepPoint{Point p;const vector<I>* depth;bool primary;};
vector<DeepPoint> needed_depths(const Choices& v,int i,const P& red_alt,const P& blue_alt,const vector<int>& owners){
    vector<DeepPoint> out;
    for(int c=0;c<2;c++){
        const auto& rack=c?v.blue:v.red;int id=(c?v.B:v.A)[i];
        out.push_back({rack.mark[id],depth_table.grid?&depth_table.base:nullptr,true});
        bool has=false;for(int j=0;j<2;j++)if(owners[c*2+j]==i)has=true;
        if(has)continue;
        P full=rack.moves[id];full.push_back(rack.mark[id]);full=hull(move(full));
        if(full!=(c?blue_alt:red_alt))continue;
        for(auto p:rack.moves[id]){
            auto lookup=(c && &v.red!=&v.blue)?Point{p.y,v.side-p.x}:p;
            auto it=depth_table.per_move.find(make_tuple(id,lookup.x,lookup.y));
            if(it!=depth_table.per_move.end())out.push_back({p,&it->second,false});
        }
    }
    return out;
}
P depth_clip(P p,const Row& row,Point z,I width){
    for(auto n:row.axes){
        n.k=-fl(-(W)n.k*width,1000000)+dot(n,z);
        if(p.empty())return {};
        if(mx(p,n)>n.k)p=cut(p,n);
    }
    return p;
}
void pad(P& p,Point site,I width){
    I r=(1000000-width)/2;
    if(r<2)return;
    for(auto z:vector<Point>{{r,0},{-r,0},{0,r},{0,-r}})p.push_back({site.x+z.x,site.y+z.y});
    I a=r*7071/10000;
    for(int i:{-1,1})for(int j:{-1,1})p.push_back({site.x+i*a,site.y+j*a});
}

bool contract_disjunction(Engine& x,const Choices& records,const vector<int>& owners,int& removed){
    auto old=x.seed;removed=0;
    for(int i=0;i<N;++i){
        int id=records.A[i];
        auto red=records.alternatives(0,i,owners),blue=records.alternatives(1,i,owners);
        vector<P> out(x.B),core_choices;
        for(const auto& r:red)for(const auto& b:blue){
            P req=convex_union(convex_union(x.seed[id],r),b); auto demands=needed_depths(records,i,r,b,owners);vector<I> worst(demands.size());
            bool impossible=false;
            for(int other:records.A)if(other!=id&&intersect_closed(req,old[other])){impossible=true;break;}
            if(impossible)continue;
            vector<HP> all;all.reserve(8*x.B);
            for(int k=0;k<x.B;++k){
                P p=x.init[k][id];if(p.empty())continue;
                p=restrict_to_anchors(move(p),x.rows[k],req);for(const auto& dm:demands)if(!p.empty()){
                    I width=depth_table.bound(dm.depth,x.rows[k],dm.primary);
                    if(width<1000000)p=depth_clip(move(p),x.rows[k],dm.p,width);
                }
                for(int h=0;h<4&&!p.empty();++h){
                    if(owners[h]==-2||owners[h]==i)continue;
                    const auto& rack=h>=2?records.blue:records.red;
                    p=avoid_mark(move(p),x.rows[k],rack.mark[records.hole[h/2][h%2]]);
                }
                if(p.empty())continue;
                for(size_t dd=0;dd<demands.size();dd++)worst[dd]=max(worst[dd],depth_table.bound(demands[dd].depth,x.rows[k],demands[dd].primary));
                for(auto h:x.rows[k].fac){h.k+=mn(p,h);all.push_back(h);}
                merge_vertices(out[k],p);
            }
            if(!all.empty()){for(size_t dd=0;dd<demands.size();dd++)pad(req,demands[dd].p,worst[dd]);
            core_choices.push_back(convex_union(req,safe(all,x.U)));}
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
struct AuxiliarySite {Point p;bool avoider=false;int wall=-1;I shift=0;};
using Rack=vector<AuxiliarySite>;
vector<Rack> aux_racks;
// Extend a translated certified pattern by four marked points on one line.
// If translating the tile back would cross a wall, its chord on that line
// contains an interior fifth-grid ordinate. The angle-specific escape band
// is an additional necessary condition for using any of those four points.
void load_shifted(I U){
    auto path=getenv("N20_SHIFT_FILE");if(!path||!*path)return;
    ifstream in(path);int n;I side;in>>side>>n;if(!in||side!=U||side>5000000||side%5||n<1||n>150)throw runtime_error("shift data");
    for(int j=0;j<n;j++){
        int axis,sign,npts;I delta,tau;in>>axis>>sign>>delta>>tau>>npts;
        if(!in||axis<0||axis>1||abs(sign)!=1||delta<=0||delta+500000>tau||tau>914200||npts<20||npts>40)throw runtime_error("uncertified shift");
        Rack rack;
        for(int i=0;i<npts;i++){
            Point p;in>>p.x>>p.y;if(!in||min(p.x,p.y)<0||max(p.x,p.y)>U)throw runtime_error("shift point");
            if(axis)p.y+=sign*delta;else p.x+=sign*delta;
            if(min(p.x,p.y)>=0&&max(p.x,p.y)<=U)rack.push_back({p,false,-1,0});
        }
        for(int i=1;i<=4;i++){
            I level=sign==1?tau:U-tau;Point p=axis?Point{i*(U/5),level}:Point{level,i*(U/5)};
            rack.push_back({p,false,2*axis+(sign<0),delta});
        }
        aux_racks.push_back(move(rack));
    }
    string more;if(in>>more)throw runtime_error("trailing shift data");
}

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
    load_shifted(U);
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
    if(site.wall>=0 && !p.empty()){
        I extent=site.shift+(u_upper(row,D)+1)/2;
        int axis=site.wall/2,far=site.wall%2;
        I pos=far?U-extent:extent,sign=far?-1:1;
        HP wall{axis?0:sign,axis?sign:0,sign*pos};
        if(mx(p,wall)>wall.k)p=cut(p,wall);
        if(p.empty())return {};
    }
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
bool apply_resource(Engine& e,const vector<int>& ids,const Rack& rack,bool grid,I grid_cap=0){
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
                P p=resource_domain(e.init[k][id],e.rows[k],rack[j],grid,grid_cap?grid_cap:e.U,e.D);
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
// Embed the board in a larger square of side H < 5, spread its centers to side 5,
// and keep concentric unit squares. Map the integer grid and its holes back.
bool alternate_lattices(Engine& e,const vector<int>& ids){
    int levels=stoi(getenv("N20_GRID_LEVELS"));
    if(levels<0 || levels>16 || e.U>=5*e.D || e.U%10)throw runtime_error("invalid translated lattice");
    for(int j=1;j<=max(1,levels);j++){
        I H=levels==0?5*e.D-10:e.U+10*((5*e.D-e.U)*j/(10*(levels+1)));
        if(H<=e.U || H>=5*e.D || H%10)continue;
        I p=H/5;
        for(I ox:vector<I>{0,(e.U-H)/2,e.U-H})for(I oy:vector<I>{0,(e.U-H)/2,e.U-H}){
            if(ox>0||oy>0||ox+H<e.U||oy+H<e.U)throw runtime_error("non-enclosing board");
            Rack grid;for(int x=1;x<=4;x++)for(int y=1;y<=4;y++)grid.push_back({{ox+x*p,oy+y*p},false});
            for(int x=0;x<5;x++)for(int y=0;y<5;y++){
                if((x==0||x==4)&&(y==0||y==4))continue;
                grid.push_back({{ox+x*p+p/2,oy+y*p+p/2},true});
            }
            if(grid.size()!=37)throw runtime_error("wrong lattice size");
            if(!apply_resource(e,ids,grid,true,H))return false;
        }
    }
    return true;
}

bool apply_resources(Engine& e,const vector<int>& ids){
    for(size_t i=0;i<aux_racks.size();i++)if(!apply_resource(e,ids,aux_racks[i],i==0))return false;
    return !getenv("N20_GRID_LEVELS") || alternate_lattices(e,ids);
}

// Split another tile's continuous center-angle domain into a finite cover.
// Its required inner polygons give separate necessary nonoverlap conditions.
// For a fixed candidate tile a center is impossible if it is forbidden for
// every part of that cover. Intersecting translated Minkowski sums may be
// strictly stronger than translating the common inner polygon.
P half(P p,int axis,int sign,I threshold){
    if(p.empty())return p;
    HP n=axis==0?HP{sign,0,sign*threshold}:axis==1?HP{0,sign,sign*threshold}:axis==3?HP{sign,sign,sign*threshold}:HP{sign,-sign,sign*threshold};
    if(mx(p,n)>n.k)p=cut(p,n);
    return p;
}
vector<P> conditional_cores(const Engine& e,int id){
    P all;for(int k=0;k<e.B;++k)merge_vertices(all,e.init[k][id]);if(all.empty())return {};
    auto bb=bbox(all);I midx=(bb.r+bb.l)/2,midy=(bb.t+bb.b)/2;
    int lo=e.rows[0].gi,hi=0;for(int k=0;k<e.B;k++)if(!e.init[k][id].empty()){lo=min(lo,e.rows[k].ki);hi=max(hi,e.rows[k].ki);}
    int amid=(lo+hi+1)/2;
    vector<vector<HP>> normals(8);
    for(int k=0;k<e.B;k++)for(int a=0;a<2;a++)for(int b=0;b<2;b++){
        P p=half(e.init[k][id],0,a?1:-1,midx);
        p=half(move(p),1,b?1:-1,midy);if(p.empty())continue;
        auto& dst=normals[a+2*b+4*(e.rows[k].ki>=amid)];
        for(auto f:e.rows[k].fac){f.k+=mn(p,f);dst.push_back(f);}
    }
    vector<P> cores;
    for(auto& v:normals)if(!v.empty()){
        P p=convex_union(e.seed[id],safe(v,e.U));
        if(p.size()<3)return {e.seed[id]}; // This coarse fallback only weakens the test.
        cores.push_back(move(p));
    }
    return cores;
}
bool cluster_filter(Engine& e,const vector<int>& ids){
    for(int j:ids){
        auto shapes=conditional_cores(e,j);
        if(shapes.empty())return false;
        if(shapes.size()==1 && shapes[0].size()<3)continue;
        for(int k=0;k<e.B;k++){
            vector<vector<HP>> parts;vector<HP> all;Bound shared={INT64_MIN,INT64_MAX,INT64_MIN,INT64_MAX};
            for(auto& shape:shapes){
                Ban b=add(shape,facets(shape),e.rows[k].core,e.rows[k].fac);
                shared.l=max(shared.l,b.b.l);shared.r=min(shared.r,b.b.r);shared.b=max(shared.b,b.b.b);shared.t=min(shared.t,b.b.t);
                all.insert(all.end(),b.p.begin(),b.p.end());
            }
            if(shared.l>=shared.r||shared.b>=shared.t)continue;
            for(int i:ids)if(i!=j){
                auto& p=e.init[k][i];if(p.empty())continue;
                if(!bmatch(bbox(p),shared))continue;
                p=noninterior_hull(p,all);
            }
        }
    }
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
// Complete complement of a union of open convex obstacles on a center chart.
// Every extreme point is on an edge of the outer chart or of an obstacle.
// We clip each such edge against the chart and remove all open forbidden
// intervals jointly. Rational endpoint tests precede outward rounding.
struct RatU{I n,d;};
RatU urat(I n,I d){if(d<0){n=-n;d=-d;}if(!d)throw runtime_error("infinite fraction");return {n,d};}
bool ult(RatU a,RatU b){return (W)a.n*b.d<(W)b.n*a.d;}
RatU umax(RatU a,RatU b){return ult(a,b)?b:a;}
RatU umin(RatU a,RatU b){return ult(a,b)?a:b;}
struct USegment{RatU a,b;};
struct UObstacle{P vertices;vector<HP> fs;Bound box;};
bool closed_interval(Point a,Point b,const vector<HP>& fs,USegment& z,bool open){
    for(auto f:fs){I s=eval(f,a),t=eval(f,b);
        if(s==t){if(open?s>=0:s>0)return false;continue;}
        if(s<t)z.b=umin(z.b,urat(-s,t-s));
        else z.a=umax(z.a,urat(-s,t-s));
        if(open?!ult(z.a,z.b):ult(z.b,z.a))return false;
    }
    return true;
}
void uadd(P& out,Point p,Point q,RatU t){
    W x=(W)p.x*t.d+(W)(q.x-p.x)*t.n,y=(W)p.y*t.d+(W)(q.y-p.y)*t.n;
    I l=fl(x,t.d),r=-fl(-x,t.d),b=fl(y,t.d),u=-fl(-y,t.d);
    out.push_back({l,b});out.push_back({r,b});out.push_back({l,u});out.push_back({r,u});
}
bool uinside(const UObstacle& o,Point p){
    if(p.x<=o.box.l||p.x>=o.box.r||p.y<=o.box.b||p.y>=o.box.t)return false;
    for(auto h:o.fs)if(eval(h,p)>=0)return false;return true;
}
P union_complement(const P& domain,const vector<UObstacle>& all){
    if(domain.size()<3)return domain;auto box=bbox(domain);vector<const UObstacle*> obs;
    for(auto& o:all){
        if(o.box.l>=box.r||o.box.r<=box.l||o.box.t<=box.b||o.box.b>=box.t)continue;
        bool apart=false;for(auto f:o.fs)if(mn(domain,f)>=f.k){apart=true;break;}
        if(!apart)obs.push_back(&o);
    }
    if(obs.empty())return domain;
    bool all_ok=true;for(auto p:domain){for(auto o:obs)if(uinside(*o,p)){all_ok=false;break;}if(!all_ok)break;}
    if(all_ok)return domain;
    auto cap=facets(domain);P keep;
    auto edge=[&](Point a,Point b,int origin){
        USegment part{{0,1},{1,1}};
        if(origin>=0&&!closed_interval(a,b,cap,part,false))return;
        vector<USegment> removed;vector<RatU> locations={part.a,part.b};
        for(int i=0;i<(int)obs.size();i++)if(i!=origin){
            auto& o=*obs[i];if(max(a.x,b.x)<=o.box.l||min(a.x,b.x)>=o.box.r||
                max(a.y,b.y)<=o.box.b||min(a.y,b.y)>=o.box.t)continue;
            USegment z{{-1,1},{2,1}};if(!closed_interval(a,b,o.fs,z,true))continue;
            if(!ult(z.a,part.b)||!ult(part.a,z.b)){
                if(ult(part.a,part.b)||!ult(z.a,part.a)||!ult(part.a,z.b))continue;
            }
            if(ult(z.a,part.a)&&ult(part.b,z.b))return;
            removed.push_back(z);
            for(RatU t:{z.a,z.b})if(!ult(t,part.a)&&!ult(part.b,t))locations.push_back(t);
        }
        for(RatU t:locations){bool blocked=false;
            for(auto z:removed)if(ult(z.a,t)&&ult(t,z.b)){blocked=true;break;}
            if(!blocked)uadd(keep,a,b,t);
        }
    };
    for(int i=-1;i<(int)obs.size();i++){
        auto& v=i<0?domain:obs[i]->vertices;
        auto a=v.back();for(auto b:v){edge(a,b,i);a=b;}
    }
    return hull(move(keep));
}
void append_uob(vector<UObstacle>& os,P p){
    p=hull(move(p));if(p.size()<3)return;
    auto b=bbox(p);auto f=facets(p);os.push_back({move(p),move(f),b});
}
// In a narrow angle interval use rational coordinates in its midpoint frame.
// Required anchors give an outer center rectangle. The open obstacles from
// every other tile's certified points are removed simultaneously.
struct LocalF{
    I C,S,E,H,outer,edge;
    LocalF(int p,int g,I D){
        auto m=cs(2*p+1,2*g);C=m.c;S=m.s;E=m.d;
        H=D;outer=0;edge=D;
        for(auto l:{cs(p,g),cs(p+1,g)}){
            W dot=(W)C*l.c+(W)S*l.s,cr=(W)C*l.s-(W)S*l.c; if(cr<0)cr=-cr;
            H=min(H,fl((W)D*E*l.d,2*(dot+cr))-2);
            outer=max(outer,-fl(-(W)D*(dot+cr),2*(W)E*l.d));
            edge=min(edge,fl((W)D*(l.c+l.s),2*l.d));
        }if(H<490000||outer>515000)throw runtime_error("local chart too wide");
    }
    Point project(Point p,bool inv=false)const{
        I s=inv?-S:S;
        // E is positive. Keep the wide numerator until the range check.
        auto floor_by_E=[&](W n){
            if(n<INT64_MIN || n>INT64_MAX)return fl(n,E);
            I q=I(n)/E;return q-(I(n)%E<0);
        };
        return {floor_by_E((W)C*p.x+(W)s*p.y),floor_by_E(-(W)s*p.x+(W)C*p.y)};
    }
    Bound projected_box(const P& v)const{
        // Extrema of the four rounded corners survive convexification.
        auto t=project(v.at(0));Bound b{t.x,t.x+1,t.y,t.y+1};
        for(size_t i=1;i<v.size();++i){
            auto u=project(v[i]);
            b.l=min(b.l,u.x);b.r=max(b.r,u.x+1);
            b.b=min(b.b,u.y);b.t=max(b.t,u.y+1);
        }
        return b;
    }
    // A vertex of the sum has a supporting direction with both components
    // nonzero. A translated corner cannot be such a vertex if any other
    // projected point dominates it in that quadrant. It suffices to discard
    // the corners for which one of the two neighbours already does so.
    P expanded(const P& v,I lo,I hi,bool inv)const{
        if(v.empty())return {};
        P pts;pts.reserve(v.size());
        for(auto p:v)pts.push_back(project(p,inv));
        P out;out.reserve(pts.size()+8);
        size_t last=pts.size()-1;
        for(size_t j=0;j<pts.size();++j){
            Point t=pts[j],a=pts[j?j-1:last],b=pts[j==last?0:j+1];
            auto dominated=[&](Point q,int x,int y){
                return !(q==t)&&(x?q.x>=t.x:q.x<=t.x)&&(y?q.y>=t.y:q.y<=t.y);
            };
            for(int x=0;x<=1;x++)for(int y=0;y<=1;y++){
                if(dominated(a,x,y)||dominated(b,x,y))continue;
                out.push_back({t.x+(x?hi:lo),t.y+(y?hi:lo)});
            }
        }
        return hull(move(out));
    }
    P outer_project(const P& v,bool inv=false)const{return expanded(v,0,1,inv);}
    P obstacle(const P& v,bool other=false)const{
        I extent=H+(other ? 7*(contact_half-halfunit)/5 : 0);
        return expanded(v,-extent,extent,false);
    }
    P restrict_req(P p,const P& req)const{
        auto b=projected_box(req);
        for(HP f:array<HP,4>{{{1,0,b.l+outer+2},{-1,0,-b.r+outer+2},{0,1,b.b+outer+2},{0,-1,-b.t+outer+2}}}){
            if(p.empty())return {};if(mx(p,f)>f.k)p=cut(p,f);}
        return p;
    }
    vector<HP> common(const Bound& b)const{
        return {{C,S,(b.l+H)*E},{-C,-S,(-b.r+H)*E},{-S,C,(b.b+H)*E},{S,-C,(-b.t+H)*E}};
    }
};
bool local_frame(Engine& e,const Choices& set,const vector<int>& owners,int sub){
    vector<vector<HP>> normals(e.Z);bool live_chart=false;
    for(int k=0;k<e.B;k++){
        bool any=false;for(int id:set.A)any|=!e.init[k][id].empty();if(!any)continue;
        vector<P> merged(e.Z);
        for(int a=0;a<sub;a++){
            LocalF f(e.rows[k].ki*sub+a,e.rows[k].gi*sub,e.D);vector<UObstacle> ob(e.Z);
            for(int j:set.A){auto p=f.obstacle(e.seed[j],true);ob[j]={p,facets(p),bbox(p)};}
            for(int i=0;i<(int)set.A.size();i++){
                int id=set.A[i];if(e.init[k][id].empty())continue;P region=e.init[k][id];
                for(auto t:vector<HP>{{1,0,e.U-f.edge},{0,1,e.U-f.edge},{-1,0,-f.edge},{0,-1,-f.edge}}){
                    if(!region.empty()&&mx(region,t)>t.k)region=cut(region,t);}
                if(region.empty())continue;auto p=f.restrict_req(f.outer_project(region),e.seed[id]);
                if(p.empty())continue;auto bb=bbox(p);vector<UObstacle> ban;
                for(int j:set.A)if(j!=id&&bmatch(ob[j].box,bb))ban.push_back(ob[j]);
                for(int l=0;l<4;l++)if(owners[l]!=i&&owners[l]!=-2){
                    const auto& rack=l>=2?set.blue:set.red;auto q=rack.mark[set.hole[l/2][l%2]];
                    auto obstacle=f.obstacle({q});if(bmatch(bb,bbox(obstacle)))append_uob(ban,move(obstacle));}
                p=union_complement(p,ban);if(p.empty())continue;
                auto nb=f.common(bbox(p));normals[id].insert(normals[id].end(),nb.begin(),nb.end());
                merge_vertices(merged[id],f.outer_project(p,true));live_chart=true;
            }
        }
        for(int id:set.A)if(!e.init[k][id].empty())e.init[k][id]=intersect_outer(e.init[k][id],hull(move(merged[id])));
    }
    if(!live_chart)return false;
    for(int id:set.A){if(normals[id].empty()||none_of(e.init.begin(),e.init.end(),[&](const vector<P>& r){return !r[id].empty();}))return false;
        e.seed[id]=convex_union(e.seed[id],safe(normals[id],e.U));}
    return true;
}

void save_state(const Engine& x,const vector<int>& A,const string& filename){
    ofstream f(filename);if(!f)throw runtime_error("state file open");
    f<<x.B<<" "<<x.Z<<" "<<x.U<<"\n";
    for(int id:A){write_poly(f,x.seed[id]);for(int k=0;k<x.B;k++)write_poly(f,x.init[k][id]);}
}
int main(int argc,char**argv){try{
    if(argc<8)throw runtime_error("mode table profilefolder moves mask-red mask-blue rounds [cycles] [owners] [cuts]");
    string mode=argv[1];Engine base(argv[2]);string dir=argv[3];Movement p(argv[4],base.U),q=p;read_extra(base.U);depth_table.load(getenv("N20_DEPTH_TABLE"),base.U);q.rotate(base.U);
    Mask ma=stoull(argv[5]),mb=stoull(argv[6]);int rounds=stoi(argv[7]),cycles=argc>8?stoi(argv[8]):2;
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

    const char* imported=getenv("N20_CERTIFIED_MATCHING_STATE");
    if(imported){
    ifstream prior(imported);int prior_grid=0,prior_size=0;I prior_U=0;
    prior>>prior_grid>>prior_size>>prior_U;
    if(!prior || prior_grid!=64 || prior_grid!=x.B || prior_size!=x.Z || prior_U!=x.U)throw runtime_error("incompatible matching state");
    for(int id:data.A){
        P anchor=read_poly(prior);if(anchor.empty())throw runtime_error("missing guaranteed points");
        x.seed[id]=convex_union(x.seed[id],anchor);
        for(int k=0;k<x.B;k++)x.init[k][id]=intersect_outer(x.init[k][id],read_poly(prior));
    }
    string tail;if(!prior || prior>>tail)throw runtime_error("trailing state");

    }
    int reason=0;
    if(!propagate(x,data,owners,cycles,rounds,reason)){cout<<"CLOSED "<<reason<<endl;return 0;}
    if(mode=="frame"){
        int f=stoi(getenv("N20_FINE"));if(f>1)fine(x,data.A,f,base.B*f);
        int rounds=stoi(getenv("N20_UNION_PASSES")),sub=stoi(getenv("N20_FRAME_SUB"));
        if(sub<1||(W)sub*x.rows[0].gi>16384)throw runtime_error("frame subdivision");
        for(int pass=0;pass<rounds;pass++){
            if(!local_frame(x,data,owners,sub)){cout<<"CLOSED_FRAME "<<pass+1<<endl;return 0;}
            if(!cluster_filter(x,data.A)||!propagate(x,data,owners,1,12,reason)){
                cout<<"CLOSED_FRAME "<<pass+1<<" "<<reason<<endl;return 0;}
        }
        if(argc>11 && string(argv[11])!="-") {
            ofstream out(argv[11]);
            if(!out || base.B!=64)throw runtime_error("frame output");
            out<<64<<" "<<x.Z<<" "<<x.U<<"\n";
            for(int id:data.A) {
                write_poly(out,x.seed[id]);
                vector<P> layers(64);
                for(int k=0;k<x.B;k++) {
                    int g=x.rows[k].gi, lo=x.rows[k].ki;
                    if(g%64 || lo<0 || lo>=g)throw runtime_error("angle map");
                    merge_vertices(layers[lo/(g/64)],x.init[k][id]);
                }
                for(auto& pts:layers)write_poly(out,hull(move(pts)));
            }
        }
        cout<<"OPEN_FRAME "<<rounds<<endl;return 0;
    }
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
