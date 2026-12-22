// Standalone differential tests of the exact polygon kernels.
// Build from the archive directory with, for example,
// g++ -O3 -march=native -std=c++17 -DBINS=64 fast_test.cc -o fast_test
// No data files or archived search results are read.
#define main packing_search_entry
#include "plus.cc"
#undef main
#include <random>

namespace test {
void require(bool ok, const char* what) {
    if (!ok) throw runtime_error(what);
}
wide project(Pt n, Pt v) {
    return wide(n.x)*v.x + wide(n.y)*v.y;
}

// Jarvis march. For a collinear tie, choose the farther endpoint.
Poly wrap(const Poly& points) {
    if (points.empty()) return {};
    Poly out;
    Pt current=*min_element(points.begin(),points.end());
    do {
        require(out.size()<points.size(),"gift-wrapping cycle");
        out.push_back(current);
        Pt next=current;
        for (Pt p:points) {
            Pt a=next-current,b=p-current;
            wide turn=wide(a.x)*b.y-wide(a.y)*b.x;
            if (turn<0 || (turn==0 && project(b,b)>project(a,a))) next=p;
        }
        current=next;
    } while (!(current==out.front()));
    return out;
}

// Clip with 128-bit evaluation. On an edge from an interior to a
// surviving vertex, compute the earliest exit in homogeneous coordinates.
bool reference(const Poly& p, Poly& out, const vector<HP>& planes) {
    vector<bool> inside;
    Poly points;
    for (Pt x:p) {
        bool hit=all_of(planes.begin(),planes.end(),[&](HP f) {
            return project(f.a,x)<f.c;
        });
        inside.push_back(hit);
        if (!hit) points.push_back(x);
    }
    if (points.size()==p.size()) return false;
    for (size_t i=0;i<p.size();i++) {
        size_t j=(i+1)%p.size();
        if (inside[i]==inside[j]) continue;
        Pt a=p[i],b=p[j];
        if (!inside[i]) swap(a,b);
        wide from=1,to=0;
        for (HP f:planes) {
            wide excess=project(f.a,b)-f.c;
            if (excess<=0) continue;
            wide slack=f.c-project(f.a,a);
            if (slack*to<excess*from) { from=slack;to=excess; }
        }
        wide x=to*a.x+from*b.x,y=to*a.y+from*b.y,w=from+to;
        for (int u : {int(x/w), int((x+w-1)/w)})
            for (int v : {int(y/w), int((y+w-1)/w)}) points.push_back({u,v});
    }
    out=wrap(points);
    return true;
}

// The integer parabola makes each vertex a unique maximizer of one
// linear form. An offset of one tick places it strictly inside that
// half-plane. Offset zero puts it on the boundary. All other vertices
// satisfy this plane strictly. Exercise every survival mask of size 1..12.
void masksTest() {
    int count=0;
    for (int n=1;n<=12;n++) {
        Poly p(n);
        for (int i=0;i<n;i++) p[i]={500000*i,100000+150000*(i-5)*(i-5)};
        for (int m=0;m<(1<<n);m++) {
            vector<HP> planes;
            Poly expected,actual;
            for (int i=0;i<n;i++) {
                Pt normal={32768*6*(i-5),-327680};
                int hit=(m>>i)&1;
                planes.push_back({normal,ll(project(normal,p[i]))+hit});
                if (!hit) expected.push_back(p[i]);
            }
            while (planes.size()<5) planes.push_back(planes.front());
            bool cut=Ban::apply(p,actual,planes.data(),int(planes.size()));
            require(cut==(m!=0) && (!cut || actual==expected),"vertex survival mask");
            count++;
        }
    }
    cout<<"PASS "<<count<<" exhaustive vertex masks\n";
}

// Repeat a fixed-seed corpus with duplicate, degenerate and full-scale
// inputs. Compare the packed hull, large hull and independent reference.
void polygonTest() {
    mt19937 gen(68421);
    auto randc=[&](){return int(gen()%(U+1));};
    int cuts=0,emptied=0,eligible=0,total=0;
    for (int q=0;q<200000;q++) {
        int n=gen()%46;
        Poly p;
        for (int j=0;j<n;j++) {
            if (j&&gen()%5==0) p.push_back(p[gen()%j]);
            else if (q%6==0) p.push_back({int(gen()%10),int(gen()%10)});
            else if (q%6==1) p.push_back({int(gen()%100),0});
            else if (q%6==2) p.push_back({U,randc()});
            else if (q%6==3) p.push_back({U/2,U/2});
            else p.push_back({randc(),randc()});
        }
        Poly s,t;
        large_hull(s,p);
        hull(t,p);
        require(s==t && s==wrap(p),"different hull");
        if (t.empty()) continue;
        int m=gen()%R+1;
        bool force=q%5==1;
        if (force) m=gen()%8+1;
        Pt center=t[gen()%t.size()];
        vector<HP> planes;
        for (int j=0;j<m;j++) {
            Pt v=::norm[gen()%R];
            ll c=ll(project(v,center))+int(gen()%3)-1;
            if (!force) {
                c=ll(project(v,center))+10000000+int(gen()%1000000);
                if (q%4==0) c+=1000000000000LL;
            }
            planes.push_back({v,c});
        }
        Poly r,u;
        bool x=Ban::apply(t,r,planes.data(),m),y=reference(t,u,planes);
        require(x==y && r==u,"different crop");
        eligible+=t.size()<=12 && m>=5;
        cuts+=x;emptied+=x && r.empty();total++;
    }
    cout<<"PASS 200000 hulls, "<<total<<" removal tests, "<<eligible
        <<" eligible AVX2 calls, "<<cuts<<" clips, "<<emptied<<" emptied\n";
}

// Exercise both projection extrema and the box filter on synthetic
// source domains. Rebuild the full plane list before any deletion.
void projectionTest() {
    mt19937 gen(28109);
    auto jitter=[&](int size){return int(gen()%(2*size+1))-size;};
    int calls=0,clips=0,partial=0,skips=0;
    for (int trial=0;trial<128;trial++) {
        Tile source{};
        for (int k=0;k<B;k++) {
            bool live=(k==trial%B) || (trial%4==1 && gen()%8==0)
                      || (trial%4==2 && gen()%2==0) || trial%4==3;
            if (!live) continue;
            Poly points;
            for (int r=0;r<=k%10;r++) points.push_back({U/2+jitter(60000),U/2+jitter(60000)});
            source.p[k]=wrap(points);
        }
        source.refresh();
        arcs.start(source);
        arcs.coarse();
        array<ll,R> A,T;
        A.fill(INF);T.fill(INF);
        for (int k=0;k<B;k++) if (!source.p[k].empty()) {
            for (int d=0;d<R;d++) {
                ll least=INF;
                for (Pt v:source.p[k]) least=min(least,ll(project(::norm[d],v)));
                A[d]=min(A[d],least+lam[k][d]);
                for (int j=0;j<8;j++) if ((k+(j%2)+(j/2)*B)%R==d) {
                    T[d]=min(T[d],least+mid[k][j%2]);
                    require(arcs.C[k][j]==least+2*mid[k][j%2],"C extremum");
                }
            }
        }
        for (int d=0;d<R;d++) require(arcs.A[d]==A[d] && arcs.T[d]==T[d],"A or T extremum");
        for (int k=0;k<B;k++) {
            Pt c={U/2+jitter(1600000),U/2+jitter(1600000)};
            Poly points;
            for (int j=0;j<12;j++) points.push_back({c.x+jitter(190000),c.y+jitter(190000)});
            Poly p=wrap(points),actual,expected;
            Box b=bbox(p);
            auto rhs=T;
            for (int d=0;d<R;d++) rhs[d]+=lam[k][d];
            for (int j=0;j<8;j++) {
                int d=(k+(j%2)+(j/2)*B)%R;
                rhs[d]=min(rhs[d],A[d]+mid[k][j%2]);
                if (!source.p[k].empty()) rhs[d]=min(rhs[d],arcs.C[k][j]);
            }
            vector<HP> planes;
            for (int d=0;d<R;d++) if (rhs[d]<INF) planes.push_back({::norm[d],rhs[d]});
            bits env[4]{};
            bool use=arcs.envelope(b,env);
            if (use) {
                for (int d=0;d<R;d++) {
                    wide highest=-INF;
                    for (int x:{b.x0,b.x1}) for (int y:{b.y0,b.y1})
                        highest=max(highest,project(::norm[d],{x,y}));
                    require(bool((env[d/B]>>(d%B))&1)==(highest>=T[d]+minLam[d]),"box mask");
                }
            } else skips++;
            arcs.make(k);
            auto& slice=arcs.bans[k];
            bool got=use && arcs.possible(k,b) && slice.possible(b) && slice.remove(p,actual,b,env);
            bool ref=reference(p,expected,planes);
            require(got==ref && actual==expected,"filtered domain");
            calls++;clips+=got;partial+=got && !actual.empty();
        }
    }
    require(partial>0 && clips>partial && skips>0,"projection test coverage");
    cout<<"PASS "<<calls<<" projection and filtering tests, "<<partial
        <<" partial clips, "<<skips<<" box skips\n";
}
} // namespace test

int main() {
    geom();
    cout<<"BINS="<<B;
#if defined(__AVX2__) && !defined(SCALAR)
    cout<<" AVX2 classifier";
#else
    cout<<" scalar classifier";
#endif
#if defined(__AVX512F__) && !defined(SCALAR)
    cout<<" AVX512 projections\n";
#elif defined(__AVX2__) && !defined(SCALAR)
    cout<<" AVX2 projections\n";
#else
    cout<<" scalar projections\n";
#endif
    test::masksTest();
    test::polygonTest();
    test::projectionTest();
}
