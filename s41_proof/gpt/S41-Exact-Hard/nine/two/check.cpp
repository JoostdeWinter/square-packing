// Replay an entire tree14 proof, without LP, search, or an input Area.
// Fixed board, marks, and ownership radius. C++17, little-endian x86-64.
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <iostream>
#include <iomanip>
#include "bounds.h"
static_assert(sizeof(double)==8 && sizeof(float)==4 && sizeof(int)==4);
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<float>::is_iec559);
void require(bool valid, const char* error) {
    if (!valid) throw runtime_error(error);
}
struct Step { char op; Law law; };
struct Node {
    char op;
    int z;
    double c,s;
    Split p;
    int child[2];
    vector<Step> steps;
};
struct Reader {
    ifstream f;
    bool env=false;
    explicit Reader(const char* path): f(path,ios::binary) {require(f.good(),"cannot open file");}
    template<class T> T get() {
        T t;
        require(bool(f.read(reinterpret_cast<char*>(&t),sizeof t)),"truncated file");
        return t;
    }
    long long coefficient(bool envelope) {
        float v=get<float>();
        require(isfinite(v) && v>0 && v<=(envelope?9.01e18:1.01e10)
                && v==floor(v),"bad multiplier");
        return static_cast<long long>(v);
    }
    void readLaw(Law &l) {
        unsigned n=get<uint16_t>();
        require(n>0 && n<=1024,"bad row count");
        for (unsigned j=0;j<n;++j) {
            unsigned v=get<uint32_t>();
            int pt=v%NP; v/=NP;
            int k=v%4; v/=4;
            int b=int(v%42)-1,a=v/42;
            require(a<41 && a!=b && pt<(b<0?4:4028),"bad row");
            l.r.push_back({a,b,k,pt});
            l.m.push_back(coefficient(false));
        }
        if (!env) return;
        n=get<uint16_t>();
        require(n<=1024,"bad envelope count");
        for (unsigned j=0;j<n;++j) {
            unsigned v=get<uint32_t>();
            int k=v%40; v/=40;
            int a=v/123,t=v%123;
            require(a<41 && k<=36 && (k<4 || t==3*a+2),"bad envelope");
            l.e.push_back({a,t,k});
            l.em.push_back(coefficient(true));
        }
    }
    vector<Node> parse(U omitted,double header) {
        string magic;
        for(int i=0;i<4;i++) magic+=get<char>();
        env=(magic=="SQT2");
        require(magic=="SQT1" || env,"bad format");
        require(get<U>()==omitted,"group mismatch");
        require(get<double>()==header,"side mismatch");
        int count=get<int>();
        require(count>0 && count<=2000000,"bad node count");
        vector<Node> nodes;
        vector<bool> seen(count);
        for (int i=0;i<count;++i) {
            Node n{};
            n.op=get<char>(); n.z=get<int>(); n.c=get<double>(); n.s=get<double>();
            n.p.i=get<int>(); n.p.ax=get<int>(); n.p.t=get<I>();
            for(int &k:n.child) {
                k=get<int>();
                require(k>=-1 && k<i,"bad child");
                if(k>=0) seen[k]=true;
            }
            switch(n.op) {
                case 'E': require(n.child[0]==-1 && n.child[1]==-1,"children at E"); break;
                case 'J': require(n.child[0]>=0 && n.child[1]==-1,"bad J"); break;
                case 'S':
                    require(n.p.i>=0 && n.p.i<45 && !(omitted>>n.p.i&1)
                           && n.p.ax>=0 && n.p.ax<=4,"bad mark split");
                    if(n.p.ax==4)
                        require(n.p.t>=0 && n.p.t/1000<n.p.t%1000 && n.p.t%1000<=K,"bad bins");
                    else require(-32000000<=n.p.t && n.p.t<=32000000,"bad mark offset");
                    break;
                case 'D':
                    require(n.z>=0 && n.z<41*41 && n.z/41>n.z%41 &&
                            n.c>=1 && n.c<=254 && n.c==floor(n.c),"bad direction split");
                    break;
                case 'X':
                    require(n.z>=0 && n.z<123 && fabs(n.c)<=4 && isfinite(n.s),"bad range split");
                    if(n.z%3==2) require(fabs(n.c*n.c+n.s*n.s-1)<1e-10,"bad angle split");
                    break;
                default: throw runtime_error("unknown node");
            }
            int m=get<int>();
            require(m>=0 && m<=100000,"bad step count");
            for(int j=0;j<m;++j) {
                Step s{}; s.op=get<char>();
                require(string("PHKRCVLQ").find(s.op)!=string::npos,"unknown step");
                if(s.op=='L'||s.op=='V') readLaw(s.law);
                n.steps.push_back(move(s));
            }
            nodes.push_back(move(n));
        }
        for(int i=0;i<count-1;i++) require(seen[i],"detached node");
        require(f.peek()==EOF && f.eof() && !f.bad(),"extra bytes or stream error");
        return nodes;
    }
};
struct Work {
    int index;
    Board board;
    Area a{};
    bool has=false;
};
static long long visits=0,nlaws=0,local=0,envlaws=0;
bool reduceNode(Work& w,const Node& n,U live,const Board& root,bool acceptQ) {
    vector<Law> tilted;
    for(const Step& s:n.steps) {
        if(s.op=='P') {
            if(!prop(live,w.board,ROUNDS)) return true;
            Area tmp=areaOf(live,w.board);
            require(tmp.n==41,"incorrect area");
            if(w.has) { if(!meet(w.a,tmp)) return true; }
            else w.a=tmp;
            continue;
        }
        if(s.op=='K') {
            for(int i=0;i<45;i++) if(live>>i&1) w.board[i].news=1;
            continue;
        }
        require(w.a.n==41,"missing area");
        switch(s.op) {
            case 'H': w.has=true; break;
            case 'R':
                require(w.has,"reset without active area");
                w.board=root;
                if(!cutDown(w.a,w.board)) return true;
                break;
            case 'C':
                if(!cutDown(w.a,w.board)) return true;
                break;
            case 'L':
                ++nlaws;
                if(!s.law.e.empty()) ++envlaws;
                w.has=true;
                if(narrow(w.a,s.law)==1) return true;
                break;
            case 'V': tilted.push_back(s.law); break;
            case 'Q':
                if(w.has) for(int g=0;g<8;++g) if(inPack(w.a,g,tilted)) {
                    require(acceptQ,"Q needs separate local theorem (use --local)");
                    ++local;
                    return true;
                }
                tilted.clear(); break;
            default: throw runtime_error("bad step");
        }
    }
    return false;
}
bool childAlive(Work &w,const Node &n,int e) {
    if(n.op=='S') return part(n.p,e,w.board);
    Area &a=w.a;
    require(a.n==41,"split without area");
    w.has=true;
    if(n.op=='D') {
        int i=n.z/41,j=n.z%41,mask=int(n.c);
        allow(a,i,j,e?255^mask:mask);
        return maskOf(a,i,j)!=0;
    }
    require(n.op=='X',"unknown split");
    int i=n.z/3,k=n.z%3;
    double h=halfOf(a,n.z);
    double d=k==0?n.c-a.x[i]:k==1?n.c-a.y[i]:offs(a,i,n.c,n.s);
    require(isfinite(d) && isfinite(h) && h>0,"invalid range");
    // When split outside or at a boundary, the other child receives the full range.
    if(e==0) {
        if(d<=-h) return false;
        if(d<h) setRange(a,n.z,-h,d+1e-15);
    } else {
        if(d>=h) return false;
        if(d>-h) setRange(a,n.z,d-1e-15,h);
    }
    return cutDown(a,w.board);
}
// An alternate conservative arithmetic can leave a node alive where
// the generating search had no child. Verify additional tightening there.
static bool retryLeaf(Work& w,const Node& n,U live,const Board& root) {
    for(int pass=0;pass<6;pass++){
        if(w.has&&!cutDown(w.a,w.board))return true;
        for(int i=0;i<45;i++) if(live>>i&1) w.board[i].news=1;
        if(!prop(live,w.board,2200))return true;
        Area tmp=areaOf(live,w.board);
        if(w.has){if(!meet(w.a,tmp))return true;}else {w.has=true;w.a=tmp;}
        for(const Step& t:n.steps)if(t.op=='L'||t.op=='V'){
            ++nlaws;
            if(narrow(w.a,t.law)==1)return true;
        }
    }
    return false;
}
void verify(const vector<Node>& nodes,U omitted,bool acceptQ) {
    require(setup(6.9267,0.4944) && N==45,"board initialization");
    U live=((1ULL<<45)-1)^omitted;
    Board root;
    if(!start(live,root)) return;
    vector<Work> stack{{int(nodes.size()-1),root}};
    while(!stack.empty()) {
        require(++visits<=10000000 && stack.size()<=4096,"replay work limit");
        Work w=move(stack.back());stack.pop_back();
        const Node& n=nodes[w.index];
        if(reduceNode(w,n,live,root,acceptQ)) continue;
        if(n.op=='E' && retryLeaf(w,n,live,root))continue;
        if(n.op=='E') throw runtime_error("unclosed E at node "+to_string(w.index));
        if(n.op=='J') {
            w.index=n.child[0]; stack.push_back(move(w));
            continue;
        }
        for(int e=1;e>=0;--e) {
            Work child=w;
            if(!childAlive(child,n,e)) continue;
            if(n.child[e]<0){
                cerr<<"Checking extra child at node "<<w.index<<" side "<<e<<" mode "<<n.op<<" of "<<n.steps.size()<<" steps"<<endl;
                require(retryLeaf(child,n,live,root),"missing live child");continue;
            }
            child.index=n.child[e];
            stack.push_back(move(child));
        }
    }
}
int main(int argc,char** argv) try {
    require(argc>=4,"usage: check tree.bin GROUP HEADER_SIDE [--retarget] [--local]");
    bool retarget=false,acceptQ=false;
    for(int i=4;i<argc;++i) {
        if(string(argv[i])=="--retarget") retarget=true;
        else if(string(argv[i])=="--local") acceptQ=true;
        else throw runtime_error("bad option");
    }
    string group=argv[2];
    require(group.size()>=1 && group.size()<=12 &&
        group.find_first_not_of("0123456789abcdefABCDEF")==string::npos,"bad group");
    U omitted=stoull(group,nullptr,16);
    require(omitted<(1ULL<<45) && __builtin_popcountll(omitted)==4,"expected four omitted marks");
    constexpr double target=6.92669309446881, old=6.926693;
    string side=argv[3];
    require(side=="6.926693" || side=="6.92669309446881","unexpected header side");
    double header=side=="6.926693"?old:target;
    S0=retarget?target:header;
    Reader r(argv[1]);
    vector<Node> nodes=r.parse(omitted,header);
    verify(nodes,omitted,acceptQ);
    cout<<(local?"CONDITIONAL":"PASS")<<" group="<<group<<" header="<<side
        <<" replay="<<setprecision(17)<<S0<<" nodes="<<nodes.size()
        <<" visits="<<visits<<" laws="<<nlaws<<" envelope_laws="<<envlaws<<" Q="<<local<<"\n";
    return 0;
} catch(const exception& e) {
    cerr<<"FAIL after "<<visits<<" visits: "<<e.what()<<"\n";
    return 1;
}
