// Replay the SQT1 tree on a restricted joint-mask leaf. The caller must certify that leaf.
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
                require(string("PHKCL").find(s.op)!=string::npos,"unknown step");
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
Board readBoard(const string&name,U live,U second){
    Reader r((name+".remain").c_str());
    Board board(45);
    for(auto &sq:board) {
        for(auto &d:sq.g)d=-INF;
        for(auto &h:sq.hint)h=-1;
        sq.news=1;
    }
    bool seen[45][K]={};
    int mapped[45],taken[45];
    fill(mapped,mapped+45,-1);
    fill(taken,taken+45,-1);
    while(r.f.peek()!=EOF){
        int i=r.get<int>(); Zone z{};
        z.bin=r.get<int>();z.n=r.get<int>();int j=r.get<int>();
        require(i>=0&&i<45&&(live>>i&1),"invalid live index");
        require(j>=0&&j<45&&(second>>j&1),"invalid partner");
        require(z.bin>=0&&z.bin<K&&!seen[i][z.bin],"bad or duplicate bin");
        seen[i][z.bin]=true;
        require((mapped[i]==-1||mapped[i]==j)&&(taken[j]==-1||taken[j]==i),"partner mismatch");
        mapped[i]=j;taken[j]=i;
        require(z.n>=3&&z.n<=VM,"bad vertex count");
        for(int k=0;k<z.n;k++)z.x[k]=r.get<float>();
        for(int k=0;k<z.n;k++)z.y[k]=r.get<float>();
        for(int k=0;k<z.n;k++){
            double x=z.x[k],y=z.y[k];int h=(k+1)%z.n;
            require(abs(x)<12000000&&abs(y)<12000000&&x==round(x)&&y==round(y),"invalid vertex");
            for(int t=0;t<z.n;t++)if(t!=k&&t!=h)
                require((z.x[h]-x)*(z.y[t]-y)>(z.y[h]-y)*(z.x[t]-x),"bad polygon");
        }
        z.ar=area(z.x,z.y,z.n);z.fresh=1;z.live=0;z.b=&RU[i][z.bin];
        const auto&rules=*z.b;
        for(size_t p=0;p<rules.r.size();p++)
            if(rules.peer[p]<0||bool(live>>rules.peer[p]&1)==bool(rules.ban[p])) z.live|=1u<<p;
        board[i].z.mut().push_back(z);
    }
    require(r.f.eof()&&!r.f.bad(),"zone read error");
    for(int i=0;i<45;i++) if(live>>i&1) {
        require(!board[i].z.empty(),"missing square");
        box(board[i]);
    }
    return board;
}
void verify(const vector<Node>& nodes,U omitted,U omitted2,const string& name) {
    U live=((1ULL<<45)-1)^omitted;
    Board root=readBoard(name,live,((1ULL<<45)-1)^omitted2);
    constexpr bool acceptQ=false;
    vector<Work> stack{{int(nodes.size()-1),root}};
    while(!stack.empty()) {
        require(++visits<=10000000 && stack.size()<=4096,"replay work limit");
        Work w=move(stack.back());stack.pop_back();
        const Node& n=nodes[w.index];
        if(reduceNode(w,n,live,root,acceptQ)) continue;
        if(n.op=='E') throw runtime_error("unclosed E at node "+to_string(w.index));
        if(n.op=='J') {
            w.index=n.child[0]; stack.push_back(move(w));
            continue;
        }
        for(int e=1;e>=0;--e) {
            Work child=w;
            if(!childAlive(child,n,e)) continue;
            require(n.child[e]>=0,"missing live child");
            child.index=n.child[e];
            stack.push_back(move(child));
        }
    }
}
int main() try {
    require(setup(6.9267,0.4944)&&N==45,"bad engine setup");
    S0=6.92669309446881;
    string name;
    while(cin>>name){
        require(name.substr(0,5)=="joint" && name.find_first_not_of("0123456789abcdef_-",5)==string::npos,"bad leaf name");
        auto pos=name.find('_');
        require(pos!=string::npos,"missing separator");
        U omitted=stoull(name.substr(5),nullptr,16);
        U omitted2=stoull(name.substr(pos+1),nullptr,16);
        for(U m:{omitted,omitted2})
            require(m<(1ULL<<45)&&__builtin_popcountll(m)==4,"expected four omitted marks");
        Reader r((name+".sqt").c_str());
        vector<Node> nodes=r.parse(omitted,S0);
        require(!r.env,"expected SQT1");
        visits=nlaws=local=envlaws=0;
        verify(nodes,omitted,omitted2,name);
        cout<<"PASS "<<name<<" "<<nodes.size()<<" "<<visits<<" "<<nlaws<<"\n";
    }
    return 0;
} catch(const exception& e) {
    cerr<<"FAIL after "<<visits<<" visits. "<<e.what()<<"\n";
    return 1;
}
