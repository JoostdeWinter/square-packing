// Optional replacement for the heuristic trials in picks.h.
// This chooses a coordinate only. The original search computes both children.
namespace lookahead {
int remaining;
void begin(int idx) {
    int id;
    if (!(cin>>id>>remaining) || id!=idx || remaining<0 || remaining>30000)
        throw runtime_error("invalid route header");
}
void pick(Layer& p, int& owner, int& kind, int& mid) {
    int code;
    if (remaining<=0 || !(cin>>code) || code<0 || code>=2*N)
        throw runtime_error("bad branch selector");
    --remaining;
    int i=code/2, a=code%2;
    if (!(mask&bit(i)) || !p.t[i]->live)
        throw runtime_error("unoccupied branch owner");
    Box b=p.t[i]->total;
    int low=lo(b,a), high=hi(b,a);
    if (low<0 || high>U || high-low<=1000)
        throw runtime_error("invalid coordinate interval");
    owner=i;
    kind=2*a;
    mid=low+(high-low)/2;
    if (mid<=low || mid>=high) throw runtime_error("empty bisection");
}
void finish() {
    if (remaining!=0) throw runtime_error("extra branch selectors");
}
}
