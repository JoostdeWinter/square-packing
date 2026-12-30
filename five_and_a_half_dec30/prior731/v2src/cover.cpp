// Complete coverage of one board, using only integer inputs.
// A new in-process tree generator for the #1290 area checker.
// See V2.md for the two support formulas and the deficit schedule.
#ifdef NDEBUG
#error Keep assertions enabled.
#endif
#include <cassert>
#include "geometry.hpp"
#include "spatial.hpp"
#include "translations.hpp"
#include "batch.hpp"

namespace {
constexpr I SCALE = 10000000;
struct Interval { I a, b; int left; };

// Root j covers (2j-1)/400 through (2j+1)/400 in tan(theta/2).
// The effective range is [0,sqrt(2)-1]. Adjacent intervals meet.
void make_tree(int j, int depth, I shift, I top) {
  std::vector<Interval> todo{{j, 200, depth}};
  angles.clear();
  directions.clear();
  for (int i = 0; i < int(todo.size()); ++i) {
    auto [a,b,left] = todo[i];
    int first = int(todo.size());
    if (left > 0) {
      for (I r : {3*a-1, 3*a, 3*a+1}) {
        // Keep all children whose interval meets the effective range.
        I u = 2*r - 1 + 6*b;
        if (r >= 0 && u*u < 2*(6*b)*(6*b))
          todo.push_back({r,3*b,left-1});
      }
      assert(int(todo.size()) > first);
    }
    assert(0 <= a && a*2 <= b && b <= 1312200);
    // h(t)=(1+2t-t^2)/(2+2t^2) is nondecreasing on the range.
    I p = std::max(I(0), 2*a-1), q = 2*b;
    I num = q*q + 2*p*q - p*p, den = 2*(q*q + p*p);
    I lo = I((W(G)*num*SCALE + W(shift)*den) / (W(den)*SCALE));
    assert(0 <= lo && lo < top);
    angles.push_back({b*b-a*a, 2*a*b, b*b+a*a, (AQ+b-1)/b,
                      lo,lo,top,first,int(todo.size())-first,top});
  }
}
}

int main(int argc,char**argv) {
  std::ios::sync_with_stdio(false);
  std::cin.tie(nullptr);
  I shift,top;
  std::string depths;
  if (!(std::cin >> shift >> top >> depths) || depths.size()!=84 ||
      shift<0 || shift>G*SCALE/4 || top<G || top>17*G) return 2;
  for (char d:depths) if (d<'1' || d>'8') return 2;
  if (!grid_input(std::cin)) return 2;
  int count;
  if (!(std::cin>>base_credit>>count) || base_credit<0 || base_credit>=M || count<0 || count>bins*bins) return 2;
  for (int j=0; j<count; ++j) {
    int u,v; I value;
    if (!(std::cin>>u>>v>>value) || u<0 || v<0 || u>=bins || v>=bins ||
        value<=0 || value>=M-base_credit || allowance[u][v])return 2;
    allowance[u][v]=value;
  }
  std::string extra;
  if (std::cin >> extra) return 2;
  static_assert(567*567 >= 2*400*400);
  strip_mode=false;
  cap=30000000;
  if(argc!=3)return 2;
  int offset=std::stoi(argv[1]),stride=std::stoi(argv[2]);
  if(stride<1||stride>84||offset<0||offset>=stride)return 2;
  for (int j=offset; j<84; j+=stride) {
    make_tree(j,depths[j]-'0',shift,top);
    auto h=angles.front();
    nodes=leaves=clips=changes=0;
    maxdepth=0;
    least=std::numeric_limits<I>::max();
    if (!cover_root({h.lo,h.bottom,h.hi,h.top})) {
      std::cerr << "Undecided root " << j << "\n";
      return 1;
    }
    if (nodes<leaves || leaves==0 || least<M) return 2;
    std::cout << j << " " << nodes << " " << leaves << " " << least << " "
              << changes << " " << maxdepth << "\n";
    std::cout.flush();
  }
  std::cout<<"END "<<offset<<" "<<stride<<std::endl;
}
