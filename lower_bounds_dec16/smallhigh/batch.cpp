// Batch reader by OpenAI ChatGPT and Codex. Uses the unchanged integer checker.
// See BATCH.md and ../smallgrid/speed/SPEED.md for cache and arithmetic details.
#define main one_tree
#include "../smallgrid/speed/integer.cpp"
#undef main

// Keep the integer checker's original grid checks.
static bool grid_input(std::istream &in) {
  int k;
  in >> k;
  if (!in || k <= 0 || k > 400000)
    return false;
  rs.resize(k);
  W total = 0;
  for (auto &r : rs) {
    in >> r.x0 >> r.y0 >> r.x1 >> r.y1 >> r.X0 >> r.Y0 >> r.X1 >> r.Y1 >> r.den >> r.m;
    if (!in || r.X0 < 0 || r.Y0 < 0 || r.X1 > 12 * G || r.Y1 > 12 * G ||
        !(r.X0 <= r.x0 && r.x0 < r.x1 && r.x1 <= r.X1) ||
        !(r.Y0 <= r.y0 && r.y0 < r.y1 && r.y1 <= r.Y1) || r.den <= 0 || r.m < 0 || r.m > 4 * M)
      return false;
    // Bound all products, including the area * density conversion and the sum of affine supports.
    W rect2 = W(2) * (r.X1 - r.X0) * (r.Y1 - r.Y0);
    if (rect2 <= 0 || rect2 >= ((W(1) << 126) + r.den - 1) / r.den ||
        ((rect2 * r.den) / (W(2) * G * G / (M / DS))) > W(5) * M)
      return false;
    r.inner = area_mass(W(2) * (r.x1-r.x0) * (r.y1-r.y0), r);
    total += r.m;
  }
  if (total > 400 * M)
    return false;
  all_rectangles.resize(k);
  std::iota(all_rectangles.begin(), all_rectangles.end(), 0);
  return true;
}

// Read one complete angle tree. No direction-dependent result is reused
// across roots, even if the same grid and root index occur twice.
static bool run_tree(std::istream &dir, int index) {
  angles.clear();
  directions.clear();
  cache.fill(Vertex{});
  nodes = leaves = clips = changes = 0;
  maxdepth = 0;
  least = std::numeric_limits<I>::max();
  int N;
  dir >> N;
  if (!dir || N < 1 || N > 200000)
    return false;
  Box root;
  for (int a = 0; a < N; ++a) {
    I Twhole, Trem;
    Box b;
    dir >> C >> H >> E >> Twhole >> Trem >> b.x0 >> b.y0 >> b.x1 >> b.y1;
    if (!dir || C <= 0 || H < 0 || E <= 0 || C > E || H > E || E > 10000000000000LL || Twhole < 0 ||
        Twhole > G || Trem < 0 || Trem >= E)
      return false;

    I num;
    dir >> num;
    if (!dir || num <= 0 || num > AQ / 20 || Twhole != G / 2 || Trem != 0 ||
        ab(W(C) * C + W(H) * H - W(E) * E) != 0)
      return false;

    int start, count;
    dir >> start >> count;
    if (!dir || start <= a || count < 0 || count > 3 || start > N - count || b.x0 < 0 ||
        b.x0 > b.x1 || b.x1 > 12 * G || b.y0 < 0 || b.y0 > b.y1 || b.y1 > 12 * G)
      return false;
    angles.push_back({C, H, E, num, b.x0, b.y0, b.x1, start, count, b.y1});
    if (a == 0)
      root = b;
  }
  directions.resize(angles.size());
  select_direction(0);
  if (!decide(root, all_rectangles, 0, 0))
    return false;
  std::cout << "PASS " << index << " " << nodes << " " << leaves << " " << clips << " "
            << maxdepth << " " << least << " " << changes << "\n";
  return true;
}

int main(int argc, char **argv) {
  if (argc != 5 || std::string(argv[1]) != "--batch")
    return one_tree(argc, argv);
  strip_mode = std::string(argv[4]) == "strip";
  if (!strip_mode && std::string(argv[4]) != "full")
    return 2;
  cap = 30000000;
  std::ifstream grid(argv[2]), stream(argv[3]);
  if (!grid_input(grid))
    return 2;
  int count;
  if (!(stream >> count) || count < 1 || count > 168)
    return 2;
  for (int i = 0; i < count; i++)
    if (!run_tree(stream, i))
      return 1;
  std::string extra;
  if (stream >> extra)
    return 2;
  return 0;
}
