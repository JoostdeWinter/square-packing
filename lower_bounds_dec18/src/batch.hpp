// Derived from de Winter's 16 December 2026 verification package (#1290),
// after Hakan Karakuş and Hiroaki Hosono. Licences are under ../credits/.
// Changes for this release by OpenAI ChatGPT and Codex are listed in SOURCES.md.
// The old stream parser has been replaced by cover.cpp.
// Each call starts at the top of a complete tree. On failure, restore
// the incoming radii and retry that entire root with the archived path.
static bool cover_root(Box root) {
  const auto original = angles;
  if (!strip_mode) {
    for (auto &row : angles) {
      // t = H/(C+E), u >= max(0,t-num/(2AQ)). See NOTES.md.
      I t = I(W(AQ)*row.H/(row.C+row.E));
      W den = W(2)*AQ*AQ + W(t)*std::max(I(0),2*t-row.num);
      row.num = I((W(2)*AQ*AQ*row.num+den-1)/den);
    }
    directions.resize(angles.size());
    select_direction(0);
    if (periodic_cover::cover(root)) return true;
    std::cerr << "Retrying a full root with the original traversal.\n";
    angles = original;
    directions.clear();
    nodes = leaves = clips = changes = 0;
    maxdepth = 0;
    least = std::numeric_limits<I>::max();
  }
  directions.resize(angles.size());
  select_direction(0);
  return decide(root, all_rectangles, 0, 0);
}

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
  all_rectangles.reserve(k);
  for (int i = 0; i < k; i++)
    all_rectangles.emplace_back(i);
  return true;
}

