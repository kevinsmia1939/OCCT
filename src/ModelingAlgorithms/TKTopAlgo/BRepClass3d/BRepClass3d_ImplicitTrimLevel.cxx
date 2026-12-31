// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#include "BRepClass3d_ImplicitTrimInternal.pxx"

#include <Geom_ImplicitGyroid.hxx>
#include <cstdint>
#include <unordered_map>

namespace BRepClass3d_Trim
{
namespace
{
constexpr double Tau = 6.28318530717958647693;
using Grid           = std::array<int, 3>;
using Tet            = std::array<int, 4>;

// A phase-space point, with the original field and the affine interpolant
// on a Freudenthal tetrahedron. Midpoints are for certification only.
struct Sample
{
  gp_XYZ Point, Gradient;
  double Value, Linear;

  Sample(const gp_XYZ& p, double level)
      : Point(p)
  {
    // Near a maximum the strongest curvature is along (1,1,1).
    // Reflect the first axis to keep the longest tetrahedron diagonal
    // away from that direction. Undo the reflection in islands().
    const bool   reflected = level > 1.;
    const double phase     = reflected ? Tau * .25 - p.X() : p.X();
    const double x = std::sin(phase), y = std::sin(p.Y()), z = std::sin(p.Z());
    const double a = std::cos(phase), b = std::cos(p.Y()), c = std::cos(p.Z());
    Value = Linear = x * b + y * c + z * a - level;
    Gradient.SetCoord((reflected ? -1. : 1.) * (a * b - x * z), b * c - x * y, c * a - y * z);
  }
};

gp_XYZ tangent(gp_XYZ v, int walls)
{
  for (int i = 0; i < 3; ++i)
    if (walls & (1 << i))
      v.SetCoord(i + 1, 0.);
  return v;
}

struct Proof
{
  const Trim::Settings& Limits;
  Trim::Result&         Out;
  double                Level, Target;
  double                Distance = 0, Lower = 1.;
  using Simplex = std::array<const Sample*, 4>;

  // At every possible zero of (1-s) Linear + s Value, both endpoints
  // increase along the *same* unit direction: the analytic gradient
  // projected along the active box walls. Check all incident affine
  // pieces, even ones touching a wall only along an edge. Strict local
  // directions can be blended while preserving the walls and the speed
  // bound |Value-Linear| / directional derivative.
  bool local(Simplex simplex, int count, int walls, const gp_XYZ& slope, int depth)
  {
    Work::Checkpoint();
    check(++Out.Cells <= Limits.MaximumCells, "cell_budget", Trim::Status::Budget);
    double minValue = 4, maxValue = -4, minLinear = 4, maxLinear = -4;
    double gap = 0, norm = 0, dot = 16, longest = 0;
    int    a = 0, b = 1;
    gp_XYZ low = simplex[0]->Point, high = low;
    for (int i = 0; i < count; ++i)
    {
      const auto& p = *simplex[i];
      minValue      = std::min(minValue, p.Value);
      maxValue      = std::max(maxValue, p.Value);
      minLinear     = std::min(minLinear, p.Linear);
      maxLinear     = std::max(maxLinear, p.Linear);
      gap           = std::max(gap, std::abs(p.Value - p.Linear));
      const auto g  = tangent(p.Gradient, walls);
      norm          = std::max(norm, g.Modulus());
      dot           = std::min(dot, g.Dot(slope));
      for (int k = 1; k <= 3; ++k)
      {
        low.SetCoord(k, std::min(low.Coord(k), p.Point.Coord(k)));
        high.SetCoord(k, std::max(high.Coord(k), p.Point.Coord(k)));
      }
      for (int j = 0; j < i; ++j)
      {
        const double d = (simplex[j]->Point - p.Point).SquareModulus();
        if (d > longest)
        {
          a       = j;
          b       = i;
          longest = d;
        }
      }
    }
    // The Hessians of F and of each component of its gradient have
    // operator norm <= 2. Bound barycentric variance by the sum of the
    // coordinate variances, or by 3/8 of the squared diameter.
    constexpr double eps = 8192 * Eps;
    const double     e   = std::min(.375 * longest, .25 * (high - low).SquareModulus()) + eps;
    if ((minValue > e && minLinear > eps) || (maxValue < -e && maxLinear < -eps))
      return true;
    const double variation = std::sqrt(3.) * e;
    const double length    = slope.Modulus();
    // Divide the common lower dot product by both upper lengths.
    // This bounds the analytic norm and the directional affine slope.
    const double lower = (dot - variation * length - eps) / std::max(length, norm + variation);
    if (lower > 0. && gap + e + eps < Target * lower)
    {
      Lower    = std::min(Lower, lower);
      Distance = std::max(Distance, (gap + e + eps) / lower);
      return true;
    }
    if (!depth || count < 2)
      return false;
    Sample midpoint((simplex[a]->Point + simplex[b]->Point) * .5, Level);
    midpoint.Linear = (simplex[a]->Linear + simplex[b]->Linear) * .5;
    Simplex other   = simplex;
    simplex[a] = other[b] = &midpoint;
    return local(simplex, count, walls, slope, depth - 1)
           && local(other, count, walls, slope, depth - 1);
  }
};

struct Node
{
  Grid   Base;
  int    Direction;
  double Fraction;
};

// One period plus its six *optional* exterior caps. Interior period
// interfaces contain only shared grid-edge roots and never get caps.
class Tile
{
public:
  Tile(const Input& input, int n, Proof& proof, int sign)
      : In(input),
        N(n),
        H(Tau / (sign ? 4 * n : n)),
        Check(proof),
        Stride{1, n + 1, (n + 1) * (n + 1)},
        Isolated(sign != 0),
        Negative(In.Negative != (sign < 0))
  {
  }

  bool      build();
  Reference expand(double pitch) const;
  Reference islands(double pitch, int sign) const;

private:
  const Input&                           In;
  const int                              N;
  const double                           H;
  Proof&                                 Check;
  const Grid                             Stride;
  const bool                             Isolated, Negative;
  std::vector<Sample>                    Points;
  std::unordered_map<std::uint64_t, int> Index;
  std::vector<Node>                      Nodes;
  std::array<std::vector<Triangle>, 7>   Sections;
  int                                    node(int i, int j);
  void                                   clip(const Tet& t, const gp_XYZ& normal);
  void                                   cap(int axis, int side);
  bool                                   cube(const Grid& cell);

  bool inside(int i) const { return (Points[i].Linear < 0.) == Negative; }

  Grid coords(int i) const { return {i % (N + 1), (i / Stride[1]) % (N + 1), i / Stride[2]}; }

  int id(const Grid& p) const { return p[0] + p[1] * Stride[1] + p[2] * Stride[2]; }
};

int Tile::node(int i, int j)
{
  if (i > j)
    std::swap(i, j);
  auto entry = Index.emplace((std::uint64_t(i) << 32) | std::uint64_t(j), int(Nodes.size()));
  if (entry.second)
  {
    const auto a = coords(i), b = coords(j);
    int        direction = 0;
    for (int k = 0; k < 3; ++k)
      if (a[k] != b[k])
        direction |= 1 << k;
    const double x = Points[i].Linear, y = Points[j].Linear;
    Nodes.push_back({a, direction, i == j ? 0. : x / (x - y)});
  }
  return entry.first->second;
}

void Tile::clip(const Tet& t, const gp_XYZ& normal)
{
  Tet in{}, out{};
  int n = 0, m = 0;
  for (int i : t)
  {
    if (inside(i))
      in[n++] = i;
    else
      out[m++] = i;
  }
  if (!n || !m)
    return;
  auto point = [&](int i) {
    const auto& p = Nodes[i];
    gp_XYZ      v;
    for (int k = 0; k < 3; ++k)
      v.SetCoord(k + 1, p.Base[k] + (p.Direction & (1 << k) ? p.Fraction : 0.));
    return v;
  };
  auto add = [&](int a, int b, int c) {
    const auto p   = point(a);
    const auto dot = (point(b) - p).Crossed(point(c) - p).Dot(normal);
    if ((dot < 0.) == Negative)
      std::swap(b, c);
    Sections[0].push_back({a, b, c});
  };
  if (n == 3)
    std::swap(in, out);
  const int a = node(in[0], out[0]), b = node(in[0], out[1]);
  if (n == 2)
  {
    const int c = node(in[1], out[1]), d = node(in[1], out[0]);
    add(a, b, c);
    add(a, c, d);
  }
  else
    add(a, b, node(in[0], out[2]));
}

void Tile::cap(int axis, int side)
{
  const int y = (axis + 1) % 3, z = (axis + 2) % 3;
  auto&     triangles = Sections[1 + 2 * axis + side];
  for (int i = 0; i < N; ++i)
    for (int j = 0; j < N; ++j)
    {
      const int a = side * N * Stride[axis] + i * Stride[y] + j * Stride[z];
      const int b = a + Stride[y], d = a + Stride[z], c = b + Stride[z];
      for (const Triangle& t : {Triangle{a, b, c}, Triangle{a, c, d}})
      {
        Tet polygon;
        int n = 0;
        for (int k = 0; k < 3; ++k)
        {
          const int u = t[k], v = t[(k + 1) % 3];
          if (inside(u))
            polygon[n++] = node(u, u);
          if (inside(u) != inside(v))
            polygon[n++] = node(u, v);
        }
        for (int k = 2; k < n; ++k)
          triangles.push_back({polygon[0], polygon[k - side], polygon[k - 1 + side]});
      }
    }
}

bool Tile::cube(const Grid& cell)
{
  const int base  = id(cell);
  int       walls = 0;
  for (int i = 0; i < 3; ++i)
    if (cell[i] == 0 || cell[i] == N - 1)
      walls |= 1 << i;
  Grid order{0, 1, 2};
  do
  {
    Tet    t{base};
    gp_XYZ slope;
    for (int i = 0; i < 3; ++i)
    {
      const int a = order[i];
      t[i + 1]    = t[i] + Stride[a];
      slope.SetCoord(a + 1, (Points[t[i + 1]].Linear - Points[t[i]].Linear) / H);
    }
    for (int subset = walls;; subset = (subset - 1) & walls)
    {
      Proof::Simplex simplex{};
      int            size = 0;
      for (int p : t)
      {
        const auto v  = coords(p);
        bool       on = true;
        for (int j = 0; j < 3; ++j)
          if ((subset & (1 << j)) && v[j] != 0 && v[j] != N)
            on = false;
        if (on)
          simplex[size++] = &Points[p];
      }
      if (size > 0 && !Check.local(simplex, size, subset, tangent(slope, subset), 10))
        return false;
      if (!subset)
        break;
    }
    clip(t, slope);
  } while (std::next_permutation(order.begin(), order.end()));
  return true;
}

bool Tile::build()
{
  // Endpoints use the very same nodal values on both sides. A root
  // near a grid vertex is a reason to try another spacing, never to
  // move the zero or weld nearly coincident topology.
  Points.reserve((N + 1) * Stride[2]);
  for (int k = 0; k <= N; ++k)
    for (int j = 0; j <= N; ++j)
    {
      Work::Checkpoint();
      // Charge sampled rows even when a grid has to be abandoned
      // before its first tetrahedron can be certified.
      Check.Out.Cells += N + 1;
      check(Check.Out.Cells <= Check.Limits.MaximumCells, "cell_budget", Trim::Status::Budget);
      for (int i = 0; i <= N; ++i)
      {
        Points.emplace_back(gp_XYZ(i * H, j * H, k * H), Check.Level);
        auto& p = Points.back();
        if (!Isolated && (i == N || j == N || k == N))
          p.Linear = Points[id({i % N, j % N, k % N})].Linear;
        if (std::abs(p.Linear) < 1.e-5)
          return false;
      }
    }
  for (int k = 0; k < N; ++k)
    for (int j = 0; j < N; ++j)
      for (int i = 0; i < N; ++i)
        if (!cube({i, j, k}))
          return false;
  if (!Isolated)
    for (int i = 0; i < 6; ++i)
      cap(i / 2, i % 2);
  return true;
}

// For |level|>sqrt(2) all three products must have the desired sign
// (any two sum to at most sqrt(2)). The eight eligible quarter cubes
// are reflections of a single positive one. No zero can meet their
// walls, so every component is closed and no new seams are needed.
Reference Tile::islands(double pitch, int sign) const
{
  const auto& count  = In.Periods;
  const auto& limits = Check.Limits;
  auto&       report = Check.Out;
  size_t      total  = Negative ? 12 : 0;
  check(!Sections[0].empty(), "missing_periodic_island");
  size_t copies = 8;
  for (int n : count)
  {
    check(size_t(n) <= limits.MaximumTriangles / copies, "triangle_budget", Trim::Status::Budget);
    copies *= n;
  }
  check(total <= limits.MaximumTriangles
          && Sections[0].size() <= (limits.MaximumTriangles - total) / copies,
        "triangle_budget",
        Trim::Status::Budget);
  total += copies * Sections[0].size();
  check(total <= limits.MaximumCells - report.Cells, "cell_budget", Trim::Status::Budget);
  report.Cells += total;
  report.Leaves = total;
  while ((1 << report.FinestLevel) < 4 * N * *std::max_element(count.begin(), count.end()))
    ++report.FinestLevel;

  Reference ref;
  ref.Nodes.reserve(Nodes.size() * copies + 8);
  ref.Triangles.reserve(total);
  ref.Patches.reserve(total);
  for (int i = 0; i < 4 * count[0]; ++i)
    for (int j = 0; j < 4 * count[1]; ++j)
      for (int k = 0; k < 4 * count[2]; ++k)
      {
        const Grid offset{i, j, k};
        bool       eligible = true;
        for (int a = 0; a < 3; ++a)
          if (quarterSine(offset[a]) * quarterCosine(offset[(a + 1) % 3]) != sign)
            eligible = false;
        if (!eligible)
          continue;
        const int base = int(ref.Nodes.size());
        for (const auto& node : Nodes)
        {
          Work::Checkpoint();
          gp_Pnt p;
          for (int a = 0; a < 3; ++a)
          {
            const double t = (node.Base[a] + (node.Direction & (1 << a) ? node.Fraction : 0.)) / N;
            const double phase = offset[a] + (bool(offset[a] % 2) != (a == 0) ? 1. - t : t);
            p.SetCoord(a + 1, std::fma(pitch * .25, phase, In.Low.Coord(a + 1)));
          }
          ref.Nodes.push_back(p);
        }
        const int odd = (i + j + k + 1) % 2;
        for (const auto& t : Sections[0])
        {
          ref.Triangles.push_back({base + t[0], base + t[1 + odd], base + t[2 - odd]});
          ref.Patches.push_back(0);
        }
      }
  if (Negative)
  {
    const int base = int(ref.Nodes.size());
    for (int mask = 0; mask < 8; ++mask)
    {
      gp_Pnt corner;
      for (int a = 0; a < 3; ++a)
        corner.SetCoord(a + 1, (mask & (1 << a) ? In.High : In.Low).Coord(a + 1));
      ref.Nodes.push_back(corner);
    }
    for (int f = 0; f < 6; ++f)
      for (int a = 0; a < 3; ++a)
      {
        const double v = In.Supports[f].Frame.Direction().Coord(a + 1);
        if (v == 0.)
          continue;
        const int b = base + (v > 0. ? 1 << a : 0);
        const int x = 1 << ((a + (v > 0. ? 1 : 2)) % 3), y = 1 << ((a + (v > 0. ? 2 : 1)) % 3);
        ref.Triangles.push_back({b, b + x, b + x + y});
        ref.Triangles.push_back({b, b + x + y, b + y});
        ref.Patches.insert(ref.Patches.end(), 2, 4 * (f + 1));
      }
  }
  check(ref.Triangles.size() == total, "periodic_island_count");
  ref.Motion.push_back({In.Low.XYZ(), In.High.XYZ(), report.TransportBound});
  return ref;
}

Reference Tile::expand(double pitch) const
{
  const auto& count  = In.Periods;
  const auto& limits = Check.Limits;
  auto&       report = Check.Out;
  size_t      copies = 1;
  for (int n : count)
  {
    check(size_t(n) <= limits.MaximumCells / copies, "cell_budget", Trim::Status::Budget);
    copies *= n;
  }
  size_t total = 0;
  for (int i = 0; i < 7; ++i)
  {
    const size_t times = i == 0 ? copies : copies / count[(i - 1) / 2];
    check(Sections[i].size() <= (limits.MaximumTriangles - total) / times,
          "triangle_budget",
          Trim::Status::Budget);
    total += times * Sections[i].size();
  }
  check(total <= limits.MaximumCells - report.Cells, "cell_budget", Trim::Status::Budget);
  report.Cells += total;
  report.Leaves = total;
  while ((1 << report.FinestLevel) < N * *std::max_element(count.begin(), count.end()))
    ++report.FinestLevel;
  int patches[7] = {};
  for (int f = 0; f < 6; ++f)
    for (int j = 0; j < 3; ++j)
    {
      const double v = In.Supports[f].Frame.Direction().Coord(j + 1);
      if (v != 0.)
        patches[1 + 2 * j + int(v > 0.)] = 4 * (f + 1);
    }
  Reference ref;
  ref.Nodes.reserve(total / 2);
  ref.Triangles.reserve(total);
  ref.Patches.reserve(total);
  std::unordered_map<std::uint64_t, int> shared;
  shared.reserve(total / 2);
  std::vector<int> mapped(Nodes.size());
  for (int i = 0; i < count[0]; ++i)
    for (int j = 0; j < count[1]; ++j)
      for (int k = 0; k < count[2]; ++k)
      {
        Grid offset{i, j, k};
        std::fill(mapped.begin(), mapped.end(), -1);
        auto emit = [&](int index) {
          auto& result = mapped[index];
          if (result >= 0)
            return result;
          const auto& node = Nodes[index];
          // A grid edge is identified by its lower endpoint and a
          // three-bit direction. N*count <= 2^18 on each axis.
          std::uint64_t key = node.Direction;
          Grid          base;
          for (int d = 0; d < 3; ++d)
          {
            base[d] = node.Base[d] + N * offset[d];
            key     = (key << 19) | std::uint64_t(base[d]);
          }
          auto entry = shared.emplace(key, int(ref.Nodes.size()));
          if (entry.second)
          {
            gp_Pnt p;
            for (int d = 0; d < 3; ++d)
            {
              const auto u = base[d] + (node.Direction & (1 << d) ? node.Fraction : 0.);
              p.SetCoord(d + 1,
                         base[d] == N * count[d] ? In.High.Coord(d + 1)
                                                 : std::fma(pitch / N, u, In.Low.Coord(d + 1)));
            }
            ref.Nodes.push_back(p);
          }
          result = entry.first->second;
          return result;
        };
        for (int s = 0; s < 7; ++s)
        {
          if (s)
          {
            const int axis = (s - 1) / 2, side = (s - 1) % 2;
            if (offset[axis] != side * (count[axis] - 1))
              continue;
          }
          for (const auto& t : Sections[s])
          {
            Work::Checkpoint();
            ref.Triangles.push_back({emit(t[0]), emit(t[1]), emit(t[2])});
            ref.Patches.push_back(patches[s]);
          }
        }
      }
  check(ref.Triangles.size() == total, "periodic_triangle_count");
  // Global speed is valid everywhere, including between disjoint
  // component covers. Never infer a smaller local displacement.
  ref.Motion.push_back({In.Low.XYZ(), In.High.XYZ(), report.TransportBound});
  return ref;
}
} // namespace

Reference periodicLevel(const Input& input, const Trim::Settings& limits, Trim::Result& out)
{
  const auto&  g      = static_cast<const Geom_ImplicitGyroid&>(*input.Functions[0].Field);
  const double pitch  = g.Period();
  const double scale  = pitch / Tau;
  const double margin = 64 * input.Reserve + 8192 * Eps * pitch;
  const double level  = std::abs(g.IsoValue());
  const int    sign   = level > 1. ? (g.IsoValue() > 0. ? 1 : -1) : 0;
  const double target = std::min(.89 * limits.Tolerance, (sign ? .02 : .04) * pitch) - margin;
  check(target > 0., "periodic_precision", Trim::Status::Precision);
  // Start close to the usual curvature-limited spacing. The proof, not
  // the estimate, determines whether any particular grid is accepted.
  const double first = std::ceil(sign ? 1.05 / std::sqrt(target / scale * std::sqrt(1.5 - level))
                                      : std::sqrt(2.4 * pitch / target));
  check(first <= 256., "cell_budget", Trim::Status::Budget);
  for (int n = std::max(7, int(first));; n += std::max(1, n / 8))
  {
    check((sign ? 4 * n : n) <= (1 << limits.MaximumDepth)
                                  / *std::max_element(input.Periods.begin(), input.Periods.end()),
          "depth_limit_or_nontransverse_contact",
          Trim::Status::Unresolved);
    check(size_t(n) * n * n * 6 <= limits.MaximumCells - out.Cells,
          "cell_budget",
          Trim::Status::Budget);
    Proof proof{limits, out, sign ? level : g.IsoValue(), target / scale};
    Tile  tile(input, n, proof, sign);
    if (tile.build())
    {
      out.TransportBound        = proof.Distance * scale + margin;
      out.MinimumTransversality = proof.Lower / (8 * std::sqrt(3.));
      return sign ? tile.islands(pitch, sign) : tile.expand(pitch);
    }
  }
}
} // namespace BRepClass3d_Trim
