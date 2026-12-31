// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#include "BRepClass3d_ImplicitTrimInternal.pxx"

#include <Geom_ImplicitGyroid.hxx>
#include <cstdint>
#include <unordered_map>

namespace BRepClass3d_Trim
{
namespace
{
constexpr double Quarter = 1.57079632679489661923;
using Grid               = std::array<int, 3>;

// Reduce every quarter-period cube to positive sine and cosine factors
// by reflecting its axes. If the three product signs agree there is no
// interior sheet. Otherwise a cyclic permutation and an overall sign give
// exactly the same equation in all 48 mixed cubes of every period.
double value(double x, double y, double z)
{
  return std::sin(x) * std::cos(y) + std::sin(y) * std::cos(z) - std::sin(z) * std::cos(x);
}

double arc(double t)
{
  return std::atan(std::sin(t));
}

// On the sheet 0 <= x <= z <= pi/2. For fixed y and u=x+z the derivative
// with respect to x is cos x cos y + sin y sin z + cos(z-x) >= 1. The
// limits in u are B(y) and pi-B(pi/2-y), where B(t)=atan(sin(t)).
// Interpolate those limits and correct the two other edges so that the
// independent coordinate on every shared arc has exactly the same knots.
gp_Pnt sample(double t, double y)
{
  const double s = t / Quarter, v = y / Quarter;
  if (t == 0.)
    return {0., y, arc(y)};
  if (t == Quarter)
    return {Quarter - arc(Quarter - y), y, Quarter};
  if (y == 0.)
    return {arc(t), 0., t};
  if (y == Quarter)
    return {t, Quarter, Quarter - arc(Quarter - t)};

  const double u   = (1 - s) * arc(y) + s * (2 * Quarter - arc(Quarter - y))
                     + (1 - v) * (arc(t) - t * .5) + v * ((Quarter - t) * .5 - arc(Quarter - t));
  double       low = std::max(0., u - Quarter), high = u * .5;
  double       x = (low + high) * .5;
  for (int step = 0; step < 56; ++step)
  {
    const double z = u - x;
    const double f = value(x, y, z);
    if (std::abs(f) <= 64 * Eps)
      return {x, y, z};
    if (f < 0.)
      low = x;
    else
      high = x;
    const double slope = std::cos(x) * std::cos(y) + std::sin(y) * std::sin(z) + std::cos(z - x);
    const double next  = x - f / slope;
    x                  = low < next && next < high ? next : (low + high) * .5;
  }
  throw Failure{Trim::Status::Precision, "periodic_root_precision"};
}

// Compare the PL map to the exact chart at the *same* (t,y), including
// the four boundary arcs. Subdivision only tightens this proof. It never
// inserts certification samples into the final topology or display.
struct Sample
{
  gp_XY  Param;
  gp_Pnt Surface;
  gp_Pnt Linear;

  Sample(double t, double y)
      : Param(t, y),
        Surface(sample(t, y)),
        Linear(Surface)
  {
  }

  Sample(const Sample& a, const Sample& b)
      : Param((a.Param + b.Param) * .5),
        Surface(sample(Param.X(), Param.Y())),
        Linear((a.Linear.XYZ() + b.Linear.XYZ()) * .5)
  {
  }
};

struct Patch
{
  std::vector<Sample>   Samples;
  std::vector<Triangle> Triangles;
  size_t                Tests = 0;
  size_t                Limit;
  double                Target;
  double                Error = 0;
  gp_XYZ                Offset;
  double                MaxShift = 0;

  Patch(size_t limit, double target)
      : Limit(limit),
        Target(target)
  {
  }

  double bound(const Sample& a, const Sample& b, const Sample& c, int depth)
  {
    Work::Checkpoint();
    check(++Tests <= Limit, "cell_budget", Trim::Status::Budget);
    const double gap = std::max(
      {a.Surface.Distance(a.Linear), b.Surface.Distance(b.Linear), c.Surface.Distance(c.Linear)});
    if (gap > Target)
      return gap;
    // Interpolate the three exact subtriangle samples. Its residual R
    // follows from ||H(F)|| <= 2 and barycentric variance <= diameter^2/3.
    // For u=x+z the pure second derivatives have magnitude <= 1 (|B''|<=1),
    // the mixed derivative <= 2/Quarter. This gives a chord error U in u.
    // If x and z move oppositely, Fx >= 0, Fz <= 0, Fx-Fz >= 1 bound the
    // smaller change by R and the larger by R+U. Otherwise their absolute
    // changes sum to at most U. Add the vertex gap by convexity.
    const auto diameter2 = [](const auto& p, const auto& q, const auto& r) {
      return std::max({(p - q).SquareModulus(), (q - r).SquareModulus(), (r - p).SquareModulus()});
    };
    const double r = diameter2(a.Surface.XYZ(), b.Surface.XYZ(), c.Surface.XYZ()) / 3 + 4096 * Eps;
    const double u = (1 + 2 / Quarter) * diameter2(a.Param, b.Param, c.Param) / 6 + 4096 * Eps;
    const double error = gap + std::hypot(r, r + u) + 4096 * Eps;
    if (error <= Target || depth == 0)
      return error;
    const Sample ab(a, b), bc(b, c), ca(c, a);
    double       maximum = bound(a, ab, ca, depth - 1);
    if (maximum <= Target)
      maximum = std::max(maximum, bound(ab, b, bc, depth - 1));
    if (maximum <= Target)
      maximum = std::max(maximum, bound(ca, bc, c, depth - 1));
    if (maximum <= Target)
      maximum = std::max(maximum, bound(ab, bc, ca, depth - 1));
    return maximum;
  }

  double certify(const Sample& a, const Sample& b, const Sample& c)
  {
    // Strict winding of the projection to (x+z,y), together with the
    // monotone perimeter, rules out overlaps even after splitting a cell.
    const auto project = [](const gp_Pnt& p) { return gp_XY(p.X() + p.Z(), p.Y()); };
    const auto origin  = project(a.Linear);
    check((project(b.Linear) - origin).Crossed(project(c.Linear) - origin) < -4096 * Eps,
          "periodic_chart_fold",
          Trim::Status::Precision);
    return bound(a, b, c, 8);
  }

  double certify(Triangle t) { return certify(Samples[t[0]], Samples[t[1]], Samples[t[2]]); }

  enum class Diagonal
  {
    Keep,
    AcrossS,
    AcrossC
  };

  static Diagonal diagonal(int p, int gq)
  {
    if ((p == 0 && gq > 0) || (p == 2 && gq < 0))
      return Diagonal::AcrossC;
    if ((p == 1 && gq < 0) || (p == 2 && gq > 0))
      return Diagonal::AcrossS;
    return Diagonal::Keep;
  }

  // Multiply each component by the sign of the corresponding gradient
  // component at the corner. Use exactly the same shifts in construction
  // and in the displacement proof below.
  gp_XYZ shift(bool odd) const
  {
    return odd ? gp_XYZ(-Offset.Y(), -Offset.X(), Offset.Z())
               : gp_XYZ(Offset.Z(), -Offset.X(), -Offset.Y());
  }

  // The other diagonal of a one-cell chart runs from S=(0,0,0) to
  // C=(Q,Q,Q). Its two triangles belong to different fans around an
  // arc vertex V. Certify the map to the final triangle directly, even
  // when V maps to the midpoint of a replacement diagonal.
  bool compact()
  {
    Offset = sample(Quarter / 8, Quarter / 8).XYZ();
    MaxShift =
      std::max({Offset.Modulus(), Quarter / 2 - Offset.X(), Quarter / 2 - Offset.Z()}) + 4096 * Eps;
    if (MaxShift >= Target)
      return false;
    // Also keep displacement below 9.8% of a small pitch.
    Target       = std::min(Target, .392 * Quarter);
    const auto s = shift(false), c = shift(true);
    // In the canonical chart the gradients at S and C have signs
    // (++-) and (+--). Account for all cyclic orders and both overall
    // signs. Reflections cancel between the gradients and displacements.
    for (int x = 0; x < 3; ++x)
      for (int sign : {-1, 1})
      {
        const int  y = (x + 1) % 3, z = (x + 2) % 3;
        const auto ds = gp_XYZ(s.Coord(x + 1), s.Coord(y + 1), -s.Coord(z + 1)) * sign;
        const auto dc = gp_XYZ(c.Coord(x + 1), -c.Coord(y + 1), -c.Coord(z + 1)) * sign;
        for (bool left : {true, false})
        {
          Sample     a(0., 0.), b(Quarter, Quarter), v(left ? 0. : Quarter, left ? Quarter : 0.);
          const auto test = [&]() {
            Error = std::max(Error, left ? certify(a, v, b) : certify(a, b, v));
          };
          b.Linear.SetXYZ(b.Surface.XYZ() + dc);
          // A fan retained next to a wall can have a fixed or a moved S.
          test();
          a.Linear.SetXYZ(a.Surface.XYZ() + ds);
          test();
          // In fan coordinates (p,q,r), V=(0,Q,Q/2) relative to S.
          // p is canonical x or y. gq is the sign of the corresponding
          // q derivative at S directed toward C. Opposite endpoints
          // cancel their shifts along p and q and agree along r.
          const auto mode = diagonal(left ? x : y, left ? sign : -sign);
          if (mode != Diagonal::Keep)
          {
            const int    r   = left ? 3 : 1;
            const double mid = mode == Diagonal::AcrossS ? ds.Coord(r) : Quarter + dc.Coord(r);
            v.Linear.SetCoord(r, mid);
            test();
          }
          if (Error > Target)
            return false;
        }
      }
    return true;
  }

  bool build(int n, size_t maxTriangles)
  {
    for (int j = 0; j <= n; ++j)
      for (int i = 0; i <= n; ++i)
        Samples.emplace_back(Quarter * (double(i) / n), Quarter * (double(j) / n));

    size_t count = 2 * n * n;
    for (int j = 1; j <= n; ++j)
      for (int i = 1; i <= n; ++i)
      {
        const int      c = j * (n + 1) + i, d = c - 1, b = c - n - 1, a = b - 1;
        const Triangle first{b, a, d}, second{b, d, c};
        const double   error = std::max(certify(first), certify(second));
        if (error <= Target)
        {
          Triangles.push_back(first);
          Triangles.push_back(second);
          Error = std::max(Error, error);
          continue;
        }
        // A saddle can miss the target along a diagonal while all four
        // sides fit. Split just that diagonal, leaving adjacent cells intact.
        count += 2;
        if (count > maxTriangles)
          return false;
        const int  e      = int(Samples.size());
        const auto middle = (Samples[b].Param + Samples[d].Param) * .5;
        Samples.emplace_back(middle.X(), middle.Y());
        for (const Triangle t :
             {Triangle{b, a, e}, Triangle{a, d, e}, Triangle{d, c, e}, Triangle{c, b, e}})
        {
          Error = std::max(Error, certify(t));
          if (Error > Target)
            return false;
          Triangles.push_back(t);
        }
      }
    return true;
  }
};

// Exact combinatorial keys on quarter-cube sides. Every independent arc
// parameter uses a multiple of four. Odd codes name B(t) and its reflection.
// The shared midpoint B(pi/2) is always the unique half-grid code.
class Pattern
{
public:
  Pattern(const Input& input, const Patch& patch, int n, double period)
      : In(input),
        Template(patch),
        N(n),
        Stride(4 * n),
        Pitch(period * .25)
  {
  }

  Reference run(size_t triangleCount);

private:
  const Input&                           In;
  const Patch&                           Template;
  int                                    N, Stride;
  double                                 Pitch;
  Reference                              Ref;
  std::unordered_map<std::uint64_t, int> Shared;
  std::vector<int>                       Indices;

  int bend(int i) const { return i == 0 ? 0 : i == N ? 2 * N : 2 * i - 1; }

  double fraction(int code) const
  {
    if (!(code & 1))
      return double(code) / Stride;
    if (code > 2 * N)
      return 1. - fraction(Stride - code);
    return arc(Quarter * ((code + 1) / 2) / N) / Quarter;
  }

  int  shared(Grid, const gp_XYZ& offset = {});
  void sheet(const Grid&);
  void compactSheet();
  void cap(int, int, int);

  void triangle(int a, int b, int c, int support, bool reverse)
  {
    if (reverse)
      std::swap(b, c);
    Ref.Triangles.push_back({a, b, c});
    Ref.Patches.push_back(4 * support);
  }
};

int Pattern::shared(Grid index, const gp_XYZ& offset)
{
  // Depth <= 18 leaves two bits for the arc tags, plus the end point.
  const auto key =
    (std::uint64_t(index[0]) << 42) | (std::uint64_t(index[1]) << 21) | std::uint64_t(index[2]);
  const auto entry = Shared.emplace(key, int(Ref.Nodes.size()));
  if (entry.second)
  {
    gp_Pnt p;
    for (int a = 0; a < 3; ++a)
    {
      const int    q = index[a] / Stride;
      const double u = q + fraction(index[a] % Stride) + offset.Coord(a + 1) / Quarter;
      p.SetCoord(a + 1,
                 q == 4 * In.Periods[a] ? In.High.Coord(a + 1)
                                        : std::fma(Pitch, u, In.Low.Coord(a + 1)));
    }
    Ref.Nodes.push_back(p);
  }
  return entry.first->second;
}

void Pattern::sheet(const Grid& cell)
{
  int signs[3];
  for (int a = 0; a < 3; ++a)
    signs[a] = quarterSine(cell[a]) * quarterCosine(cell[(a + 1) % 3]);
  if (signs[0] == signs[1] && signs[1] == signs[2])
    return;
  const int  x = signs[0] == signs[1] ? 0 : signs[1] == signs[2] ? 1 : 2;
  const int  y = (x + 1) % 3, z = (x + 2) % 3;
  const bool reverse = ((cell[0] + cell[1] + cell[2]) % 2 != 0) != ((signs[x] < 0) == In.Negative);
  const auto coord   = [&](int axis, int code) {
    return Stride * cell[axis] + (cell[axis] % 2 ? Stride - code : code);
  };

  for (int id = 0; id < int(Indices.size()); ++id)
  {
    const int j = id / (N + 1), i = id % (N + 1);
    if (j <= N && (i == 0 || i == N || j == 0 || j == N))
    {
      Grid key;
      key[x] = coord(x, i == 0 ? 0 : i == N ? Stride - bend(N - j) : j == 0 ? bend(i) : 4 * i);
      key[y] = coord(y, 4 * j);
      key[z] = coord(z, i == 0 ? bend(j) : i == N ? Stride : j == 0 ? 4 * i : Stride - bend(N - i));
      Indices[id] = shared(key);
    }
    else
    {
      const auto& local = Template.Samples[id].Surface;
      gp_Pnt      p;
      for (int k = 0; k < 3; ++k)
      {
        const int    a = (x + k) % 3;
        const double t = local.Coord(k + 1) / Quarter;
        const double u = cell[a] + (cell[a] % 2 ? 1. - t : t);
        p.SetCoord(a + 1, std::fma(Pitch, u, In.Low.Coord(a + 1)));
      }
      Indices[id] = int(Ref.Nodes.size());
      Ref.Nodes.push_back(p);
    }
  }
  for (const auto& t : Template.Triangles)
    triangle(Indices[t[0]], Indices[t[1]], Indices[t[2]], 0, reverse);
}

// In quarter-period coordinates the sheet visits all-even S and
// all-odd C corners. Between consecutive S along q is an arc vertex V
// with p even, q odd and r half-integral (p,q,r in cyclic order).
// Its neighbors, in order, are S, C+, S', C-. Each fan is independent
// and keeps its complete perimeter when replaced with two triangles.
void Pattern::compactSheet()
{
  const Grid end{4 * In.Periods[0], 4 * In.Periods[1], 4 * In.Periods[2]};
  auto       corner = [&](Grid pos, bool wall) {
    gp_XYZ shift;
    if (!wall)
    {
      // Product signs at S use two adjacent cosines. At C the sines
      // instead reverse the cycle. Both shifts give the chart equation
      // up to an overall sign, so these points stay on the field.
      const bool odd = pos[0] % 2;
      shift          = Template.shift(odd);
      for (int a = 0; a < 3; ++a)
      {
        const int sign = odd ? -quarterSine(pos[a]) * quarterSine(pos[(a + 2) % 3])
                             : quarterCosine(pos[a]) * quarterCosine(pos[(a + 1) % 3]);
        shift.SetCoord(a + 1, sign * shift.Coord(a + 1));
      }
    }
    for (int& v : pos)
      v *= Stride;
    return shared(pos, shift);
  };

  for (int p = 0; p < 3; ++p)
  {
    const int q = (p + 1) % 3, r = (p + 2) % 3;
    for (int i = 0; i <= end[p]; i += 2)
      for (int j = 0; j < end[q]; j += 2)
        for (int k = 0; k <= end[r]; k += 2)
        {
          Work::Checkpoint();
          const int gq   = quarterCosine(j) * quarterCosine(k);
          const int gr   = quarterCosine(k) * quarterCosine(i);
          const int side = -gq * gr;
          if (k + side < 0 || k + side > end[r])
            continue;
          const bool reverse = (gr > 0) != In.Negative;
          const bool outer   = i == 0 || i == end[p] || k == 0 || k == end[r];
          Grid       pos;
          pos[p]      = i;
          pos[q]      = j;
          pos[r]      = k;
          const int a = corner(pos, outer || j == 0);
          pos[q] += 2;
          const int c = corner(pos, outer || j + 2 == end[q]);
          pos[q]      = j + 1;
          pos[r]      = k + side;
          pos[p]      = i + 1;
          const int b = i == end[p] ? -1 : corner(pos, false);
          pos[p]      = i - 1;
          const int e = i == 0 ? -1 : corner(pos, false);

          // In the local S frame choose the diagonal that shortens
          // the distance to V. Keep every fan touching a wall intact.
          if (!outer && j > 0 && j + 2 < end[q])
          {
            const auto verify = [&](int first, int last) {
              gp_Pnt original;
              original.SetCoord(p + 1, std::fma(Pitch, i, In.Low.Coord(p + 1)));
              original.SetCoord(q + 1, std::fma(Pitch, j + 1, In.Low.Coord(q + 1)));
              original.SetCoord(r + 1, std::fma(Pitch, k + side * .5, In.Low.Coord(r + 1)));
              const gp_Pnt midpoint((Ref.Nodes[first].XYZ() + Ref.Nodes[last].XYZ()) * .5);
              check(midpoint.Distance(original)
                      <= Template.MaxShift * Pitch / Quarter + 4 * In.Reserve,
                    "periodic_diagonal_precision",
                    Trim::Status::Precision);
            };
            const auto mode = Patch::diagonal(p, gq);
            if (mode == Patch::Diagonal::AcrossC)
            {
              verify(b, e);
              triangle(a, b, e, 0, reverse);
              triangle(b, c, e, 0, reverse);
              continue;
            }
            if (mode == Patch::Diagonal::AcrossS)
            {
              verify(a, c);
              triangle(a, b, c, 0, reverse);
              triangle(a, c, e, 0, reverse);
              continue;
            }
          }
          Grid key;
          key[p]      = i * Stride;
          key[q]      = (j + 1) * Stride;
          key[r]      = k * Stride + side * (Stride / 2);
          const int v = shared(key);
          if (b >= 0)
          {
            triangle(v, a, b, 0, reverse);
            triangle(v, b, c, 0, reverse);
          }
          if (e >= 0)
          {
            triangle(v, c, e, 0, reverse);
            triangle(v, e, a, 0, reverse);
          }
        }
  }
}

size_t savedTriangles(const Grid& periods)
{
  size_t fans = 0;
  for (int p = 0; p < 3; ++p)
  {
    const int q = (p + 1) % 3, r = (p + 2) % 3;
    // The 2*(periods[q]-1) interior intervals alternate in sign.
    // Use both signs for p=2 and one sign along each other axis.
    fans += size_t(2 * periods[p] - 1) * (2 * periods[r] - 1) * (periods[q] - 1) * (p == 2 ? 2 : 1);
  }
  return 2 * fans;
}

void Pattern::cap(int support, int axis, int side)
{
  // On a whole-period box plane the field reduces to sin y cos z + sin z.
  // In a reflected square with opposite signs the only arc is z=B(y).
  const int y = (axis + 1) % 3, z = (axis + 2) % 3;
  for (int j = 0; j < 4 * In.Periods[y]; ++j)
    for (int k = 0; k < 4 * In.Periods[z]; ++k)
    {
      Work::Checkpoint();
      const int sy = quarterSine(j) * quarterCosine(k) * (In.Negative ? 1 : -1);
      const int sz = quarterSine(k) * (In.Negative ? 1 : -1);
      if (sy > 0 && sz > 0)
        continue;
      const bool reverse = ((j + k) % 2 != 0) != (side == 0);
      auto       node    = [&](int a, int b) {
        Grid key;
        key[axis] = side * 4 * In.Periods[axis] * Stride;
        key[y]    = j * Stride + (j % 2 ? Stride - a : a);
        key[z]    = k * Stride + (k % 2 ? Stride - b : b);
        return shared(key);
      };
      const int start = node(0, 0);
      if (sy == sz)
      {
        const int end = node(Stride, Stride);
        triangle(start, node(Stride, 0), end, support, reverse);
        triangle(start, end, node(0, Stride), support, reverse);
        continue;
      }
      // The lower fan lies under the concave arc. Every chord of the
      // upper fan sees (0,pi/2) strictly above its supporting line.
      const bool lower = sz > 0;
      const int  pivot = lower ? node(Stride, 0) : node(0, Stride);
      int        prev  = start;
      for (int i = 1; i <= N; ++i)
      {
        const int next = node(4 * i, bend(i));
        triangle(pivot, prev, next, support, reverse != lower);
        prev = next;
      }
      if (!lower)
        triangle(pivot, prev, node(Stride, Stride), support, reverse);
    }
}

Reference Pattern::run(size_t triangleCount)
{
  Ref.Nodes.reserve(triangleCount / 2);
  Ref.Triangles.reserve(triangleCount);
  Ref.Patches.reserve(triangleCount);
  if (Template.MaxShift > 0.)
    compactSheet();
  else
  {
    Indices.resize(Template.Samples.size());
    for (int i = 0; i < 4 * In.Periods[0]; ++i)
      for (int j = 0; j < 4 * In.Periods[1]; ++j)
        for (int k = 0; k < 4 * In.Periods[2]; ++k)
        {
          Work::Checkpoint();
          sheet({i, j, k});
        }
  }
  for (int f = 0; f < 6; ++f)
  {
    const auto& normal = In.Supports[f].Frame.Direction();
    for (int a = 0; a < 3; ++a)
      if (normal.Coord(a + 1) != 0.)
        cap(f + 1, a, normal.Coord(a + 1) > 0.);
  }
  check(Ref.Triangles.size() == triangleCount, "periodic_triangle_count");
  return std::move(Ref);
}

Reference zeroLevel(const Input& input, const Trim::Settings& limits, Trim::Result& out)
{
  const auto& g       = static_cast<const Geom_ImplicitGyroid&>(*input.Functions[0].Field);
  const auto& count   = input.Periods;
  size_t      repeats = 1;
  for (int n : count)
  {
    check(size_t(n) <= limits.MaximumCells / 64 / repeats, "cell_budget", Trim::Status::Budget);
    repeats *= n;
  }
  const size_t sides    = 2 * (repeats / count[0] + repeats / count[1] + repeats / count[2]);
  const double scale    = g.Period() / (4 * Quarter);
  const double margin   = 64 * input.Reserve + 8192 * Eps * g.Period();
  const int    longest  = *std::max_element(count.begin(), count.end());
  const auto   capacity = [&](int n, size_t saved = 0) -> Failure {
    if (4 * n * longest > (1 << limits.MaximumDepth))
      return {Trim::Status::Unresolved, "depth_limit_or_nontransverse_contact"};
    const size_t triangles = 96 * repeats * n * n + sides * (8 * n + 12) - saved;
    if (triangles > limits.MaximumTriangles)
      return {Trim::Status::Budget, "triangle_budget"};
    if (64 * repeats + triangles > limits.MaximumCells)
      return {Trim::Status::Budget, "cell_budget"};
    return {Trim::Status::Done, nullptr};
  };

  // Prefer smooth outlines (1D chord error <= 1/6 of tolerance).
  // Admit a coarser chart only after proving the whole surface error.
  int    n      = 1;
  size_t saved  = 0;
  double target = .6 * limits.Tolerance;
  for (;; ++n)
  {
    const double h     = Quarter / n;
    const auto   limit = capacity(n);
    if (limit.Reason)
    {
      if (n == 1)
      {
        saved = savedTriangles(count);
        if (capacity(n, saved).Reason)
          throw limit;
      }
      else
        --n;
      target = .98 * limits.Tolerance;
      break;
    }
    if (scale * h * h / 8 <= limits.Tolerance / 6)
      break;
  }
  check(target > margin, "periodic_precision", Trim::Status::Precision);
  const size_t caps = sides * (8 * n + 12);
  const size_t room = std::min(limits.MaximumCells - 64 * repeats, limits.MaximumTriangles) - caps;
  Patch        patch(limits.MaximumCells - 64 * repeats - caps - (96 * repeats * n * n - saved),
                     (target - margin) / scale);
  if (saved)
  {
    if (!patch.compact())
      throw capacity(1);
  }
  else if (!patch.build(n, room / (48 * repeats)))
  {
    const auto limit = capacity(n + 1);
    if (limit.Reason)
      throw limit;
    throw Failure{Trim::Status::Unresolved, "periodic_accuracy"};
  }
  const size_t triangles =
    (saved ? 96 * repeats - saved : 48 * repeats * patch.Triangles.size()) + caps;
  out.TransportBound = patch.Error * scale + margin;
  out.Leaves         = triangles;
  out.Cells          = 64 * repeats + triangles + patch.Tests;
  check(out.Cells <= limits.MaximumCells, "cell_budget", Trim::Status::Budget);
  while ((1 << out.FinestLevel) < 4 * n * longest)
    ++out.FinestLevel;
  // The phase gradient along x-z is >= 1; along a cap's arc its
  // in-plane derivative is >= 1. On a box edge the free derivative
  // has magnitude 1. For up to three unit-bounded rows use |det|/3.
  out.MinimumTransversality = 1. / (8 * std::sqrt(3.));
  return Pattern(input, patch, n, g.Period()).run(triangles);
}
} // namespace

Reference periodicGyroid(const Input& input, const Trim::Settings& limits, Trim::Result& out)
{
  auto ref =
    input.Corners.empty() ? periodicLevel(input, limits, out) : zeroLevel(input, limits, out);
  // A centered array can start an odd half-period away from the origin
  // on any axis. Each product picks up the signs of two neighboring
  // phases. Reverse its sine axis to compensate. There are always zero
  // or two reversals, so winding is preserved. Swap the wall roles too.
  const auto& g   = static_cast<const Geom_ImplicitGyroid&>(*input.Functions[0].Field);
  const auto  odd = [&](int a) {
    return int(std::round(2 * (input.Low.Coord(a) / g.Period()))) % 2 != 0;
  };
  for (int a = 1; a <= 3; ++a)
  {
    if (odd(a) == odd(a % 3 + 1))
      continue;
    const double low = input.Low.Coord(a), high = input.High.Coord(a);
    for (auto& point : ref.Nodes)
    {
      Work::Checkpoint();
      const double x = point.Coord(a);
      point.SetCoord(a, x == low ? high : x == high ? low : high - (x - low));
    }
    int lo = 0, hi = 0;
    for (int i = 0; i < 6; ++i)
    {
      const auto v = input.Supports[i].Frame.Direction().Coord(a);
      if (v != 0.)
        (v > 0. ? hi : lo) = 4 * (i + 1);
    }
    check(lo && hi, "missing_periodic_walls");
    for (auto& patch : ref.Patches)
      patch = patch == lo ? hi : patch == hi ? lo : patch;
  }
  return ref;
}
} // namespace BRepClass3d_Trim
