// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#include "BRepClass3d_ImplicitTrimInternal.pxx"

#include <cstdint>
#include <unordered_map>

namespace BRepClass3d_Trim
{
namespace
{
using Tet  = std::array<int, 4>;
using Grid = std::array<int, 3>;
using Key  = std::uint64_t;

struct Sample
{
  Grid   Index;
  gp_Pnt Point;
  double Shift = 0;
  int    Jet   = -1;
};

Key edgeKey(int i, int j)
{
  return (Key(std::min(i, j)) << 32) | Key(std::max(i, j));
}

struct Leaf
{
  Tet    Corners;
  double Bound, Derivative;
};

struct Record
{
  std::array<int, 4> Vertices{};
  std::array<int, 4> Surfaces{};

  bool operator==(const Record& other) const
  {
    return Vertices == other.Vertices && Surfaces == other.Surfaces;
  }
};

struct Hash
{
  size_t operator()(const Record& r) const
  {
    size_t h = 1469598103934665603ull;
    for (int v : r.Vertices)
      h = (h ^ size_t(v)) * 1099511628211ull;
    for (int s : r.Surfaces)
      h = (h ^ size_t(s)) * 1099511628211ull;
    return h;
  }
};

// Lower bound on the smallest singular value of a system with independent rows.
// For three planes use the inverse Frobenius norm. Every subset inherits
// the same lower bound by deleting rows.
double lowerBound(const std::array<gp_Vec, 3>& a, int n)
{
  if (n == 1)
    return a[0].Magnitude();
  const gp_Vec cross = a[0].Crossed(a[1]);
  if (n == 2)
  {
    const double sum   = a[0].SquareMagnitude() + a[1].SquareMagnitude();
    const double major = std::sqrt(
      .5 * (sum + std::hypot(a[0].SquareMagnitude() - a[1].SquareMagnitude(), 2 * a[0].Dot(a[1]))));
    return major > 0 ? cross.Magnitude() / major : 0;
  }
  const double cofactors = std::sqrt(cross.SquareMagnitude() + a[1].CrossSquareMagnitude(a[2])
                                     + a[2].CrossSquareMagnitude(a[0]));
  return cofactors > 0 ? std::abs(cross.Dot(a[2])) / cofactors : 0;
}

struct LocalPoint
{
  std::array<double, 4> Weights{};
  unsigned              Corners = 0, Planes = 0;
  double                Uncertainty = 0;
};

class Subdivision
{
public:
  Subdivision(const Input& input, const Trim::Settings& settings, Trim::Result& result)
      : In(input),
        Limits(settings),
        Report(result),
        N(int(input.Functions.size()))
  {
  }

  Reference run();

private:
  const Input&                          In;
  const Trim::Settings&                 Limits;
  Trim::Result&                         Report;
  int                                   N;
  double                                Step = 0;
  gp_Pnt                                Origin;
  std::vector<Sample>                   Samples;
  std::vector<double>                   Values;
  std::unordered_map<Key, int>          GridNodes, Splits;
  std::vector<Leaf>                     Leaves;
  std::unordered_map<Record, int, Hash> Nodes;
  Reference                             Ref;

  const gp_Pnt& point(int id) const { return Samples[size_t(id)].Point; }

  double value(int id, int function) const { return Values[size_t(id) * N + function]; }

  int  node(const Grid&);
  Pair longest(const Tet&) const;
  bool hanging(const Tet&) const;
  void split(const Tet&);
  void visit(const Tet&);
  int  surfaceNode(const Tet&, const LocalPoint&, const Tet&);
  void verifyRoot(const Tet&, LocalPoint&, const Tet&) const;
  void extract(const Tet&);
  void charts(int, int);
};

int Subdivision::node(const Grid& index)
{
  const Key  key   = (Key(index[0]) << 40) | (Key(index[1]) << 20) | Key(index[2]);
  const auto found = GridNodes.find(key);
  if (found != GridNodes.end())
    return found->second;
  const int id = int(Samples.size());
  check(Values.size() + N <= 24000000, "sample_storage_limit", Trim::Status::Budget);
  GridNodes.emplace(key, id);
  const gp_Pnt p(std::fma(Step, index[0], Origin.X()),
                 std::fma(Step, index[1], Origin.Y()),
                 std::fma(Step, index[2], Origin.Z()));
  Samples.push_back({index, p});
  for (const auto& function : In.Functions)
  {
    const double v = function.Value(p);
    check(std::isfinite(v), "nonfinite_field_sample", Trim::Status::Precision);
    Values.push_back(v);
  }
  for (int i = 0; i < int(In.Corners.size()); ++i)
  {
    const auto&  c = In.Corners[i];
    const gp_Vec delta(c.Anchor, p);
    const double r = delta.Magnitude() / c.Radius;
    if (r >= 2.)
      continue;
    double&      sample   = Values[size_t(id) * N];
    const double jet      = c.Gradient.Dot(delta);
    const double adjusted = r <= 1. ? jet : sample + (2. - r) * (jet - sample);
    auto&        node     = Samples.back();
    node.Shift            = std::abs(adjusted - sample);
    check(node.Shift <= In.CornerShift, "corner_jet_precision", Trim::Status::Precision);
    if (r <= 1.)
      node.Jet = i;
    sample = adjusted;
    break;
  }
  return id;
}

Pair Subdivision::longest(const Tet& t) const
{
  Pair result{-1, -1};
  Key  maximum = 0;
  for (int i = 0; i < 4; ++i)
    for (int j = i + 1; j < 4; ++j)
    {
      const auto& a      = Samples[t[i]].Index;
      const auto& b      = Samples[t[j]].Index;
      Key         length = 0;
      for (int d = 0; d < 3; ++d)
      {
        const std::int64_t delta = a[d] - b[d];
        length += Key(delta * delta);
      }
      if (result.first < 0 || length > maximum
          || (length == maximum
              && edgeKey(t[i], t[j]) < edgeKey(t[result.first], t[result.second])))
      {
        result  = {i, j};
        maximum = length;
      }
    }
  return result;
}

bool Subdivision::hanging(const Tet& t) const
{
  for (int i = 0; i < 4; ++i)
    for (int j = i + 1; j < 4; ++j)
      if (Splits.count(edgeKey(t[i], t[j])))
        return true;
  return false;
}

void Subdivision::split(const Tet& t)
{
  const auto edge = longest(t);
  const int  a = t[edge.first], b = t[edge.second];
  const Key  key = edgeKey(a, b);
  auto       it  = Splits.find(key);
  int        mid;
  if (it == Splits.end())
  {
    Grid index;
    for (int d = 0; d < 3; ++d)
    {
      const int sum = Samples[a].Index[d] + Samples[b].Index[d];
      check(sum % 2 == 0, "depth_limit_or_nontransverse_contact", Trim::Status::Unresolved);
      index[d] = sum / 2;
    }
    mid       = node(index);
    int level = Limits.MaximumDepth;
    for (int bit = index[0] | index[1] | index[2]; bit && !(bit & 1); bit >>= 1)
      --level;
    Report.FinestLevel = std::max(Report.FinestLevel, level);
    Splits.emplace(key, mid);
  }
  else
    mid = it->second;
  Tet first = t, second = t;
  first[edge.first] = second[edge.second] = mid;
  visit(first);
  visit(second);
}

// A tetrahedron may be discarded only when the exact functions AND every
// nodal interpolant of every further refinement exclude material boundary.
// Barycentric Taylor remainders use half the Hessian norm times the weighted
// variance, bounded by 3/8 of squared diameter for at most four points.
void Subdivision::visit(const Tet& t)
{
  Work::Checkpoint();
  check(++Report.Cells <= Limits.MaximumCells, "cell_budget", Trim::Status::Budget);
  const auto   edge     = longest(t);
  const double diameter = point(t[edge.first]).Distance(point(t[edge.second])) + In.Reserve;
  check(diameter > 4 * In.Reserve, "cell_precision", Trim::Status::Precision);
  Tet  active{};
  int  count    = 0;
  int  curved   = -1;
  bool multiple = false;
  for (int i = 0; i < N; ++i)
  {
    if (In.ignored(i))
      continue;
    if (i >= In.Count())
    {
      if (curved < 0 || multiple)
        break;
      const int j = In.ChartStarts[curved];
      if (i < j || i >= j + 2)
        continue;
    }
    const auto&  f = In.Functions[i];
    const double err =
      .1875 * f.Hessian * diameter * diameter + 2 * f.Error + (i == 0 ? 2 * In.CornerShift : 0.);
    const double a = value(t[0], i), b = value(t[1], i), c = value(t[2], i), d = value(t[3], i);
    if (std::min({a, b, c, d}) > err)
    {
      if (i < In.Count())
        return;
      continue;
    }
    if (std::max({a, b, c, d}) < -err)
      continue;
    if (count < 4)
      active[count] = i;
    ++count;
    if (i < In.Count() && In.ChartStarts[i] >= 0)
    {
      multiple |= curved >= 0;
      curved = i;
    }
  }
  if (!count)
    return;
  // The supported bore walls are separated by a strictly positive gap.
  // Refine until a cell can touch at most one cylindrical/round support.
  if (multiple)
  {
    split(t);
    return;
  }
  // The homotopy controls analytic-to-affine displacement. Reserve an
  // independent allowance for the UV interpolant on a curved face. This is
  // a refinement predictor only. Assembly checks every actual UV triangle.
  bool refineChart = false;
  if (curved >= 0)
  {
    const auto& support = In.Functions[curved].Surface;
    double      r       = support.Radius;
    if (support.Slope != 0)
    {
      r = std::numeric_limits<double>::infinity();
      for (int id : t)
      {
        const double z =
          gp_Vec(support.Frame.Location(), point(id)).Dot(gp_Vec(support.Frame.Direction()));
        r = std::min(r, support.Radius + support.Slope * z);
      }
    }
    const double factor = support.Type == Kind::Ball ? .45 : .88 / (1 + std::abs(support.Slope));
    refineChart         = diameter > .6 * r || diameter * diameter > factor * Limits.Tolerance * r;
  }
  const int  jet = Samples[t[0]].Jet;
  const bool corner =
    count == 4 && active[0] == 0 && jet >= 0
    && std::all_of(t.begin(), t.end(), [&](int v) { return Samples[v].Jet == jet; })
    && std::all_of(active.begin() + 1, active.end(), [&](int id) {
         return In.Functions[id].Value(In.Corners[jet].Anchor) == 0.;
       });
  if ((count > 3 && !corner) || refineChart || hanging(t))
  {
    split(t);
    return;
  }

  const gp_Pnt& p = point(t[0]);
  const gp_Vec  a(p, point(t[1])), b(p, point(t[2])), c(p, point(t[3]));
  const double  det = a.Dot(b.Crossed(c));
  check(std::abs(det) > diameter * diameter * In.Reserve,
        "cell_condition",
        Trim::Status::Precision);
  const gp_Vec x = b.Crossed(c) / det, y = c.Crossed(a) / det, z = a.Crossed(b) / det;
  const gp_Pnt center = p.Translated((a + b + c) * .25);
  double       radius = 0;
  for (int id : t)
    radius = std::max(radius, point(id).Distance(center));
  radius += In.Reserve;
  const double          sensitivity = 2 * (x.Magnitude() + y.Magnitude() + z.Magnitude());
  std::array<gp_Vec, 4> rows;
  double                variation2 = 0, defect2 = 0, residual2 = 0;
  for (int i = 0; i < count; ++i)
  {
    const int    id   = active[i];
    const auto&  f    = In.Functions[id];
    const double base = value(t[0], id);
    const gp_Vec linear =
      x * (value(t[1], id) - base) + y * (value(t[2], id) - base) + z * (value(t[3], id) - base);
    rows[i]                = f.Gradient(center);
    const double variation = f.Hessian * radius + f.GradientError;
    const double defect    = (linear - rows[i]).Magnitude() + variation + f.Error * sensitivity;
    double       shift     = 0;
    if (id == 0)
      for (int v : t)
        shift = std::max(shift, Samples[v].Shift);
    const double residual =
      .5 * f.Hessian * std::min(radius * radius, .375 * diameter * diameter) + 2 * f.Error + shift;
    variation2 += variation * variation;
    defect2 += defect * defect;
    residual2 += residual * residual;
  }
  // Restrict all incident affine pieces to the SAME normal space of the
  // smooth equations at the query point. Their Jacobians differ from the
  // smooth Jacobian by at most defect, including at a shared simplex.
  // At the exact corner all four equations vanish throughout the
  // deformation. The point stays fixed. Every proper subset must still
  // have independent gradients throughout the entire cell.
  std::array<gp_Vec, 3> subset{rows[0], rows[1], rows[2]};
  double                singular = lowerBound(subset, std::min(count, 3));
  if (corner)
    for (int j = 0; j < 3; ++j)
    {
      subset[j] = rows[3];
      singular  = std::min(singular, lowerBound(subset, 3));
      subset[j] = rows[j];
    }
  const double lower  = singular - std::sqrt(variation2) - std::sqrt(defect2) - 8192 * Eps;
  const double travel = lower > 0 ? std::sqrt(residual2) / lower : 0.;
  // Near a saddle a small, weakly transverse cell can meet the model
  // tolerance yet permit motion several times its own diameter. Require
  // a local bound as well so nearby sheets can be separated independently.
  if (lower > 0 && std::isfinite(travel)
      && travel <= std::min(.59 * Limits.Tolerance, .5 * diameter))
    Leaves.push_back({t, travel, lower});
  else
    split(t);
}

// An intersection on a simplex is a square system for its non-base
// barycentric coordinates. Check the residual against the unmodified
// nodal coefficients. A near-parallel restriction to a grid edge/triangle
// can be ill-conditioned even when the spatial gradients are transverse.
void Subdivision::verifyRoot(const Tet& t, LocalPoint& q, const Tet& ids) const
{
  int n = 0;
  Tet corners{};
  for (int j = 0; j < 4; ++j)
    if (q.Corners & (1u << j))
      corners[n++] = j;
  --n;
  check(n >= 1 && n <= 3, "invalid_root_simplex");
  long double error = 8 * Eps;
  if (n > 1)
  {
    constexpr long double eps = std::numeric_limits<long double>::epsilon();
    long double           m[3][3]{}, residual = 0;
    int                   row = 0;
    for (int i = 0; i < 4; ++i)
    {
      if (!(q.Planes & (1u << i)))
        continue;
      check(row < n, "nonsquare_root_system");
      const auto  f     = [&](int k) -> long double { return value(t[corners[k]], ids[i]); };
      long double scale = 0;
      for (int j = 0; j <= n; ++j)
        scale = std::max(scale, std::abs(f(j)));
      check(scale > 0, "zero_root_equation", Trim::Status::Precision);
      const long double base = f(0) / scale;
      long double       r    = base;
      for (int j = 1; j <= n; ++j)
      {
        m[row][j - 1] = f(j) / scale - base;
        r += m[row][j - 1] * q.Weights[corners[j]];
      }
      residual = std::max(residual, std::abs(r));
      ++row;
    }
    check(row == n, "incomplete_root_system");
    const auto& a   = m[0];
    const auto& b   = m[1];
    const auto& c   = m[2];
    const auto  det = n == 2
                        ? a[0] * b[1] - a[1] * b[0]
                        : a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                            + a[2] * (b[0] * c[1] - b[1] * c[0]);
    // Each normalized matrix entry is bounded by two. The infinity
    // norm of its adjugate is at most 4 (two rows) or 24 (three rows).
    const auto lower = std::abs(det) - 1024 * eps;
    check(lower > 0, "singular_grid_restriction", Trim::Status::Precision);
    error += (n == 2 ? 4 : 24) * (residual + 64 * eps) / lower;
  }
  const double barycentric = double(n * error);
  double       diameter    = 0;
  for (int j = 0; j <= n; ++j)
  {
    check(q.Weights[corners[j]] > barycentric,
          "uncertain_simplex_support",
          Trim::Status::Precision);
    diameter = std::max(diameter, point(t[corners[0]]).Distance(point(t[corners[j]])));
  }
  q.Uncertainty = 2 * barycentric;
  check(diameter * barycentric <= In.Reserve * .5, "grid_root_precision", Trim::Status::Precision);
}

int Subdivision::surfaceNode(const Tet& t, const LocalPoint& q, const Tet& ids)
{
  Record key;
  int    vertices = 0, equations = 0;
  gp_XYZ delta(0, 0, 0);
  for (int j = 0; j < 4; ++j)
    if (q.Corners & (1u << j))
    {
      key.Vertices[vertices++] = t[j] + 1;
      delta += (point(t[j]).XYZ() - point(t[0]).XYZ()) * q.Weights[j];
    }
  for (int j = 0; j < 4; ++j)
    if (q.Planes & (1u << j))
      key.Surfaces[equations++] = ids[j] + 1;
  const bool fixed = equations == 4 && vertices == 4 && Samples[t[0]].Jet >= 0;
  check(fixed || (vertices == equations + 1 && equations > 0), "non_simple_intersection");
  std::sort(key.Vertices.begin(), key.Vertices.end());
  gp_Pnt pos(point(t[0]).XYZ() + delta);
  if (fixed)
  {
    const auto& anchor = In.Corners[Samples[t[0]].Jet].Anchor;
    check(pos.Distance(anchor) <= In.Reserve, "corner_anchor_precision", Trim::Status::Precision);
    pos = anchor;
  }
  const auto insertion = Nodes.emplace(key, int(Ref.Nodes.size()));
  if (insertion.second)
    Ref.Nodes.push_back(pos);
  else
    check(Ref.Nodes[size_t(insertion.first->second)].Distance(pos) <= In.Reserve,
          "inconsistent_shared_root",
          Trim::Status::Precision);
  return insertion.first->second;
}

// Clip each transverse affine plane by the other inequalities. A node is
// identified by its minimal grid simplex AND all active constraints. No
// welding tolerance participates in connectivity.
void Subdivision::extract(const Tet& t)
{
  Tet ids{};
  int count = 0;
  for (int i = 0; i < In.Count(); ++i)
  {
    if (In.ignored(i))
      continue;
    double low = value(t[0], i), high = low;
    for (int j = 1; j < 4; ++j)
    {
      low  = std::min(low, value(t[j], i));
      high = std::max(high, value(t[j], i));
    }
    if (low > 0)
      return;
    if (high < 0)
      continue;
    check(count < 4, "too_many_active_planes");
    ids[count++] = i;
  }
  for (int i = 0; i < count; ++i)
  {
    const int surface = ids[i];
    int       inside[4], outside[4], in = 0, out = 0;
    for (int j = 0; j < 4; ++j)
    {
      const double v = value(t[j], surface);
      check(std::abs(v) > In.Functions[surface].Error,
            "ambiguous_grid_vertex",
            Trim::Status::Precision);
      if (v < 0)
        inside[in++] = j;
      else
        outside[out++] = j;
    }
    auto root = [&](int a, int b) {
      const double fa = value(t[a], surface), fb = value(t[b], surface);
      LocalPoint   q;
      q.Corners    = (1u << a) | (1u << b);
      q.Planes     = 1u << i;
      q.Weights[a] = fb / (fb - fa);
      q.Weights[b] = -fa / (fb - fa);
      verifyRoot(t, q, ids);
      return q;
    };
    std::array<LocalPoint, 8> poly, buffer;
    int                       size = 0;
    for (int j = 0; j < in; ++j)
      for (int k = 0; k < out; ++k)
        poly[size++] = root(inside[j], outside[j % 2 ? out - 1 - k : k]);

    for (int j = 0; j < count && size; ++j)
    {
      if (i == j)
        continue;
      const int clip     = ids[j];
      auto      evaluate = [&](const LocalPoint& q) {
        // Three independent planes through the certified anchor have a
        // unique intersection. The fourth constraint is exactly incident.
        if (count == 4 && (q.Planes | (1u << j)) == 15u)
        {
          check(q.Corners == 15u && Samples[t[0]].Jet >= 0, "unexpected_corner_rank");
          return 0.;
        }
        double f = 0, scale = 0;
        for (int d = 0; d < 4; ++d)
        {
          f += q.Weights[d] * value(t[d], clip);
          scale = std::max(scale, std::abs(value(t[d], clip)));
        }
        check(std::abs(f) > In.Functions[clip].Error + (q.Uncertainty + 8 * Eps) * scale,
              "ambiguous_grid_crossing",
              Trim::Status::Precision);
        return f;
      };
      int n = 0;
      for (int k = 0; k < size; ++k)
      {
        const auto&  a  = poly[k];
        const auto&  b  = poly[(k + 1) % size];
        const double fa = evaluate(a), fb = evaluate(b);
        if (fa <= 0)
        {
          buffer[n] = a;
          if (fa == 0)
            buffer[n].Planes = 15u;
          ++n;
        }
        if (fa == 0 || fb == 0 || (fa < 0) == (fb < 0))
          continue;
        LocalPoint q;
        q.Corners = a.Corners | b.Corners;
        q.Planes  = (a.Planes & b.Planes) | (1u << j);
        for (int d = 0; d < 4; ++d)
          q.Weights[d] = (fb * a.Weights[d] - fa * b.Weights[d]) / (fb - fa);
        verifyRoot(t, q, ids);
        buffer[n++] = q;
      }
      size = n;
      poly.swap(buffer);
    }
    if (!size || (size == 1 && poly[0].Planes == 15u))
      continue;
    check(size >= 3, "collapsed_retained_region");
    std::array<int, 8> vertices;
    for (int j = 0; j < size; ++j)
      vertices[j] = surfaceNode(t, poly[j], ids);
    const auto& origin  = Ref.Nodes[vertices[0]];
    const auto  normal  = In.Functions[surface].Gradient(origin);
    bool        reverse = false;
    for (int j = 2; j < size; ++j)
    {
      const auto   a    = gp_Vec(origin, Ref.Nodes[vertices[j - 1]]);
      const auto   b    = gp_Vec(origin, Ref.Nodes[vertices[j]]);
      const double area = a.Crossed(b).Dot(normal);
      const double uncertainty =
        In.Reserve * std::max(a.Magnitude(), b.Magnitude()) * normal.Magnitude();
      check(std::abs(area) > uncertainty, "collapsed_reference_triangle", Trim::Status::Precision);
      if (j == 2)
        reverse = area < 0;
      check((area < 0) == reverse, "inconsistent_polygon_winding");
      check(Ref.Triangles.size() < Limits.MaximumTriangles,
            "triangle_budget",
            Trim::Status::Budget);
      Ref.Triangles.push_back(
        {vertices[0], vertices[reverse ? j : j - 1], vertices[reverse ? j - 1 : j]});
      Ref.Patches.push_back(4 * surface);
    }
  }
}

// Split the curved support into four nonsingular charts. Shared-edge splits
// propagate to the adjacent cap or field triangle without splitting its face.
void Subdivision::charts(int support, int axis)
{
  const auto&                  cut = In.Functions[In.ChartStarts[support] + axis];
  std::unordered_map<Key, int> crossings;
  const size_t                 count = Ref.Triangles.size();
  for (size_t i = 0; i < count; ++i)
  {
    if (Ref.Patches[i] / 4 != support)
      continue;
    Work::Checkpoint();
    const auto& t = Ref.Triangles[i];
    for (int j = 0; j < 3; ++j)
    {
      const int    a = t[j], b = t[(j + 1) % 3];
      const double u = cut.Value(Ref.Nodes[a]), v = cut.Value(Ref.Nodes[b]);
      check(std::abs(u) > cut.Error && std::abs(v) > cut.Error,
            "ambiguous_chart_split",
            Trim::Status::Precision);
      if ((u < 0) == (v < 0))
        continue;
      if (crossings.emplace(edgeKey(a, b), int(Ref.Nodes.size())).second)
      {
        const auto p = Ref.Nodes[a].Translated(gp_Vec(Ref.Nodes[a], Ref.Nodes[b]) * (u / (u - v)));
        Ref.Nodes.push_back(p);
      }
    }
  }
  for (size_t i = 0; i < count; ++i)
  {
    Work::Checkpoint();
    const auto t        = Ref.Triangles[i];
    int        split[3] = {-1, -1, -1}, n = 0;
    for (int j = 0; j < 3; ++j)
    {
      const auto pos = crossings.find(edgeKey(t[j], t[(j + 1) % 3]));
      if (pos != crossings.end())
      {
        ++n;
        split[j] = pos->second;
      }
    }
    const int  patch  = Ref.Patches[i];
    const bool curved = patch / 4 == support;
    const auto chart  = [&](int vertex) {
      return patch + ((curved && cut.Value(Ref.Nodes[vertex]) > 0) ? (1 << axis) : 0);
    };
    if (!n)
    {
      Ref.Patches[i] = chart(t[0]);
      continue;
    }
    check(n <= 2 && (!curved || n == 2), "chart_split_incidence");
    check(Ref.Triangles.size() + n <= Limits.MaximumTriangles,
          "triangle_budget",
          Trim::Status::Budget);
    for (int j = 0; j < 3; ++j)
    {
      if (split[j] < 0 || (n == 2 && split[(j + 2) % 3] < 0))
        continue;
      const int a = t[j], b = t[(j + 1) % 3], c = t[(j + 2) % 3], m = split[j],
                k      = split[(j + 2) % 3];
      Ref.Triangles[i] = {a, m, n == 1 ? c : k};
      Ref.Patches[i]   = chart(a);
      Ref.Triangles.push_back({m, b, c});
      Ref.Patches.push_back(chart(b));
      if (n == 2)
      {
        Ref.Triangles.push_back({m, c, k});
        Ref.Patches.push_back(chart(c));
      }
      break;
    }
  }
}

Reference Subdivision::run()
{
  // Pad and stagger the sampling grid only. Model coordinates, pitches,
  // domains and analytic zeros stay unchanged. Disjoint supports are
  // excluded by sign cones, never by sampled corner signs alone.
  const int    width = 1 << Limits.MaximumDepth;
  const auto   span  = gp_Vec(In.Low, In.High);
  const double side  = 1.2147 * std::max({span.X(), span.Y(), span.Z()});
  Step               = side / width;
  Origin             = In.Low.Translated(span * .5 - gp_Vec(.491271, .524861, .507413) * side);
  const auto first = node({0, 0, 0}), last = node({width, width, width});
  Grid       order{0, 1, 2};
  do
  {
    Grid index{};
    index[order[0]] = width;
    const int a     = node(index);
    index[order[1]] = width;
    visit({first, a, node(index), last});
  } while (std::next_permutation(order.begin(), order.end()));

  // A bisection on one side of a shared triangle must be propagated to
  // the other side. Longest edges on shared faces depend only on the face.
  // Descendants of excluded cells cannot reach the retained boundary.
  bool changed;
  do
  {
    changed      = false;
    auto pending = std::move(Leaves);
    Leaves.clear();
    Leaves.reserve(pending.size());
    for (const auto& leaf : pending)
    {
      Work::Checkpoint();
      if (hanging(leaf.Corners))
      {
        split(leaf.Corners);
        changed = true;
      }
      else
        Leaves.push_back(leaf);
    }
  } while (changed);
  Report.Leaves                = Leaves.size();
  Report.MinimumTransversality = Leaves.empty() ? 0 : std::numeric_limits<double>::infinity();
  Ref.Motion.reserve(Leaves.size());
  for (const auto& leaf : Leaves)
  {
    Work::Checkpoint();
    Report.TransportBound        = std::max(Report.TransportBound, leaf.Bound);
    Report.MinimumTransversality = std::min(Report.MinimumTransversality, leaf.Derivative);
    auto low = point(leaf.Corners[0]).XYZ(), high = low;
    for (const int id : leaf.Corners)
    {
      const auto& p = point(id);
      for (int j = 1; j <= 3; ++j)
      {
        low.SetCoord(j, std::min(low.Coord(j), p.Coord(j)));
        high.SetCoord(j, std::max(high.Coord(j), p.Coord(j)));
      }
    }
    Ref.Motion.push_back({low, high, leaf.Bound});
    extract(leaf.Corners);
  }
  for (int id = 1; id < In.Count(); ++id)
  {
    if (In.ChartStarts[id] < 0)
      continue;
    charts(id, 0);
    charts(id, 1);
  }
  return std::move(Ref);
}
} // namespace

Reference subdivide(const Input& input, const Trim::Settings& settings, Trim::Result& result)
{
  if (input.Active == Input::Restriction::Empty)
    return {};
  return Subdivision(input, settings, result).run();
}
} // namespace BRepClass3d_Trim
