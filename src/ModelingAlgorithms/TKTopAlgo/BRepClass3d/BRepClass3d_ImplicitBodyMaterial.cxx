// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#include "BRepClass3d_ImplicitBodyInternal.pxx"

#include <BRep_ImplicitTool.hxx>
#include <BRep_Tool.hxx>
#include <ElSLib.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_ImplicitGyroid.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Pln.hxx>
#include <gp_Sphere.hxx>
#include <queue>

namespace BRepClass3d_Body
{
namespace
{
// Independently locate an interior point of the actual trimmed chart.
// Its p-curves have already been checked to be linear between poles.
bool inChart(const TopoDS_Face& face, const gp_Pnt& p, const gp_Vec& normal, double reserve)
{
  TopLoc_Location     location;
  const auto&         surface = BRep_Tool::Surface(face, location);
  const auto          q       = p.Transformed(location.Transformation().Inverted());
  GeomAdaptor_Surface chart(surface);
  double              u, v;
  switch (chart.GetType())
  {
    case GeomAbs_Plane:
      ElSLib::Parameters(chart.Plane(), q, u, v);
      break;
    case GeomAbs_Sphere:
      ElSLib::Parameters(chart.Sphere(), q, u, v);
      break;
    case GeomAbs_Cylinder:
      ElSLib::Parameters(chart.Cylinder(), q, u, v);
      break;
    case GeomAbs_Cone:
      ElSLib::Parameters(chart.Cone(), q, u, v);
      break;
    default:
      return false;
  }
  gp_Pnt actual;
  gp_Vec du, dv;
  surface->D1(u, v, actual, du, dv);
  auto axis = du.Crossed(dv).Transformed(location.Transformation());
  if (actual.Distance(q) > 8 * reserve || !(axis.Dot(normal) > (1. - 1.e-9) * axis.Magnitude()))
    return false;
  int winding = 0;
  for (TopExp_Explorer it(face, TopAbs_EDGE); it.More(); it.Next())
  {
    double      first, last;
    const auto& edge = TopoDS::Edge(it.Current());
    const auto  uv =
      occ::down_cast<Geom2d_BSplineCurve>(BRep_Tool::CurveOnSurface(edge, face, first, last));
    const int direction = edge.Orientation() == TopAbs_FORWARD ? 1 : -1;
    for (int i = 1; i < uv->NbPoles(); ++i)
    {
      Work::Checkpoint();
      const auto a = uv->Pole(i), b = uv->Pole(i + 1);
      if ((a.Y() > v) == (b.Y() > v))
        continue;
      const double x = (a.X() - u) * (b.Y() - v), y = (b.X() - u) * (a.Y() - v);
      if (std::abs(x - y) <= 128 * Eps * (std::abs(x) + std::abs(y)))
        return false;
      if ((x > y) == (b.Y() > a.Y()))
        winding += b.Y() > a.Y() ? direction : -direction;
    }
  }
  return winding == 1;
}

// A two-sided analytical sign test for each face. Projection only proposes
// a point. The bracket must cross its support monotonically and no other
// support may become active anywhere in the bracket.
bool witness(int                   triangle,
             const Construction&   data,
             const Body::Settings& limits,
             const Partition&      owners,
             Body::Result&         out)
{
  const auto&  b       = out.Boundary;
  const auto&  mesh    = b.Preview;
  const auto&  t       = mesh.Triangles[triangle];
  const int    face    = mesh.TriangleFaces[triangle];
  const auto&  shape   = b.Faces[face];
  const int    source  = b.Sources[face] + 1;
  const auto&  input   = data.Source;
  const auto&  eq      = input.Functions[source];
  const double reserve = input.Reserve + data.PlacementError;
  const gp_Pnt center((mesh.Nodes[t[0]].XYZ() + mesh.Nodes[t[1]].XYZ() + mesh.Nodes[t[2]].XYZ())
                      / 3.);
  auto         p = center.Transformed(data.ToLocal);
  for (int step = 0; step < 12; ++step)
  {
    const auto g = eq.Gradient(p);
    if (!(g.Magnitude() > eq.GradientError))
      return false;
    const auto delta = g * (-eq.Value(p) / g.SquareMagnitude());
    p.Translate(delta);
    if (p.Transformed(data.ToWorld).Distance(center) > b.TransportBound + 8 * reserve)
      return false;
    if (delta.Magnitude() <= reserve)
      break;
  }
  const auto gradient = eq.Gradient(p);
  const auto norm     = gradient.Magnitude();
  if (!(norm > eq.GradientError))
    return false;
  const auto axis   = gradient / norm;
  const auto world  = p.Transformed(data.ToWorld);
  const auto normal = axis.Transformed(data.ToWorld);
  if (!(normal.Dot(mesh.Normals[triangle][0]) > 0.))
    return false;
  if (source == 0)
  {
    if (!BRep_ImplicitTool::IsInDomain(shape, world)
        || BRep_ImplicitTool::Normal(shape, world).Dot(normal) < 1. - 1.e-9)
      return false;
  }
  else if (!inChart(shape, world, normal, reserve))
    return false;

  const int region = b.FaceRegions[face];
  auto&     solid  = out.Solids[region];
  for (double d = .25 * limits.Boundary.Tolerance; d > 16 * reserve; d *= .5)
  {
    const double r = d + 4 * reserve;
    if (norm <= eq.GradientError + eq.Hessian * r)
      continue;
    const auto inside = p.Translated(-axis * d), outside = p.Translated(axis * d);
    if (eq.Value(inside) >= -eq.Error - reserve || eq.Value(outside) <= eq.Error + reserve)
      continue;
    bool unique = true;
    for (int i = 0; i < input.Count(); ++i)
    {
      if (i == source || input.ignored(i))
        continue;
      const auto&  other = input.Functions[i];
      const double range =
        other.Error
        + r * (other.Gradient(p).Magnitude() + other.GradientError + .5 * other.Hessian * r);
      if (!(other.Value(p) < -range * (1. + 256 * Eps) - reserve))
      {
        unique = false;
        break;
      }
    }
    if (!unique)
      continue;
    const auto iw = inside.Transformed(data.ToWorld), ow = outside.Transformed(data.ToWorld);
    const auto q = b.Query(iw, 0.);
    if (q.State != TopAbs_IN || b.Classify(ow, 0.) != TopAbs_OUT || owners.locate(inside) != region)
      continue;
    if (q.DistanceLowerBound > solid.Clearance)
    {
      solid.Clearance = q.DistanceLowerBound;
      solid.Interior  = iw;
    }
    return true;
  }
  return false;
}

void witnesses(const Construction&   data,
               const Body::Settings& limits,
               const Partition&      owners,
               Body::Result&         out)
{
  const auto&                                      mesh = out.Boundary.Preview;
  std::vector<std::vector<std::pair<double, int>>> candidates(out.Boundary.Faces.size());
  for (int i = 0; i < int(mesh.Triangles.size()); ++i)
  {
    Work::Checkpoint();
    const auto& t    = mesh.Triangles[i];
    const auto  area = gp_Vec(mesh.Nodes[t[0]], mesh.Nodes[t[1]])
                         .Crossed(gp_Vec(mesh.Nodes[t[0]], mesh.Nodes[t[2]]));
    candidates[mesh.TriangleFaces[i]].emplace_back(area.SquareMagnitude(), i);
  }
  for (auto& list : candidates)
  {
    Work::Checkpoint();
    const auto count = std::min<size_t>(list.size(), 64);
    std::partial_sort(list.begin(), list.begin() + count, list.end(), std::greater<>());
    bool found = false;
    for (size_t j = 0; j < count; ++j)
      if (witness(list[j].second, data, limits, owners, out))
      {
        found = true;
        break;
      }
    check(found, "body_face_witness", Trim::Status::Unresolved);
    ++out.FaceWitnesses;
  }
}

// Let Y be the sum of independent uniforms on [0,b] and [0,c], b>=c.
// E[max(z-Y,0)] is a piecewise cubic. The centered, factored formulas
// also cover a zero coefficient without dividing by the small width.
double positivePart(double z, double b, double c)
{
  const double mean   = .5 * (b + c);
  const double linear = std::max(0., z - mean);
  if (z > mean)
    z = b + c - z;
  if (z <= 0.)
    return linear;
  if (z < c)
    return linear + (z / 6.) * (z / b) * (z / c);
  return linear + .5 * ((z - c) * (z / b) + (c / 3.) * (c / b));
}

// Fraction of the box under an affine plane. After reflecting the axes
// with negative gradient, integrate the widest one first. The remaining
// two-dimensional integral is a difference of the positive parts above.
double fraction(double value, const std::array<double, 3>& widths)
{
  const auto [a, b, c]   = widths;
  const double threshold = .5 * (a + b + c) - value;
  if (threshold <= 0.)
    return 0.;
  if (threshold >= a + b + c)
    return 1.;
  return std::clamp((positivePart(threshold, b, c) - positivePart(threshold - a, b, c)) / a,
                    0.,
                    1.);
}

struct Amount
{
  long double Low = 0, High = 0;

  long double width() const { return High - Low; }

  void add(const Amount& other, int sign)
  {
    Low += sign * other.Low;
    High += sign * other.High;
  }
};

long double measure(const Box& box)
{
  long double product = 1.;
  for (int j = 1; j <= 3; ++j)
    product *= static_cast<long double>(box.High.Coord(j)) - box.Low.Coord(j);
  return product;
}

// Direct bulk integration. Taylor cones bracket each physical inequality
// by parallel halfspaces. The upper bound for an intersection is the
// smallest of the upper volumes. The union bound on their complements
// gives the lower volume. This does not assume independent cuts.
Amount integrate(const Input& input, const Box& box, int equations)
{
  const auto   p = box.center();
  const gp_Vec span(box.Low, box.High);
  const double r   = .5 * span.Magnitude() + 4 * input.Reserve;
  double       low = 1., high = 1.;
  for (int i = 0; i < equations; ++i)
  {
    if (input.ignored(i))
      continue;
    const auto&           eq    = input.Functions[i];
    const auto            g     = eq.Gradient(p);
    const double          value = eq.Value(p);
    std::array<double, 3> w{std::abs(g.X() * span.X()),
                            std::abs(g.Y() * span.Y()),
                            std::abs(g.Z() * span.Z())};
    const double          radius = .5 * (w[0] + w[1] + w[2]);
    const double          error  = 2 * eq.Error + 4 * input.Reserve * (1. + g.Magnitude())
                                   + (1. + 512 * Eps) * r * (eq.GradientError + .5 * eq.Hessian * r)
                                   + 512 * Eps * (radius + std::abs(value));
    check(std::isfinite(value) && std::isfinite(error),
          "body_volume_precision",
          Trim::Status::Precision);
    if (value > radius + error)
      return {};
    if (value < -radius - error)
      continue;
    if (w[0] < w[1])
      std::swap(w[0], w[1]);
    if (w[1] < w[2])
      std::swap(w[1], w[2]);
    if (w[0] < w[1])
      std::swap(w[0], w[1]);
    if (w.front() <= input.Reserve)
    {
      low = 0;
      continue;
    }
    const double lower = fraction(value + error, w) - 2048 * Eps;
    const double upper = fraction(value - error, w) + 2048 * Eps;
    high               = std::min(high, upper);
    low                = std::max(0., low - (1. - lower));
  }
  check(low <= high && low >= 0. && high <= 1., "body_volume_interval", Trim::Status::Precision);
  const auto vol = measure(box);
  return {low * vol, high * vol};
}

struct VolumeCell
{
  Box    Bounds;
  Amount Range;
  int    Region;
  int    Depth;
  size_t Copies;

  bool operator<(const VolumeCell& other) const { return Range.width() < other.Range.width(); }
};

struct Integrator
{
  const Input&                    Source;
  const Body::Settings&           Limits;
  const Partition&                Owners;
  Body::Result&                   Out;
  std::priority_queue<VolumeCell> Queue;
  std::vector<Amount>             Regions;
  Amount                          Total;
  int                             Equations;
  bool                            Congruent = false;

  Integrator(const Input&          input,
             const Body::Settings& limits,
             const Partition&      owners,
             Body::Result&         out)
      : Source(input),
        Limits(limits),
        Owners(owners),
        Out(out),
        Regions(out.Solids.size()),
        Equations(input.Count())
  {
  }

  void charge()
  {
    Work::Checkpoint();
    check(++Out.VolumeCells <= Limits.MaximumVolumeCells,
          "body_volume_budget",
          Trim::Status::Budget);
  }

  // Clip ownership leaves to this period. Work only with positive-volume
  // intersections, retaining the independent check on unassigned cells.
  using Piece = std::pair<Box, int>;

  void clip(const Box& domain, int id, const Box& tile, std::vector<Piece>& pieces)
  {
    Box part = tile;
    for (int j = 1; j <= 3; ++j)
    {
      part.Low.SetCoord(j, std::max(domain.Low.Coord(j), tile.Low.Coord(j)));
      part.High.SetCoord(j, std::min(domain.High.Coord(j), tile.High.Coord(j)));
      if (part.High.Coord(j) <= part.Low.Coord(j))
        return;
    }
    charge();
    const auto& cell = Owners.Cells[id];
    if (!cell.FirstChild)
      pieces.emplace_back(part, cell.Region);
    else
      for (int i = 0; i < 8; ++i)
        clip(domain.child(i), cell.FirstChild + i, tile, pieces);
  }

  bool periodic()
  {
    const auto&  count  = Source.Periods;
    const size_t copies = size_t(count[0]) * count[1] * count[2];
    if (copies <= 1)
      return false;
    const auto&  g = static_cast<const Geom_ImplicitGyroid&>(*Source.Functions[0].Field);
    const double p = g.Period();
    const Box    unit{gp_Pnt(), gp_Pnt(p, p, p)};
    // All supports are exactly the six walls of the integration domain.
    // Repeated periods have identical integrals, including for a translated
    // carrier, but the per-solid partition need not repeat.
    if (Regions.size() == 1)
    {
      check(Owners.Cells.size() == 1 && Owners.Cells.front().Region == 0,
            "periodic_material_region");
      Equations = 1;
      visit(unit, 0, -1, 0, copies);
      return true;
    }

    if (std::abs(g.IsoValue()) > std::sqrt(2.))
    {
      // The certified reflected patches are isometric, one closed sheet
      // per eligible quarter cube. Only split a common integral across
      // separate islands after every shell has passed its ownership audit.
      check(Regions.size() == 8 * copies && Out.Shells.size() == Regions.size(),
            "periodic_island_ownership");
      Congruent = true;
      Equations = 1;
      visit(unit, 0, -1, 0, copies);
      return true;
    }

    std::array<std::vector<double>, 3> grid;
    for (int a = 0; a < 3; ++a)
    {
      const double first = .5 * std::round(2 * (Source.Low.Coord(a + 1) / p));
      for (int i = 0; i <= count[a]; ++i)
      {
        const double x = (first + i) * p;
        if (std::fma(-(first + i), p, x) != 0.)
          return false; // Fall back to the full partition for inexact cuts.
        grid[a].push_back(x);
      }
    }
    Equations = 1;
    std::vector<size_t> weights(Regions.size());
    std::vector<Piece>  pieces;
    for (int i = 0; i < count[0]; ++i)
      for (int j = 0; j < count[1]; ++j)
        for (int k = 0; k < count[2]; ++k)
        {
          const Box tile{gp_Pnt(grid[0][i], grid[1][j], grid[2][k]),
                         gp_Pnt(grid[0][i + 1], grid[1][j + 1], grid[2][k + 1])};
          pieces.clear();
          clip(Owners.Domain, 0, tile, pieces);
          check(!pieces.empty(), "periodic_unassigned_tile");
          const int owner = pieces.front().second;
          if (owner >= 0 && std::all_of(pieces.begin(), pieces.end(), [&](const Piece& piece) {
                return piece.second == owner;
              }))
            ++weights[owner];
          else
            for (const auto& part : pieces)
              visit(part.first, 0, -1, part.second);
        }
    for (int r = 0; r < int(weights.size()); ++r)
      if (weights[r])
        visit(unit, 0, -1, r, weights[r]);
    return true;
  }

  void visit(const Box& box, int depth, int id, int region, size_t copies = 1)
  {
    charge();
    if (id >= 0)
    {
      const auto cell = Owners.Cells[id];
      if (cell.FirstChild)
      {
        for (int i = 0; i < 8; ++i)
          visit(box.child(i), depth + 1, cell.FirstChild + i, -1);
        return;
      }
      region = cell.Region;
    }
    // Integrate the whole domain, including every box certified as empty
    // by the shell partition. No winding decision may suppress a positive
    // analytical lower bound, or remove uncertainty from the global sum.
    auto amount = integrate(Source, box, Equations);
    // Scale both endpoints before prioritizing cells and testing the
    // absolute interval width requested for the entire model.
    amount.Low *= copies;
    amount.High *= copies;
    Total.add(amount, 1);
    if (region >= 0)
      Regions[region].add(amount, 1);
    else
      check(amount.Low == 0., "body_unassigned_material");
    if (amount.width() > 0. && depth < 24 && box.Low.Distance(box.High) > 32 * Source.Reserve)
      Queue.push({box, amount, region, depth, copies});
  }

  void run()
  {
    const auto domain = measure(Owners.Domain);
    Out.VolumeTolerance =
      Limits.VolumeTolerance > 0. ? Limits.VolumeTolerance : double(.01L * domain);
    check(std::isfinite(Out.VolumeTolerance) && Out.VolumeTolerance > 0.,
          "body_volume_tolerance",
          Trim::Status::Precision);
    if (!periodic())
      visit(Owners.Domain, 0, 0, -1);
    // Leave room for final outward rounding of all component intervals.
    while (Total.width() > .998L * Out.VolumeTolerance)
    {
      Work::Checkpoint();
      check(!Queue.empty(), "body_volume_resolution", Trim::Status::Unresolved);
      const auto cell = Queue.top();
      Queue.pop();
      Total.add(cell.Range, -1);
      if (cell.Region >= 0)
        Regions[cell.Region].add(cell.Range, -1);
      for (int i = 0; i < 8; ++i)
        visit(cell.Bounds.child(i), cell.Depth + 1, -1, cell.Region, cell.Copies);
    }

    if (Congruent)
    {
      const Amount part{Total.Low / Regions.size(), Total.High / Regions.size()};
      std::fill(Regions.begin(), Regions.end(), part);
    }
    long double       lower = 0., upper = 0.;
    const long double unit     = std::numeric_limits<long double>::epsilon();
    const auto        roundoff = (16384 * Eps + 64 * unit * Out.VolumeCells) * domain;
    for (size_t r = 0; r < Regions.size(); ++r)
    {
      auto&       solid    = Out.Solids[r];
      const auto& integral = Regions[r];
      // The strict interior ball also supplies positive volume for an
      // island much smaller than the absolute bulk integration tolerance.
      const double radius = solid.Clearance * .5;
      const double ball   = 4. * radius * radius * radius;
      solid.VolumeLower   = std::max(ball, double(integral.Low - roundoff));
      solid.VolumeUpper   = double(integral.High + roundoff);
      check(solid.VolumeLower > 0. && std::isfinite(solid.VolumeUpper)
              && solid.VolumeUpper >= solid.VolumeLower,
            "body_material_volume",
            Trim::Status::Precision);
      lower += solid.VolumeLower;
      upper += solid.VolumeUpper;
    }
    check(Total.Low - roundoff <= upper && lower <= Total.High + roundoff,
          "body_inconsistent_volume");
    Out.VolumeLower = std::nextafter(double(lower), 0.);
    Out.VolumeUpper = std::nextafter(double(std::max(upper, Total.High + roundoff)),
                                     std::numeric_limits<double>::infinity());
    check(Out.VolumeLower > 0. && std::isfinite(Out.VolumeUpper)
            && Out.VolumeUpper - Out.VolumeLower <= Out.VolumeTolerance,
          "body_volume_roundoff",
          Trim::Status::Precision);
  }
};
} // namespace

void material(const Construction&   data,
              const Body::Settings& limits,
              const Partition&      owners,
              Body::Result&         out)
{
  if (out.Solids.empty())
  {
    out.VolumeTolerance = limits.VolumeTolerance;
    return;
  }
  witnesses(data, limits, owners, out);
  Integrator(data.Source, limits, owners, out).run();
}
} // namespace BRepClass3d_Body
