// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#include "BRepClass3d_ImplicitTrimInternal.pxx"

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepClass3d_ImplicitBox.hxx>
#include <BRep_ImplicitSphereOps.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Geom_ImplicitDifferentialBounds.hxx>
#include <Geom_ImplicitGyroid.hxx>
#include <Geom_ImplicitSphere.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Precision.hxx>
#include <Standard_AbortiveTransaction.hxx>
#include <Standard_DomainError.hxx>
#include <Standard_NotImplemented.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <NCollection_IndexedMap.hxx>
#include <typeinfo>

namespace BRepClass3d_Trim
{
namespace
{
using ShapeMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;

void require(bool valid, const char* reason)
{
  if (!valid)
    throw Standard_NotImplemented(reason);
}

double extent(const gp_Pnt& p)
{
  return std::max({std::abs(p.X()), std::abs(p.Y()), std::abs(p.Z())});
}

struct Bounds
{
  gp_Pnt Low, High;
  bool   Empty = true;

  void add(const gp_Pnt& p)
  {
    for (int i = 1; i <= 3; ++i)
    {
      require(std::isfinite(p.Coord(i)), "Non-finite support extent");
      if (Empty || p.Coord(i) < Low.Coord(i))
        Low.SetCoord(i, p.Coord(i));
      if (Empty || p.Coord(i) > High.Coord(i))
        High.SetCoord(i, p.Coord(i));
    }
    Empty = false;
  }

  void disk(const gp_Pnt& center, double r, const gp_Dir& axis)
  {
    gp_Vec span;
    for (int i = 1; i <= 3; ++i)
      span.SetCoord(i, r * std::hypot(axis.Coord(i % 3 + 1), axis.Coord((i + 1) % 3 + 1)));
    add(center.Translated(-span));
    add(center.Translated(span));
  }

  // The maximum of a linear form over a spherical band occurs at a
  // radial extremum of the sphere or on the nearer limiting circle.
  void band(const gp_Pnt& center, double r, const gp_Dir& axis, double low, double high)
  {
    gp_Pnt first, last;
    for (int i = 1; i <= 3; ++i)
    {
      const auto maximum = [&](double axial) {
        const double z = std::clamp(axial * r, low, high);
        if (z == axial * r)
          return r;
        const double radial = std::hypot(axis.Coord(i % 3 + 1), axis.Coord((i + 1) % 3 + 1));
        return axial * z + radial * std::sqrt(std::max(0., (r - z) * (r + z)));
      };
      first.SetCoord(i, center.Coord(i) - maximum(-axis.Coord(i)));
      last.SetCoord(i, center.Coord(i) + maximum(axis.Coord(i)));
    }
    add(first);
    add(last);
  }
};

void readSurface(const TopoDS_Face& face, Support& s)
{
  require(!BRep_Tool::IsImplicit(face)
            && (face.Orientation() == TopAbs_FORWARD || face.Orientation() == TopAbs_REVERSED),
          "Expected an oriented conventional carrier face");
  BRepAdaptor_Surface adaptor(face);
  const bool          forward = face.Orientation() == TopAbs_FORWARD;
  int                 wires   = 0;
  for (TopoDS_Iterator it(face); it.More(); it.Next())
  {
    require(it.Value().ShapeType() == TopAbs_WIRE, "Unexpected carrier face child");
    ++wires;
  }
  require(wires == 1 || (wires > 1 && adaptor.GetType() == GeomAbs_Plane),
          "Only planar caps may contain through-hole wires");
  switch (adaptor.GetType())
  {
    case GeomAbs_Plane: {
      const auto  plane  = adaptor.Plane();
      const auto& frame  = plane.Position();
      auto        normal = frame.Direction();
      if (forward != frame.Direct())
        normal.Reverse();
      s.Frame = gp_Ax2(frame.Location(), normal, frame.XDirection());
      break;
    }
    case GeomAbs_Sphere: {
      const auto  sphere = adaptor.Sphere();
      const auto& frame  = sphere.Position();
      require(forward == frame.Direct(), "Inward sphere");
      s.Type   = Kind::Ball;
      s.Frame  = gp_Ax2(frame.Location(), frame.Direction(), frame.XDirection());
      s.Radius = sphere.Radius();
      break;
    }
    case GeomAbs_Cylinder:
    case GeomAbs_Cone: {
      const bool cone  = adaptor.GetType() == GeomAbs_Cone;
      const auto frame = cone ? adaptor.Cone().Position() : adaptor.Cylinder().Position();
      const bool inner = forward != frame.Direct();
      require(!cone || !inner, "Inward cone");
      s.Type   = inner ? Kind::Bore : Kind::Revolution;
      s.Frame  = gp_Ax2(frame.Location(), frame.Direction(), frame.XDirection());
      s.Radius = cone ? adaptor.Cone().RefRadius() : adaptor.Cylinder().Radius();
      s.Slope  = cone ? std::tan(adaptor.Cone().SemiAngle()) : 0;
      break;
    }
    default:
      throw Standard_NotImplemented("Carrier must be planar, spherical, cylindrical or conical");
  }
}

bool isRim(const TopoDS_Edge& edge, const std::vector<TopoDS_Edge>& rims)
{
  return std::any_of(rims.begin(), rims.end(), [&](const auto& rim) { return edge.IsSame(rim); });
}

void boundPolyhedron(const Input&                    input,
                     const ShapeMap&                 vertices,
                     const std::vector<TopoDS_Edge>& rims,
                     Bounds&                         world,
                     Bounds&                         local)
{
  require(vertices.Extent() >= 4 && input.Sources.size() >= 4 + rims.size() / 2,
          "Open planar carrier");
  for (TopExp_Explorer it(input.Solid, TopAbs_EDGE); it.More(); it.Next())
  {
    const auto& edge = TopoDS::Edge(it.Current());
    if (isRim(edge, rims))
      continue;
    require(!BRep_Tool::Degenerated(edge) && BRepAdaptor_Curve(edge).GetType() == GeomAbs_Line,
            "Expected straight polyhedron edges");
  }
  for (size_t i = 0; i < input.Sources.size(); ++i)
  {
    const auto& s = input.Supports[i];
    for (TopExp_Explorer it(input.Sources[i], TopAbs_VERTEX); it.More(); it.Next())
    {
      const auto p = BRep_Tool::Pnt(TopoDS::Vertex(it.Current()));
      require(std::abs(s.SignedBound(p))
                <= 2048 * Eps * (1 + extent(p) + extent(s.Frame.Location())),
              "Planar carrier vertex does not lie on its supporting plane");
    }
  }
  const auto inverse = input.FieldTransform.Inverted();
  for (int i = 1; i <= vertices.Extent(); ++i)
  {
    const gp_Pnt p = BRep_Tool::Pnt(TopoDS::Vertex(vertices(i)));
    world.add(p);
    local.add(p.Transformed(inverse));
    for (const auto& s : input.Supports)
    {
      if (s.Type == Kind::Bore)
        continue;
      const double d = gp_Vec(s.Frame.Location(), p).Dot(gp_Vec(s.Frame.Direction()));
      require(d <= 2048 * Eps * (1 + extent(p) + extent(s.Frame.Location())),
              "Expected a convex planar carrier");
    }
  }
}

// A convex sector is swept between two coaxial disk sectors. Along a
// generator every linear coordinate is affine, so extrema occur at an end.
// At an end they occur on its axis, an arc endpoint or a radial extremum.
void boundSector(const gp_Pnt&                      center,
                 double                             radius,
                 const gp_Dir&                      axis,
                 const std::vector<const Support*>& cuts,
                 const gp_Trsf&                     inverse,
                 Bounds&                            world,
                 Bounds&                            local)
{
  world.add(center);
  local.add(center.Transformed(inverse));
  for (int i = 1; i <= 3; ++i)
    for (double sign : {-1., 1.})
      for (bool localAxis : {false, true})
      {
        gp_Vec direction;
        direction.SetCoord(i, sign);
        if (localAxis)
          direction.Transform(inverse.Inverted());
        const auto v = gp_Vec(axis).Crossed(direction.Crossed(gp_Vec(axis)));
        if (v.Magnitude() == 0)
          continue;
        const auto p = center.Translated(v.Normalized() * radius);
        if (cuts[0]->Contains(p) && cuts[1]->Contains(p))
        {
          world.add(p);
          local.add(p.Transformed(inverse));
        }
      }
}

void boundRound(Input& input, const std::vector<TopoDS_Edge>& rims, Bounds& world, Bounds& local)
{
  const auto                  inverse   = input.FieldTransform.Inverted();
  auto&                       s         = input.Supports[size_t(input.OuterRound - 1)];
  const auto&                 side      = input.Sources[size_t(input.OuterRound - 1)];
  const auto                  origin    = s.Frame.Location();
  const auto                  axis      = s.Frame.Direction();
  const auto                  localAxis = axis.Transformed(inverse);
  const double                scale     = std::abs(inverse.ScaleFactor());
  const bool                  ball      = s.Type == Kind::Ball;
  const double                pi        = std::acos(-1.);
  const double                precision = 4096 * Eps * (1 + extent(origin) + s.Radius);
  std::vector<const Support*> cuts;
  std::vector<size_t>         caps;
  for (size_t i = 0; i < input.Sources.size(); ++i)
  {
    const auto& plane = input.Supports[i];
    if (plane.Type != Kind::Plane)
      continue;
    const auto normal = plane.Frame.Direction();
    if (normal.IsParallel(axis, 4096 * Eps))
    {
      caps.push_back(i);
      continue;
    }
    require(!ball && std::abs(normal.Dot(axis)) <= 4096 * Eps
              && std::abs(plane.SignedBound(origin)) <= precision,
            "Expected an axial end cap or a radial cut through the axis");
    cuts.push_back(&plane);
  }
  require(ball ? (caps.size() <= 2 && s.Radius > precision) : caps.size() == 2,
          "Expected a sphere, spherical segment or two revolution end caps");
  require(cuts.empty() || cuts.size() == 2, "Incomplete angular sector");
  const bool sector = !cuts.empty();
  double     sweep  = 2 * pi;
  if (sector)
  {
    require(rims.empty(), "Angular sectors with bores are unsupported");
    sweep = pi - cuts[0]->Frame.Direction().Angle(cuts[1]->Frame.Direction());
    require(sweep > 1.e-10 && sweep < pi - 1.e-10, "Expected a strictly convex sector");
    for (size_t i = 0; i < input.Sources.size(); ++i)
    {
      const auto& support = input.Supports[i];
      for (TopExp_Explorer it(input.Sources[i], TopAbs_VERTEX); it.More(); it.Next())
      {
        const auto   p       = BRep_Tool::Pnt(TopoDS::Vertex(it.Current()));
        const double reserve = precision + 4096 * Eps * extent(p);
        require(std::abs(support.SignedBound(p)) <= reserve, "Sector vertex off its support");
        for (const auto& bound : input.Supports)
          require(bound.Contains(p, reserve), "Expected a convex revolution sector");
        world.add(p);
        local.add(p.Transformed(inverse));
      }
      if (std::find(cuts.begin(), cuts.end(), &support) == cuts.end())
        continue;
      int lines = 0;
      for (TopExp_Explorer it(input.Sources[i], TopAbs_EDGE); it.More(); it.Next())
      {
        require(BRepAdaptor_Curve(TopoDS::Edge(it.Current())).GetType() == GeomAbs_Line,
                "Nonlinear radial cut");
        ++lines;
      }
      require(lines == 4, "Expected a quadrilateral radial cut");
    }
  }

  double low = -s.Radius, high = s.Radius;
  int    found = 0;
  for (size_t i : caps)
  {
    const auto&  plane  = input.Supports[i];
    const auto   normal = plane.Frame.Direction();
    const double height = gp_Vec(origin, plane.Frame.Location()).Dot(gp_Vec(axis));
    const auto   center = origin.Translated(gp_Vec(axis) * height);
    require(!ball || std::abs(height) < s.Radius, "Singular spherical end cap");
    const double r =
      ball ? std::sqrt((s.Radius - height) * (s.Radius + height)) : s.Radius + s.Slope * height;
    const double reserve = precision + 4096 * Eps * (std::abs(height) + std::abs(r));
    require(r > reserve, "Mismatched or singular end cap");
    int lines = 0, arcs = 0;
    for (TopExp_Explorer it(input.Sources[i], TopAbs_EDGE); it.More(); it.Next())
    {
      const auto& edge = TopoDS::Edge(it.Current());
      if (isRim(edge, rims))
        continue;
      const BRepAdaptor_Curve curve(edge);
      if (curve.GetType() == GeomAbs_Line)
      {
        ++lines;
        continue;
      }
      require(curve.GetType() == GeomAbs_Circle && BRep_Tool::IsClosed(edge) != sector
                && std::abs(curve.LastParameter() - curve.FirstParameter() - sweep) < 1.e-10,
              "Invalid circular end cap");
      const auto circle = curve.Circle();
      require(circle.Axis().Direction().IsParallel(axis, 4096 * Eps)
                && center.Distance(circle.Location()) <= reserve
                && std::abs(circle.Radius() - r) <= reserve,
              "Inconsistent cap and side");
      ++arcs;
    }
    require(arcs == 1 && lines == (sector ? 2 : 0), "Extra edges on circular end cap");
    if (sector)
      boundSector(center, r, axis, cuts, inverse, world, local);
    else if (!ball)
    {
      world.disk(center, r, axis);
      local.disk(center.Transformed(inverse), r * scale, localAxis);
    }
    const int flag = normal.Dot(axis) < 0 ? 1 : 2;
    require(!(found & flag), "Cap normals do not bound an axial interval");
    found |= flag;
    if (flag == 1)
      low = height;
    else
      high = height;
  }
  require(high > low, "Invalid oriented end caps");
  int seams = 0, poles = 0, rings = 0, lines = 0;
  for (TopExp_Explorer it(side, TopAbs_EDGE); it.More(); it.Next())
  {
    const auto& edge = TopoDS::Edge(it.Current());
    if (BRep_Tool::Degenerated(edge))
      ++poles;
    else if (BRep_Tool::IsClosed(edge, side))
      ++seams;
    else if (BRepAdaptor_Curve(edge).GetType() == GeomAbs_Circle)
      ++rings;
    else
    {
      require(BRepAdaptor_Curve(edge).GetType() == GeomAbs_Line, "Unexpected revolution boundary");
      ++lines;
    }
  }
  require(rings == int(caps.size()) && poles == 2 - rings && seams == (sector ? 0 : 2)
            && lines == (sector ? 2 : 0),
          "Incomplete revolution side");
  if (ball)
  {
    world.band(origin, s.Radius, axis, low, high);
    local.band(origin.Transformed(inverse), s.Radius * scale, localAxis, low * scale, high * scale);
    return;
  }
  // Move the reference section to the mid-plane, including cones whose
  // original reference circle had zero radius at a remote apex.
  const double mid = low + (high - low) * .5;
  s.Frame.SetLocation(origin.Translated(gp_Vec(axis) * mid));
  s.Radius += s.Slope * mid;
}

// Four active equations at one exact F=0 box corner are necessarily
// dependent. Only admit the known lattice/monotone case. At a uniform
// cone the field has a point contact but no 2-D sheet in this neighborhood.
void prepareCorners(Input& input, const ShapeMap& vertices, double tolerance)
{
  if (input.OuterRound >= 0 || input.Sources.size() < 6
      || size_t(vertices.Extent()) != 8 + 2 * (input.Sources.size() - 6))
    return;
  for (int i = 1; i <= 3; ++i)
    for (int j = 1; j <= 4; ++j)
      if (input.FieldTransform.Value(i, j) != (i == j ? 1. : 0.))
        return;
  int planes = 0;
  for (const auto& s : input.Supports)
  {
    if (s.Type == Kind::Bore)
      continue;
    const auto& n = s.Frame.Direction();
    for (int i = 1; i <= 3; ++i)
    {
      if (n.Coord(i) == 0.)
        continue;
      if (std::abs(n.Coord(i)) != 1.)
        return;
      const bool upper = n.Coord(i) > 0;
      if (s.Frame.Location().Coord(i) != (upper ? input.High : input.Low).Coord(i))
        return;
      planes |= 1 << (2 * (i - 1) + int(upper));
    }
  }
  if (planes != 63)
    return;
  const auto& eq    = input.Functions.front();
  const auto& field = static_cast<const Geom_ImplicitGyroid&>(*eq.Field);
  // Only an unperforated axial box with exact full periods on all
  // three axes has matching opposing sections. Never round a sliver
  // away. LatticeJet also bounds the integer indices and phase error.
  std::array<int, 3> periods{};
  double             cornerValue;
  gp_Vec             derivative;
  const double       level = std::abs(field.IsoValue());
  // Very small corner islands and nearly tangent edge roots need the
  // adaptive solver. On a box edge |dF/dphase| = sqrt(1-level^2).
  const bool isolated = level > std::sqrt(2.) + .005 && level < 1.5 - .005;
  if (input.Sources.size() == 6
      && (level == 0. || (level >= 1.e-5 && level * level <= .75) || isolated)
      && field.LatticeJet(input.Low, cornerValue, derivative)
      && field.LatticeJet(input.High, cornerValue, derivative))
  {
    for (int i = 0; i < 3; ++i)
    {
      const double a = std::round(4 * (input.Low.Coord(i + 1) / field.Period()));
      const double b = std::round(4 * (input.High.Coord(i + 1) / field.Period()));
      if (b <= a || int(a) % 2 != 0 || int(b - a) % 4 != 0)
      {
        periods = {};
        break;
      }
      periods[i] = int(b - a) / 4;
    }
  }
  if (field.IsoValue() != 0. && periods[0])
  {
    input.Periods = periods;
    return;
  }
  TopoDS_Face local;
  BRep_Builder()
    .MakeImplicitFace(local, eq.Field, input.Low, input.High, TopLoc_Location(), tolerance);
  using Box        = BRepClass3d_ImplicitBox;
  const auto model = Box::CheckCornerGerms(local, tolerance);
  if (!model.Resolved || model.ExactZeroCount == 0)
    return;
  for (const auto& germ : model.Corners)
  {
    if (!germ.ExactZero)
      continue;
    Corner c;
    c.Anchor     = germ.Anchor;
    double value = 0;
    check(field.LatticeJet(c.Anchor, value, c.Gradient) && value == 0., "unsupported_lattice_jet");
    c.Gradient *= eq.Factor;
    c.Isolated = germ.Kind != Box::CornerKind::SplitCone;
    c.Retained = !c.Isolated || (germ.Kind == Box::CornerKind::NegativeCone) == input.Negative;
    for (int i = 1; i <= vertices.Extent(); ++i)
    {
      const auto& v = TopoDS::Vertex(vertices(i));
      if (BRep_Tool::Pnt(v).IsEqual(c.Anchor, 0.))
        c.Source = v;
    }
    check(!c.Source.IsNull(), "noncanonical_box_corner");
    // Interpolate the exact jet in a small ball and taper it to the field
    // over a second radius. Bound the total change using Taylor's theorem.
    c.Radius = std::min(germ.Radius * .5, std::sqrt(.0005 * tolerance / eq.Hessian));
    check(c.Radius > input.Reserve * 64, "corner_precision", Trim::Status::Precision);
    input.CornerShift =
      std::max(input.CornerShift, 2 * eq.Hessian * c.Radius * c.Radius + 4 * eq.Error);
    if (c.Isolated)
      input.Exclusions.push_back({germ.Minimum, germ.Maximum});
    input.Corners.push_back(c);
  }

  if (input.Corners.size() == 8)
    input.Periods = periods;
}

// Reuse the dyadic contact predicate on original sphere data. The carrier
// support returned by the world adaptor may already contain rounding from
// its placement, so retain the original local sphere and location here.
void sphereContact(Input& input, const BRep_TImplicitFace& data, double tolerance)
{
  if (input.Sources.size() != 1 || input.Supports[0].Type != Kind::Ball)
  {
    sphereSupportContacts(input, tolerance);
    return;
  }
  using Ops           = BRep_ImplicitSphereOps;
  using Active        = Input::Restriction;
  const auto complete = [&](const occ::handle<Geom_ImplicitSphere>& ball,
                            const TopLoc_Location&                  placement) {
    const auto&  c = ball->Center();
    const double r = ball->Radius();
    const gp_Vec extent(r, r, r);
    TopoDS_Face  face;
    BRep_Builder().MakeImplicitFace(face,
                                    ball,
                                    c.Translated(-extent),
                                    c.Translated(extent),
                                    placement,
                                    tolerance);
    return face;
  };
  TopLoc_Location location;
  const auto      surface = BRep_Tool::Surface(input.Sources[0], location);
  const auto      sphere  = GeomAdaptor_Surface(surface).Sphere();
  const auto      carrier =
    complete(new Geom_ImplicitSphere(sphere.Location(), sphere.Radius()), location);
  const auto field = complete(occ::down_cast<Geom_ImplicitSphere>(data.Field()),
                              input.Field.Location() * data.Location());
  const auto kind  = Ops::ClassifyContact(carrier, field);
  check(kind != Ops::Contact::Coincident,
        "coincident_spherical_supports",
        Trim::Status::Unresolved);
  check(kind != Ops::Contact::Ambiguous, "ambiguous_sphere_contact", Trim::Status::Unresolved);
  if (kind != Ops::Contact::ExternalTangent && kind != Ops::Contact::InternalTangent)
    return;

  if (kind == Ops::Contact::ExternalTangent)
    input.Active = input.Negative ? Active::Empty : Active::CarrierOnly;
  else if (input.Supports[0].Radius < input.Functions[0].Surface.Radius)
    input.Active = input.Negative ? Active::CarrierOnly : Active::Empty;
  else
  {
    // Cutting a smaller internally tangent sphere produces a pinched
    // cavity. No manifold trim graph represents that boundary.
    check(input.Negative, "nonmanifold_tangent_cavity", Trim::Status::Unresolved);
    input.Active = Active::FieldOnly;
  }
  const auto op = input.Negative ? Ops::Operation::Common : Ops::Operation::Cut;
  input.Contacts.push_back({Ops::TangentBoolean(carrier, field, op).ContactPoint, 0});
}

// 2|ab| <= a^2+b^2 bounds the unshifted gyroid by 3/2. Equality
// requires |sin|=|cos| on all three axes and the corresponding signs
// below. Every zero is isolated, so the regularized material is either
// the whole carrier or empty. Preserve each supported contact separately.
void gyroidExtrema(Input&                     input,
                   const Bounds&              local,
                   const Geom_ImplicitGyroid& gyroid,
                   const Trim::Settings&      limits)
{
  if (std::abs(gyroid.IsoValue()) != 1.5)
    return;
  const int sign = gyroid.IsoValue() > 0 ? 1 : -1;
  input.Active =
    ((sign > 0) == input.Negative) ? Input::Restriction::CarrierOnly : Input::Restriction::Empty;
  const double step  = gyroid.Period() * .25;
  const double scale = std::abs(input.FieldTransform.ScaleFactor());
  check(step * scale > 64 * input.Reserve, "extremum_precision", Trim::Status::Precision);
  std::array<long long, 3> low, high;
  size_t                   count = 1;
  for (int j = 0; j < 3; ++j)
  {
    const double a = local.Low.Coord(j + 1) / step;
    const double b = local.High.Coord(j + 1) / step;
    check(std::max(std::abs(a), std::abs(b)) < 1.e12, "extremum_index", Trim::Status::Precision);
    low[j]             = static_cast<long long>(std::floor(a)) - 1;
    high[j]            = static_cast<long long>(std::ceil(b)) + 1;
    const size_t width = size_t(high[j] - low[j] + 1);
    check(width <= limits.MaximumCells / count, "extremum_budget", Trim::Status::Budget);
    count *= width;
  }
  constexpr int sine[4] = {1, 1, -1, -1}, cosine[4] = {1, -1, -1, 1};
  const auto    phase = [](long long v) { return int((v % 4 + 4) % 4); };
  for (auto i = low[0]; i <= high[0]; ++i)
    for (auto j = low[1]; j <= high[1]; ++j)
      for (auto k = low[2]; k <= high[2]; ++k)
      {
        Work::Checkpoint();
        const int x = phase(i), y = phase(j), z = phase(k);
        if (sine[x] * cosine[y] != sign || sine[y] * cosine[z] != sign
            || sine[z] * cosine[x] != sign)
          continue;
        const auto position = [&](long long n) { return (double(n) + .5) * step; };
        gp_Pnt     point(position(i), position(j), position(k));
        point.Transform(input.FieldTransform);
        double margin = -std::numeric_limits<double>::infinity();
        for (const auto& support : input.Supports)
          margin = std::max(margin, support.SignedBound(point));
        if (margin > 8 * input.Reserve)
          continue;
        check(margin < -8 * input.Reserve, "extremum_on_carrier", Trim::Status::Unresolved);
        check(input.Contacts.size() < std::min<size_t>(limits.MaximumCoverCells, 65536),
              "extremum_storage_budget",
              Trim::Status::Budget);
        TopoDS_Vertex vertex;
        BRep_Builder().MakeVertex(vertex, point, std::max(Precision::Confusion(), input.Reserve));
        input.Contacts.push_back({vertex});
      }
}

Equation supportEquation(const Support& surface, double reserve, double span)
{
  Equation eq;
  eq.Surface = surface;
  if (surface.Type != Kind::Plane)
    eq.Hessian = std::max(1., surface.Slope * surface.Slope) / surface.Radius;
  eq.Error         = reserve * (1 + eq.Hessian * span + std::abs(surface.Slope));
  eq.GradientError = 1024 * Eps * (1 + eq.Hessian * span) + eq.Hessian * reserve;
  return eq;
}
} // namespace

double Equation::Value(const gp_Pnt& p) const
{
  if (Field)
    return Factor * Field->Value(p.Transformed(Inverse));
  const gp_Vec v(Surface.Frame.Location(), p);
  const double z = v.Dot(gp_Vec(Surface.Frame.Direction()));
  if (Surface.Type == Kind::Plane)
    return z;
  const double radius = Surface.Radius;
  if (Surface.Type == Kind::Ball)
    return Factor * (v.SquareMagnitude() - radius * radius) / (2 * radius);
  const double r = radius + Surface.Slope * z;
  const double x = v.Dot(gp_Vec(Surface.Frame.XDirection()));
  const double y = v.Dot(gp_Vec(Surface.Frame.YDirection()));
  return (x * x + y * y - r * r) / (Surface.Type == Kind::Bore ? -2 * radius : 2 * radius);
}

gp_Vec Equation::Gradient(const gp_Pnt& p) const
{
  if (Field)
  {
    const auto g = Field->Gradient(p.Transformed(Inverse));
    return g.Transformed(Inverse.Inverted())
           * (Factor * Inverse.ScaleFactor() * Inverse.ScaleFactor());
  }
  const gp_Vec v(Surface.Frame.Location(), p), n(Surface.Frame.Direction());
  if (Surface.Type == Kind::Plane)
    return n;
  if (Surface.Type == Kind::Ball)
    return v * (Factor / Surface.Radius);
  const double z      = v.Dot(n);
  const auto   radial = v - n * (z + Surface.Slope * (Surface.Radius + Surface.Slope * z));
  return radial / (Surface.Type == Kind::Bore ? -Surface.Radius : Surface.Radius);
}

Input read(const TopoDS_Face&    field,
           const TopoDS_Solid&   solid,
           bool                  negative,
           const Trim::Settings& settings)
{
  const double tolerance = settings.Tolerance;
  const auto   data      = occ::down_cast<BRep_TImplicitFace>(field.TShape());
  require(!data.IsNull() && typeid(*data) == typeid(BRep_TImplicitFace)
            && data->ExcludedDomains().empty() && field.Orientation() == TopAbs_FORWARD
            && !TopoDS_Iterator(field).More(),
          "Expected an unrestricted forward field");
  require(solid.Orientation() == TopAbs_FORWARD, "Expected a forward conventional solid");
  TopoDS_Iterator shell(solid);
  require(shell.More() && shell.Value().ShapeType() == TopAbs_SHELL
            && BRep_Tool::IsClosed(shell.Value()),
          "Expected a closed carrier shell");
  shell.Next();
  require(!shell.More(), "Expected a single carrier shell");
  Input input;
  input.Field          = field;
  input.Solid          = solid;
  input.Negative       = negative;
  input.FieldTransform = (field.Location() * data->Location()).Transformation();
  const double scale   = std::abs(input.FieldTransform.ScaleFactor());
  require(std::isfinite(scale) && scale > 0, "Invalid source placement scale");
  ShapeMap vertices;
  TopExp::MapShapes(solid, TopAbs_VERTEX, vertices);
  for (TopExp_Explorer it(solid, TopAbs_FACE); it.More(); it.Next())
  {
    Work::Checkpoint();
    const auto& face = TopoDS::Face(it.Current());
    Support     s;
    readSurface(face, s);
    input.Sources.push_back(face);
    input.Supports.push_back(s);
    if (s.Type != Kind::Plane && s.Type != Kind::Bore)
    {
      require(input.OuterRound < 0, "Multiple outer curved supports in carrier");
      input.OuterRound = int(input.Sources.size());
    }
    require(input.Sources.size() <= 64, "Too many carrier supports");
  }
  for (auto type : {TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX})
    check(BRep_Tool::MaxTolerance(solid, type) <= tolerance,
          "carrier_tolerance_exceeds_target",
          Trim::Status::Precision);
  require(!input.Sources.empty()
            && BRepCheck_Analyzer(BRepBuilderAPI_Copy(solid).Shape()).IsValid(),
          "Invalid conventional carrier");
  Bounds     world, local;
  const auto rims = boreRims(input);
  if (input.OuterRound < 0)
    boundPolyhedron(input, vertices, rims, world, local);
  else
    boundRound(input, rims, world, local);
  input.Low              = world.Low;
  input.High             = world.High;
  const double span      = world.High.Distance(world.Low);
  double       magnitude = 1
                           + std::max({extent(world.Low),
                                       extent(world.High),
                                       extent(local.Low) * scale,
                                       extent(local.High) * scale});
  for (const auto& support : input.Supports)
    magnitude = std::max(magnitude, 1 + extent(support.Frame.Location()));
  input.Reserve = 4096 * Eps * magnitude;
  check(std::isfinite(span) && span > 0 && input.Reserve < tolerance / 4096,
        "coordinate_precision",
        Trim::Status::Precision);
  for (int i = 1; i <= 3; ++i)
    require(local.Low.Coord(i) >= data->Minimum().Coord(i)
              && local.High.Coord(i) <= data->Maximum().Coord(i),
            "Carrier leaves the field's computational domain");

  Equation    eq;
  const auto& math = *data->Field();
  if (typeid(math) == typeid(Geom_ImplicitSphere))
  {
    const auto& ball = static_cast<const Geom_ImplicitSphere&>(math);
    Support     s;
    s.Type = Kind::Ball;
    s.Frame.SetLocation(ball.Center().Transformed(input.FieldTransform));
    s.Radius  = ball.Radius() * scale;
    eq        = supportEquation(s,
                                input.Reserve,
                                3 * span + s.Radius + s.Frame.Location().Distance(world.Low));
    eq.Factor = negative ? 1 : -1;
  }
  else
  {
    eq.Field             = data->Field();
    eq.Inverse           = input.FieldTransform.Inverted();
    double       hessian = 0, error = 0, gradientError = 0;
    const double lipschitz = math.LipschitzBound();
    if (typeid(math) == typeid(Geom_ImplicitGyroid))
    {
      const auto&  gyroid = static_cast<const Geom_ImplicitGyroid&>(math);
      const double k      = 2 * std::acos(-1.) / gyroid.Period();
      // In phase coordinates the absolute x-row sum of the Hessian is
      // at most |sx*cy| + |cx*sy| + |sx*cz| + |cx*sz|. Each pair is a
      // dot product of unit vectors after taking absolute values. The
      // other rows are cyclic permutations. Symmetry gives ||H||2 <=
      // ||H||infinity <= 2*k^2, attained at phase (pi/4, pi/4, pi/4).
      hessian       = (2 + 64 * Eps) * k * k;
      error         = 2048 * Eps * (1 + std::abs(gyroid.IsoValue()));
      gradientError = 2048 * Eps * k;
    }
    else if (const auto* bounds = dynamic_cast<const Geom_ImplicitDifferentialBounds*>(&math))
    {
      hessian       = bounds->HessianNormBound();
      error         = bounds->ValueRoundoffBound();
      gradientError = bounds->GradientRoundoffBound();
    }
    else
      throw Standard_NotImplemented("Field needs global differential bounds for native clipping");
    require(std::isfinite(lipschitz) && lipschitz > 0 && std::isfinite(hessian) && hessian >= 0
              && std::isfinite(error) && error >= 0 && std::isfinite(gradientError)
              && gradientError >= 0,
            "Invalid differential bounds");
    // Normalize to world length before comparing different equations.
    eq.Factor        = (negative ? 1 : -1) * scale / lipschitz;
    eq.Hessian       = hessian / (lipschitz * scale);
    eq.Error         = error * std::abs(eq.Factor) + input.Reserve;
    eq.GradientError = gradientError / lipschitz + input.Reserve * eq.Hessian + 2048 * Eps;
  }
  input.Functions.push_back(eq);
  for (const auto& s : input.Supports)
    input.Functions.push_back(supportEquation(s, input.Reserve, 3 * span));
  if (settings.RegularizeAnalyticContacts)
  {
    if (typeid(math) == typeid(Geom_ImplicitSphere))
      sphereContact(input, *data, tolerance);
    if (typeid(math) == typeid(Geom_ImplicitGyroid))
      gyroidExtrema(input, local, static_cast<const Geom_ImplicitGyroid&>(math), settings);
  }
  if (input.Active == Input::Restriction::Both && settings.RegularizeLatticeCorners
      && typeid(math) == typeid(Geom_ImplicitGyroid))
    prepareCorners(input, vertices, tolerance);

  input.ChartStarts.resize(input.Count(), -1);
  for (int id = 1; id < input.Count(); ++id)
  {
    // Split only the parameter charts of each curved support. No cut plane
    // removes any material. Four sectors avoid periodic seams and poles.
    const auto& s = input.Supports[size_t(id - 1)];
    if (s.Type == Kind::Plane)
      continue;
    input.ChartStarts[id] = int(input.Functions.size());
    const auto&  f        = s.Frame;
    const double angle    = .347621;
    auto         x        = f.XDirection().Rotated(f.Axis(), angle);
    auto         y        = f.YDirection().Rotated(f.Axis(), angle);
    if (s.Type == Kind::Ball)
      y.Rotate(gp_Ax1(f.Location(), x), .419857);
    for (auto axis : {x, y})
    {
      Support cut;
      cut.Frame = gp_Ax2(f.Location(), axis);
      input.Functions.push_back(supportEquation(cut, input.Reserve, span));
    }
  }
  for (const auto& e : input.Functions)
    check(std::isfinite(e.Hessian) && std::isfinite(e.Factor) && std::isfinite(e.GradientError)
            && std::isfinite(e.Error) && e.Error < tolerance / 4096,
          "field_precision",
          Trim::Status::Precision);
  return input;
}

// Solve in a common rigid frame whenever both inputs carry exactly the
// same placement. In particular an exact lattice corner must stay exact
// after moving an assembly. Never infer coincidence from a distance test.
namespace
{
bool sharedFrame(const TopoDS_Face& field, const TopoDS_Solid& solid)
{
  const auto& location = solid.Location();
  if (location.IsIdentity() || field.Location().IsIdentity())
    return false;
  const auto& a = location.Transformation();
  const auto& b = field.Location().Transformation();
  if (std::abs(a.ScaleFactor() - 1.) > 64 * Eps || std::abs(b.ScaleFactor() - 1.) > 64 * Eps)
    return false;
  for (int i = 1; i <= 3; ++i)
    for (int j = 1; j <= 4; ++j)
      if (a.Value(i, j) != b.Value(i, j))
        return false;
  return true;
}

void placeResult(const Input&           local,
                 const TopoDS_Face&     field,
                 const TopLoc_Location& location,
                 double                 allowance,
                 Trim::Result&          out)
{
  // Use one location datum for every incident shape. Re-key history by the
  // *original* input identities, even if the two locations are distinct
  // datums representing the same exact matrix.
  occ::handle<BRepTools_History> placed = new BRepTools_History;
  const auto transfer = [&](const TopoDS_Shape& key, const TopoDS_Shape& original) {
    Work::Checkpoint();
    for (const auto& shape : out.History->Generated(key))
      placed->AddGenerated(original, shape.Moved(location));
    for (const auto& shape : out.History->Modified(key))
      placed->AddModified(original, shape.Moved(location));
    if (out.History->IsRemoved(key))
      placed->Remove(original);
  };
  transfer(local.Field, field);
  ShapeMap shapes;
  for (auto type : {TopAbs_SOLID, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX})
    TopExp::MapShapes(local.Solid, type, shapes);
  for (int i = 1; i <= shapes.Extent(); ++i)
    transfer(shapes(i), shapes(i).Moved(location));

  out.History = placed;
  out.Boundary.Move(location);
  for (auto& f : out.Faces)
    f.Move(location);
  for (auto& e : out.Edges)
    e.Move(location);
  for (auto& v : out.Vertices)
    v.Move(location);
  for (auto& p : out.PointContacts)
    p.Move(location);
  for (auto& e : out.CurveContacts)
    e.Move(location);
  const auto& transform = location.Transformation();
  for (auto& p : out.Preview.Nodes)
  {
    Work::Checkpoint();
    p.Transform(transform);
  }
  for (auto& normals : out.Preview.Normals)
  {
    Work::Checkpoint();
    for (auto& n : normals)
      n.Transform(transform);
  }
  if (!out.Faces.empty())
  {
    out.CurveBound += allowance;
    out.SurfaceBound += allowance;
    out.TransportBound += allowance;
  }
}
} // namespace
} // namespace BRepClass3d_Trim

// Store only the equations, placement and certified extent. No reference
// triangulation, mutable source topology or parameter charts are consulted.
struct BRepClass3d_ImplicitTrim::Classifier
{
  using Equation = BRepClass3d_Trim::Equation;
  std::vector<Equation>                  Functions;
  std::vector<std::pair<gp_Pnt, double>> ExcludedContacts;
  gp_Pnt                                 Low, High;
  gp_Trsf                                WorldToLocal;
  double                                 Reserve;
  bool                                   Empty;

  Classifier(const BRepClass3d_Trim::Input& input,
             bool                           empty,
             const gp_Trsf&                 inverse,
             double                         allowance)
      : Low(input.Low),
        High(input.High),
        WorldToLocal(inverse),
        Reserve(input.Reserve + allowance),
        Empty(empty)
  {
    for (int index = 0; index < input.Count(); ++index)
      if (!input.ignored(index))
        Functions.push_back(input.Functions[index]);
    // At an isolated exterior corner a whole one-sided ball contains no
    // material. Bound it by the radius of monotonicity of every coordinate.
    const auto& eq = Functions.front();
    for (const auto& c : input.Corners)
      if (c.Isolated && !c.Retained)
      {
        const auto&  g     = c.Gradient;
        const double lower = std::min({std::abs(g.X()), std::abs(g.Y()), std::abs(g.Z())});
        ExcludedContacts.emplace_back(c.Anchor, .9 * (lower - eq.GradientError) / eq.Hessian);
      }
  }

  // All sign tests use a lower bound in model units. A value within the
  // tolerance band need not be near any zero, especially near a critical point.
  static double bound(const Equation& e, const gp_Pnt& p)
  {
    return e.Field ? e.Value(p) : e.Factor * e.Surface.SignedBound(p);
  }

  static gp_Vec derivative(const Equation& e, const gp_Pnt& p)
  {
    using Kind = BRepClass3d_Trim::Kind;
    if (e.Field || e.Surface.Type == Kind::Plane)
      return e.Gradient(p);
    const auto&  s = e.Surface;
    const gp_Vec v(s.Frame.Location(), p), n(s.Frame.Direction());
    const gp_Vec radial = s.Type == Kind::Ball ? v : v - n * v.Dot(n);
    const double length = radial.Magnitude();
    const auto   u      = length > 0 ? radial / length : gp_Vec(s.Frame.XDirection());
    const double sign   = s.Type == Kind::Bore ? -1. : 1.;
    return (u - n * s.Slope) * (sign * e.Factor / std::hypot(1., s.Slope));
  }

  // The zero-tolerance query subtracts one reserve from the normalized
  // function value and another from the distance bound. Leave a further
  // reserve for roundoff so a returned world-space witness remains strict
  // even when a plane is the only active support.
  double witnessMargin(const Equation& e) const { return e.Error + 3 * Reserve; }

  TopAbs_State strictState(const gp_Pnt& p) const
  {
    bool inside = true;
    for (const auto& e : Functions)
    {
      const double v = bound(e, p);
      if (!std::isfinite(v))
        return TopAbs_UNKNOWN;
      const double error = witnessMargin(e);
      if (v > error)
        return TopAbs_OUT;
      if (v >= -error)
        inside = false;
    }
    return inside ? TopAbs_IN : TopAbs_UNKNOWN;
  }

  // At an acute intersection, alternating single-plane projections can
  // move almost parallel to the edge for many iterations. Solve the active
  // linearized constraints together. This only proposes a witness. Accept
  // it after checking the actual nonlinear inequalities and distance.
  bool jointInterior(const gp_Pnt& p, double radius, gp_Pnt& witness) const
  {
    std::array<gp_Vec, 3> basis;
    size_t                count = 0;
    gp_Vec                delta(0., 0., 0.);
    for (const auto& e : Functions)
    {
      const double v = bound(e, p), error = witnessMargin(e);
      if (v < -error)
        continue;
      if (count == basis.size())
        return false;
      const auto g         = derivative(e, p);
      auto       direction = g;
      for (size_t j = 0; j < count; ++j)
        direction -= basis[j] * direction.Dot(basis[j]);
      const double length = direction.Magnitude();
      if (!(length > 4096 * BRepClass3d_Trim::Eps * g.Magnitude()) || !std::isfinite(length))
        return false;
      direction /= length;
      basis[count++] = direction;
      delta -= direction * ((v + 32 * error + g.Dot(delta)) / length);
      if (!(delta.Magnitude() < radius))
        return false;
    }
    if (count < 2)
      return false;
    const gp_Pnt candidate = p.Translated(delta);
    if (!(candidate.Distance(p) < radius) || strictState(candidate) != TopAbs_IN)
      return false;
    witness = candidate;
    return true;
  }

  PointQuery bracket(const gp_Pnt& world, double tol, gp_Pnt in, gp_Pnt out) const
  {
    // At an exact midpoint zero, try the two quarter points. Discard an
    // interval only with a strict witness of the retained or removed side.
    for (int step = 0; step < 64 && in.Distance(out) > tol / 512; ++step)
    {
      BRepClass3d_Trim::Work::Checkpoint();
      bool moved = false;
      for (double t : {.5, .25, .75})
      {
        const auto candidate = in.Translated(gp_Vec(in, out) * t);
        const auto side      = strictState(candidate);
        if (side == TopAbs_UNKNOWN)
          continue;
        (side == TopAbs_IN ? in : out) = candidate;
        moved                          = true;
        break;
      }
      if (!moved)
        break;
    }
    PointQuery query;
    const auto placement      = WorldToLocal.Inverted();
    query.Inside              = in.Transformed(placement);
    query.Outside             = out.Transformed(placement);
    query.WitnessBracketWidth = query.Inside.Distance(query.Outside) + 2 * Reserve;
    query.WitnessDistanceUpperBound =
      std::max(world.Distance(query.Inside), world.Distance(query.Outside)) + Reserve;
    if (!(query.WitnessBracketWidth <= tol / 256 && query.WitnessDistanceUpperBound <= tol))
      return {};
    if (strictState(query.Inside.Transformed(WorldToLocal)) != TopAbs_IN
        || strictState(query.Outside.Transformed(WorldToLocal)) != TopAbs_OUT)
      return {};
    query.State = TopAbs_ON;
    return query;
  }

  // A full-radius step can skip a narrow layer or hit the next sheet.
  // At a possible zero, first try a short step in each normal direction
  // just past the sign uncertainty. This is a proposal only. Require
  // strict feasibility of all inequalities and the usual witness width.
  PointQuery normalPair(const gp_Pnt& world, double tol, const gp_Pnt& p, double radius) const
  {
    for (const auto& e : Functions)
    {
      const double v = bound(e, p), error = witnessMargin(e);
      if (std::abs(v) > error)
        continue;
      const auto g      = derivative(e, p);
      const auto length = g.Magnitude();
      if (!(length > 0) || !std::isfinite(length))
        continue;
      const auto offset = 1.5 * error;
      if (offset + std::abs(v) >= radius * length)
        continue;
      const auto n = g / length;
      const auto a = p.Translated(n * ((-offset - v) / length));
      const auto b = p.Translated(n * ((offset - v) / length));
      if (a.Distance(p) < radius && b.Distance(p) < radius && strictState(a) == TopAbs_IN
          && strictState(b) == TopAbs_OUT)
      {
        const auto candidate = bracket(world, tol, a, b);
        if (candidate.State == TopAbs_ON)
          return candidate;
      }
    }
    return {};
  }

  // At a stationary point a gradient proposal may have no useful
  // direction at all. Only search if the derivative bounds allow a
  // stationary point in this neighbourhood. Failure proves nothing.
  PointQuery nearCritical(const gp_Pnt& world, double tol, const gp_Pnt& p, double radius) const
  {
    const auto& field = Functions.front();
    if (!field.Field
        || field.Gradient(p).Magnitude() > field.GradientError + field.Hessian * radius)
      return {};
    const auto state  = strictState(p);
    bool       inside = state == TopAbs_IN, outside = state == TopAbs_OUT;
    gp_Pnt     in = p, out = p;
    for (double fraction : {.125, .25, .5, 1.})
    {
      BRepClass3d_Trim::Work::Checkpoint();
      for (int i = -1; i <= 1; ++i)
        for (int j = -1; j <= 1; ++j)
          for (int k = -1; k <= 1; ++k)
          {
            if (!i && !j && !k)
              continue;
            const auto v = gp_Vec(i, j, k);
            const auto h = p.Translated(v * (fraction * radius / v.Magnitude()));
            if (h.Distance(p) >= tol - Reserve)
              continue;
            const auto sign = strictState(h);
            if (!inside && sign == TopAbs_IN)
            {
              in     = h;
              inside = true;
            }
            if (!outside && sign == TopAbs_OUT)
            {
              out     = h;
              outside = true;
            }
            if (inside && outside)
              return bracket(world, tol, in, out);
          }
    }
    return {};
  }

  PointQuery evaluate(const gp_Pnt& world, double tol) const
  {
    using namespace BRepClass3d_Trim;
    const auto p     = world.Transformed(WorldToLocal);
    const auto clear = [](TopAbs_State state, double distance) {
      PointQuery query;
      query.State              = state;
      query.DistanceLowerBound = distance;
      return query;
    };
    if (Empty)
      return clear(TopAbs_OUT, std::numeric_limits<double>::max());
    if (!std::isfinite(p.X()) || !std::isfinite(p.Y()) || !std::isfinite(p.Z()))
      return {};
    for (const auto& contact : ExcludedContacts)
    {
      const double lower = contact.second - p.Distance(contact.first) - Reserve;
      if (lower > tol)
        return clear(TopAbs_OUT, lower);
    }
    double gap = 0, span = 0;
    for (int i = 1; i <= 3; ++i)
    {
      span = std::max(span, High.Coord(i) - Low.Coord(i));
      gap  = std::max({gap, Low.Coord(i) - p.Coord(i), p.Coord(i) - High.Coord(i)});
    }
    const double gapBound = gap * (1. - 4096 * Eps) - Reserve;
    if (std::isfinite(gapBound) && gapBound > tol)
      return clear(TopAbs_OUT, gapBound);
    // Keep probes inside the padded evaluation volume even for a custom
    // field with a finite validity domain and a very large query radius.
    if (gap > .03 * span)
      return {};
    bool   negative  = true;
    double clearance = std::numeric_limits<double>::max();
    for (const auto& e : Functions)
    {
      const double v = bound(e, p);
      if (!std::isfinite(v))
        return {};
      const double error     = e.Error + Reserve;
      const double magnitude = std::max(0., std::abs(v) - error);
      double       distance  = magnitude;
      if (e.Field && magnitude > 0)
      {
        // Both the global Lipschitz bound and Taylor's inequality imply
        // lower bounds. Solve d <= |gradient|*r + Hessian*r^2/2 without
        // subtracting nearly equal numbers.
        const double slope   = e.Gradient(p).Magnitude() + e.GradientError;
        const double divisor = slope + std::sqrt(slope * slope + 2 * e.Hessian * magnitude);
        if (divisor > 0 && std::isfinite(divisor))
          distance = std::max(distance, 2 * magnitude / divisor);
      }
      distance = std::max(0., distance * (1. - 4096 * Eps) - Reserve);
      if (!std::isfinite(distance))
        return {};
      if (v > 0 && distance > tol)
        return clear(TopAbs_OUT, distance);
      clearance = std::min(clearance, distance);
      if (v >= -error)
        negative = false;
    }
    if (negative && clearance > tol)
      return clear(TopAbs_IN, clearance);
    const double radius = std::min(.03 * span, tol - 4 * Reserve);
    if (!(radius > 4 * Reserve))
      return {};
    const auto seed   = strictState(p);
    bool       inside = seed == TopAbs_IN, outside = seed == TopAbs_OUT;
    if (!inside && !outside)
    {
      const auto local = normalPair(world, tol, p, radius);
      if (local.State == TopAbs_ON)
        return local;
    }
    const auto fallback = [&]() { return nearCritical(world, tol, p, radius); };
    gp_Pnt     exterior = p;
    // A definite outside point needs only one violated constraint.
    if (!outside)
      for (const auto& e : Functions)
      {
        const gp_Vec g      = derivative(e, p);
        const double length = g.Magnitude();
        if (!(length > 0) || !std::isfinite(length))
          continue;
        const auto q = p.Translated(g * (radius / length));
        if (p.Distance(q) < tol - Reserve && bound(e, q) > witnessMargin(e))
        {
          exterior = q;
          outside  = true;
          break;
        }
      }
    if (!outside)
      return fallback();

    // Seek strict feasibility against ALL inequalities. Projecting on a
    // single carrier can report a false contact beyond a clipped edge.
    gp_Pnt q = p;
    if (!inside)
      inside = jointInterior(p, radius, q);
    for (int step = 0; step < 48 && !inside; ++step)
    {
      Work::Checkpoint();
      inside = true;
      for (const auto& e : Functions)
      {
        const double v = bound(e, q);
        if (!std::isfinite(v))
          return {};
        const double error = witnessMargin(e);
        if (v < -error)
          continue;
        inside               = false;
        const auto   g       = derivative(e, q);
        const double length2 = g.SquareMagnitude();
        if (!(length2 > 0) || !std::isfinite(length2))
          return fallback();
        const double length = std::sqrt(length2);
        q.Translate(g * (-std::min(radius, (v + 8 * error) / length) / length));
        const gp_Vec delta(p, q);
        if (delta.Magnitude() > radius)
          q = p.Translated(delta.Normalized() * radius);
      }
    }
    if (!inside || q.Distance(p) >= tol - Reserve)
      return fallback();
    return bracket(world, tol, q, exterior);
  }
};

BRepClass3d_ImplicitTrim::PointQuery BRepClass3d_ImplicitTrim::Result::Query(const gp_Pnt& point,
                                                                             double tolerance) const
{
  if (!std::isfinite(tolerance) || tolerance < 0 || !std::isfinite(point.X())
      || !std::isfinite(point.Y()) || !std::isfinite(point.Z()))
    throw Standard_DomainError("Non-finite trim query or invalid length tolerance");
  return IsDone() && myClassifier ? myClassifier->evaluate(point, tolerance) : PointQuery{};
}

TopAbs_State BRepClass3d_ImplicitTrim::Result::Classify(const gp_Pnt& point, double tolerance) const
{
  return Query(point, tolerance).State;
}

BRepClass3d_ImplicitTrim::Result BRepClass3d_ImplicitTrim::Build(const TopoDS_Shape& left,
                                                                 const TopoDS_Shape& right,
                                                                 Operation           op,
                                                                 const Settings&     settings)
{
  return build(left, right, op, settings, nullptr);
}

BRepClass3d_ImplicitTrim::Result BRepClass3d_ImplicitTrim::build(
  const TopoDS_Shape&             left,
  const TopoDS_Shape&             right,
  Operation                       op,
  const Settings&                 settings,
  BRepClass3d_Trim::Construction* construction)
{
  using namespace BRepClass3d_Trim;
  if (left.IsNull() || right.IsNull() || (op != Operation::Common && op != Operation::Cut)
      || !std::isfinite(settings.Tolerance) || settings.Tolerance <= 0 || settings.MaximumDepth < 1
      || settings.MaximumDepth > 18 || settings.MaximumCells < 1 || settings.MaximumCells > 20000000
      || settings.MaximumTriangles < 1 || settings.MaximumTriangles > 2000000
      || settings.MaximumCoverCells < 1 || settings.MaximumCoverCells > 8000000)
    throw Standard_DomainError("Invalid native trim operands, operation or limits");
  const bool  fieldFirst = left.ShapeType() == TopAbs_FACE;
  const auto& field      = fieldFirst ? left : right;
  const auto& solid      = fieldFirst ? right : left;
  if (solid.ShapeType() != TopAbs_SOLID || field.ShapeType() != TopAbs_FACE
      || (fieldFirst && op == Operation::Cut))
    throw Standard_NotImplemented("Expected field/solid Common or solid minus field Cut");
  Result result;
  try
  {
    Work::EnterPhase(Work::Phase::Copying);
    auto            localField = TopoDS::Face(field);
    auto            localSolid = TopoDS::Solid(solid);
    TopLoc_Location location;
    if (sharedFrame(localField, localSolid))
    {
      location = solid.Location();
      localField.Location(TopLoc_Location());
      localSolid.Location(TopLoc_Location());
    }
    auto     input     = read(localField, localSolid, op == Operation::Common, settings);
    Settings limits    = settings;
    double   allowance = 0;
    if (!location.IsIdentity())
    {
      const auto& t = location.Transformation();
      allowance =
        2048 * Eps * (1 + extent(input.Low) + extent(input.High) + t.TranslationPart().Modulus());
      check(std::isfinite(allowance) && allowance < settings.Tolerance / 4096,
            "placement_precision",
            Status::Precision);
      limits.Tolerance -= 2 * allowance;
    }
    Work::EnterPhase(Work::Phase::Topology);
    if (!settings.UsePeriodicGyroids)
      input.Periods = {};
    result.UsedPeriodicGyroid = input.Periods[0] != 0;
    auto ref                  = result.UsedPeriodicGyroid ? periodicGyroid(input, limits, result)
                                                          : subdivide(input, limits, result);
    Work::EnterPhase(Work::Phase::TrimAttachment);
    connect(ref, limits);
    // The periodic chart has no local motion tree. Its one field section
    // and one shell must have been joined across every internal seam.
    if (input.Periods[0] && !input.Corners.empty())
      check(std::count(ref.FacePatches.begin(), ref.FacePatches.end(), 0) == 1
              && std::all_of(ref.FaceComponents.begin(),
                             ref.FaceComponents.end(),
                             [](int i) { return i == 0; }),
            "disconnected_periodic_gyroid");
    Work::EnterPhase(Work::Phase::Geometry);
    assemble(input, ref, limits, result);
    if (!location.IsIdentity())
      placeResult(input, TopoDS::Face(field), location, allowance, result);
    Work::Checkpoint();
    result.myClassifier = std::make_shared<const Classifier>(input,
                                                             result.Faces.empty(),
                                                             location.Transformation().Inverted(),
                                                             allowance);
    if (construction)
    {
      construction->Source         = std::move(input);
      construction->Motion         = std::move(ref.Motion);
      construction->ToWorld        = location.Transformation();
      construction->ToLocal        = construction->ToWorld.Inverted();
      construction->PlacementError = allowance;
    }
    result.State = Status::Done;
    return result;
  }
  catch (const Failure& error)
  {
    Result failure;
    failure.State       = error.State;
    failure.Reason      = error.Reason;
    failure.Cells       = result.Cells;
    failure.FinestLevel = result.FinestLevel;
    return failure;
  }
}
