// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#include "BRepClass3d_ImplicitTrimInternal.pxx"

#include <BRepAdaptor_Curve.hxx>
#include <BRep_Tool.hxx>
#include <Standard_NotImplemented.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>

namespace BRepClass3d_Trim
{
namespace
{
void expect(bool valid, const char* reason)
{
  if (!valid)
    throw Standard_NotImplemented(reason);
}

struct Rim
{
  size_t      Bore;
  TopoDS_Edge Edge;
  gp_Pnt      Center;
  int         Cap = -1;
};

// A straight cylinder passing between two parallel planes must meet each
// on a whole circle. Verify identity with the cap wire as well as geometry.
// Otherwise e.g. a blind hole would change the material between the caps.
void collectRims(const Input& in, size_t i, std::vector<Rim>& rings)
{
  const auto& face   = in.Sources[i];
  const auto& s      = in.Supports[i];
  const auto  axis   = s.Frame.Direction();
  const auto  origin = s.Frame.Location();
  const auto  first  = rings.size();
  int         seams  = 0;
  TopoDS_Edge seam;
  for (TopExp_Explorer it(face, TopAbs_EDGE); it.More(); it.Next())
  {
    Work::Checkpoint();
    const auto& edge = TopoDS::Edge(it.Current());
    expect(!BRep_Tool::Degenerated(edge), "Degenerate cylindrical hole edge");
    const BRepAdaptor_Curve curve(edge);
    if (BRep_Tool::IsClosed(edge, face))
    {
      expect(curve.GetType() == GeomAbs_Line && (seam.IsNull() || seam.IsSame(edge)),
             "Unexpected inner cylinder seam");
      seam = edge;
      ++seams;
      continue;
    }
    expect(curve.GetType() == GeomAbs_Circle && BRep_Tool::IsClosed(edge)
             && std::abs(curve.LastParameter() - curve.FirstParameter() - 2 * std::acos(-1.))
                  < 1.e-10,
           "A through hole needs two complete circular rims");
    const auto   circle = curve.Circle();
    const auto   center = circle.Location();
    const double reserve =
      4096 * Eps * (1 + s.Radius + origin.XYZ().Modulus() + center.XYZ().Modulus());
    expect(s.Radius > reserve && std::abs(circle.Radius() - s.Radius) <= reserve
             && circle.Axis().Direction().IsParallel(axis, 4096 * Eps)
             && gp_Vec(origin, center).Crossed(gp_Vec(axis)).Magnitude() <= reserve,
           "The hole and its rim are not coaxial");
    rings.push_back({i, edge, center});
    expect(rings.size() <= first + 2, "Split or intersecting hole rims");
  }
  expect(seams == 2 && rings.size() == first + 2, "Incomplete cylindrical hole");
}

void attachRims(const Input& in, std::vector<Rim>& rings)
{
  for (size_t i = 0; i < in.Sources.size(); ++i)
  {
    if (in.Supports[i].Type != Kind::Plane)
      continue;
    int outer = 0;
    for (TopoDS_Iterator wire(in.Sources[i]); wire.More(); wire.Next())
    {
      Work::Checkpoint();
      int count = 0, rims = 0;
      for (TopoDS_Iterator edge(wire.Value()); edge.More(); edge.Next())
      {
        ++count;
        for (auto& ring : rings)
          if (ring.Edge.IsSame(edge.Value()))
          {
            expect(ring.Cap < 0 && !ring.Edge.IsEqual(edge.Value()),
                   "Duplicate or reversed bore wire");
            ring.Cap = int(i);
            ++rims;
          }
      }
      if (!rims)
        ++outer;
      else
        expect(count == 1, "Expected a single closed bore edge per inner wire");
    }
    expect(outer == 1, "Unsupported carrier face inner wire");
  }
}

// A disk remains inside every planar or coaxially directed round support
// iff its extreme radial offset is admissible. Convexity then covers the
// complete sweep between its two ends. Require strict clearance from the
// other bores. No tessellated samples participate in this qualification.
void checkEnd(const Input& in, const Rim& ring)
{
  expect(ring.Cap >= 0, "Missing shared through-hole rim");
  const auto& bore = in.Supports[ring.Bore];
  const auto  axis = bore.Frame.Direction();
  for (size_t i = 0; i < in.Supports.size(); ++i)
  {
    if (i == ring.Bore)
      continue;
    const auto&  support = in.Supports[i];
    const auto   n       = support.Frame.Direction();
    const auto   origin  = support.Frame.Location();
    const double reserve =
      8192 * Eps
      * (1 + bore.Radius + support.Radius + ring.Center.XYZ().Modulus() + origin.XYZ().Modulus());
    if (int(i) == ring.Cap)
    {
      expect(n.IsParallel(axis, 4096 * Eps)
               && std::abs(support.SignedBound(ring.Center)) <= reserve,
             "Oblique or inconsistent hole cap");
      continue;
    }
    if (support.Type == Kind::Plane)
    {
      const double reach = bore.Radius * gp_Vec(n).Crossed(gp_Vec(axis)).Magnitude();
      expect(support.SignedBound(ring.Center) + reach < -reserve, "Hole crosses a carrier plane");
      continue;
    }
    expect(support.Type != Kind::Ball && n.IsParallel(axis, 4096 * Eps),
           "Expected parallel cylindrical holes in a planar or revolution carrier");
    const gp_Vec v(origin, ring.Center);
    const double radial    = v.Crossed(gp_Vec(n)).Magnitude();
    const double radius    = support.Radius + support.Slope * v.Dot(gp_Vec(n));
    const double clearance = support.Type == Kind::Bore ? radial - radius : radius - radial;
    expect(clearance > bore.Radius + reserve * (1 + std::abs(support.Slope)),
           "Touching or overlapping cylinder supports");
  }
}
} // namespace

std::vector<TopoDS_Edge> boreRims(Input& in)
{
  std::vector<Rim> rings;
  for (size_t i = 0; i < in.Supports.size(); ++i)
    if (in.Supports[i].Type == Kind::Bore)
      collectRims(in, i, rings);
  attachRims(in, rings);
  std::vector<TopoDS_Edge> edges;
  for (size_t i = 0; i < rings.size(); i += 2)
  {
    const auto& a = rings[i];
    const auto& b = rings[i + 1];
    checkEnd(in, a);
    checkEnd(in, b);
    expect(a.Cap != b.Cap
             && in.Supports[a.Cap].Frame.Direction().Dot(in.Supports[b.Cap].Frame.Direction()) < 0,
           "Inconsistent bore cap normals");
    auto& support = in.Supports[a.Bore];
    support.Frame.SetLocation(a.Center.Translated(gp_Vec(a.Center, b.Center) * .5));
    edges.push_back(a.Edge);
    edges.push_back(b.Edge);
  }
  return edges;
}
} // namespace BRepClass3d_Trim
