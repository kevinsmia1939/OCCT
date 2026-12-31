// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#include "BRepClass3d_ImplicitTrimInternal.pxx"
#include "BRepClass3d_ImplicitIncidence.pxx"

#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Precision.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopTools_ShapeMapHasher.hxx>

namespace BRepClass3d_Trim
{
namespace
{
using ShapeMap      = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;
constexpr double Pi = 3.1415926535897932384626433832795;

struct Chart
{
  gp_Ax2                    Frame;
  occ::handle<Geom_Surface> Surface;
  Kind                      Type   = Kind::Plane;
  bool                      Inner  = false;
  double                    Radius = 0, Slope = 0;

  Chart(const Input& input, int patch)
  {
    if (patch == 0)
      return;
    const auto& s = input.Supports[size_t(patch / 4 - 1)];
    Inner         = s.Type == Kind::Bore;
    Type          = Inner ? Kind::Revolution : s.Type;
    Frame         = s.Frame;
    Radius        = s.Radius;
    Slope         = s.Slope;
    if (Type == Kind::Plane)
    {
      Surface = new Geom_Plane(Frame);
      return;
    }
    const int    first = input.ChartStarts[patch / 4];
    const auto&  a     = input.Functions[first].Surface.Frame.Direction();
    const auto&  b     = input.Functions[first + 1].Surface.Frame.Direction();
    const gp_Dir x(gp_Vec(a) * ((patch & 1) ? 1 : -1) + gp_Vec(b) * ((patch & 2) ? 1 : -1));
    // At a sphere's two sector junctions the local latitude is zero.
    // Even there, neither pole of the UV chart is in the retained sector.
    const gp_Dir z = Type == Kind::Ball ? x.Crossed(a.Crossed(b)) : s.Frame.Direction();
    Frame          = gp_Ax2(s.Frame.Location(), z, x);
    gp_Ax3 position(Frame.Location(), z, x.Reversed());
    if (Inner)
      position.YReverse(); // increasing u faces into the bore
    if (Type == Kind::Ball)
      Surface = new Geom_SphericalSurface(position, Radius);
    else if (Slope == 0)
      Surface = new Geom_CylindricalSurface(position, Radius);
    else
      Surface = new Geom_ConicalSurface(position, std::atan(Slope), Radius);
  }

  gp_Pnt2d coordinates(const gp_Pnt& p) const
  {
    const gp_Vec v(Frame.Location(), p);
    const double x = v.Dot(gp_Vec(Frame.XDirection())), y = v.Dot(gp_Vec(Frame.YDirection()));
    if (Type == Kind::Plane)
      return gp_Pnt2d(x, y);
    const double z = v.Dot(gp_Vec(Frame.Direction()));
    const double u = Pi + std::atan2(Inner ? -y : y, x);
    const double w =
      Type == Kind::Ball ? std::atan2(z, std::hypot(x, y)) : z * std::hypot(1., Slope);
    check(std::isfinite(u) && std::isfinite(w) && std::abs(u - Pi) <= Pi * .501
            && (Type != Kind::Ball || std::abs(w) <= Pi * .251),
          "chart_singularity");
    return gp_Pnt2d(u, w);
  }

  // Barycentric interpolation of world positions vs. evaluating the
  // interpolated UVs. Each parameter variance is at most range^2/4.
  double deviation(const gp_Pnt& a, const gp_Pnt& b, const gp_Pnt& c, double reserve) const
  {
    const auto   p = coordinates(a), q = coordinates(b), r = coordinates(c);
    const double du       = std::max({p.X(), q.X(), r.X()}) - std::min({p.X(), q.X(), r.X()});
    const double dv       = std::max({p.Y(), q.Y(), r.Y()}) - std::min({p.Y(), q.Y(), r.Y()});
    const double endpoint = std::max({a.Distance(Surface->Value(p.X(), p.Y())),
                                      b.Distance(Surface->Value(q.X(), q.Y())),
                                      c.Distance(Surface->Value(r.X(), r.Y()))});
    double       error    = 0;
    if (Type == Kind::Ball)
      error = Radius * (du + dv) * (du + dv) / 8;
    if (Type == Kind::Revolution)
    {
      const double sine    = Slope / std::hypot(1., Slope);
      const double maximum = Radius + std::max({sine * p.Y(), sine * q.Y(), sine * r.Y()});
      error                = maximum * du * du / 8 + std::abs(sine) * du * dv / 4;
    }
    return endpoint + error + reserve;
  }
};

struct Chain
{
  std::array<int, 2> Faces;
  std::vector<int>   Nodes;
};

std::vector<Chain> chains(const Reference& ref)
{
  const auto&                     segments = ref.Segments;
  std::map<int, std::vector<int>> incident;
  for (int i = 0; i < int(segments.size()); ++i)
  {
    incident[segments[i].First].push_back(i);
    incident[segments[i].Last].push_back(i);
  }
  std::vector<Chain> result;
  std::vector<bool>  used(segments.size(), false);
  // Start open chains only at actual junctions. A remaining closed curve
  // gets one canonical vertex. Intermediate samples are only spline poles.
  for (int pass = 0; pass < 2; ++pass)
    for (int i = 0; i < int(segments.size()); ++i)
    {
      const auto& first = segments[i];
      if (used[i] || (!pass && incident.at(first.First).size() == 2))
        continue;
      Chain chain{{first.ForwardFace, first.ReverseFace}, {first.First}};
      int   next = i;
      for (;;)
      {
        Work::Checkpoint();
        const auto& seg = segments[next];
        check(!used[next] && seg.First == chain.Nodes.back() && seg.ForwardFace == first.ForwardFace
                && seg.ReverseFace == first.ReverseFace,
              "broken_shared_trim_chain");
        used[next] = true;
        chain.Nodes.push_back(seg.Last);
        const auto& at = incident.at(seg.Last);
        if (seg.Last == first.First || at.size() != 2)
          break;
        next = at[0] == next ? at[1] : at[0];
      }
      check(chain.Nodes.size() >= 2
              && (chain.Nodes.front() != chain.Nodes.back() || chain.Nodes.size() >= 4),
            "collapsed_native_chain");
      result.push_back(std::move(chain));
    }
  return result;
}

struct Assembly
{
  const Input&                          In;
  Reference&                            Ref;
  const Trim::Settings&                 Limits;
  Trim::Result&                         Out;
  BRep_Builder                          Builder;
  std::vector<Chart>                    Charts;
  std::map<int, int>                    Vertices;
  std::vector<std::vector<int>>         Uses;
  std::vector<std::vector<TopoDS_Wire>> Wires;
  double                                SurfaceDeviation = 0;
  double                                CurveDeviation   = 0;

  Assembly(const Input& input, Reference& ref, const Trim::Settings& limits, Trim::Result& result)
      : In(input),
        Ref(ref),
        Limits(limits),
        Out(result),
        Uses(ref.FacePatches.size()),
        Wires(ref.FacePatches.size())
  {
    for (int code : ref.FacePatches)
      Charts.emplace_back(input, code);
  }

  TopoDS_Vertex vertex(int id, double tolerance)
  {
    const auto entry = Vertices.emplace(id, int(Out.Vertices.size()));
    if (entry.second)
    {
      TopoDS_Vertex shape;
      Builder.MakeVertex(shape, Ref.Nodes[id], tolerance);
      Out.Vertices.push_back(shape);
      Out.Preview.VertexNodes.push_back(id);
    }
    auto& node = Out.Vertices[entry.first->second];
    Builder.UpdateVertex(node, tolerance);
    return node;
  }

  void   edge(const Chain& chain);
  void   wires(int face);
  void   buildFaces();
  void   recordHistory();
  void   display();
  void   audit();
  double chartGap(const std::vector<size_t>&, double) const;
};

void Assembly::edge(const Chain& chain)
{
  Work::Checkpoint();
  const int                  index     = int(Out.Edges.size());
  const int                  size      = int(chain.Nodes.size());
  const auto&                nodes     = chain.Nodes;
  const auto&                incident  = chain.Faces;
  double                     deviation = 0;
  NCollection_Array1<gp_Pnt> poles(1, size);
  NCollection_Array1<double> knots(1, size);
  NCollection_Array1<int>    multiplicities(1, size);
  for (int i = 1; i <= size; ++i)
  {
    const auto& p = Ref.Nodes[nodes[i - 1]];
    poles.SetValue(i, p);
    multiplicities.SetValue(i, i == 1 || i == size ? 2 : 1);
    if (i == 1)
    {
      knots.SetValue(i, 0.);
      continue;
    }
    Work::Checkpoint();
    const auto&  previous = poles.Value(i - 1);
    const double length   = p.Distance(previous);
    check(length > In.Reserve, "degenerate_trim_segment", Trim::Status::Precision);
    knots.SetValue(i, knots.Value(i - 1) + length);
    for (int f : incident)
      if (!Charts[f].Surface.IsNull())
        deviation = std::max(deviation, Charts[f].deviation(previous, p, p, In.Reserve));
  }
  // Adaptive segments can span many orders of magnitude near a saddle.
  // Giving every span one parameter unit can make an almost stationary
  // piece appear to intersect itself in the wire check. Use constant
  // chord speed with the same range and knots on the 3D and UV curves.
  const double scale = (size - 1.) / knots.Value(size);
  for (int i = 2; i <= size; ++i)
  {
    Work::Checkpoint();
    const double t = i == size ? size - 1. : knots.Value(i) * scale;
    check(t - knots.Value(i - 1) > 8 * Eps * t, "trim_knot_precision", Trim::Status::Precision);
    knots.SetValue(i, t);
  }
  CurveDeviation         = std::max(CurveDeviation, deviation);
  const double tolerance = std::max(Precision::Confusion(), deviation + In.Reserve);
  check(tolerance + Out.TransportBound <= Limits.Tolerance,
        "curve_distance_budget",
        Trim::Status::Unresolved);
  TopoDS_Edge                          e;
  const occ::handle<Geom_BSplineCurve> curve =
    new Geom_BSplineCurve(poles, knots, multiplicities, 1);
  Builder.MakeEdge(e, curve, tolerance);
  auto a = vertex(nodes.front(), tolerance), b = vertex(nodes.back(), tolerance);
  a.Orientation(TopAbs_FORWARD);
  b.Orientation(TopAbs_REVERSED);
  Builder.Add(e, a);
  Builder.Add(e, b);
  Builder.UpdateVertex(a, 0., e, tolerance);
  Builder.UpdateVertex(b, size - 1., e, tolerance);
  Builder.Range(e, 0., size - 1.);
  e.Closed(a.IsSame(b));
  for (int f : incident)
  {
    const auto& chart = Charts[f];
    Uses[f].push_back((f == incident[0] ? 1 : -1) * (index + 1));
    if (chart.Surface.IsNull())
      continue;
    NCollection_Array1<gp_Pnt2d> uv(1, size);
    for (int j = 1; j <= size; ++j)
      uv.SetValue(j, chart.coordinates(poles.Value(j)));
    const occ::handle<Geom2d_BSplineCurve> pc =
      new Geom2d_BSplineCurve(uv, knots, multiplicities, 1);
    Builder.UpdateEdge(e, pc, chart.Surface, TopLoc_Location(), tolerance);
    Builder.Range(e, chart.Surface, TopLoc_Location(), 0., size - 1.);
  }
  Builder.SameRange(e, true);
  Builder.SameParameter(e, true);
  Out.Edges.push_back(e);
  Out.EdgeFaces.push_back(incident);
  Out.ChartEdges.push_back(Ref.FacePatches[incident[0]] / 4 == Ref.FacePatches[incident[1]] / 4);
  Out.Preview.EdgeNodes.push_back(nodes);
}

void Assembly::wires(int face)
{
  const auto ends = [&](int use) {
    const auto& nodes = Out.Preview.EdgeNodes[size_t(std::abs(use) - 1)];
    return use > 0 ? Pair{nodes.front(), nodes.back()} : Pair{nodes.back(), nodes.front()};
  };
  std::map<int, int> outgoing;
  std::set<int>      incoming;
  for (int use : Uses[face])
  {
    const auto endpoints = ends(use);
    check(outgoing.emplace(endpoints.first, use).second && incoming.insert(endpoints.second).second,
          "branching_face_boundary");
  }
  while (!outgoing.empty())
  {
    TopoDS_Wire wire;
    Builder.MakeWire(wire);
    int       current = outgoing.begin()->first;
    const int first   = current;
    do
    {
      Work::Checkpoint();
      const auto it = outgoing.find(current);
      check(it != outgoing.end(), "open_trim_wire");
      const int use = it->second;
      auto      e   = Out.Edges[size_t(std::abs(use) - 1)];
      if (use < 0)
        e.Reverse();
      Builder.Add(wire, e);
      current = ends(use).second;
      outgoing.erase(it);
    } while (current != first);
    wire.Closed(true);
    check(BRepCheck_Analyzer(wire).IsValid(), "invalid_shared_wire");
    Wires[face].push_back(wire);
  }
}

void Assembly::buildFaces()
{
  const auto covers = separate(In, Ref, Out.TransportBound + 8 * In.Reserve, Limits);
  const auto data   = occ::down_cast<BRep_TImplicitFace>(In.Field.TShape());
  Builder.MakeCompound(Out.Boundary);
  for (int f = 0; f < int(Charts.size()); ++f)
  {
    Work::Checkpoint();
    wires(f);
    const auto& chart = Charts[f];
    TopoDS_Face face;
    if (chart.Surface.IsNull())
    {
      // The construction-frame mask stays fixed to the source math. Keep
      // the placement in the geometry so the world-space wire is used once.
      occ::handle<BRep_TImplicitRegion> region = new BRep_TImplicitRegion(data->Field(),
                                                                          data->Minimum(),
                                                                          data->Maximum(),
                                                                          Limits.Tolerance,
                                                                          In.FieldTransform,
                                                                          In.Supports,
                                                                          covers[f],
                                                                          In.Exclusions);
      region->Location(In.Field.Location() * data->Location());
      face.TShape(region);
      face.Orientation(TopAbs_FORWARD);
      for (auto wire : Wires[f])
      {
        if (!In.Negative)
          wire.Reverse();
        Builder.Add(face, wire);
      }
      face.Closed(Wires[f].empty());
      if (!In.Negative)
        face.Reverse();
    }
    else
    {
      check(!Wires[f].empty(), "missing_conventional_wire");
      Builder.MakeFace(face, chart.Surface, std::max(In.Reserve, Precision::Confusion()));
      for (const auto& wire : Wires[f])
        Builder.Add(face, wire);
      check(BRepCheck_Analyzer(face).IsValid(), "invalid_conventional_face");
    }
    Builder.Add(Out.Boundary, face);
    Out.Faces.push_back(face);
    Out.Sources.push_back(Ref.FacePatches[f] / 4 - 1);
  }
  Out.FaceRegions    = Ref.FaceRegions;
  Out.FaceComponents = Ref.FaceComponents;
}

void Assembly::audit()
{
  ShapeMap edges, vertices;
  for (const auto& edge : Out.Edges)
    edges.Add(edge);
  for (const auto& v : Out.Vertices)
    vertices.Add(v);
  check(edges.Extent() == int(Out.Edges.size()) && vertices.Extent() == int(Out.Vertices.size()),
        "duplicate_topology_owner");
  std::vector<std::array<int, 2>> actual(Out.Edges.size(), {-1, -1});
  std::vector<bool>               used(Out.Vertices.size(), false);
  for (int f = 0; f < int(Out.Faces.size()); ++f)
  {
    Work::Checkpoint();
    for (TopExp_Explorer it(Out.Faces[f], TopAbs_EDGE); it.More(); it.Next())
    {
      const auto& e  = TopoDS::Edge(it.Current());
      const int   id = edges.FindIndex(e) - 1;
      check(id >= 0 && (e.Orientation() == TopAbs_FORWARD || e.Orientation() == TopAbs_REVERSED)
              && BRep_Tool::Tolerance(e) <= Limits.Tolerance,
            "invalid_edge_use");
      auto& slot = actual[id][e.Orientation() == TopAbs_FORWARD ? 0 : 1];
      check(slot < 0, "duplicate_edge_use");
      slot = f;
      if (!Charts[f].Surface.IsNull())
      {
        double low, high;
        check(!BRep_Tool::CurveOnSurface(e, Out.Faces[f], low, high).IsNull() && low == 0
                && high == double(Out.Preview.EdgeNodes[id].size() - 1),
              "missing_conventional_pcurve");
      }
      TopoDS_Vertex a, b;
      TopExp::Vertices(e, a, b, false);
      const auto& chain = Out.Preview.EdgeNodes[id];
      check(!a.IsNull() && !b.IsNull() && a.IsSame(Out.Vertices[Vertices.at(chain.front())])
              && b.IsSame(Out.Vertices[Vertices.at(chain.back())]),
            "wrong_native_endpoints");
      for (const auto& v : {a, b})
      {
        const int node = vertices.FindIndex(v) - 1;
        check(node >= 0 && BRep_Tool::Tolerance(v) <= Limits.Tolerance, "invalid_vertex_use");
        used[node] = true;
      }
    }
  }
  check(actual == Out.EdgeFaces && std::find(used.begin(), used.end(), false) == used.end(),
        "native_incidence_mismatch");
}

void Assembly::recordHistory()
{
  Out.History        = new BRepTools_History;
  auto&      history = *Out.History;
  const auto source  = [&](int id) -> const TopoDS_Face& {
    return id < 0 ? In.Field : In.Sources[id];
  };
  ShapeMap oldEdges, oldVertices;
  TopExp::MapShapes(In.Solid, TopAbs_EDGE, oldEdges);
  TopExp::MapShapes(In.Solid, TopAbs_VERTEX, oldVertices);
  std::map<Pair, int>        common;
  std::vector<std::set<int>> incident(oldEdges.Extent() + 1);
  std::vector<std::set<int>> original(oldVertices.Extent() + 1);
  for (int f = 0; f < int(In.Sources.size()); ++f)
  {
    for (TopExp_Explorer it(source(f), TopAbs_EDGE); it.More(); it.Next())
      incident[oldEdges.FindIndex(it.Current())].insert(f);
    for (TopExp_Explorer it(source(f), TopAbs_VERTEX); it.More(); it.Next())
      original[oldVertices.FindIndex(it.Current())].insert(f);
  }
  for (int i = 1; i <= oldEdges.Extent(); ++i)
    if (incident[i].size() == 2)
      check(common.emplace(Pair{*incident[i].begin(), *incident[i].rbegin()}, i).second,
            "ambiguous_source_edge_history");
  for (size_t i = 0; i < Out.Faces.size(); ++i)
    history.AddModified(source(Out.Sources[i]), Out.Faces[i]);

  std::vector<std::set<int>> at(Out.Vertices.size());
  for (size_t i = 0; i < Out.Edges.size(); ++i)
  {
    Work::Checkpoint();
    const int a = Out.Sources[Out.EdgeFaces[i][0]], b = Out.Sources[Out.EdgeFaces[i][1]];
    history.AddGenerated(source(a), Out.Edges[i]);
    if (a != b)
      history.AddGenerated(source(b), Out.Edges[i]);
    if (a >= 0 && b >= 0 && a != b)
    {
      const auto pos = common.find(std::minmax(a, b));
      check(pos != common.end(), "missing_source_edge");
      history.AddModified(oldEdges(pos->second), Out.Edges[i]);
    }
    const auto& nodes = Out.Preview.EdgeNodes[i];
    for (int v : {nodes.front(), nodes.back()})
    {
      auto& sources = at[Vertices.at(v)];
      sources.insert(a);
      sources.insert(b);
    }
  }
  std::set<int> cornerVertices;
  for (const auto& contact : In.Contacts)
  {
    Work::Checkpoint();
    history.AddGenerated(In.Field, contact.Shape);
    if (contact.SupportId >= 0)
      history.AddGenerated(In.Sources[contact.SupportId], contact.Shape);
    if (contact.Shape.ShapeType() == TopAbs_EDGE)
      Out.CurveContacts.push_back(TopoDS::Edge(contact.Shape));
    else
      Out.PointContacts.push_back(TopoDS::Vertex(contact.Shape));
  }
  for (const auto& c : In.Corners)
  {
    TopoDS_Vertex contact;
    for (int i = 0; i < int(Out.Vertices.size()); ++i)
    {
      const auto& v = Out.Vertices[i];
      if (!BRep_Tool::Pnt(v).IsEqual(c.Anchor, 0.))
        continue;
      check(c.Retained && contact.IsNull() && cornerVertices.insert(i).second,
            "unexpected_corner_vertex");
      check(at[i].count(-1) == size_t(!c.Isolated), "incorrect_corner_incidence");
      contact = v;
      history.AddModified(c.Source, v);
    }
    if (c.Retained)
      check(!contact.IsNull(), "missing_regularized_corner");
    if (c.Isolated)
    {
      if (contact.IsNull())
      {
        Builder.MakeVertex(contact, c.Anchor, std::max(Precision::Confusion(), In.Reserve));
        history.AddGenerated(c.Source, contact);
      }
      history.AddGenerated(In.Field, contact);
      Out.PointContacts.push_back(contact);
    }
  }
  for (size_t i = 0; i < at.size(); ++i)
  {
    const auto& sources = at[i];
    const auto& v       = Out.Vertices[i];
    for (int f : sources)
      history.AddGenerated(source(f), v);
    if (sources.size() == 3 && !sources.count(-1) && !cornerVertices.count(int(i)))
    {
      int old = 0;
      for (int j = 1; j <= oldVertices.Extent(); ++j)
        if (original[j] == sources)
        {
          check(!old, "ambiguous_source_vertex");
          old = j;
        }
      check(old != 0, "missing_source_vertex");
      history.AddModified(oldVertices(old), v);
    }
    for (const auto& pair : common)
      if (sources.count(pair.first.first) && sources.count(pair.first.second))
        history.AddGenerated(oldEdges(pair.second), v);
  }
  for (int i = -1; i < int(In.Sources.size()); ++i)
    if (history.Modified(source(i)).IsEmpty())
      history.Remove(source(i));
  for (const auto* shapes : {&oldEdges, &oldVertices})
    for (int i = 1; i <= shapes->Extent(); ++i)
      if (history.Modified((*shapes)(i)).IsEmpty())
        history.Remove((*shapes)(i));
  history.Remove(In.Solid);
}

// The straight UV image has exactly the p-curves as its directed boundary.
// Its degree is one in the trimmed region and zero outside. Thus the image
// covers the region, and any excess is also covered by a nonpositive triangle.
// Tiny slivers can reverse in UV even when the 3-D triangulation is embedded.
// Bound only the excess, without changing triangulation or hiding overlaps.
double Assembly::chartGap(const std::vector<size_t>& uncertain, double allowance) const
{
  using UVTriangle = std::array<gp_Pnt2d, 3>;
  double gap       = 0;
  size_t tests     = 0;
  for (size_t id : uncertain)
  {
    const int   f     = Ref.Faces[id];
    const auto& chart = Charts[f];
    const auto& t     = Ref.Triangles[id];
    // The two partials of each chart are orthogonal. Scaling by upper
    // bounds on their lengths bounds all world distances from above.
    double su = 1, sv = 1;
    if (chart.Type == Kind::Ball)
      su = sv = chart.Radius;
    if (chart.Type == Kind::Revolution)
      su = chart.Radius + std::abs(chart.Slope) * In.Low.Distance(In.High);
    const auto uv = [&](int v) {
      auto q = chart.coordinates(Ref.Nodes[v]);
      return gp_Pnt2d(su * q.X(), sv * q.Y());
    };
    const auto distance = [](const gp_Pnt2d& a, const gp_Pnt2d& b, const gp_Pnt2d& p) {
      const gp_Vec2d ab(a, b), ap(a, p);
      const double   u =
        ab.SquareMagnitude() == 0 ? 0 : std::clamp(ap.Dot(ab) / ab.SquareMagnitude(), 0., 1.);
      return (ap - ab * u).Magnitude();
    };
    std::vector<UVTriangle> pending{{uv(t[0]), uv(t[1]), uv(t[2])}};
    while (!pending.empty())
    {
      Work::Checkpoint();
      auto tri = pending.back();
      pending.pop_back();
      const gp_Pnt2d center((tri[0].XY() + tri[1].XY() + tri[2].XY()) / 3.);
      const double   radius =
        std::max({center.Distance(tri[0]), center.Distance(tri[1]), center.Distance(tri[2])});
      double nearest = std::numeric_limits<double>::infinity(), upper = nearest;
      int    winding = 0;
      for (int use : Uses[f])
      {
        const auto& line = Out.Preview.EdgeNodes[size_t(std::abs(use) - 1)];
        for (size_t j = 1; j < line.size(); ++j)
        {
          check(++tests <= Limits.MaximumCells * 8, "chart_coverage_budget", Trim::Status::Budget);
          if (!(tests % 512))
            Work::Checkpoint();
          const auto a = uv(line[use > 0 ? j - 1 : j]), b = uv(line[use > 0 ? j : j - 1]);
          nearest = std::min(nearest, distance(a, b, center));
          // Distance to one segment is convex, so the vertex maximum
          // applies to every point of the subtriangle.
          upper = std::min(
            upper,
            std::max({distance(a, b, tri[0]), distance(a, b, tri[1]), distance(a, b, tri[2])}));
          const double det = gp_Vec2d(a, b).Crossed(gp_Vec2d(a, center));
          if (a.Y() <= center.Y() && b.Y() > center.Y() && det > 0)
            ++winding;
          if (b.Y() <= center.Y() && a.Y() > center.Y() && det < 0)
            --winding;
        }
      }
      if (nearest > radius + In.Reserve && winding == 1)
        continue;
      if (upper + In.Reserve <= allowance)
      {
        gap = std::max(gap, upper + In.Reserve);
        continue;
      }
      check(radius > In.Reserve && nearest <= radius + allowance + In.Reserve,
            "chart_coverage_unresolved",
            Trim::Status::Unresolved);
      int longest = 0;
      for (int j = 1; j < 3; ++j)
        if (tri[j].Distance(tri[(j + 1) % 3]) > tri[longest].Distance(tri[(longest + 1) % 3]))
          longest = j;
      auto      other = tri;
      const int next  = (longest + 1) % 3;
      tri[longest] = other[next] = gp_Pnt2d((tri[longest].XY() + tri[next].XY()) * .5);
      pending.push_back(tri);
      pending.push_back(other);
    }
  }
  return gap;
}

void Assembly::display()
{
  Work::EnterPhase(Work::Phase::Meshing);
  if (Ref.Triangles.empty())
  {
    check(Ref.Nodes.empty() && Out.Faces.empty(), "empty_reference_incidence");
    // Separate analytic contacts do not contribute a displayed surface.
    Out.TransportBound = 0.;
    return;
  }
  auto&                     preview = Out.Preview;
  std::vector<size_t>       uncertain;
  std::vector<NodeGradient> gradients(Ref.Nodes.size());
  preview.Normals.reserve(Ref.Triangles.size());
  for (size_t i = 0; i < Ref.Triangles.size(); ++i)
  {
    Work::Checkpoint();
    const auto&           t        = Ref.Triangles[i];
    const auto&           chart    = Charts[Ref.Faces[i]];
    const auto&           equation = In.Functions[Ref.Patches[i] / 4];
    const auto&           a        = Ref.Nodes[t[0]];
    const auto&           b        = Ref.Nodes[t[1]];
    const auto&           c        = Ref.Nodes[t[2]];
    const auto            cross    = gp_Vec(a, b).Crossed(gp_Vec(a, c));
    std::array<gp_Vec, 3> normals;
    for (int j = 0; j < 3; ++j)
    {
      auto& entry = gradients[t[j]];
      if (entry.Source != &equation)
        entry = {&equation, equation.Gradient(Ref.Nodes[t[j]])};
      const auto& n = entry.Value;
      check(n.Magnitude() > equation.GradientError && n.Dot(cross) > 0,
            "inverted_reference_triangle");
      normals[j] = n.Normalized();
    }
    preview.Normals.push_back(normals);
    if (chart.Surface.IsNull())
      continue;
    const auto     u = chart.coordinates(a), v = chart.coordinates(b), w = chart.coordinates(c);
    const gp_Vec2d uv(u, v), uw(u, w);
    if (uv.Crossed(uw) <= 8192 * Eps * uv.Magnitude() * uw.Magnitude())
      uncertain.push_back(i);
    SurfaceDeviation = std::max(SurfaceDeviation, chart.deviation(a, b, c, In.Reserve));
  }
  Out.CurveBound = Out.TransportBound + CurveDeviation + 2 * In.Reserve;
  Out.SurfaceBound =
    Out.TransportBound + std::max(CurveDeviation, SurfaceDeviation) + 2 * In.Reserve;
  if (!uncertain.empty() && Out.SurfaceBound < Limits.Tolerance)
    Out.SurfaceBound += chartGap(uncertain, Limits.Tolerance - Out.SurfaceBound);
  else if (!uncertain.empty())
    throw Failure{Trim::Status::Unresolved, "chart_coverage_budget"};
  check(std::isfinite(Out.SurfaceBound) && Out.SurfaceBound <= Limits.Tolerance,
        "surface_distance_budget",
        Trim::Status::Unresolved);
  preview.Nodes         = std::move(Ref.Nodes);
  preview.Triangles     = std::move(Ref.Triangles);
  preview.TriangleFaces = std::move(Ref.Faces);
}
} // namespace

void assemble(const Input& input, Reference& ref, const Trim::Settings& limits, Trim::Result& out)
{
  Assembly build(input, ref, limits, out);
  for (const auto& chain : chains(ref))
    build.edge(chain);
  build.buildFaces();
  build.audit();
  build.recordHistory();
  build.display();
}
} // namespace BRepClass3d_Trim
