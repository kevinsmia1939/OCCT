// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#include "BRepClass3d_ImplicitBodyInternal.pxx"
#include "BRepClass3d_ImplicitIncidence.pxx"

#include <BRep_Builder.hxx>
#include <BRep_ImplicitTool.hxx>
#include <BRep_Tool.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopExp.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <cstdint>
#include <unordered_map>

namespace BRepClass3d_Body
{
namespace
{
using Map = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;
using Key = std::uint64_t;

Key directed(int a, int b)
{
  return Key(a) << 32 | Key(b);
}

void tolerance(double value, double limit, Body::Result& out)
{
  check(std::isfinite(value) && value > 0 && value <= limit,
        "stored_tolerance_exceeds_target",
        Trim::Status::Precision);
  out.MaxTolerance = std::max(out.MaxTolerance, value);
}

// Check the *stored* synchronized 3D and UV splines over whole spans.
// Taylor interpolation on a segment incurs at most max|d²S/dt²| / 8.
// The location is common and rigid. Thus no subtraction of large world
// coordinates is needed to compare the two curves.
void pcurve(const TopoDS_Edge&       edge,
            const TopoDS_Face&       face,
            const Geom_BSplineCurve& curve,
            const TopLoc_Location&   location,
            double                   reserve,
            Body::Result&            out)
{
  if (BRep_Tool::IsImplicit(face))
    return;
  TopLoc_Location where;
  const auto&     surface = BRep_Tool::Surface(face, where);
  bool            stored  = false;
  double          low, high;
  const auto      uv =
    occ::down_cast<Geom2d_BSplineCurve>(BRep_Tool::CurveOnSurface(edge, face, low, high, &stored));
  const int count = curve.NbPoles();
  check(stored && !uv.IsNull() && where == location && !surface.IsNull() && !uv->IsPeriodic()
          && !uv->IsRational() && uv->Degree() == 1 && uv->NbPoles() == count
          && uv->NbKnots() == count && low == 0 && high == count - 1,
        "body_pcurve_contract");

  const auto sphere   = occ::down_cast<Geom_SphericalSurface>(surface);
  const auto cylinder = occ::down_cast<Geom_CylindricalSurface>(surface);
  const auto cone     = occ::down_cast<Geom_ConicalSurface>(surface);
  check(sphere || cone || cylinder || occ::down_cast<Geom_Plane>(surface), "body_surface_type");
  double previous = 0;
  for (int i = 1; i <= count; ++i)
  {
    Work::Checkpoint();
    check(uv->Knot(i) == curve.Knot(i) && uv->Multiplicity(i) == curve.Multiplicity(i),
          "body_pcurve_knots");
    const auto&  p   = uv->Pole(i);
    const double gap = surface->Value(p.X(), p.Y()).Distance(curve.Pole(i));
    if (i > 1)
    {
      const auto&  a = uv->Pole(i - 1);
      const double u = std::abs(p.X() - a.X()), v = std::abs(p.Y() - a.Y());
      double       curvature = 0;
      if (sphere)
        curvature = sphere->Radius() * (u + v) * (u + v);
      if (cylinder)
        curvature = cylinder->Radius() * u * u;
      if (cone)
      {
        const double s = std::sin(cone->SemiAngle());
        const double r = cone->RefRadius() + std::max(s * a.Y(), s * p.Y());
        curvature      = r * u * u + 2 * std::abs(s) * u * v;
      }
      const double deviation = std::max(gap, previous) + curvature / 8 + reserve;
      check(std::isfinite(deviation) && deviation <= BRep_Tool::Tolerance(edge)
              && deviation <= out.Boundary.CurveBound,
            "body_pcurve_distance");
      out.MaxPCurveDeviation = std::max(out.MaxPCurveDeviation, deviation);
    }
    previous = gap;
  }
}

// The face Euler numbers include holes and handles. They come from each
// connected patch, before gluing its boundary to the neighbour's boundary.
// Compare the glued graph with the closed reference one shell at a time.
struct Patch
{
  size_t           Triangles = 0, Nodes = 0, Segments = 0;
  int              First = -1, Wires = 0;
  std::vector<int> Adjacent;
};

struct Audit
{
  const Construction&           Data;
  const Body::Settings&         Limits;
  Body::Result&                 Out;
  const Trim::Result&           B;
  const Trim::Display&          D;
  Map                           Edges, Vertices;
  std::vector<Patch>            Faces;
  std::vector<int>              VertexShell, EdgeShell, Next;
  std::vector<std::vector<int>> Germs;
  std::unordered_map<Key, int>  Seams;

  Audit(const Construction& data, const Body::Settings& limits, Body::Result& out)
      : Data(data),
        Limits(limits),
        Out(out),
        B(out.Boundary),
        D(B.Preview),
        Faces(B.Faces.size()),
        VertexShell(B.Vertices.size(), -1),
        EdgeShell(B.Edges.size(), -1),
        Next(2 * B.Edges.size(), -1),
        Germs(B.Vertices.size())
  {
  }

  void labels();
  void surface();
  void chains();
  void wires(int);
  void assemble();
};

void Audit::labels()
{
  const auto count = B.Faces.size();
  check(!B.Boundary.IsNull() && B.Sources.size() == count && B.FaceRegions.size() == count
          && B.FaceComponents.size() == count && B.EdgeFaces.size() == B.Edges.size()
          && D.EdgeNodes.size() == B.Edges.size() && D.VertexNodes.size() == B.Vertices.size()
          && D.TriangleFaces.size() == D.Triangles.size() && D.Normals.size() == D.Triangles.size()
          && D.Triangles.empty() == B.Faces.empty(),
        "body_incomplete_boundary");
  check(B.TransportBound >= 0 && B.TransportBound <= B.CurveBound && B.CurveBound <= B.SurfaceBound
          && B.SurfaceBound <= Limits.Boundary.Tolerance,
        "body_geometric_budget",
        Trim::Status::Precision);
  TopoDS_Iterator actual(B.Boundary);
  Map             faces;
  for (int f = 0; f < int(count); ++f)
  {
    Work::Checkpoint();
    const auto& face = B.Faces[f];
    check(actual.More() && actual.Value().IsEqual(face) && faces.Add(face) == f + 1,
          "body_face_identity");
    actual.Next();
    const int c = B.FaceComponents[f], r = B.FaceRegions[f], source = B.Sources[f];
    check(c >= 0 && r >= 0 && size_t(c) < count && size_t(r) < count && source >= -1
            && source + 1 < Data.Source.Count(),
          "body_invalid_label");
    if (int(Out.Shells.size()) <= c)
      Out.Shells.resize(c + 1);
    if (int(Out.Solids.size()) <= r)
      Out.Solids.resize(r + 1);
    auto& shell = Out.Shells[c];
    check(shell.Faces.empty() || shell.Region == r, "body_inconsistent_region");
    shell.Region = r;
    shell.Faces.push_back(f);
    tolerance(BRep_Tool::Tolerance(face), Limits.Boundary.Tolerance, Out);
    check(face.Orientation()
              == (source < 0 && !Data.Source.Negative ? TopAbs_REVERSED : TopAbs_FORWARD)
            && BRep_Tool::IsImplicit(face) == (source < 0),
          "body_face_orientation");
    if (source < 0)
    {
      const auto region = occ::down_cast<BRep_TImplicitRegion>(face.TShape());
      const auto field  = occ::down_cast<BRep_TImplicitFace>(Data.Source.Field.TShape());
      check(region && region->Field() == field->Field()
              && region->Supports().size() == Data.Source.Supports.size()
              && B.TransportBound <= BRep_Tool::Tolerance(face),
            "body_incorrect_field");
    }
  }
  check(!actual.More(), "body_extra_face");
  for (const auto& shell : Out.Shells)
    check(!shell.Faces.empty(), "body_empty_shell");
}

void Audit::surface()
{
  const auto count = D.Triangles.size();
  // Keep matched keys until the end of the pass. Erasing a pair would
  // allow a second, oppositely oriented pair to reuse the same segment.
  SegmentIndex              segment(D.Nodes.size(), count);
  std::vector<NodeGradient> gradients(D.Nodes.size());
  size_t                    paired = 0;
  std::vector<Triangle>     adjacent(count, {-1, -1, -1});
  std::vector<int>          degree(D.Nodes.size()), seed(D.Nodes.size(), -1);
  std::vector<int>          nodeShell(D.Nodes.size(), -1);
  std::vector<int>          nodeCounts(Out.Shells.size());
  for (int i = 0; i < int(count); ++i)
  {
    Work::Checkpoint();
    const auto& t = D.Triangles[i];
    const int   f = D.TriangleFaces[i];
    check(f >= 0 && f < int(Faces.size()), "body_triangle_face");
    const int shell = B.FaceComponents[f];
    ++Out.Shells[shell].Triangles;
    auto& face = Faces[f];
    ++face.Triangles;
    face.First = i;
    for (int a : t)
    {
      check(a >= 0 && a < int(D.Nodes.size()), "body_triangle_index");
      if (nodeShell[a] < 0)
      {
        nodeShell[a] = shell;
        ++nodeCounts[shell];
      }
      check(nodeShell[a] == shell, "body_touching_shells");
    }
    const auto cross =
      gp_Vec(D.Nodes[t[0]], D.Nodes[t[1]]).Crossed(gp_Vec(D.Nodes[t[0]], D.Nodes[t[2]]));
    const auto& eq = Data.Source.Functions[B.Sources[f] + 1];
    for (int j = 0; j < 3; ++j)
    {
      const auto a = t[j], b = t[(j + 1) % 3];
      auto&      entry = gradients[a];
      if (entry.Source != &eq)
        entry = {&eq, eq.Gradient(D.Nodes[a].Transformed(Data.ToLocal)).Transformed(Data.ToWorld)};
      const auto& gradient = entry.Value;
      const auto& n        = D.Normals[i][j];
      check(gradient.Magnitude() > eq.GradientError && std::abs(n.SquareMagnitude() - 1.) <= 1.e-10
              && n.Dot(gradient) >= (1. - 1.e-9) * gradient.Magnitude() && n.Dot(cross) > 0.,
            "body_surface_orientation");
      const int end = 3 * i + j;
      seed[a]       = end;
      ++degree[a];
      const int code = segment.insert(a, b, end);
      if (code < 0)
        continue;
      const int other = code / 3, side = code % 3;
      check(adjacent[other][side] == -1 && D.Triangles[other][side] == b,
            "body_nonmanifold_segment");
      adjacent[i][j]        = code;
      adjacent[other][side] = end;
      ++paired;
      const int g = D.TriangleFaces[other];
      if (g != f)
      {
        ++Faces[f].Segments;
        ++Faces[g].Segments;
        check(Seams.emplace(directed(a, b), f).second && Seams.emplace(directed(b, a), g).second,
              "body_duplicate_seam");
      }
    }
  }
  check(paired == segment.size(), "body_open_reference");

  // Every corner at a vertex must belong to one fan. This rejects a
  // pinched surface even when all its edge incidence counts are two.
  for (int v = 0; v < int(seed.size()); ++v)
  {
    Work::Checkpoint();
    check(degree[v] >= 3, "body_unused_or_degenerate_node");
    int corner = seed[v];
    for (int step = 1; step <= degree[v]; ++step)
    {
      const int opposite = adjacent[corner / 3][corner % 3];
      corner             = 3 * (opposite / 3) + (opposite + 1) % 3;
      check(D.Triangles[corner / 3][corner % 3] == v
              && ((corner == seed[v]) == (step == degree[v])),
            "body_nonmanifold_node");
    }
  }
  for (size_t s = 0; s < Out.Shells.size(); ++s)
  {
    auto& shell = Out.Shells[s];
    check(shell.Triangles % 2 == 0, "body_odd_triangle_count");
    shell.Euler = nodeCounts[s] - int(shell.Triangles / 2);
    check(shell.Euler <= 2 && shell.Euler % 2 == 0, "body_shell_genus");
  }

  std::vector<bool> visited(count);
  std::vector<int>  last(D.Nodes.size(), -1), pending;
  for (int f = 0; f < int(Faces.size()); ++f)
  {
    auto& face = Faces[f];
    check(face.First >= 0, "body_missing_patch");
    pending.push_back(face.First);
    size_t reached = 0;
    while (!pending.empty())
    {
      Work::Checkpoint();
      const int i = pending.back();
      pending.pop_back();
      if (visited[i])
        continue;
      visited[i] = true;
      ++reached;
      for (int id : D.Triangles[i])
        if (last[id] != f)
        {
          ++face.Nodes;
          last[id] = f;
        }
      for (int corner : adjacent[i])
      {
        const int k = corner / 3;
        if (D.TriangleFaces[k] == f && !visited[k])
          pending.push_back(k);
      }
    }
    check(face.Triangles == reached, "body_disconnected_patch");
  }
}

void Audit::chains()
{
  const double  limit = Limits.Boundary.Tolerance;
  std::set<int> distinct;
  for (int v = 0; v < int(B.Vertices.size()); ++v)
  {
    const auto& vertex = B.Vertices[v];
    tolerance(BRep_Tool::Tolerance(vertex), limit, Out);
    const int id = D.VertexNodes[v];
    check(Vertices.Add(vertex) == v + 1 && id >= 0 && id < int(D.Nodes.size())
            && distinct.insert(id).second && BRep_Tool::Pnt(vertex).IsEqual(D.Nodes[id], 0.),
          "body_vertex_identity");
  }
  for (int e = 0; e < int(B.Edges.size()); ++e)
  {
    Work::Checkpoint();
    const auto& edge     = B.Edges[e];
    const auto& chain    = D.EdgeNodes[e];
    const auto  incident = B.EdgeFaces[e];
    tolerance(BRep_Tool::Tolerance(edge), limit, Out);
    check(Edges.Add(edge) == e + 1 && edge.Orientation() == TopAbs_FORWARD && chain.size() >= 2
            && BRep_Tool::SameRange(edge) && BRep_Tool::SameParameter(edge)
            && !BRep_Tool::Degenerated(edge),
          "body_edge_contract");
    for (int f : incident)
      check(f >= 0 && f < int(Faces.size()) && B.FaceComponents[f] == B.FaceComponents[incident[0]],
            "body_inconsistent_edge_labels");
    check(incident[0] != incident[1], "body_self_paired_edge");
    EdgeShell[e] = B.FaceComponents[incident[0]];
    Faces[incident[0]].Adjacent.push_back(incident[1]);
    Faces[incident[1]].Adjacent.push_back(incident[0]);
    TopLoc_Location location;
    double          low, high;
    const auto      curve =
      occ::down_cast<Geom_BSplineCurve>(BRep_Tool::Curve(edge, location, low, high));
    const int count = int(chain.size());
    check(curve && curve->Degree() == 1 && !curve->IsRational() && !curve->IsPeriodic()
            && curve->NbPoles() == count && curve->NbKnots() == count && low == 0
            && high == count - 1,
          "body_seam_contract");
    for (int f : incident)
      pcurve(edge, B.Faces[f], *curve, location, Data.Source.Reserve, Out);
    for (int i = 0; i < count; ++i)
    {
      Work::Checkpoint();
      const int a = chain[i];
      check(a >= 0 && a < int(D.Nodes.size())
              && curve->Pole(i + 1).Transformed(location.Transformation()).IsEqual(D.Nodes[a], 0.)
              && curve->Multiplicity(i + 1) == ((i == 0 || i == count - 1) ? 2 : 1),
            "body_seam_coordinates");
      if (!i)
        continue;
      const int b = chain[i - 1];
      for (int j = 0; j < 2; ++j)
      {
        const auto it = Seams.find(j ? directed(a, b) : directed(b, a));
        check(it != Seams.end() && it->second == incident[j], "body_missing_seam_segment");
        Seams.erase(it);
      }
      ++Out.SeamSegments;
    }
    TopoDS_Vertex first, last;
    TopExp::Vertices(edge, first, last);
    check(!first.IsNull() && !last.IsNull() && BRep_Tool::Parameter(first, edge) == low
            && BRep_Tool::Parameter(last, edge) == high,
          "body_seam_parameters");
    for (int j = 0; j < 2; ++j)
    {
      const int v = Vertices.FindIndex(j ? last : first) - 1;
      check(v >= 0 && D.VertexNodes[v] == (j ? chain.back() : chain.front())
              && (VertexShell[v] < 0 || VertexShell[v] == EdgeShell[e])
              && BRep_Tool::Tolerance(B.Vertices[v]) >= BRep_Tool::Tolerance(edge),
            "body_seam_endpoint");
      VertexShell[v] = EdgeShell[e];
      Germs[v].push_back(2 * e + j);
    }
  }
  check(Seams.empty(), "body_unmatched_mesh_seam");
}

// Each edge contributes two distinct ends (germs), even on a closed loop
// whose two ends share the very same vertex. Oriented wire corners give
// the successor permutation of those ends in each native vertex link.
void Audit::wires(int f)
{
  const auto& face  = B.Faces[f];
  auto&       patch = Faces[f];
  for (TopoDS_Iterator wire(face); wire.More(); wire.Next())
  {
    Work::Checkpoint();
    check(wire.Value().ShapeType() == TopAbs_WIRE && wire.Value().Closed()
            && BRep_Tool::IsClosed(wire.Value()),
          "body_open_wire");
    ++patch.Wires;
    int first = -1, previous = -1;
    for (TopoDS_Iterator edge(wire.Value()); edge.More(); edge.Next())
    {
      const auto& use     = edge.Value();
      const int   e       = Edges.FindIndex(use) - 1;
      const int   reverse = use.Orientation() == TopAbs_REVERSED ? 1 : 0;
      check(e >= 0 && (reverse || use.Orientation() == TopAbs_FORWARD)
              && B.EdgeFaces[e][reverse] == f,
            "body_wire_orientation");
      const int start = 2 * e + reverse;
      if (first < 0)
        first = start;
      else
      {
        check(Next[previous] < 0, "body_multiple_edge_use");
        Next[previous] = start;
      }
      previous = start ^ 1;
    }
    check(first >= 0 && Next[previous] < 0, "body_invalid_wire");
    Next[previous] = first;
  }
  check(patch.Wires > 0 || (face.Closed() && BRep_Tool::IsImplicit(face)), "body_unbounded_face");
  check((patch.Triangles + patch.Segments) % 2 == 0, "body_invalid_patch_incidence");
  const int euler      = int(patch.Nodes) - int((patch.Triangles + patch.Segments) / 2);
  const int twiceGenus = 2 - patch.Wires - euler;
  check(twiceGenus >= 0 && twiceGenus % 2 == 0 && (B.Sources[f] < 0 || twiceGenus == 0),
        "body_patch_genus");
}

void Audit::assemble()
{
  std::vector<int> euler(Out.Shells.size());
  for (int f = 0; f < int(Faces.size()); ++f)
  {
    wires(f);
    const auto& face = Faces[f];
    euler[B.FaceComponents[f]] += int(face.Nodes) - int((face.Triangles + face.Segments) / 2);
  }
  for (int s : EdgeShell)
    --euler[s];
  std::vector<int> vertexAt(Next.size(), -1);
  for (int v = 0; v < int(Germs.size()); ++v)
  {
    Work::Checkpoint();
    const auto& ends = Germs[v];
    check(ends.size() >= 2 && VertexShell[v] >= 0, "body_dangling_vertex");
    ++euler[VertexShell[v]];
    for (int end : ends)
      vertexAt[end] = v;
    int end = ends.front();
    for (size_t step = 0; step < ends.size(); ++step)
    {
      end = Next[end];
      check(end >= 0 && vertexAt[end] == v && ((step + 1 == ends.size()) == (end == ends.front())),
            "body_nonmanifold_vertex_link");
    }
  }

  BRep_Builder      builder;
  std::vector<bool> visited(Faces.size());
  for (int c = 0; c < int(Out.Shells.size()); ++c)
  {
    auto& shell = Out.Shells[c];
    check(euler[c] == shell.Euler, "body_shell_euler");
    std::vector<int> pending{shell.Faces.front()};
    size_t           reached = 0;
    while (!pending.empty())
    {
      Work::Checkpoint();
      const int f = pending.back();
      pending.pop_back();
      if (visited[f])
        continue;
      visited[f] = true;
      ++reached;
      for (int g : Faces[f].Adjacent)
        if (!visited[g])
          pending.push_back(g);
    }
    check(reached == shell.Faces.size(), "body_disconnected_shell");
    builder.MakeShell(shell.Shape);
    for (int f : shell.Faces)
      builder.Add(shell.Shape, B.Faces[f]);
    TopoDS_Iterator actual(shell.Shape);
    for (int f : shell.Faces)
    {
      check(actual.More() && actual.Value().IsEqual(B.Faces[f]), "body_lost_shell_face");
      actual.Next();
    }
    check(!actual.More(), "body_extra_shell_face");
    shell.Shape.Closed(true);
    check(BRep_Tool::IsClosed(shell.Shape), "body_open_shell");
  }
}
} // namespace

void shells(const Construction& data, const Body::Settings& limits, Body::Result& out)
{
  Audit audit(data, limits, out);
  audit.labels();
  audit.surface();
  audit.chains();
  audit.assemble();
}
} // namespace BRepClass3d_Body
