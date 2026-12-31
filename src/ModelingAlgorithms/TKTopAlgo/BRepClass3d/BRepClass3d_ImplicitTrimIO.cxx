// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#include "BRepClass3d_ImplicitTrimIOEdges.pxx"
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <Geom_Circle.hxx>
#include <gp_Circ.hxx>
#include <numeric>

namespace BRepClass3d_TrimIO
{
namespace
{
void contacts(Writer& out, const Trim::Result& g, const Map& vertices)
{
  out.count(g.PointContacts.size(), MaxEdges);
  for (const auto& v : g.PointContacts)
  {
    Work::Checkpoint();
    require(v.Location() == g.Boundary.Location());
    const int index = vertices.FindIndex(v);
    out.count(index, vertices.Size());
    if (!index)
      vertex(out, v);
  }
  out.count(g.CurveContacts.size(), MaxSources);
  for (const auto& e : g.CurveContacts)
  {
    TopLoc_Location loc;
    double          first, last;
    const auto      circle = occ::down_cast<Geom_Circle>(BRep_Tool::Curve(e, loc, first, last));
    require(!circle.IsNull() && loc == g.Boundary.Location() && first == 0.
            && last == 2. * std::acos(-1.));
    axes(out, gp_Ax3(circle->Position()));
    out.real(circle->Radius());
  }
}

void contacts(Reader& in, Trim::Result& g, const Trim::Result* reference)
{
  g.PointContacts.resize(in.count(MaxEdges, 4));
  std::vector<bool> used(g.Vertices.size());
  for (auto& v : g.PointContacts)
  {
    Work::Checkpoint();
    const int index = in.count(g.Vertices.size());
    if (!index)
      vertex(in, v);
    else
    {
      require(!used[index - 1]);
      used[index - 1] = true;
      v               = g.Vertices[index - 1];
    }
  }
  g.CurveContacts.resize(in.count(MaxSources, 84));
  for (auto& e : g.CurveContacts)
  {
    auto frame = directAxes(in);
    if (reference)
    {
      TopLoc_Location loc;
      double          first, last;
      const auto&     edge = reference->CurveContacts.at(&e - g.CurveContacts.data());
      const auto circle    = occ::down_cast<Geom_Circle>(BRep_Tool::Curve(edge, loc, first, last));
      require(!circle.IsNull());
      frame = circle->Position();
    }
    BRepBuilderAPI_MakeEdge edge(gp_Circ(frame, in.positive()));
    require(edge.IsDone());
    e = edge.Edge();
  }
}

template <class Shapes, class Indices>
void members(Writer& out, const TopoDS_Shape& parent, const Shapes& shapes, const Indices& indices)
{
  out.count(indices.size(), shapes.size());
  TopoDS_Iterator it(parent);
  for (int id : indices)
  {
    out.index(id, shapes.size());
    require(it.More() && it.Value().IsEqual(shapes[id]), "Inconsistent native shell or solid");
    it.Next();
  }
  require(!it.More());
}

void material(Writer& out, const Body::Result& body)
{
  out.count(body.Shells.size(), body.Boundary.Faces.size());
  out.count(body.Solids.size(), body.Shells.size());
  std::vector<TopoDS_Shell> shells;
  for (const auto& shell : body.Shells)
  {
    Work::Checkpoint();
    out.index(shell.Region, body.Solids.size());
    out.integer(shell.Parent);
    out.flag(shell.Cavity);
    out.integer(shell.Euler);
    members(out, shell.Shape, body.Boundary.Faces, shell.Faces);
    shells.push_back(shell.Shape);
  }
  TopoDS_Iterator it(body.Shape);
  for (const auto& solid : body.Solids)
  {
    Work::Checkpoint();
    require(it.More() && solid.Shape.IsEqual(it.Value()));
    members(out, solid.Shape, shells, solid.Shells);
    it.Next();
  }
  require(!it.More());
}

// Native face components must be precisely the connected components of
// the edge-use graph. This does not claim geometric validity or enclosure.
void components(const Trim::Result& g)
{
  const auto                    count = g.Faces.size();
  std::vector<std::vector<int>> adjacency(count);
  for (auto pair : g.EdgeFaces)
  {
    adjacency[pair[0]].push_back(pair[1]);
    adjacency[pair[1]].push_back(pair[0]);
  }
  std::vector<bool> seen(count), used(count), regions(count);
  std::vector<int>  stack;
  for (int i = 0; i < int(count); ++i)
  {
    if (seen[i])
      continue;
    const int c = g.FaceComponents[i];
    require(!used[c], "Disconnected native component");
    used[c]                   = true;
    regions[g.FaceRegions[i]] = true;
    stack.push_back(i);
    seen[i] = true;
    while (!stack.empty())
    {
      const auto f = stack.back();
      stack.pop_back();
      for (int k : adjacency[f])
        if (!seen[k])
        {
          stack.push_back(k);
          seen[k] = true;
        }
    }
  }
  require(std::is_sorted(used.rbegin(), used.rend())
          && std::is_sorted(regions.rbegin(), regions.rend()));
}

void material(Reader& in, Body::Result& body)
{
  const auto& g  = body.Boundary;
  const int   ns = in.count(g.Faces.size(), 24);
  const int   nr = in.count(ns, 8);
  body.Shells.resize(ns);
  body.Solids.resize(nr);
  BRep_Builder      builder;
  std::vector<bool> seen(g.Faces.size()), used(ns);
  std::vector<int>  children(ns);
  for (int i = 0; i < ns; ++i)
  {
    Work::Checkpoint();
    auto& shell  = body.Shells[i];
    shell.Region = in.index(nr);
    shell.Parent = in.integer();
    shell.Cavity = in.flag();
    shell.Euler  = in.integer();
    require(shell.Parent >= -1 && shell.Parent < ns && shell.Parent != i && shell.Euler <= 2
            && shell.Euler >= -2 * int(MaxPoles) && shell.Euler % 2 == 0);
    if (shell.Parent >= 0)
      ++children[shell.Parent];
    else
      require(!shell.Cavity);
    shell.Faces.resize(in.count(g.Faces.size(), 4));
    require(!shell.Faces.empty());
    builder.MakeShell(shell.Shape);
    for (auto& f : shell.Faces)
    {
      f = in.index(g.Faces.size());
      require(!seen[f] && g.FaceComponents[f] == i && g.FaceRegions[f] == shell.Region,
              "Conflicting native face ownership");
      seen[f] = true;
      builder.Add(shell.Shape, g.Faces[f]);
    }
    shell.Shape.Closed(false);
  }
  require(std::find(seen.begin(), seen.end(), false) == seen.end());
  std::vector<int> leaves;
  for (int i = 0; i < ns; ++i)
  {
    if (!children[i])
      leaves.push_back(i);
    const auto& s = body.Shells[i];
    if (s.Parent >= 0)
    {
      const auto& p = body.Shells[s.Parent];
      require(s.Cavity != p.Cavity && (s.Region == p.Region) == s.Cavity,
              "Invalid shell containment");
    }
  }
  for (size_t i = 0; i < leaves.size(); ++i)
  {
    const int p = body.Shells[leaves[i]].Parent;
    if (p >= 0 && !--children[p])
      leaves.push_back(p);
  }
  require(int(leaves.size()) == ns, "Cyclic shell containment");
  builder.MakeCompound(body.Shape);
  for (int i = 0; i < nr; ++i)
  {
    auto& solid = body.Solids[i];
    builder.MakeSolid(solid.Shape);
    solid.Shells.resize(in.count(ns, 4));
    require(!solid.Shells.empty());
    for (auto& index : solid.Shells)
    {
      index         = in.index(ns);
      const auto& s = body.Shells[index];
      require(!used[index] && s.Region == i && s.Cavity == (index != solid.Shells.front())
                && (!s.Cavity || s.Parent == solid.Shells.front()),
              "Conflicting native shell ownership");
      used[index] = true;
      builder.Add(solid.Shape, s.Shape);
    }
    solid.Shape.Closed(false);
    builder.Add(body.Shape, solid.Shape);
  }
  require(std::find(used.begin(), used.end(), false) == used.end());
}

std::string encode(const TopoDS_Face&  field,
                   Trim::Operation     op,
                   const Body::Result& body,
                   bool                solid)
{
  const auto& g = body.Boundary;
  require(op == Trim::Operation::Common || op == Trim::Operation::Cut);
  require(!g.Boundary.IsNull() && g.Boundary.NbChildren() == int(g.Faces.size()));
  Writer out;
  out.raw(Magic);
  out.flag(solid);
  out.flag(op == Trim::Operation::Cut);
  const bool shared = !g.Boundary.Location().IsIdentity();
  out.flag(shared);
  Source source(field, shared);
  require(sameTransform(source.Global.Transformation(), g.Boundary.Location().Transformation()));
  std::ostringstream data;
  BRep_ImplicitIO::Write(field, data);
  const auto primitive = data.str();
  out.count(primitive.size(), 65536);
  out.raw(primitive);
  const size_t count = g.Faces.size();
  require(g.Sources.size() == count && g.FaceComponents.size() == count
          && g.FaceRegions.size() == count);
  out.count(count, MaxFaces);
  TopoDS_Iterator faces(g.Boundary);
  Map             faceMap;
  for (size_t i = 0; i < count; ++i)
  {
    Work::Checkpoint();
    const auto& f = g.Faces[i];
    require(faces.More() && f.IsEqual(faces.Value()) && f.Location() == g.Boundary.Location()
            && faceMap.Add(f) == int(i + 1));
    faces.Next();
    const int id = g.Sources[i];
    require(id >= -1 && id < int(MaxSources));
    out.integer(id);
    out.index(g.FaceComponents[i], count);
    out.index(g.FaceRegions[i], count);
    require(f.Orientation()
            == (id < 0 && op == Trim::Operation::Cut ? TopAbs_REVERSED : TopAbs_FORWARD));
    out.real(BRep_Tool::Tolerance(f));
    if (id < 0)
      source.write(out, f);
    else
      surface(out, TopoDS::Face(f.Located({})));
  }
  Map vertices, edgeMap;
  out.count(g.Vertices.size(), MaxEdges);
  for (const auto& v : g.Vertices)
  {
    require(v.Location() == g.Boundary.Location() && !vertices.Contains(v));
    vertices.Add(v);
    vertex(out, v);
  }
  for (const auto& e : g.Edges)
  {
    require(e.Location() == g.Boundary.Location() && !edgeMap.Contains(e));
    edgeMap.Add(e);
  }
  edges(out, g, vertices);
  wires(out, g, edgeMap);
  contacts(out, g, vertices);
  if (solid)
    material(out, body);
  out.word(checksum(out.Bytes));
  return std::move(out.Bytes);
}

// A reference is available only after exact comparison against the live
// construction. gp_Ax3 and gp_Trsf constructors re-orthogonalize their
// inputs. Reuse just the verified analytic frames to avoid accumulating
// roundoff in those frames across successive save/reopen cycles.
IO::Snapshot decode(std::string_view    record,
                    const TopoDS_Face*  field     = nullptr,
                    const Trim::Result* reference = nullptr)
{
  require(record.size() <= IO::MaximumBytes && record.size() >= Magic.size() + 4);
  Reader in{record.substr(0, record.size() - 4)};
  Reader end{record.substr(record.size() - 4)};
  require(in.take(Magic.size()) == Magic, "Unsupported native trim schema");
  require(checksum(record.substr(0, record.size() - 4)) == end.word<std::uint32_t>(),
          "Native trim checksum mismatch");
  IO::Snapshot snapshot;
  snapshot.Material         = in.flag();
  snapshot.Operation        = in.flag() ? Trim::Operation::Cut : Trim::Operation::Common;
  const bool         shared = in.flag();
  std::istringstream input(std::string(in.take(in.count(65536))));
  BRep_ImplicitIO::Read(input, snapshot.Field);
  if (field)
    snapshot.Field = *field;
  Source source(snapshot.Field, shared);
  auto&  g                   = snapshot.Topology.Boundary;
  g.Reason                   = "restored_native_trim_unverified";
  const int            count = in.count(MaxFaces, 20);
  std::vector<Surface> surfaces(count);
  g.Faces.resize(count);
  for (int i = 0; i < count; ++i)
  {
    Work::Checkpoint();
    const int id = in.integer();
    require(id >= -1 && id < int(MaxSources));
    g.Sources.push_back(id);
    g.FaceComponents.push_back(in.index(count));
    g.FaceRegions.push_back(in.index(count));
    const auto  tol      = in.tolerance();
    auto&       face     = g.Faces[i];
    const auto* original = reference ? &reference->Faces.at(i) : nullptr;
    if (id < 0)
    {
      source.read(in, tol, face, original);
      if (snapshot.Operation == Trim::Operation::Cut)
        face.Reverse();
    }
    else
    {
      surfaces[i] = surface(in);
      if (original)
        surfaces[i] = BRep_Tool::Surface(TopoDS::Face(original->Located({})));
      BRep_Builder().MakeFace(face, surfaces[i], tol);
    }
  }
  g.Vertices.resize(in.count(MaxEdges, 32));
  for (auto& v : g.Vertices)
    vertex(in, v);
  const auto ends = edges(in, g, surfaces);
  wires(in, g, ends);
  components(g);
  contacts(in, g, reference);
  // One datum for all shared shapes, including retained contact vertices.
  if (shared)
  {
    g.Boundary.Move(source.Global);
    for (auto& v : g.Vertices)
      v.Move(source.Global);
    for (auto& e : g.Edges)
      e.Move(source.Global);
    for (auto& f : g.Faces)
      f.Move(source.Global);
    for (auto& v : g.PointContacts)
      v.Move(source.Global);
    for (auto& e : g.CurveContacts)
      e.Move(source.Global);
  }
  if (snapshot.Material)
    material(in, snapshot.Topology);
  require(in.Bytes.empty(), "Trailing native trim data");
  return snapshot;
}
} // namespace
} // namespace BRepClass3d_TrimIO

void BRepClass3d_ImplicitTrimIO::Write(const TopoDS_Face&  field,
                                       Trim::Operation     op,
                                       const Body::Result& result,
                                       Standard_OStream&   stream)
{
  using namespace BRepClass3d_TrimIO;
  const bool solid = result.IsValidated();
  require(result.Boundary.IsDone()
            && (solid || (result.Shape.IsNull() && result.Shells.empty() && result.Solids.empty())),
          "Incomplete native trim construction");
  const auto record = encode(field, op, result, solid);
  decode(record);
  stream.write(record.data(), std::streamsize(record.size()));
  require(bool(stream), "Native trim write failure");
}

std::string BRepClass3d_ImplicitTrimIO::Read(Standard_IStream& stream, Snapshot& result)
{
  using namespace BRepClass3d_TrimIO;
  auto record = readRecord(stream);
  result      = decode(record);
  return record;
}

namespace BRepClass3d_TrimIO
{
namespace
{
occ::handle<BRepTools_History> remapHistory(const TopoDS_Face&  field,
                                            const TopoDS_Shape& solid,
                                            const Trim::Result& fresh,
                                            const Trim::Result& restored)
{
  Map                       original;
  std::vector<TopoDS_Shape> replacement;
  const auto                bind = [&](const auto& a, const auto& b) {
    require(a.size() == b.size());
    for (size_t i = 0; i < a.size(); ++i)
    {
      const auto index = size_t(original.Add(a[i]) - 1);
      if (index == replacement.size())
        replacement.emplace_back(b[i]);
      else
        require(replacement[index].IsEqual(b[i]));
    }
  };
  bind(fresh.Faces, restored.Faces);
  bind(fresh.Edges, restored.Edges);
  bind(fresh.Vertices, restored.Vertices);
  bind(fresh.PointContacts, restored.PointContacts);
  bind(fresh.CurveContacts, restored.CurveContacts);
  const auto target = [&](const TopoDS_Shape& shape) -> const TopoDS_Shape& {
    const auto id = original.FindIndex(shape);
    require(id > 0, "Unknown stored history element");
    return replacement[size_t(id - 1)];
  };
  Map inputs;
  inputs.Add(field);
  for (auto kind : {TopAbs_SOLID, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX})
    TopExp::MapShapes(solid, kind, inputs);
  occ::handle<BRepTools_History> history = new BRepTools_History;
  for (int i = 1; i <= inputs.Extent(); ++i)
  {
    Work::Checkpoint();
    const auto& input = inputs(i);
    for (const auto& item : fresh.History->Generated(input))
      history->AddGenerated(input, target(item));
    for (const auto& item : fresh.History->Modified(input))
      history->AddModified(input, target(item));
    if (fresh.History->IsRemoved(input))
      history->Remove(input);
  }
  return history;
}
} // namespace
} // namespace BRepClass3d_TrimIO

BRepClass3d_ImplicitBody::Result BRepClass3d_ImplicitTrimIO::Build(const TopoDS_Shape&   left,
                                                                   const TopoDS_Shape&   right,
                                                                   Trim::Operation       op,
                                                                   const Body::Settings& settings,
                                                                   bool                  material,
                                                                   const std::string*    record,
                                                                   bool&                 reused)
{
  using namespace BRepClass3d_TrimIO;
  reused = false;
  const auto construct = [&](const Body::Settings& options) {
    if (material)
      return Body::Build(left, right, op, options);
    Body::Result result;
    result.Boundary = Trim::Build(left, right, op, options.Boundary);
    return result;
  };
  auto fresh = construct(settings);
  if (!record || !fresh.Boundary.IsDone() || (material && !fresh.IsValidated()))
    return fresh;

  const bool  fieldFirst = left.ShapeType() == TopAbs_FACE;
  const auto& field      = TopoDS::Face(fieldFirst ? left : right);
  const auto& carrier    = fieldFirst ? right : left;
  if (encode(field, op, fresh, material) != *record)
  {
    // Older gyroid files used adaptive clipping even on exact period
    // boxes. Their arc poles can straddle a naming-grid tie. Requalify
    // that construction from the live operands under the same limits.
    // Never use proximity or matching counts to adopt an archived graph.
    {
      const auto previous = decode(*record); // Reject damage even on changed operands.
      if (!fresh.Boundary.UsedPeriodicGyroid || previous.Operation != op
          || previous.Material != material
          || previous.Topology.Boundary.Faces.size() != fresh.Boundary.Faces.size())
        return fresh;
      std::ostringstream saved, current;
      BRep_ImplicitIO::Write(previous.Field, saved);
      BRep_ImplicitIO::Write(field, current);
      if (saved.str() != current.str())
        return fresh;
    }
    auto adaptive = settings;
    adaptive.Boundary.UsePeriodicGyroids = false;
    auto prior = construct(adaptive);
    if (!prior.Boundary.IsDone() || (material && !prior.IsValidated())
        || encode(field, op, prior, material) != *record)
      return fresh;
    fresh = std::move(prior);
  }
  auto stored = decode(*record, &field, &fresh.Boundary);
  if (encode(stored.Field, op, stored.Topology, material) != *record)
    return fresh;

  fresh.Boundary.History = remapHistory(field, carrier, fresh.Boundary, stored.Topology.Boundary);
  fresh.adoptTopology(std::move(stored.Topology));
  reused = true;
  return fresh;
}
