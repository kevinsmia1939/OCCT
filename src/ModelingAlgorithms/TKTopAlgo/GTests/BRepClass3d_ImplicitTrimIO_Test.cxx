// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#include <BRepClass3d_ImplicitTrimIO.hxx>
#include <BRepClass3d_ImplicitWork.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRep_Builder.hxx>
#include <BRep_ImplicitTool.hxx>
#include <BRep_TImplicitRegion.hxx>
#include <BRep_Tool.hxx>
#include <Geom_ImplicitGyroid.hxx>
#include <Geom_ImplicitSphere.hxx>
#include <NCollection_IndexedMap.hxx>
#include <Standard_AbortiveTransaction.hxx>
#include <Standard_DomainError.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>
#include <gtest/gtest.h>
#include <cstdint>
#include <sstream>

namespace
{
using IO   = BRepClass3d_ImplicitTrimIO;
using Body = IO::Body;
using Op   = IO::Trim::Operation;
using Map  = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;

TopoDS_Face field(const occ::handle<Geom_ImplicitField>& f)
{
  TopoDS_Face face;
  BRep_Builder().MakeImplicitFace(face, f, {-30., -30., -30.}, {30., 30., 30.}, {}, .1);
  return face;
}

std::string stored(const TopoDS_Face& f, Op op, const Body::Result& body)
{
  std::ostringstream data;
  IO::Write(f, op, body, data);
  return data.str();
}

IO::Snapshot restore(const std::string& data)
{
  IO::Snapshot       graph;
  std::istringstream input(data);
  IO::Read(input, graph);
  return graph;
}

// Exercise the public raw graph, including ownership after the original
// builder is gone. Nothing here may require or synthesize a surface mesh.
void checkGraph(const IO::Snapshot& snapshot)
{
  const auto& body = snapshot.Topology;
  const auto& g    = body.Boundary;
  EXPECT_FALSE(g.IsDone());
  EXPECT_FALSE(body.IsValidated());
  EXPECT_FALSE(g.Boundary.IsNull());
  EXPECT_EQ(g.Classify({}, .1), TopAbs_UNKNOWN);
  EXPECT_EQ(body.Classify({}, .1), TopAbs_UNKNOWN);
  EXPECT_TRUE(g.Preview.Nodes.empty() && g.Preview.Triangles.empty());
  EXPECT_TRUE(g.Preview.EdgeNodes.empty() && g.Preview.Normals.empty());
  EXPECT_EQ(g.SurfaceBound, 0.);
  EXPECT_EQ(body.VolumeLower, 0.);
  EXPECT_EQ(body.VolumeUpper, 0.);
  EXPECT_EQ(body.Shape.IsNull(), !snapshot.Material);
  Map faces, edges, vertices;
  TopExp::MapShapes(g.Boundary, TopAbs_FACE, faces);
  TopExp::MapShapes(g.Boundary, TopAbs_EDGE, edges);
  TopExp::MapShapes(g.Boundary, TopAbs_VERTEX, vertices);
  EXPECT_EQ(faces.Size(), g.Faces.size());
  EXPECT_EQ(edges.Size(), g.Edges.size());
  EXPECT_EQ(vertices.Size(), g.Vertices.size());
  for (const auto& v : g.Vertices)
    EXPECT_TRUE(vertices.Contains(v));
  for (size_t i = 0; i < g.Faces.size(); ++i)
  {
    const auto& face = g.Faces[i];
    EXPECT_TRUE(faces.Contains(face));
    TopLoc_Location l;
    EXPECT_TRUE(BRep_Tool::Triangulation(face, l).IsNull());
    EXPECT_EQ(BRep_Tool::IsImplicit(face), g.Sources[i] < 0);
    if (g.Sources[i] < 0)
      EXPECT_FALSE(occ::down_cast<BRep_TImplicitRegion>(face.TShape()).IsNull());
    else
      EXPECT_TRUE(BRepCheck_Analyzer(face).IsValid());
  }
  for (size_t i = 0; i < g.Edges.size(); ++i)
    for (int j : {0, 1})
    {
      const auto& f    = g.Faces[g.EdgeFaces[i][j]];
      int         uses = 0;
      for (TopExp_Explorer e(f, TopAbs_EDGE); e.More(); e.Next())
        if (e.Current().IsSame(g.Edges[i]))
        {
          ++uses;
          EXPECT_EQ(e.Current().Orientation(), j == 0 ? TopAbs_FORWARD : TopAbs_REVERSED);
        }
      EXPECT_EQ(uses, 1);
    }
  for (const auto& solid : body.Solids)
  {
    EXPECT_FALSE(solid.Shape.Closed());
    TopoDS_Iterator shells(solid.Shape);
    for (int i : solid.Shells)
    {
      ASSERT_TRUE(shells.More());
      const auto& shell = body.Shells[i];
      EXPECT_TRUE(shells.Value().IsEqual(shell.Shape));
      EXPECT_FALSE(shell.Shape.Closed());
      TopoDS_Iterator it(shell.Shape);
      for (int f : shell.Faces)
      {
        ASSERT_TRUE(it.More());
        EXPECT_TRUE(it.Value().IsEqual(g.Faces[f]));
        it.Next();
      }
      EXPECT_FALSE(it.More());
      shells.Next();
    }
    EXPECT_FALSE(shells.More());
  }
}

void roundTrip(const TopoDS_Shape& solid,
               const TopoDS_Face&  f,
               Op                  op,
               bool                material,
               bool                exact = true)
{
  std::string record;
  {
    bool reused = true;
    auto body   = IO::Build(solid, f, op, {}, material, nullptr, reused);
    ASSERT_FALSE(reused);
    ASSERT_TRUE(body.Boundary.IsDone()) << body.Boundary.Reason;
    ASSERT_EQ(body.IsValidated(), material);
    record                = stored(f, op, body);
    body.Boundary.Preview = {};
    EXPECT_EQ(stored(f, op, body), record);
  }
  const auto read = restore(record);
  EXPECT_EQ(read.Operation, op);
  EXPECT_EQ(read.Material, material);
  ASSERT_NO_FATAL_FAILURE(checkGraph(read));
  bool       reused = false;
  const auto result = IO::Build(solid, f, op, {}, material, &record, reused);
  EXPECT_TRUE(result.Boundary.IsDone());
  EXPECT_EQ(result.IsValidated(), material);
  if (exact)
    EXPECT_TRUE(reused);
  const auto& g = result.Boundary;
  EXPECT_EQ(g.Faces.size(), read.Topology.Boundary.Faces.size());
  EXPECT_EQ(g.Sources, read.Topology.Boundary.Sources);
  EXPECT_EQ(g.EdgeFaces, read.Topology.Boundary.EdgeFaces);
  EXPECT_EQ(g.FaceComponents, read.Topology.Boundary.FaceComponents);
  EXPECT_EQ(g.FaceRegions, read.Topology.Boundary.FaceRegions);
  EXPECT_EQ(result.Solids.size(), read.Topology.Solids.size());
  for (const auto& s : result.Solids)
  {
    EXPECT_TRUE(s.Shape.Closed());
    EXPECT_GT(s.VolumeLower, 0.);
    EXPECT_EQ(result.Classify(s.Interior, 0.), TopAbs_IN);
  }
  Map output;
  TopExp::MapShapes(g.Boundary, TopAbs_FACE, output);
  for (const auto& item : g.History->Modified(f))
    EXPECT_TRUE(output.Contains(item));
  for (TopExp_Explorer it(solid, TopAbs_FACE); it.More(); it.Next())
    for (const auto& item : g.History->Modified(it.Current()))
      EXPECT_TRUE(output.Contains(item));
  if (exact)
    EXPECT_EQ(stored(f, op, result), record);
}
} // namespace

TEST(BRepClass3dImplicitTrimIO, AdaptiveGyroidArchiveKeepsExactGraphOnlyAfterRequalification)
{
  const auto     box = BRepPrimAPI_MakeBox(10., 10., 10.).Solid();
  const auto     f   = field(new Geom_ImplicitGyroid(5., 0.));
  Body::Settings legacy;
  legacy.Boundary.UsePeriodicGyroids = false;
  bool       reused                  = false;
  const auto old                     = IO::Build(box, f, Op::Common, legacy, true, nullptr, reused);
  ASSERT_TRUE(old.IsValidated()) << old.Boundary.Reason;
  EXPECT_FALSE(old.Boundary.UsedPeriodicGyroid);
  const auto record = stored(f, Op::Common, old);
  const auto plain  = IO::Build(box, f, Op::Common, {}, true, nullptr, reused);
  ASSERT_TRUE(plain.IsValidated());
  ASSERT_TRUE(plain.Boundary.UsedPeriodicGyroid);
  EXPECT_NE(stored(f, Op::Common, plain), record);
  const auto fromFile = IO::Build(box, f, Op::Common, {}, true, &record, reused);
  ASSERT_TRUE(reused && fromFile.IsValidated());
  EXPECT_FALSE(fromFile.Boundary.UsedPeriodicGyroid);
  EXPECT_EQ(stored(f, Op::Common, fromFile), record);
  EXPECT_EQ(fromFile.Boundary.EdgeFaces, old.Boundary.EdgeFaces);

  // If the original proof can no longer be afforded, only the new
  // independently checked construction may be returned.
  Body::Settings limits;
  limits.Boundary.MaximumCells = plain.Boundary.Cells;
  const auto cheaper           = IO::Build(box, f, Op::Common, limits, true, &record, reused);
  EXPECT_TRUE(cheaper.IsValidated() && !reused && cheaper.Boundary.UsedPeriodicGyroid);
  EXPECT_EQ(stored(f, Op::Common, cheaper), stored(f, Op::Common, plain));
}

TEST(BRepClass3dImplicitTrimIO, DefaultGyroidBothSignsAndBoundary)
{
  const auto stock = BRepPrimAPI_MakeBox(10., 10., 10.).Solid();
  const auto f     = field(new Geom_ImplicitGyroid(10., 0.));
  for (auto op : {Op::Common, Op::Cut})
    roundTrip(stock, f, op, true);
  roundTrip(stock, f, Op::Common, false);
}

TEST(BRepClass3dImplicitTrimIO, CylinderAndContacts)
{
  const auto start = gp_Ax2(gp_Pnt(0., 0., -1.), gp_Dir(0., 0., 1.));
  const auto stock = BRepPrimAPI_MakeCylinder(start, 1., 2.).Solid();
  roundTrip(stock, field(new Geom_ImplicitSphere({}, 1.)), Op::Common, true);
  const auto f = field(new Geom_ImplicitSphere({}, 1.15));
  roundTrip(stock, f, Op::Cut, true);
}

TEST(BRepClass3dImplicitTrimIO, RestoredComponentsRemainDistinct)
{
  const auto stock = BRepPrimAPI_MakeBox(10., 10., 10.).Solid();
  const auto f     = field(new Geom_ImplicitGyroid(10., 1.42));
  for (auto op : {Op::Common, Op::Cut})
  {
    auto result = Body::Build(stock, f, op, {});
    ASSERT_TRUE(result.IsValidated());
    const auto  record = stored(f, op, result);
    const auto  graph  = restore(record);
    const auto& g      = graph.Topology.Boundary;
    ASSERT_NO_FATAL_FAILURE(checkGraph(graph));
    ASSERT_EQ(graph.Topology.Shells.size(), op == Op::Common ? 9u : 8u);
    EXPECT_EQ(graph.Topology.Solids.size(), op == Op::Common ? 1u : 8u);
    ASSERT_EQ(std::count(g.Sources.begin(), g.Sources.end(), -1), 8);
    for (size_t i = 0; i < g.Faces.size(); ++i)
    {
      if (g.Sources[i] >= 0)
        continue;
      const auto region = occ::down_cast<BRep_TImplicitRegion>(g.Faces[i].TShape());
      ASSERT_FALSE(region->Component().Levels.empty());
      const auto& source = result.Boundary.Faces[i];
      EXPECT_FALSE(g.Faces[i].IsPartner(source));
      EXPECT_EQ(region->Component().Levels,
                occ::down_cast<BRep_TImplicitRegion>(source.TShape())->Component().Levels);
    }
    bool       reused  = false;
    const auto rebuilt = IO::Build(stock, f, op, {}, true, &record, reused);
    ASSERT_TRUE(reused && rebuilt.IsValidated());
    EXPECT_EQ(rebuilt.Classify({1.25, 1.25, 1.25}, .0001), op == Op::Cut ? TopAbs_IN : TopAbs_OUT);
  }
}

TEST(BRepClass3dImplicitTrimIO, AnalyticStockAndSharedLocation)
{
  const auto axis = gp_Ax2(gp_Pnt(0., 0., -3.), gp_Dir(0., 0., 1.));
  const auto body = BRepPrimAPI_MakeCylinder(axis, 3., 6.).Solid();
  const auto bore = BRepPrimAPI_MakeCylinder(gp_Ax2({0., 0., -4.}, {0., 0., 1.}), .97, 8.).Solid();
  BRepAlgoAPI_Cut tube(body, bore);
  ASSERT_TRUE(tube.IsDone());
  TopExp_Explorer it(tube.Shape(), TopAbs_SOLID);
  ASSERT_TRUE(it.More());
  const auto f = field(new Geom_ImplicitSphere({}, 2.2));
  {
    SCOPED_TRACE("drilled");
    roundTrip(it.Current(), f, Op::Common, true);
  }
  auto    ball = BRepPrimAPI_MakeSphere(gp_Pnt(1.2, 0., 0.), 2.).Solid();
  gp_Trsf move;
  move.SetTranslation({110., -80., 13.});
  const TopLoc_Location loc(move);
  ball.Move(loc);
  const auto other = TopoDS::Face(f.Moved(loc));
  {
    SCOPED_TRACE("sphere");
    roundTrip(ball, other, Op::Cut, true);
  }
  const auto cone = BRepPrimAPI_MakeCone(axis, 1., 2., 6.).Solid();
  {
    SCOPED_TRACE("cone");
    roundTrip(cone, f, Op::Common, true);
  }
}

TEST(BRepClass3dImplicitTrimIO, EmptyContactAndChangedOperandsAreNeverTrusted)
{
  const auto box   = BRepPrimAPI_MakeBox(gp_Pnt(-2., -2., -2.), 4., 4., 4.).Solid();
  const auto f     = field(new Geom_ImplicitSphere({2.5, 0., 0.}, .5));
  const auto empty = Body::Build(box, f, Op::Common, {});
  ASSERT_TRUE(empty.IsValidated() && empty.Solids.empty());
  const auto record = stored(f, Op::Common, empty);
  const auto graph  = restore(record);
  checkGraph(graph);
  EXPECT_EQ(graph.Topology.Boundary.PointContacts.size(), 1u);
  bool       reused = false;
  const auto first  = IO::Build(f, box, Op::Common, {}, true, &record, reused);
  EXPECT_TRUE(first.IsValidated() && reused);
  EXPECT_TRUE(first.Solids.empty());
  const auto changed = field(new Geom_ImplicitSphere({}, .5));
  const auto result  = IO::Build(changed, box, Op::Common, {}, true, &record, reused);
  EXPECT_FALSE(reused);
  ASSERT_TRUE(result.IsValidated());
  EXPECT_EQ(result.Solids.size(), 1u);
  EXPECT_EQ(result.Classify({}, .001), TopAbs_IN);
  Body::Settings bad;
  bad.MaximumVolumeCells = 1;
  const auto failed      = IO::Build(box, changed, Op::Common, bad, true, &record, reused);
  EXPECT_FALSE(reused);
  EXPECT_FALSE(failed.IsValidated());
  EXPECT_TRUE(failed.Shape.IsNull() && failed.Boundary.Faces.empty());
}

TEST(BRepClass3dImplicitTrimIO, RejectsMalformedOrInconsistentInputAtomically)
{
  const auto box  = BRepPrimAPI_MakeBox(gp_Pnt(-2., -2., -2.), 4., 4., 4.).Solid();
  const auto f    = field(new Geom_ImplicitSphere({}, .5));
  auto       body = Body::Build(box, f, Op::Cut, {});
  ASSERT_TRUE(body.IsValidated());
  const auto record = stored(f, Op::Cut, body);
  auto       kept   = restore(record);
  const auto shape  = kept.Topology.Shape;
  const auto reject = [&](const std::string& bad) {
    std::istringstream input(bad);
    EXPECT_THROW(IO::Read(input, kept), Standard_DomainError);
    EXPECT_TRUE(kept.Topology.Shape.IsEqual(shape));
    EXPECT_FALSE(kept.Topology.IsValidated());
  };
  reject({});
  reject(record + "junk");
  reject(record + record);
  reject(record.substr(0, record.size() - 1));
  for (auto index : {size_t(0), record.find('1'), record.size() / 2, record.size() - 1})
  {
    auto bad = record;
    bad[index] ^= 2;
    reject(bad);
  }
  std::ostringstream stream;
  stream << "unchanged";
  const auto wrong = field(new Geom_ImplicitSphere({}, .8));
  EXPECT_THROW(IO::Write(wrong, Op::Cut, body, stream), Standard_DomainError);
  EXPECT_THROW(IO::Write(f, Op::Cut, kept.Topology, stream), Standard_DomainError);
  ASSERT_FALSE(body.Boundary.Edges.empty());
  body.Boundary.EdgeFaces.front()[1] = body.Boundary.EdgeFaces.front()[0];
  EXPECT_THROW(IO::Write(f, Op::Cut, body, stream), Standard_DomainError);
  EXPECT_EQ(stream.str(), "unchanged");
}

TEST(BRepClass3dImplicitTrimIO, RejectsInconsistentTopologyEvenWithCorrectChecksum)
{
  const auto box  = BRepPrimAPI_MakeBox(gp_Pnt(-2., -2., -2.), 4., 4., 4.).Solid();
  const auto f    = field(new Geom_ImplicitSphere({}, .5));
  auto       body = Body::Build(box, f, Op::Cut, {});
  ASSERT_TRUE(body.IsValidated());
  ASSERT_EQ(body.Shells.size(), 2u);
  const auto good = stored(f, Op::Cut, body);
  const auto get  = [&good](size_t pos) {
    std::uint32_t value = 0;
    for (int i = 3; i >= 0; --i)
      value = (value << 8) | static_cast<unsigned char>(good.at(pos + i));
    return value;
  };
  auto changed = [&good](size_t pos, std::uint32_t value) {
    auto bad = good;
    auto put = [&bad](size_t index, std::uint32_t data) {
      for (int i = 0; i < 4; ++i)
        bad.at(index + i) = static_cast<char>(data >> (8 * i));
    };
    put(pos, value);
    // Independent byte-wise Adler-32. Deliberately get past the framing
    // check so that invalid geometry and graph references reach the reader.
    std::uint32_t a = 1, b = 0;
    for (size_t i = 0; i + 4 < bad.size(); ++i)
    {
      a = (a + static_cast<unsigned char>(bad[i])) % 65521;
      b = (b + a) % 65521;
    }
    put(bad.size() - 4, (b << 16) | a);
    return bad;
  };
  const auto flags = good.find('\n') + 1;
  ASSERT_NE(flags, 0u);
  ASSERT_EQ(changed(flags, 1), good);
  const auto faces = flags + 16 + get(flags + 12);
  ASSERT_EQ(get(faces), body.Boundary.Faces.size());
  ASSERT_EQ(get(good.size() - 16), 2u);
  auto       kept      = restore(good);
  const auto original  = kept.Topology.Shape;
  const auto duplicate = changed(good.size() - 8, get(good.size() - 12));
  for (const auto& corrupt : {
         changed(flags + 4, 2),      // operation
         changed(flags + 12, 65537), // primitive byte count
         changed(faces, UINT32_MAX),
         changed(faces + 4, 65),          // source id
         changed(faces + 8, get(faces)),  // component index
         changed(faces + 12, get(faces)), // region index
         changed(faces + 20, 0x7ff80000), // non-finite tolerance
         changed(faces + 20, 0x3ff00000), // tolerance >= 1 mm
         duplicate                        // one shell used twice
       })
  {
    std::istringstream input(corrupt);
    EXPECT_THROW(IO::Read(input, kept), Standard_DomainError);
    EXPECT_TRUE(kept.Topology.Shape.IsEqual(original));
  }
  bool reused = true;
  EXPECT_THROW(IO::Build(box, f, Op::Cut, {}, true, &duplicate, reused), Standard_DomainError);
  EXPECT_FALSE(reused);
  std::ostringstream stream;
  auto&              shell  = body.Shells.front();
  const auto         parent = shell.Parent;
  shell.Parent              = 0;
  EXPECT_THROW(IO::Write(f, Op::Cut, body, stream), Standard_DomainError);
  shell.Parent = parent;
  shell.Euler  = 3;
  EXPECT_THROW(IO::Write(f, Op::Cut, body, stream), Standard_DomainError);
  EXPECT_TRUE(stream.str().empty());
}

TEST(BRepClass3dImplicitTrimIO, UnverifiedGraphAndCancellationNeverReplaceLiveResults)
{
  const auto box   = BRepPrimAPI_MakeBox(gp_Pnt(-2., -2., -2.), 4., 4., 4.).Solid();
  const auto f     = field(new Geom_ImplicitSphere({}, .5));
  const auto other = field(new Geom_ImplicitSphere({}, .8));
  const auto body  = Body::Build(box, f, Op::Cut, {});
  ASSERT_TRUE(body.IsValidated());
  const auto good     = stored(f, Op::Cut, body);
  auto       kept     = restore(good);
  const auto original = kept.Topology.Shape;

  struct Stop : BRepClass3d_ImplicitWork::Control
  {
    bool IsCancelled() const override { return true; }
  } control;

  {
    BRepClass3d_ImplicitWork::Scope cancel(control);
    std::istringstream              input(good);
    EXPECT_THROW(IO::Read(input, kept), Standard_AbortiveTransaction);
    EXPECT_TRUE(kept.Topology.Shape.IsEqual(original));
    std::ostringstream output;
    EXPECT_THROW(IO::Write(f, Op::Cut, body, output), Standard_AbortiveTransaction);
    EXPECT_TRUE(output.str().empty());
  }
  // Another sphere yields identical incidence. Only the authoritative
  // equation establishes which side of the cavity this witness lies on.
  bool       reused = true;
  const auto fresh  = IO::Build(box, other, Op::Cut, {}, true, &good, reused);
  ASSERT_TRUE(fresh.IsValidated());
  EXPECT_FALSE(reused);
  EXPECT_EQ(fresh.Boundary.EdgeFaces, body.Boundary.EdgeFaces);
  EXPECT_EQ(fresh.Classify({.65, 0., 0.}, .001), TopAbs_OUT);
  EXPECT_EQ(body.Classify({.65, 0., 0.}, .001), TopAbs_IN);
  EXPECT_EQ(kept.Topology.Classify({.65, 0., 0.}, .001), TopAbs_UNKNOWN);
  const auto recovered = IO::Build(box, f, Op::Cut, {}, true, &good, reused);
  ASSERT_TRUE(recovered.IsValidated() && reused);
  EXPECT_EQ(recovered.Classify({.65, 0., 0.}, .001), TopAbs_IN);
}
