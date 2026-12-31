// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#include <BRepClass3d_ImplicitBody.hxx>
#include <BRepClass3d_ImplicitBodyContact.pxx>
#include <BRepClass3d_ImplicitContactTree.hxx>
#include <BRepClass3d_ImplicitIncidence.pxx>
#include <BRepClass3d_ImplicitWork.hxx>
#include <BRep_ImplicitIO.hxx>
#include <BRep_Tool.hxx>
#include <BRep_Builder.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepPrimAPI_MakeWedge.hxx>
#include <BRepTools.hxx>
#include <Geom_ImplicitDifferentialBounds.hxx>
#include <Geom_ImplicitGyroid.hxx>
#include <Geom_ImplicitSphere.hxx>
#include <NCollection_IndexedMap.hxx>
#include <Standard_AbortiveTransaction.hxx>
#include <Standard_DomainError.hxx>
#include <Standard_NotImplemented.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>
#include <gtest/gtest.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <sstream>
#include <thread>

namespace
{
using Body      = BRepClass3d_ImplicitBody;
using Work      = BRepClass3d_ImplicitWork;
using Op        = Body::Trim::Operation;
using Map       = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;
const double pi = std::acos(-1.);

TopoDS_Face field(const occ::handle<Geom_ImplicitField>& fn)
{
  TopoDS_Face shape;
  BRep_Builder()
    .MakeImplicitFace(shape, fn, gp_Pnt(-30, -30, -30), gp_Pnt(30, 30, 30), TopLoc_Location(), .1);
  return shape;
}

TopoDS_Face ball(double r, const gp_Pnt& p = {})
{
  return field(new Geom_ImplicitSphere(p, r));
}

TopoDS_Face gyroid(double level = 0., double period = 10.)
{
  return field(new Geom_ImplicitGyroid(period, level));
}

TopoDS_Solid cube(double r = 2.)
{
  return BRepPrimAPI_MakeBox(gp_Pnt(-r, -r, -r), 2 * r, 2 * r, 2 * r).Solid();
}

std::string snapshot(const TopoDS_Solid& stock, const TopoDS_Face& f)
{
  std::ostringstream s;
  BRepTools::Write(stock, s);
  BRep_ImplicitIO::Write(f, s);
  return s.str();
}

void audit(const Body::Result& body)
{
  ASSERT_TRUE(body.IsValidated()) << body.Boundary.Reason;
  const auto& boundary = body.Boundary;
  ASSERT_FALSE(body.Shape.IsNull());
  EXPECT_EQ(body.Shape.ShapeType(), TopAbs_COMPOUND);
  EXPECT_EQ(body.FaceWitnesses, boundary.Faces.size());
  EXPECT_LE(body.MaxPCurveDeviation, boundary.CurveBound);
  EXPECT_LE(body.MaxTolerance, .1);
  EXPECT_LE(boundary.SurfaceBound, .1);
  EXPECT_LE(body.VolumeUpper - body.VolumeLower, body.VolumeTolerance);
  EXPECT_LE(body.VolumeLower, body.VolumeUpper);
  EXPECT_FALSE(body.Solids.empty());
  EXPECT_GT(body.VolumeCells, 0u);
  EXPECT_GT(body.RegionCells, 0u);
  EXPECT_GT(body.ContactPairs, 0u);
  Map faces, edges, vertices;
  TopExp::MapShapes(body.Shape, TopAbs_FACE, faces);
  TopExp::MapShapes(body.Shape, TopAbs_EDGE, edges);
  TopExp::MapShapes(body.Shape, TopAbs_VERTEX, vertices);
  ASSERT_EQ(size_t(faces.Extent()), boundary.Faces.size());
  ASSERT_EQ(size_t(edges.Extent()), boundary.Edges.size());
  ASSERT_EQ(size_t(vertices.Extent()), boundary.Vertices.size());
  for (const auto& face : boundary.Faces)
  {
    ASSERT_TRUE(faces.Contains(face));
    EXPECT_TRUE(faces(faces.FindIndex(face)).IsEqual(face));
    TopLoc_Location location;
    EXPECT_TRUE(BRep_Tool::Triangulation(face, location).IsNull());
  }
  std::vector<std::array<int, 2>> use(boundary.Edges.size());
  for (TopExp_Explorer e(body.Shape, TopAbs_EDGE); e.More(); e.Next())
  {
    const auto& shape = e.Current();
    ASSERT_TRUE(shape.Orientation() == TopAbs_FORWARD || shape.Orientation() == TopAbs_REVERSED);
    ++use[edges.FindIndex(shape) - 1][shape.Orientation() == TopAbs_FORWARD ? 0 : 1];
  }
  size_t segments = 0;
  for (size_t i = 0; i < boundary.Edges.size(); ++i)
  {
    const auto& e = boundary.Edges[i];
    ASSERT_TRUE(edges.Contains(e));
    EXPECT_EQ(use[edges.FindIndex(e) - 1], (std::array<int, 2>{1, 1}));
    segments += boundary.Preview.EdgeNodes[i].size() - 1;
  }
  EXPECT_EQ(body.SeamSegments, segments);
  for (const auto& v : boundary.Vertices)
    EXPECT_TRUE(vertices.Contains(v));

  size_t          usedShells = 0, usedFaces = 0, triangles = 0;
  TopoDS_Iterator material(body.Shape);
  for (int i = 0; i < int(body.Solids.size()); ++i)
  {
    const auto& solid = body.Solids[i];
    ASSERT_TRUE(material.More());
    EXPECT_TRUE(material.Value().IsEqual(solid.Shape));
    EXPECT_EQ(material.Value().ShapeType(), TopAbs_SOLID);
    EXPECT_TRUE(solid.Shape.Closed());
    EXPECT_EQ(solid.Shape.Orientation(), TopAbs_FORWARD);
    EXPECT_GT(solid.VolumeLower, 0.);
    EXPECT_LE(solid.VolumeLower, solid.VolumeUpper);
    EXPECT_GT(solid.Clearance, 0.);
    const auto state = body.Query(solid.Interior, solid.Clearance / 2);
    EXPECT_EQ(state.State, TopAbs_IN);
    EXPECT_EQ(state.Region, i);
    EXPECT_GE(state.DistanceLowerBound, solid.Clearance);
    for (int j = 0; j < int(body.Solids.size()); ++j)
      EXPECT_EQ(body.Classify(solid.Interior, 0., j), i == j ? TopAbs_IN : TopAbs_OUT);
    TopoDS_Iterator shells(solid.Shape);
    ASSERT_FALSE(solid.Shells.empty());
    for (int j : solid.Shells)
    {
      ASSERT_TRUE(shells.More());
      const auto& shell = body.Shells.at(j);
      EXPECT_TRUE(shells.Value().IsEqual(shell.Shape));
      EXPECT_EQ(shell.Shape.Orientation(), TopAbs_FORWARD);
      EXPECT_TRUE(shell.Shape.Closed());
      EXPECT_TRUE(BRep_Tool::IsClosed(shell.Shape));
      EXPECT_EQ(shell.Region, i);
      EXPECT_EQ(shell.Cavity, j != solid.Shells.front());
      if (shell.Cavity)
        EXPECT_EQ(shell.Parent, solid.Shells.front());
      EXPECT_EQ(shell.Euler % 2, 0);
      EXPECT_LE(shell.Euler, 2);
      triangles += shell.Triangles;
      ++usedShells;
      TopoDS_Iterator members(shells.Value());
      for (int f : shell.Faces)
      {
        ASSERT_TRUE(members.More());
        EXPECT_TRUE(members.Value().IsEqual(boundary.Faces.at(f)));
        EXPECT_EQ(boundary.FaceComponents.at(f), j);
        EXPECT_EQ(boundary.FaceRegions.at(f), i);
        ++usedFaces;
        members.Next();
      }
      EXPECT_FALSE(members.More());
      shells.Next();
    }
    EXPECT_FALSE(shells.More());
    material.Next();
  }
  EXPECT_FALSE(material.More());
  EXPECT_EQ(usedFaces, boundary.Faces.size());
  EXPECT_EQ(usedShells, body.Shells.size());
  EXPECT_EQ(triangles, boundary.Preview.Triangles.size());
}

void refuses(const Body::Result& result)
{
  EXPECT_FALSE(result.IsValidated());
  EXPECT_FALSE(result.Boundary.IsDone());
  EXPECT_FALSE(result.Boundary.Reason.empty());
  EXPECT_TRUE(result.Shape.IsNull());
  EXPECT_TRUE(result.Boundary.Boundary.IsNull());
  EXPECT_TRUE(result.Boundary.Preview.Nodes.empty());
  EXPECT_TRUE(result.Boundary.Faces.empty());
  EXPECT_TRUE(result.Shells.empty() && result.Solids.empty());
  EXPECT_EQ(result.VolumeLower, 0.);
  EXPECT_EQ(result.VolumeUpper, 0.);
  EXPECT_EQ(result.Classify(gp_Pnt(), .01), TopAbs_UNKNOWN);
}

void encloses(const Body::Result& body, double volume)
{
  EXPECT_LE(body.VolumeLower, volume);
  EXPECT_GE(body.VolumeUpper, volume);
}

void complementary(const Body::Result& a, const Body::Result& b, double volume)
{
  EXPECT_LE(a.VolumeLower + b.VolumeLower, volume);
  EXPECT_GE(a.VolumeUpper + b.VolumeUpper, volume);
}
} // namespace

TEST(BRepClass3dImplicitBody, PeriodicGyroidBothSignsShareEverySeam)
{
  const auto stock      = BRepPrimAPI_MakeBox(10., 10., 10.).Solid();
  const auto fieldShape = gyroid();
  const auto before     = snapshot(stock, fieldShape);
  for (auto op : {Op::Common, Op::Cut})
  {
    auto body = Body::Build(stock, fieldShape, op, {});
    ASSERT_NO_FATAL_FAILURE(audit(body));
    ASSERT_EQ(body.Solids.size(), 1u);
    ASSERT_EQ(body.Shells.size(), 1u);
    EXPECT_EQ(body.Shells[0].Euler, -2);
    EXPECT_EQ(body.Boundary.Faces.size(), 13u);
    EXPECT_EQ(body.Boundary.Edges.size(), 30u);
    EXPECT_EQ(body.Boundary.Vertices.size(), 19u);
    EXPECT_EQ(body.Boundary.PointContacts.size(), 2u);
    EXPECT_GT(body.SeamSegments, body.Boundary.Edges.size());
    // Central inversion in a complete period swaps the signs.
    encloses(body, 500.);
    body.Boundary.Preview = {};
    for (int i = 1; i < 10; ++i)
      for (int j = 1; j < 10; ++j)
        for (int k = 1; k < 10; ++k)
        {
          const double w = pi / 5;
          const double f = std::sin(w * i) * std::cos(w * j) + std::sin(w * j) * std::cos(w * k)
                           + std::sin(w * k) * std::cos(w * i);
          if (std::abs(f) > 1.e-6)
            EXPECT_EQ(body.Classify(gp_Pnt(i, j, k), 0., 0),
                      (f < 0) == (op == Op::Common) ? TopAbs_IN : TopAbs_OUT);
        }
    EXPECT_EQ(body.Classify(gp_Pnt(5, 5, 5), .001), TopAbs_ON);
    // Each flat cap has a single active constraint here. Its witnesses
    // must still have positive clearance after rounding to world space.
    const double t = op == Op::Common ? 8.75 : 1.25;
    for (int axis = 1; axis <= 3; ++axis)
      for (double wall : {0., 10.})
      {
        gp_Pnt on(t, t, t);
        on.SetCoord(axis, wall);
        const auto q = body.Query(on, .1, 0);
        ASSERT_EQ(q.State, TopAbs_ON);
        EXPECT_EQ(body.Classify(q.Inside, 0., 0), TopAbs_IN);
        EXPECT_EQ(body.Classify(q.Outside, 0., 0), TopAbs_OUT);
      }
    EXPECT_EQ(snapshot(stock, fieldShape), before);
  }
}

namespace
{
struct TestInterval
{
  int Low, High;

  void extend(const TestInterval& b)
  {
    Low  = std::min(Low, b.Low);
    High = std::max(High, b.High);
  }

  int axis() const { return 0; }

  int key(int, int) const { return Low + High; }

  bool overlaps(const TestInterval& b) const { return Low <= b.High && b.Low <= High; }
};

// Each interval overlaps exactly its three nearest neighbors on either
// side, including contact at the endpoint. Use an odd, non-power-of-two
// count to exercise uneven splits, full batches and one partial batch.
template <int LeafSize>
struct TestTree : BRepClass3d_ImplicitContactTree<TestInterval, LeafSize>
{
  static constexpr int Count = 17003;

  static int position(int i) { return 2 * i % Count; }

  TestTree()
      : BRepClass3d_ImplicitContactTree<TestInterval, LeafSize>(Count)
  {
    for (int i = 0; i < Count; ++i)
      this->Boxes.push_back({position(i), position(i) + 3});
    this->Build();
  }

  void verify(size_t& tests, bool serial)
  {
    const auto                    caller = std::this_thread::get_id();
    std::vector<std::atomic<int>> seen(3 * Count);
    for (auto& n : seen)
      n.store(0);
    size_t pairs  = 0;
    auto   charge = [&](size_t n) {
      EXPECT_EQ(std::this_thread::get_id(), caller);
      tests += n;
    };
    auto visit = [&](int i, int j) {
      if (serial && std::this_thread::get_id() != caller)
        return false;
      const int a = position(i), b = position(j);
      const int d = std::abs(a - b);
      return d >= 1 && d <= 3 && seen[3 * std::min(a, b) + d - 1].fetch_add(1) == 0;
    };
    ASSERT_TRUE(this->Audit(pairs, charge, visit, LeafSize == 6));
    EXPECT_EQ(pairs, 3u * Count - 6);
    EXPECT_GE(tests, pairs);
    for (int i = 0; i < Count; ++i)
      for (int d = 1; d <= 3; ++d)
        ASSERT_EQ(seen[3 * i + d - 1].load(), i + d < Count ? 1 : 0);

    // One forbidden pair among the final leaves must still reject the result.
    auto reject = [](int i, int j) { return std::min(position(i), position(j)) != Count - 2; };
    EXPECT_FALSE(this->Audit(pairs, charge, reject, LeafSize == 6));

    struct Cancel final : Work::Control
    {
      std::atomic<bool> Requested{false};

      bool IsCancelled() const override { return Requested.load(); }
    } cancel;

    Work::Scope scope(cancel);
    const auto  stop = [&](int, int) {
      cancel.Requested.store(true);
      return true;
    };
    EXPECT_THROW(this->Audit(pairs, charge, stop), Standard_AbortiveTransaction);
  }
};
} // namespace

TEST(BRepClass3dImplicitBody, ContactBatchesCheckAllPairsCancelAndHonorBusyPool)
{
  size_t nativeTests = 0, displayTests = 0;
  TestTree<6>().verify(nativeTests, false);
  TestTree<4>().verify(displayTests, false);
  auto&                    pool = *OSD_ThreadPool::DefaultPool();
  OSD_ThreadPool::Launcher busy(pool, pool.NbThreads());
  size_t                   serialNative = 0, serialDisplay = 0;
  TestTree<6>().verify(serialNative, true);
  TestTree<4>().verify(serialDisplay, true);
  EXPECT_EQ(nativeTests, serialNative);
  EXPECT_EQ(displayTests, serialDisplay);
}

TEST(BRepClass3dImplicitBody, HighValenceCapRetainsFirstUseIncludingMatchedEdges)
{
  BRepClass3d_Trim::SegmentIndex index(2049, 2048);
  for (int i = 1; i <= 2048; ++i)
    ASSERT_EQ(index.insert(0, i, 3 * i), -1);
  for (int i = 2048; i >= 1; --i)
  {
    ASSERT_EQ(index.insert(i, 0, 3 * i + 1), 3 * i);
    ASSERT_EQ(index.insert(0, i, 3 * i + 2), 3 * i);
  }
  EXPECT_EQ(index.size(), 2048u);
}

TEST(BRepClass3dImplicitBody, LargePeriodicArraysKeepOneCheckedSolidWithOnlyExteriorCaps)
{
  for (const auto& [n, pitch] : {std::pair{10, 1.}, std::pair{20, .5}, std::pair{20, 1.}})
  {
    SCOPED_TRACE(n);
    SCOPED_TRACE(pitch);
    const double size  = pitch * n;
    const auto   stock = BRepPrimAPI_MakeBox(size, size, size).Solid();
    const auto   fn    = gyroid(0., pitch);
    for (auto op : {Op::Common, Op::Cut})
    {
      auto body = Body::Build(stock, fn, op, {});
      ASSERT_NO_FATAL_FAILURE(audit(body));
      const auto& g = body.Boundary;
      ASSERT_EQ(body.Solids.size(), 1u);
      ASSERT_EQ(body.Shells.size(), 1u);
      EXPECT_EQ(std::count(g.Sources.begin(), g.Sources.end(), -1), 1);
      EXPECT_EQ(g.PointContacts.size(), 2u);
      EXPECT_TRUE(g.UsedPeriodicGyroid);
      EXPECT_EQ(g.Faces.size(), size_t(12 * n + 1));
      EXPECT_EQ(g.Edges.size(), size_t(36 * n - 6));
      EXPECT_EQ(g.Vertices.size(), size_t(24 * n - 5));
      EXPECT_LE(g.Cells, 4000000u);
      EXPECT_LE(g.Preview.Triangles.size(), 600000u);
      if (n == 20)
        EXPECT_LE(g.SurfaceBound, .098 * pitch);
      EXPECT_LT(body.VolumeCells, 50000u);
      encloses(body, .5 * size * size * size);
      // The classification is independent of every generated triangle.
      body.Boundary.Preview = {};
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
          for (int k = 0; k < n; ++k)
          {
            for (double offset : {.125, .875})
            {
              const bool inside = (offset > .5) == (op == Op::Common);
              EXPECT_EQ(body.Classify(
                          gp_Pnt((i + offset) * pitch, (j + offset) * pitch, (k + offset) * pitch),
                          0.,
                          0),
                        inside ? TopAbs_IN : TopAbs_OUT);
            }
            if (i && j && k)
              EXPECT_EQ(body.Classify(gp_Pnt(i * pitch, j * pitch, k * pitch), .001), TopAbs_ON);
          }
    }
  }
}

TEST(BRepClass3dImplicitBody,
     RectangularRepeatScalesAbsoluteVolumeUncertaintyWithoutBypassingLimits)
{
  auto       stock  = BRepPrimAPI_MakeBox(gp_Pnt(-6., -2., 2.), 12., 4., 6.).Solid();
  auto       fn     = gyroid(0., 2.);
  const auto common = Body::Build(fn, stock, Op::Common, {});
  ASSERT_NO_FATAL_FAILURE(audit(common));
  encloses(common, 144.);
  gp_Trsf move;
  move.SetRotation(gp_Ax1(gp_Pnt(), gp_Dir(1., 2., 3.)), .41);
  move.SetTranslationPart(gp_Vec(1., 7., -4.));
  const TopLoc_Location location(move);
  stock.Move(location);
  fn.Move(location);
  Body::Settings opts;
  opts.VolumeTolerance    = 1.;
  opts.Boundary.Tolerance = .04;
  const auto cut          = Body::Build(stock, fn, Op::Cut, opts);
  ASSERT_NO_FATAL_FAILURE(audit(cut));
  EXPECT_LE(cut.Boundary.SurfaceBound, .04);
  EXPECT_GT(cut.VolumeCells, common.VolumeCells);
  EXPECT_LE(cut.VolumeUpper - cut.VolumeLower, 1.);
  encloses(cut, 144.);
  complementary(common, cut, 288.);
  EXPECT_EQ(cut.Classify(gp_Pnt(-5.75, -1.75, 2.25).Transformed(move), 0.), TopAbs_IN);
  opts.MaximumVolumeCells = common.VolumeCells;
  const auto tooTight     = Body::Build(stock, fn, Op::Cut, opts);
  refuses(tooTight);
  EXPECT_EQ(tooTight.Boundary.Reason, "body_volume_budget");
  opts                     = {};
  opts.MaximumContactTests = 1;
  const auto noCheck       = Body::Build(stock, fn, Op::Cut, opts);
  refuses(noCheck);
  EXPECT_EQ(noCheck.Boundary.Reason, "body_contact_budget");
}

TEST(BRepClass3dImplicitBody, CenteredPeriodicBoxesKeepThePhaseAndBothMaterialSigns)
{
  const auto stock = BRepPrimAPI_MakeBox(gp_Pnt(-3., -4., -1.), 6., 8., 2.).Solid();
  // Odd, even, odd half-period offsets. Reflect two *different*
  // coordinate directions to restore the phase of the products.
  for (double level : {0., .23, -.23, 1.49, -1.49})
  {
    SCOPED_TRACE(level);
    const auto f      = gyroid(level, 2.);
    const auto common = Body::Build(stock, f, Op::Common, {});
    const auto cut    = Body::Build(stock, f, Op::Cut, {});
    ASSERT_NO_FATAL_FAILURE(audit(common));
    ASSERT_NO_FATAL_FAILURE(audit(cut));
    ASSERT_TRUE(common.Boundary.UsedPeriodicGyroid);
    ASSERT_TRUE(cut.Boundary.UsedPeriodicGyroid);
    complementary(common, cut, 96.);
    if (!level)
      encloses(common, 48.);
    if (std::abs(level) > 1.)
    {
      ASSERT_EQ((level > 0. ? cut : common).Solids.size(), 96u);
      ASSERT_EQ((level > 0. ? common : cut).Shells.size(), 97u);
    }
    for (int i = -11; i < 12; i += 2)
      for (int j = -15; j < 16; j += 2)
        for (int k = -3; k < 4; k += 2)
        {
          const double a = i * pi / 4, b = j * pi / 4, c = k * pi / 4;
          const double v =
            std::sin(a) * std::cos(b) + std::sin(b) * std::cos(c) + std::sin(c) * std::cos(a);
          if (std::abs(v - level) < 1.e-6)
            continue;
          const gp_Pnt p(i * .25, j * .25, k * .25);
          ASSERT_EQ(common.Classify(p, 0.), v < level ? TopAbs_IN : TopAbs_OUT);
          ASSERT_EQ(cut.Classify(p, 0.), v > level ? TopAbs_IN : TopAbs_OUT);
        }
  }
}

TEST(BRepClass3dImplicitBody, PeriodicIslandsAndCavitiesRetainDistinctOwners)
{
  const auto     stock = BRepPrimAPI_MakeBox(10., 10., 10.).Solid();
  const auto     fn    = gyroid(1.49, 2.);
  Body::Settings limits;
  limits.VolumeTolerance = .1;
  const auto cut         = Body::Build(stock, fn, Op::Cut, limits);
  const auto common      = Body::Build(stock, fn, Op::Common, {});
  ASSERT_TRUE(cut.IsValidated()) << cut.Boundary.Reason;
  ASSERT_TRUE(common.IsValidated()) << common.Boundary.Reason;
  ASSERT_TRUE(cut.Boundary.UsedPeriodicGyroid && common.Boundary.UsedPeriodicGyroid);
  ASSERT_EQ(cut.Solids.size(), 1000u);
  ASSERT_EQ(cut.Shells.size(), 1000u);
  ASSERT_EQ(common.Solids.size(), 1u);
  ASSERT_EQ(common.Shells.size(), 1001u);
  EXPECT_LE(cut.VolumeUpper - cut.VolumeLower, limits.VolumeTolerance);
  complementary(common, cut, 1000.);
  std::vector<int> owners(cut.Solids.size());
  for (int i = 1; i < 40; i += 2)
    for (int j = 1; j < 40; j += 2)
      for (int k = 1; k < 40; k += 2)
      {
        const double a = i * pi / 4, b = j * pi / 4, c = k * pi / 4;
        if (std::sin(a) * std::cos(b) + std::sin(b) * std::cos(c) + std::sin(c) * std::cos(a)
            < 1.49)
          continue;
        const gp_Pnt center(.25 * i, .25 * j, .25 * k);
        const auto   q = cut.Query(center, .001);
        ASSERT_EQ(q.State, TopAbs_IN);
        ASSERT_GE(q.Region, 0);
        ASSERT_EQ(++owners.at(q.Region), 1);
        ASSERT_EQ(common.Classify(center, .001), TopAbs_OUT);
      }
  for (size_t i = 0; i < cut.Solids.size(); ++i)
  {
    ASSERT_EQ(owners[i], 1);
    const auto& solid = cut.Solids[i];
    ASSERT_GT(solid.VolumeLower, 0.);
    // At a maximum, the phase Hessian norm <= 2 gives an interior
    // ball of radius sqrt(1.5-1.49)/pi. Independently computed witness
    // balls can give slightly different lower bounds on congruent parts.
    EXPECT_GE(solid.VolumeUpper, 4. * pi / 3 * std::pow(.1 / pi, 3));
    EXPECT_LE(solid.VolumeLower, cut.Solids.front().VolumeUpper);
    EXPECT_GE(solid.VolumeUpper, cut.Solids.front().VolumeLower);
    EXPECT_EQ(cut.Query(solid.Interior, 0.).Region, int(i));
  }
}

TEST(BRepClass3dImplicitBody, OneClosedFieldFaceAndMatchingCavity)
{
  const auto     stock  = cube();
  const auto     f      = ball(1.);
  const auto     before = snapshot(stock, f);
  Body::Settings limits;
  limits.VolumeTolerance = .01;
  auto common            = Body::Build(f, stock, Op::Common, limits);
  auto cut               = Body::Build(stock, f, Op::Cut, limits);
  ASSERT_NO_FATAL_FAILURE(audit(common));
  ASSERT_NO_FATAL_FAILURE(audit(cut));
  const double volume = 4 * pi / 3;
  encloses(common, volume);
  encloses(cut, 64 - volume);
  complementary(common, cut, 64.);
  ASSERT_EQ(common.Shells.size(), 1u);
  EXPECT_EQ(common.Shells.front().Euler, 2);
  ASSERT_EQ(common.Boundary.Faces.size(), 1u);
  EXPECT_TRUE(common.Boundary.Faces.front().Closed());
  EXPECT_TRUE(BRep_Tool::IsImplicit(common.Boundary.Faces.front()));
  EXPECT_TRUE(common.Boundary.Edges.empty());
  EXPECT_EQ(common.MaxPCurveDeviation, 0.);
  ASSERT_EQ(cut.Solids.size(), 1u);
  ASSERT_EQ(cut.Shells.size(), 2u);
  const auto& cavity = cut.Shells.at(cut.Solids[0].Shells.back());
  EXPECT_TRUE(cavity.Cavity);
  ASSERT_EQ(cavity.Faces.size(), 1u);
  EXPECT_EQ(cut.Boundary.Faces.at(cavity.Faces.front()).Orientation(), TopAbs_REVERSED);
  for (auto* body : {&common, &cut})
  {
    auto root = body->Query(gp_Pnt(1, 0, 0), 1.e-5, 0);
    EXPECT_EQ(root.State, TopAbs_ON);
    EXPECT_EQ(root.Region, 0);
    EXPECT_LE(root.WitnessDistanceUpperBound, 1.e-5);
    EXPECT_LE(root.WitnessBracketWidth, 1.e-5 / 256.);
    EXPECT_EQ(body->Classify(root.Inside, 0.), TopAbs_IN);
    EXPECT_EQ(body->Classify(root.Outside, 0.), TopAbs_OUT);
    EXPECT_EQ(body->Classify(gp_Pnt(), 0.), body == &common ? TopAbs_IN : TopAbs_OUT);
  }
  EXPECT_EQ(snapshot(stock, f), before);
}

TEST(BRepClass3dImplicitBody, AnEmptyShellOrUnrestrictedFieldDoesNotClose)
{
  BRep_Builder builder;
  TopoDS_Shell s;
  builder.MakeShell(s);
  s.Closed(true);
  EXPECT_FALSE(BRep_Tool::IsClosed(s));
  auto raw = ball(1.);
  raw.Closed(true);
  builder.Add(s, raw);
  s.Closed(true);
  EXPECT_FALSE(BRep_Tool::IsClosed(s));

  const auto stock = cube();
  builder.MakeShell(s);
  TopoDS_Iterator faces(TopoDS_Iterator(stock).Value());
  builder.Add(s, faces.Value());
  s.Closed(true);
  EXPECT_FALSE(BRep_Tool::IsClosed(s));
  const auto body = Body::Build(stock, ball(1.), Op::Common, {});
  ASSERT_TRUE(body.IsValidated()) << body.Boundary.Reason;
  builder.MakeShell(s);
  builder.Add(s, body.Boundary.Faces.at(0));
  s.Closed(false);
  EXPECT_FALSE(BRep_Tool::IsClosed(s));
  builder.Add(s, body.Boundary.Faces.at(0));
  s.Closed(true);
  EXPECT_FALSE(BRep_Tool::IsClosed(s));
}

TEST(BRepClass3dImplicitBody, EmptyRegularizedMaterialHasNoSolidOrDisplay)
{
  const auto stock = cube();
  for (const auto& f : {ball(.5, gp_Pnt(3., 0., 0.)), ball(.5, gp_Pnt(2.5, 0., 0.))})
  {
    const auto empty = Body::Build(stock, f, Op::Common, {});
    EXPECT_TRUE(empty.IsValidated()) << empty.Boundary.Reason;
    ASSERT_FALSE(empty.Shape.IsNull());
    EXPECT_FALSE(TopoDS_Iterator(empty.Shape).More());
    EXPECT_TRUE(empty.Shells.empty() && empty.Solids.empty());
    EXPECT_EQ(empty.Classify(gp_Pnt(2, 0, 0), .1), TopAbs_OUT);
    EXPECT_EQ(empty.VolumeUpper, 0.);
    EXPECT_TRUE(empty.Boundary.Preview.Triangles.empty());
    const auto full = Body::Build(stock, f, Op::Cut, {});
    ASSERT_NO_FATAL_FAILURE(audit(full));
    encloses(full, 64.);
    EXPECT_EQ(full.Classify(gp_Pnt(2, 0, 0), 1.e-5), TopAbs_ON);
    EXPECT_EQ(full.Boundary.PointContacts.size(), empty.Boundary.PointContacts.size());
  }
  const auto tangent = Body::Build(stock, ball(1., gp_Pnt(1., 0., 0.)), Op::Cut, {});
  refuses(tangent);
  EXPECT_EQ(tangent.Boundary.Reason, "nonmanifold_tangent_cavity");
}

namespace
{
// Two concentric sheets, smooth even at the origin. Both radial and
// tangential Hessian eigenvalues are bounded by k^2 by |sin t| <= |t|.
class Bands : public Geom_ImplicitField, public Geom_ImplicitDifferentialBounds
{
public:
  explicit Bands(bool radial)
      : Radial(radial)
  {
  }

  double Value(const gp_Pnt& p) const override
  {
    return std::cos(k * (Radial ? p.XYZ().Modulus() : p.Z()));
  }

  gp_Vec Gradient(const gp_Pnt& p) const override
  {
    if (!Radial)
      return gp_Vec(0, 0, -k * std::sin(k * p.Z()));
    const auto r = p.XYZ().Modulus();
    return r == 0. ? gp_Vec() : gp_Vec(p.XYZ()) * (-k * std::sin(k * r) / r);
  }

  double LipschitzBound() const override { return k; }

  double HessianNormBound() const override { return k * k; }

  double ValueRoundoffBound() const override { return 1.e-13; }

  double GradientRoundoffBound() const override { return 1.e-12; }

private:
  const double k = pi / 2;
  bool         Radial;
};
} // namespace

TEST(BRepClass3dImplicitBody, ClosedSurfaceCannotOverrideTheFieldDuringQualification)
{
  // Inject faults only after a regular trim has been made. Its indices,
  // incidence and stored normals stay unchanged. Both independent checks
  // must still refuse it, without publishing any shell or material.
  struct Fault final : Bands, Work::Control
  {
    explicit Fault(Work::Phase target)
        : Bands(true),
          Target(target)
    {
    }

    bool IsCancelled() const override { return false; }

    void EnterPhase(Work::Phase phase) override { Active = phase == Target; }

    gp_Vec Gradient(const gp_Pnt& p) const override
    {
      const auto g = Bands::Gradient(p);
      return Active && Target == Work::Phase::ShellAssembly ? -g : g;
    }

    double Value(const gp_Pnt& p) const override
    {
      return Bands::Value(p) + (Active && Target == Work::Phase::Coverage ? .5 : 0.);
    }

    Work::Phase Target;
    bool        Active = false;
  };

  const auto stock = cube(1.25);
  for (auto phase : {Work::Phase::ShellAssembly, Work::Phase::Coverage})
  {
    const occ::handle<Fault> fault = new Fault(phase);
    const auto               f     = field(fault);
    {
      Work::Scope scope(*fault);
      const auto  failed = Body::Build(stock, f, Op::Cut, {});
      ASSERT_TRUE(fault->Active);
      refuses(failed);
      EXPECT_EQ(failed.Boundary.Reason,
                phase == Work::Phase::ShellAssembly ? "body_surface_orientation"
                                                    : "body_face_witness");
    }
    fault->Active        = false;
    const auto recovered = Body::Build(stock, f, Op::Cut, {});
    ASSERT_NO_FATAL_FAILURE(audit(recovered));
    ASSERT_EQ(recovered.Solids.size(), 1u);
    encloses(recovered, 4 * pi / 3);
  }
}

TEST(BRepClass3dImplicitBody, MaterialIslandInsideACavityUsesTheCorrectSolid)
{
  const auto f     = field(new Bands(true));
  const auto stock = BRepPrimAPI_MakeSphere(3.5).Solid();
  auto       body  = Body::Build(stock, f, Op::Cut, {});
  ASSERT_NO_FATAL_FAILURE(audit(body));
  ASSERT_EQ(body.Shells.size(), 3u);
  ASSERT_EQ(body.Solids.size(), 2u);
  const int inner = body.Query(gp_Pnt(), 0.).Region;
  const int outer = body.Query(gp_Pnt(3.2, 0, 0), 0.).Region;
  ASSERT_GE(inner, 0);
  ASSERT_GE(outer, 0);
  ASSERT_NE(inner, outer);
  const auto& island = body.Solids[inner];
  const auto& ring   = body.Solids[outer];
  ASSERT_EQ(island.Shells.size(), 1u);
  ASSERT_EQ(ring.Shells.size(), 2u);
  EXPECT_EQ(body.Shells[island.Shells[0]].Parent, ring.Shells[1]);
  EXPECT_EQ(body.Shells[ring.Shells[1]].Parent, ring.Shells[0]);
  EXPECT_EQ(body.Shells[ring.Shells[0]].Parent, -1);
  EXPECT_LE(island.VolumeLower, 4 * pi / 3);
  EXPECT_GE(island.VolumeUpper, 4 * pi / 3);
  const double target = 4 * pi / 3 * (3.5 * 3.5 * 3.5 - 27.);
  EXPECT_LE(ring.VolumeLower, target);
  EXPECT_GE(ring.VolumeUpper, target);
  body.Boundary.Preview = {};
  for (int i = 0; i < 80; ++i)
  {
    const double r = i * .05;
    const auto   p = gp_Pnt(r, 0, 0);
    EXPECT_EQ(body.Classify(p, .0001, inner),
              i == 20  ? TopAbs_ON
              : i < 20 ? TopAbs_IN
                       : TopAbs_OUT);
    EXPECT_EQ(body.Classify(p, .0001, outer),
              (i == 60 || i == 70) ? TopAbs_ON
              : i > 60 && i < 70   ? TopAbs_IN
                                   : TopAbs_OUT);
  }
}

TEST(BRepClass3dImplicitBody, SaddleSeparatesEightCavitiesFromEightMaterialIslands)
{
  const auto stock  = BRepPrimAPI_MakeBox(10., 10., 10.).Solid();
  const auto f      = gyroid(1.41422);
  const auto common = Body::Build(f, stock, Op::Common, {});
  const auto cut    = Body::Build(stock, f, Op::Cut, {});
  ASSERT_NO_FATAL_FAILURE(audit(common));
  ASSERT_NO_FATAL_FAILURE(audit(cut));
  ASSERT_EQ(common.Solids.size(), 1u);
  ASSERT_EQ(common.Shells.size(), 9u);
  ASSERT_EQ(cut.Solids.size(), 8u);
  ASSERT_EQ(cut.Shells.size(), 8u);
  EXPECT_EQ(cut.Boundary.Edges.size(), 0u);
  EXPECT_GT(cut.RegionCells, 1u);
  complementary(common, cut, 1000.);
  std::array<int, 8> maxima{};
  for (int i = 1; i < 8; i += 2)
    for (int j = 1; j < 8; j += 2)
      for (int k = 1; k < 8; k += 2)
      {
        const double a = i * pi / 4, b = j * pi / 4, c = k * pi / 4;
        const double value =
          std::sin(a) * std::cos(b) + std::sin(b) * std::cos(c) + std::sin(c) * std::cos(a);
        if (value < 1.49)
          continue;
        const gp_Pnt point(1.25 * i, 1.25 * j, 1.25 * k);
        EXPECT_EQ(common.Classify(point, .001), TopAbs_OUT);
        auto q = cut.Query(point, .001);
        ASSERT_EQ(q.State, TopAbs_IN);
        ASSERT_GE(q.Region, 0);
        ++maxima.at(q.Region);
        for (int s = 0; s < 8; ++s)
          EXPECT_EQ(cut.Classify(point, .001, s), s == q.Region ? TopAbs_IN : TopAbs_OUT);
      }
  for (int count : maxima)
    EXPECT_EQ(count, 1);
}

TEST(BRepClass3dImplicitBody, RepeatedSheetsHaveDistinctMaterialIntervals)
{
  const auto     f = field(new Bands(false));
  const gp_Ax2   frame(gp_Pnt(0, 0, -3.5), gp_Dir(0, 0, 1));
  const auto     stock = BRepPrimAPI_MakeCylinder(frame, 1., 7.).Solid();
  Body::Settings limits;
  limits.VolumeTolerance = .07;
  for (auto op : {Op::Common, Op::Cut})
  {
    auto result = Body::Build(stock, f, op, limits);
    ASSERT_NO_FATAL_FAILURE(audit(result));
    ASSERT_EQ(result.Solids.size(), op == Op::Common ? 2u : 3u);
    encloses(result, (op == Op::Common ? 4. : 3.) * pi);

    struct Interval
    {
      double Min, Max;
    };

    const std::vector<Interval> lobes = {{-3., -1.}, {1., 3.}};
    const std::vector<Interval> gaps  = {{-3.5, -3.}, {-1., 1.}, {3., 3.5}};
    for (const auto& range : (op == Op::Common ? lobes : gaps))
    {
      const auto q = result.Query(gp_Pnt(.3, .4, (range.Min + range.Max) * .5), .01);
      ASSERT_EQ(q.State, TopAbs_IN);
      ASSERT_GE(q.Region, 0);
      const auto& solid = result.Solids.at(q.Region);
      EXPECT_LE(solid.VolumeLower, pi * (range.Max - range.Min));
      EXPECT_GE(solid.VolumeUpper, pi * (range.Max - range.Min));
      for (int j = 0; j <= 80; ++j)
      {
        const double z        = (j - 40) * .1;
        const auto   expected = z < range.Min || z > range.Max     ? TopAbs_OUT
                                : z == range.Min || z == range.Max ? TopAbs_ON
                                                                   : TopAbs_IN;
        EXPECT_EQ(result.Classify(gp_Pnt(.2, .3, z), .001, q.Region), expected);
      }
    }
  }
}

TEST(BRepClass3dImplicitBody, PlacedGyroidRetainsTinyCornerSolidAndClassifiesInWorldSpace)
{
  gp_Trsf move;
  move.SetRotation(gp_Ax1(gp_Pnt(), gp_Dir(.3, -.4, 1.)), .57);
  move.SetTranslationPart(gp_Vec(63., -21., 14.));
  auto stock = BRepPrimAPI_MakeBox(10., 10., 10.).Solid();
  auto f     = gyroid(.21, 11.);
  stock.Move(TopLoc_Location(move));
  f.Move(TopLoc_Location(move));
  const auto before = snapshot(stock, f);
  const auto body   = Body::Build(f, stock, Op::Common, {});
  ASSERT_NO_FATAL_FAILURE(audit(body));
  ASSERT_EQ(body.Solids.size(), 2u);
  const gp_Pnt p(.05, .05, .05);
  EXPECT_EQ(body.Classify(p, .001), TopAbs_OUT);
  const int corner = body.Query(p.Transformed(move), .001).Region;
  ASSERT_GE(corner, 0);
  const double intercept = 11 * std::asin(.21) / (2 * pi);
  for (int j = 1; j <= 3; ++j)
  {
    gp_Pnt wall = p;
    wall.SetCoord(j, 0.);
    const auto face = body.Query(wall.Transformed(move), .001, corner);
    ASSERT_EQ(face.State, TopAbs_ON);
    EXPECT_EQ(body.Classify(face.Inside, 0., corner), TopAbs_IN);
    EXPECT_EQ(body.Classify(face.Outside, 0., corner), TopAbs_OUT);
    gp_Pnt rim;
    rim.SetCoord(j, intercept);
    const auto contact = body.Query(rim.Transformed(move), .001, corner);
    ASSERT_EQ(contact.State, TopAbs_ON);
    EXPECT_EQ(body.Classify(contact.Inside, 0., corner), TopAbs_IN);
    EXPECT_EQ(body.Classify(contact.Outside, 0., corner), TopAbs_OUT);
    EXPECT_EQ(body.Classify(rim.Transformed(move), .001, 1 - corner), TopAbs_OUT);
  }
  EXPECT_EQ(snapshot(stock, f), before);
}

TEST(BRepClass3dImplicitBody, ScaledBallIntersectedByCylinderHasAnalyticVolume)
{
  gp_Trsf scale;
  scale.SetScale(gp_Pnt(), 2.);
  auto f = ball(.6);
  f.Location(TopLoc_Location(scale), false);
  const auto stock =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, -.6), gp_Dir(0, 0, 1)), 1.7, 1.2).Solid();
  Body::Settings settings;
  settings.Boundary.Tolerance = .035;
  settings.VolumeTolerance    = .04;
  const auto result           = Body::Build(stock, f, Op::Common, settings);
  ASSERT_NO_FATAL_FAILURE(audit(result));
  encloses(result, 2 * pi * (1.2 * 1.2 * .6 - .6 * .6 * .6 / 3.));
  EXPECT_LE(result.MaxTolerance, .035);
  EXPECT_LE(result.Boundary.SurfaceBound, .035);
  EXPECT_EQ(result.Classify(gp_Pnt(1.2, 0., 0.), .001), TopAbs_ON);
  EXPECT_EQ(result.Classify(gp_Pnt(1.25, 0., 0.), .001), TopAbs_OUT);
  EXPECT_EQ(result.Classify(gp_Pnt(1., 0., 0.), .001), TopAbs_IN);
}

TEST(BRepClass3dImplicitBody, DrilledBallPreservesBoreAndHasNapkinRingVolume)
{
  const auto      base   = gp_Ax2(gp_Pnt(0, 0, -3), gp_Dir(0, 0, 1));
  const auto      cutter = gp_Ax2(gp_Pnt(0, 0, -4), gp_Dir(0, 0, 1));
  const double    r = .97, R = 2.2;
  BRepAlgoAPI_Cut tube(BRepPrimAPI_MakeCylinder(base, 3., 6.).Solid(),
                       BRepPrimAPI_MakeCylinder(cutter, r, 8.).Solid());
  ASSERT_TRUE(tube.IsDone());
  TopExp_Explorer it(tube.Shape(), TopAbs_SOLID);
  ASSERT_TRUE(it.More());
  const auto     stock  = TopoDS::Solid(it.Current());
  const auto     f      = ball(R);
  const auto     before = snapshot(stock, f);
  Body::Settings limits;
  limits.VolumeTolerance = .18;
  const auto common      = Body::Build(stock, f, Op::Common, limits);
  const auto cut         = Body::Build(stock, f, Op::Cut, limits);
  ASSERT_NO_FATAL_FAILURE(audit(common));
  ASSERT_NO_FATAL_FAILURE(audit(cut));
  const double z    = std::sqrt(R * R - r * r);
  const double ring = 4 * pi * z * z * z / 3;
  const double full = 6 * pi * (9. - r * r);
  encloses(common, ring);
  encloses(cut, full - ring);
  complementary(common, cut, full);
  EXPECT_EQ(common.Shells.front().Euler, 0);
  EXPECT_EQ(common.Classify(gp_Pnt(0., 0., 0.), .001), TopAbs_OUT);
  EXPECT_EQ(common.Classify(gp_Pnt(r, 0., 0.), .001), TopAbs_ON);
  EXPECT_EQ(cut.Classify(gp_Pnt(r, 0., 0.), .001), TopAbs_OUT);
  EXPECT_EQ(cut.Classify(gp_Pnt(2.5, 0., 0.), .001), TopAbs_IN);
  for (int i = 0; i < 48; ++i)
    for (double h : {z, -z})
      for (const auto* body : {&common, &cut})
        EXPECT_EQ(
          body->Classify(gp_Pnt(r * std::cos(i * pi / 24.), r * std::sin(i * pi / 24.), h), .001),
          TopAbs_ON);
  EXPECT_EQ(snapshot(stock, f), before);
}

TEST(BRepClass3dImplicitBody, ObliqueWedgeBisectsASphereAtTheSlopingWall)
{
  const auto stock = BRepPrimAPI_MakeWedge(4., 3., 5., 2.).Solid();
  // The wall 3*x + 2*y = 12 passes through the centre. All other
  // supports are farther away than the radius. The trim is a full circle.
  const gp_Pnt   center(3., 1.5, 2.5);
  const gp_Vec   outward(gp_Dir(3., 2., 0.));
  const double   radius = .85;
  const auto     f      = ball(radius, center);
  const auto     before = snapshot(stock, f);
  Body::Settings limits;
  limits.VolumeTolerance = .12;
  const auto common      = Body::Build(f, stock, Op::Common, limits);
  const auto cut         = Body::Build(stock, f, Op::Cut, limits);
  ASSERT_NO_FATAL_FAILURE(audit(common));
  ASSERT_NO_FATAL_FAILURE(audit(cut));
  const double half = 2 * pi * radius * radius * radius / 3;
  encloses(common, half);
  encloses(cut, 45. - half);
  complementary(common, cut, 45.);
  ASSERT_EQ(common.Boundary.Faces.size(), 2u);
  ASSERT_EQ(common.Boundary.Edges.size(), 1u);
  EXPECT_EQ(common.Classify(center, .001), TopAbs_ON);
  EXPECT_EQ(cut.Classify(center, .001), TopAbs_OUT);
  EXPECT_EQ(common.Classify(center.Translated(-.3 * outward), .001), TopAbs_IN);
  EXPECT_EQ(common.Classify(center.Translated(.3 * outward), .001), TopAbs_OUT);
  EXPECT_EQ(cut.Classify(center.Translated(-1.1 * outward), .001), TopAbs_IN);
  const auto tangent = outward.Crossed(gp_Vec(0., 0., 1.));
  for (int i = 0; i < 32; ++i)
  {
    const auto angle = i * pi / 16;
    const auto root  = center.Translated(tangent * (radius * std::cos(angle))
                                         + gp_Vec(0., 0., radius * std::sin(angle)));
    for (const auto* body : {&common, &cut})
    {
      const auto q = body->Query(root, .001);
      ASSERT_EQ(q.State, TopAbs_ON);
      EXPECT_EQ(body->Classify(q.Inside, 0., 0), TopAbs_IN);
      EXPECT_EQ(body->Classify(q.Outside, 0., 0), TopAbs_OUT);
    }
  }
  EXPECT_EQ(snapshot(stock, f), before);
}

TEST(BRepClass3dImplicitBody, TangentCirclesStaySeparateFromTheMaterialShells)
{
  const gp_Ax2 start(gp_Pnt(0., 0., -1.), gp_Dir(0., 0., 1.));
  const auto   inscribed = BRepPrimAPI_MakeCylinder(start, 1., 2.).Solid();
  const auto   outer     = BRepPrimAPI_MakeCylinder(start, 2., 2.).Solid();
  const auto   drill =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0., 0., -2.), gp_Dir(0., 0., 1.)), 1., 4.).Solid();
  BRepAlgoAPI_Cut tube(outer, drill);
  ASSERT_TRUE(tube.IsDone());
  TopExp_Explorer it(tube.Shape(), TopAbs_SOLID);
  ASSERT_TRUE(it.More());
  const auto stock  = TopoDS::Solid(it.Current());
  const auto f      = ball(1.);
  const auto common = Body::Build(inscribed, f, Op::Common, {});
  const auto empty  = Body::Build(stock, f, Op::Common, {});
  const auto full   = Body::Build(stock, f, Op::Cut, {});
  ASSERT_NO_FATAL_FAILURE(audit(common));
  ASSERT_NO_FATAL_FAILURE(audit(full));
  ASSERT_TRUE(empty.IsValidated()) << empty.Boundary.Reason;
  EXPECT_TRUE(empty.Solids.empty() && empty.Shells.empty());
  EXPECT_EQ(empty.VolumeUpper, 0.);
  encloses(common, 4 * pi / 3);
  encloses(full, 6 * pi);
  EXPECT_EQ(common.Boundary.PointContacts.size(), 2u);
  const gp_Pnt contact(1., 0., 0.);
  EXPECT_EQ(common.Classify(contact, .001), TopAbs_ON);
  EXPECT_EQ(empty.Classify(contact, .001), TopAbs_OUT);
  EXPECT_EQ(full.Classify(contact, .001), TopAbs_ON);
  for (const auto* body : {&common, &empty, &full})
  {
    ASSERT_EQ(body->Boundary.CurveContacts.size(), 1u);
    const auto& circle = body->Boundary.CurveContacts.front();
    EXPECT_TRUE(BRep_Tool::IsClosed(circle));
    for (TopExp_Explorer edge(body->Shape, TopAbs_EDGE); edge.More(); edge.Next())
      EXPECT_FALSE(edge.Current().IsSame(circle));
  }
  const auto pinched = Body::Build(inscribed, f, Op::Cut, {});
  refuses(pinched);
  EXPECT_EQ(pinched.Boundary.Reason, "nonmanifold_tangent_cavity");
}

TEST(BRepClass3dImplicitBody, RotatedSectorsAndHemispherePreserveBulkAndPCurves)
{
  const gp_Ax2 base(gp_Pnt(0, 0, -1.5), gp_Dir(0, 0, 1));
  gp_Trsf      move;
  move.SetRotation(gp_Ax1(gp_Pnt(), gp_Dir(.3, .2, 1.)), .833);
  move.SetTranslationPart(gp_Vec(21., -4.1, 14.8));
  auto f = gyroid(.37);
  f.Move(TopLoc_Location(move));
  const std::pair<TopoDS_Solid, double> examples[] = {
    {BRepPrimAPI_MakeSphere(2., 0., pi / 2.).Solid(), 16 * pi / 3.},
    {BRepPrimAPI_MakeCylinder(base, 2., 3., pi / 2.).Solid(), 3 * pi},
    {BRepPrimAPI_MakeCone(base, 2., 1., 3., 2. * pi / 3.).Solid(), 7 * pi / 3.}};
  for (auto item : examples)
  {
    auto& stock = item.first;
    stock.Move(TopLoc_Location(move));
    const auto before = snapshot(stock, f);
    const auto common = Body::Build(f, stock, Op::Common, {});
    const auto cut    = Body::Build(stock, f, Op::Cut, {});
    ASSERT_NO_FATAL_FAILURE(audit(common));
    ASSERT_NO_FATAL_FAILURE(audit(cut));
    complementary(common, cut, item.second);
    EXPECT_GT(common.MaxPCurveDeviation, 1.e-6);
    EXPECT_GT(cut.MaxPCurveDeviation, 1.e-6);
    EXPECT_EQ(common.Classify(gp_Pnt(.1, .1, .1).Transformed(move), .001), TopAbs_IN);
    EXPECT_EQ(cut.Classify(gp_Pnt(.1, .1, .1).Transformed(move), .001), TopAbs_OUT);
    EXPECT_EQ(snapshot(stock, f), before);
  }
}

TEST(BRepClass3dImplicitBody, SingularitiesAndExhaustedWorkNeverPublishASolid)
{
  const auto box = BRepPrimAPI_MakeBox(10., 10., 10.).Solid();
  for (double level : {-1., 1., std::sqrt(2.)})
    refuses(Body::Build(box, gyroid(level), Op::Common, {}));
  const auto     stock  = cube();
  const auto     f      = ball(.9);
  const auto     before = snapshot(stock, f);
  Body::Settings limits;
  limits.MaximumContactTests = 1;
  auto result                = Body::Build(stock, f, Op::Common, limits);
  refuses(result);
  EXPECT_EQ(result.Boundary.Reason, "body_contact_budget");
  limits                    = {};
  limits.MaximumVolumeCells = 1;
  result                    = Body::Build(stock, f, Op::Cut, limits);
  refuses(result);
  EXPECT_EQ(result.Boundary.Reason, "body_volume_budget");
  limits.VolumeTolerance = std::numeric_limits<double>::quiet_NaN();
  EXPECT_THROW(Body::Build(stock, f, Op::Cut, limits), Standard_DomainError);
  limits                    = {};
  limits.Boundary.Tolerance = .101;
  EXPECT_THROW(Body::Build(stock, f, Op::Cut, limits), Standard_DomainError);
  EXPECT_THROW(Body::Build(f, stock, Op::Cut, {}), Standard_NotImplemented);
  EXPECT_THROW(Body::Build(f, BRepPrimAPI_MakeTorus(2., .4).Solid(), Op::Common, {}),
               Standard_NotImplemented);
  EXPECT_EQ(snapshot(stock, f), before);
}

TEST(BRepClass3dImplicitBody, CancellationIncludesFinalAssemblyAndRecovery)
{
  const auto stock  = cube();
  const auto f      = ball(.9);
  const auto before = snapshot(stock, f);

  struct Cancel final : Work::Control
  {
    Work::Phase Target;
    bool        Active = false;
    mutable int Calls  = 0;

    bool IsCancelled() const override { return Active && ++Calls > 1; }

    void EnterPhase(Work::Phase phase) override { Active = phase == Target; }
  };

  for (const auto phase : {Work::Phase::ShellAssembly,
                           Work::Phase::ContactAudit,
                           Work::Phase::Coverage,
                           Work::Phase::SolidAssembly})
  {
    Cancel stop;
    stop.Target = phase;
    Work::Scope scope(stop);
    EXPECT_THROW(Body::Build(stock, f, Op::Cut, {}), Standard_AbortiveTransaction);
    EXPECT_GT(stop.Calls, 1);
    EXPECT_EQ(snapshot(stock, f), before);
  }
  const auto body = Body::Build(stock, f, Op::Cut, {});
  ASSERT_NO_FATAL_FAILURE(audit(body));
  EXPECT_THROW(body.Query(gp_Pnt(), .01, 1), Standard_DomainError);
  EXPECT_THROW(body.Query(gp_Pnt(), .01, -2), Standard_DomainError);
  EXPECT_THROW(body.Query(gp_Pnt(), -.01), Standard_DomainError);
  EXPECT_THROW(body.Query(gp_Pnt(std::numeric_limits<double>::quiet_NaN(), 0., 0.), .01),
               Standard_DomainError);
}

TEST(BRepClass3dImplicitBody, ContactRequiresExactSharedIndicesAndSeparationEverywhereElse)
{
  using namespace BRepClass3d_Body::Contact;
  const Triangle a    = {0, 1, 2};
  const Points   p    = {{0, 0, 0},
                         {2, 0, 0},
                         {0, 2, 0},
                         {1, -1, 0},
                         {1, 1, 0},
                         {1, 1, 1},
                         {0, 0, 0},
                         {-2, 0, 0},
                         {0, -2, 0},
                         {.1, .1, 0},
                         {.2, .1, 0},
                         {.1, .2, 0},
                         {1.8, 1.8, 0},
                         {1.8, .8, 0},
                         {.8, 1.8, 0},
                         {.25, .25, -1},
                         {.25, .25, 1},
                         {1.7, 2, 1},
                         {1.7, 2, -1}};
  const auto     test = [&](Triangle b, bool valid) {
    // All cyclic rotations, in both operand orders and both windings.
    std::sort(b.begin(), b.end());
    do
    {
      EXPECT_EQ(separated(p, a, b), valid);
      EXPECT_EQ(separated(p, b, a), valid);
    } while (std::next_permutation(b.begin(), b.end()));
  };
  test({1, 0, 3}, true);    // A proper shared edge, coplanar caps.
  test({1, 0, 5}, true);    // A crease.
  test({1, 0, 4}, false);   // Folded back onto a face.
  test({0, 1, 2}, false);   // A coincident face.
  test({0, 7, 8}, true);    // A common corner.
  test({6, 7, 8}, false);   // Same coordinates, different topology.
  test({0, 9, 10}, false);  // Overlap beyond the shared vertex.
  test({0, 15, 16}, false); // Transverse intersection away from a shared vertex.
  test({9, 10, 11}, false); // Contained coplanar triangle.
  test({12, 13, 14}, true); // Coplanar with overlapping axis-aligned bounds.
  test({4, 17, 18}, false); // Grazes the open edge at (1,1,0).
  test({15, 16, 17}, false);
  test({5, 16, 17}, true);
  EXPECT_FALSE(
    positive(gp_Vec(1., 0., 0.), gp_Vec(std::numeric_limits<double>::denorm_min(), 0., 0.)));
}

TEST(BRepClass3dImplicitBody, NestingRaysRefuseAmbiguousOriginsAndEdgeHits)
{
  using namespace BRepClass3d_Body::Contact;
  const Triangle origin = {0, 1, 2};
  const Points   p      = {{0, 0, 0},
                           {2, 0, 0},
                           {0, 2, 0},
                           {0, 0, 1},
                           {2, 0, 1},
                           {0, 2, 1},
                           {0, 0, -1},
                           {2, 0, -1},
                           {0, 2, -1},
                           {0, 0, 1.e-11},
                           {2, 0, 1.e-11},
                           {0, 2, 1.e-11}};
  Ray            ray{gp_Pnt(.5, .5, 1.e-11), 3};
  EXPECT_FALSE(ray.start(p, origin, -1));
  ASSERT_TRUE(ray.start(p, origin, 1));
  EXPECT_FALSE(ray.misses(p[0], gp_Pnt(2., 2., 0.)));
  int count = 0;
  EXPECT_FALSE(ray.crossing(p, origin, count));
  EXPECT_FALSE(ray.crossing(p, {9, 10, 11}, count));
  EXPECT_TRUE(ray.crossing(p, {6, 7, 8}, count));
  EXPECT_EQ(count, 0);
  EXPECT_TRUE(ray.crossing(p, {3, 4, 5}, count));
  EXPECT_EQ(count, 1);
  EXPECT_TRUE(ray.crossing(p, {3, 5, 4}, count));
  EXPECT_EQ(count, 0);
  Ray edge{gp_Pnt(1., 1., 0.), 3};
  EXPECT_FALSE(edge.start(p, origin, 1));
  EXPECT_FALSE(edge.crossing(p, {3, 4, 5}, count));
  EXPECT_EQ(count, 0);
}

TEST(BRepClass3dImplicitBody, CannotPairARegionPartitionWithAnotherConstruction)
{
  const auto stock = cube();
  auto       a     = Body::Build(stock, ball(1.), Op::Common, {});
  const auto b     = Body::Build(stock, ball(1.), Op::Cut, {});
  ASSERT_TRUE(a.IsValidated() && b.IsValidated());
  const auto copy = a;
  a.Boundary      = b.Boundary;
  EXPECT_FALSE(a.IsValidated());
  EXPECT_EQ(a.Classify(gp_Pnt(), .001), TopAbs_UNKNOWN);
  EXPECT_EQ(b.Classify(gp_Pnt(), .001), TopAbs_OUT);
  EXPECT_EQ(copy.Classify(gp_Pnt(), .001), TopAbs_IN);
  auto lost = copy;
  lost.Solids.clear();
  EXPECT_FALSE(lost.IsValidated());
  EXPECT_EQ(lost.Classify(gp_Pnt(), .001), TopAbs_UNKNOWN);
  lost = copy;
  lost.Shells.clear();
  EXPECT_FALSE(lost.IsValidated());
  lost       = copy;
  lost.Shape = b.Shape;
  EXPECT_FALSE(lost.IsValidated());
  EXPECT_EQ(lost.Classify(gp_Pnt(), .001), TopAbs_UNKNOWN);
  lost                   = copy;
  lost.Boundary.Boundary = b.Boundary.Boundary;
  EXPECT_FALSE(lost.IsValidated());
  lost = copy;
  lost.Shape.Reverse();
  EXPECT_FALSE(lost.IsValidated());
  EXPECT_TRUE(copy.IsValidated());
}

TEST(BRepClass3dImplicitBody, IndividualWitnessesForTwoIslandsWithinOneToleranceBall)
{
  const auto stock = BRepPrimAPI_MakeBox(10., 10., 10.).Solid();
  for (const double level : {1.41422, -1.4143})
  {
    SCOPED_TRACE(level);
    // On this line the gyroid equals sqrt(2)*cos(t) + sin(t)^2.
    // Reflecting all three coordinates negates the field. The facing
    // sheets lie about 0.0211 and 0.0773 mm apart, respectively.
    const double d = std::acos(std::sqrt(.5) + std::sqrt(1.5 - std::abs(level))) * 5 / pi;
    ASSERT_GT(2 * std::sqrt(2.) * d, .02);
    ASSERT_LT(2 * std::sqrt(2.) * d, .08);
    auto body = Body::Build(stock, gyroid(level), level > 0 ? Op::Cut : Op::Common, {});
    ASSERT_TRUE(body.IsValidated()) << body.Boundary.Reason;
    ASSERT_EQ(body.Solids.size(), 8u);
    body.Boundary.Preview = {};
    for (int axis = 0; axis < 3; ++axis)
    {
      SCOPED_TRACE(axis);
      const auto at = [&](double t) {
        const double a[] = {6.25, 5. + t * d, 7.5 - t * d};
        auto         c   = [&](int i) { return level > 0 ? a[i] : 10. - a[i]; };
        return gp_Pnt(c(axis), c((axis + 1) % 3), c((axis + 2) % 3));
      };
      // The midpoint is stationary. It lies in air, but the wider ball
      // reaches material and should yield a two-sided bracket.
      EXPECT_EQ(body.Classify(at(0), .001), TopAbs_OUT);
      EXPECT_EQ(body.Classify(at(0), .1), TopAbs_ON);
      const int left = body.Query(at(-2), .001).Region, right = body.Query(at(2), .001).Region;
      ASSERT_GE(left, 0);
      ASSERT_GE(right, 0);
      ASSERT_NE(left, right);
      for (int sign : {-1, 1})
      {
        const auto p     = at(sign);
        const int  here  = sign < 0 ? left : right;
        const int  other = sign < 0 ? right : left;
        EXPECT_EQ(body.Classify(p, 0.), TopAbs_UNKNOWN);
        EXPECT_EQ(body.Classify(p, .001, other), TopAbs_OUT);
        for (double tol : {.0001, .001, .1})
        {
          const auto unionHit = body.Query(p, tol);
          ASSERT_EQ(unionHit.State, TopAbs_ON);
          EXPECT_EQ(unionHit.Region, here);
          for (int id : {here, other})
          {
            if (id != here && tol < .1)
              continue;
            const auto hit = body.Query(p, tol, id);
            ASSERT_EQ(hit.State, TopAbs_ON);
            EXPECT_EQ(hit.Region, id);
            EXPECT_LE(hit.WitnessDistanceUpperBound, tol);
            EXPECT_LE(hit.WitnessBracketWidth, tol / 256);
            EXPECT_LE(p.Distance(hit.Inside), hit.WitnessDistanceUpperBound);
            EXPECT_LE(p.Distance(hit.Outside), hit.WitnessDistanceUpperBound);
            EXPECT_LE(hit.Inside.Distance(hit.Outside), hit.WitnessBracketWidth);
            EXPECT_EQ(body.Classify(hit.Inside, 0., id), TopAbs_IN);
            EXPECT_EQ(body.Classify(hit.Inside, 0., id == here ? other : here), TopAbs_OUT);
            EXPECT_EQ(body.Classify(hit.Outside, 0.), TopAbs_OUT);
          }
        }
      }
    }
  }
}
