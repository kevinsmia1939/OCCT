// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#include <BRepClass3d_ImplicitTrim.hxx>
#include <BRepClass3d_ImplicitWork.hxx>
#include <BRep_ImplicitIO.hxx>
#include <BRep_ImplicitTool.hxx>
#include <BRep_TImplicitRegion.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepPrimAPI_MakeWedge.hxx>
#include <BRepTools.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_ImplicitDifferentialBounds.hxx>
#include <Geom_ImplicitGyroid.hxx>
#include <Geom_ImplicitSphere.hxx>
#include <Standard_AbortiveTransaction.hxx>
#include <Standard_DomainError.hxx>
#include <Standard_NotImplemented.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Solid.hxx>
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <sstream>

namespace
{
using Trim      = BRepClass3d_ImplicitTrim;
using Work      = BRepClass3d_ImplicitWork;
using Op        = Trim::Operation;
const double Pi = std::acos(-1.);

TopoDS_Face makeField(const occ::handle<Geom_ImplicitField>& math, double size = 20.)
{
  TopoDS_Face f;
  BRep_Builder().MakeImplicitFace(f,
                                  math,
                                  gp_Pnt(-size, -size, -size),
                                  gp_Pnt(size, size, size),
                                  TopLoc_Location(),
                                  .1);
  return f;
}

TopoDS_Face gyroid(double iso = .21)
{
  return makeField(new Geom_ImplicitGyroid(10., iso));
}

TopoDS_Face sphere(double r, const gp_Pnt& p = gp_Pnt())
{
  return makeField(new Geom_ImplicitSphere(p, r));
}

gp_Ax2 base(double height)
{
  return gp_Ax2(gp_Pnt(0, 0, -height * .5), gp_Dir(0, 0, 1));
}

TopoDS_Solid cylinder(double r, double height)
{
  return BRepPrimAPI_MakeCylinder(base(height), r, height).Solid();
}

int countLabels(const std::vector<int>& labels)
{
  return int(std::set<int>(labels.begin(), labels.end()).size());
}

std::string snapshot(const TopoDS_Shape& solid, const TopoDS_Face& field)
{
  std::ostringstream stream;
  BRepTools::Write(solid, stream);
  BRep_ImplicitIO::Write(field, stream);
  return stream.str();
}

template <class T>
int indexOf(const std::vector<T>& shapes, const TopoDS_Shape& shape)
{
  for (size_t i = 0; i < shapes.size(); ++i)
    if (shapes[i].IsSame(shape))
      return int(i);
  return -1;
}

void audit(const Trim::Result& result,
           const TopoDS_Solid& solid,
           const TopoDS_Face&  field,
           Op                  operation,
           double              tolerance = .1)
{
  ASSERT_TRUE(result.IsDone()) << result.Reason;
  ASSERT_FALSE(result.Boundary.IsNull());
  ASSERT_FALSE(result.History.IsNull());
  EXPECT_TRUE(result.History->IsRemoved(solid));
  if ((result.PointContacts.empty() && result.CurveContacts.empty()) || !result.Faces.empty())
  {
    EXPECT_GT(result.Cells, 0u);
  }
  EXPECT_GE(result.SurfaceBound, result.CurveBound);
  EXPECT_GE(result.CurveBound, result.TransportBound);
  EXPECT_LE(result.SurfaceBound, tolerance);
  const auto& d = result.Preview;
  ASSERT_EQ(result.Faces.size(), result.Sources.size());
  ASSERT_EQ(result.FaceRegions.size(), result.Faces.size());
  ASSERT_EQ(result.FaceComponents.size(), result.Faces.size());
  ASSERT_EQ(result.Edges.size(), result.EdgeFaces.size());
  ASSERT_EQ(result.Edges.size(), result.ChartEdges.size());
  ASSERT_EQ(result.Edges.size(), d.EdgeNodes.size());
  ASSERT_EQ(result.Vertices.size(), d.VertexNodes.size());
  ASSERT_EQ(d.Triangles.size(), d.TriangleFaces.size());
  ASSERT_EQ(d.Triangles.size(), d.Normals.size());
  std::vector<TopoDS_Face> sources;
  for (TopExp_Explorer it(solid, TopAbs_FACE); it.More(); it.Next())
    sources.push_back(TopoDS::Face(it.Current()));
  std::vector<int> uses(result.Edges.size(), 0), vertexUses(result.Vertices.size(), 0);
  std::set<int>    found;
  for (TopExp_Explorer fit(result.Boundary, TopAbs_FACE); fit.More(); fit.Next())
  {
    const auto& face = TopoDS::Face(fit.Current());
    const int   f    = indexOf(result.Faces, face);
    ASSERT_GE(f, 0);
    ASSERT_TRUE(found.insert(f).second);
    const int label = result.Sources[f];
    ASSERT_GE(label, -1);
    ASSERT_LT(label, int(sources.size()));
    const auto& source = label < 0 ? field : sources[label];
    EXPECT_TRUE(result.History->Modified(source).Contains(face));
    TopLoc_Location location;
    EXPECT_TRUE(BRep_Tool::Triangulation(face, location).IsNull());
    ASSERT_EQ(BRep_Tool::IsImplicit(face), label < 0);
    if (label < 0)
    {
      ASSERT_FALSE(occ::down_cast<BRep_TImplicitRegion>(face.TShape()).IsNull());
      EXPECT_EQ(face.Orientation(), operation == Op::Common ? TopAbs_FORWARD : TopAbs_REVERSED);
    }
    else
    {
      ASSERT_TRUE(BRepCheck_Analyzer(face).IsValid());
      EXPECT_EQ(BRepAdaptor_Surface(face).GetType(), BRepAdaptor_Surface(source).GetType());
    }
    for (TopExp_Explorer it(face, TopAbs_EDGE); it.More(); it.Next())
    {
      const auto& edge = TopoDS::Edge(it.Current());
      const int   e    = indexOf(result.Edges, edge);
      ASSERT_GE(e, 0);
      EXPECT_TRUE(result.History->Generated(source).Contains(result.Edges[e]));
      const int side = edge.Orientation() == TopAbs_FORWARD ? 0 : 1;
      EXPECT_EQ(result.EdgeFaces[e][side], f);
      EXPECT_EQ(uses[e] & (1 << side), 0);
      uses[e] |= 1 << side;
      EXPECT_LE(BRep_Tool::Tolerance(edge), tolerance);
      const auto& chain = d.EdgeNodes[e];
      ASSERT_GE(chain.size(), 2u);
      TopoDS_Vertex a, b;
      TopExp::Vertices(edge, a, b, false);
      for (const auto& v : {a, b})
      {
        const int id = indexOf(result.Vertices, v);
        ASSERT_GE(id, 0);
        ++vertexUses[id];
        EXPECT_LE(BRep_Tool::Tolerance(v), tolerance);
        EXPECT_TRUE(result.History->Generated(source).Contains(result.Vertices[id]));
        EXPECT_EQ(d.VertexNodes[id], v.IsSame(a) ? chain.front() : chain.back());
        EXPECT_LT(BRep_Tool::Pnt(v).Distance(d.Nodes.at(d.VertexNodes[id])), 1.e-10);
      }
      double     low, high;
      const auto curve = BRep_Tool::Curve(edge, low, high);
      ASSERT_FALSE(curve.IsNull());
      ASSERT_EQ(low, 0.);
      ASSERT_EQ(high, double(chain.size() - 1));
      const auto spline = occ::down_cast<Geom_BSplineCurve>(curve);
      ASSERT_FALSE(spline.IsNull());
      ASSERT_EQ(spline->Degree(), 1);
      ASSERT_EQ(size_t(spline->NbKnots()), chain.size());
      double length = 0.;
      for (size_t j = 1; j < chain.size(); ++j)
        length += d.Nodes.at(chain[j]).Distance(d.Nodes.at(chain[j - 1]));
      ASSERT_GT(length, 0.);
      for (size_t j = 1; j < chain.size(); ++j)
      {
        const double a = spline->Knot(int(j)), b = spline->Knot(int(j + 1));
        ASSERT_LT(a, b);
        EXPECT_LT(curve->Value(b).Distance(d.Nodes.at(chain[j])), 1.e-10);
        const double segment = d.Nodes.at(chain[j]).Distance(d.Nodes.at(chain[j - 1]));
        EXPECT_NEAR((b - a) / high, segment / length, 1.e-12);
      }
      if (label < 0)
        continue;
      const auto pc =
        occ::down_cast<Geom2d_BSplineCurve>(BRep_Tool::CurveOnSurface(edge, face, low, high));
      ASSERT_FALSE(pc.IsNull());
      ASSERT_EQ(pc->NbKnots(), spline->NbKnots());
      EXPECT_EQ(pc->Knot(1), low);
      const BRepAdaptor_Surface evaluator(face);
      for (size_t j = 1; j < chain.size(); ++j)
      {
        const double a = spline->Knot(int(j)), b = spline->Knot(int(j + 1));
        EXPECT_EQ(pc->Knot(int(j + 1)), b);
        for (double fraction : {.125, .5, .875})
        {
          const double t  = a + (b - a) * fraction;
          const auto   uv = pc->Value(t);
          const auto   q  = evaluator.Value(uv.X(), uv.Y());
          ASSERT_LE(q.Distance(curve->Value(t)), BRep_Tool::Tolerance(edge));
        }
      }
    }
  }
  EXPECT_EQ(found.size(), result.Faces.size());
  for (int use : uses)
    EXPECT_EQ(use, 3);
  for (int count : vertexUses)
    EXPECT_GE(count, 2);
  for (size_t e = 0; e < result.Edges.size(); ++e)
  {
    const auto sides = result.EdgeFaces[e];
    EXPECT_NE(sides[0], sides[1]);
    EXPECT_EQ(result.FaceRegions[sides[0]], result.FaceRegions[sides[1]]);
    EXPECT_EQ(result.FaceComponents[sides[0]], result.FaceComponents[sides[1]]);
    EXPECT_EQ(result.ChartEdges[e], result.Sources[sides[0]] == result.Sources[sides[1]]);
  }
  for (size_t i = 0; i < d.Triangles.size(); ++i)
  {
    const auto& t    = d.Triangles[i];
    const auto& face = result.Faces.at(d.TriangleFaces[i]);
    const auto& p    = d.Nodes.at(t[0]);
    const auto  n    = gp_Vec(p, d.Nodes.at(t[1])).Crossed(gp_Vec(p, d.Nodes.at(t[2])));
    for (int j = 0; j < 3; ++j)
    {
      const auto& normal = d.Normals[i][j];
      ASSERT_NEAR(normal.Magnitude(), 1., 1.e-12);
      ASSERT_GT(n.Dot(normal), 0.);
      if (BRep_Tool::IsImplicit(face))
      {
        ASSERT_NEAR(normal.Dot(BRep_ImplicitTool::Normal(face, d.Nodes.at(t[j]))), 1., 1.e-12);
      }
    }
  }
}

double segmentDistance(const gp_Pnt& p, const gp_Pnt& a, const gp_Pnt& b)
{
  const gp_Vec v(a, b);
  const double t = std::clamp(gp_Vec(a, p).Dot(v) / v.SquareMagnitude(), 0., 1.);
  return p.Distance(a.Translated(v * t));
}

double boundaryDistance(const Trim::Result& result, const gp_Pnt& point, GeomAbs_SurfaceType type)
{
  double distance = std::numeric_limits<double>::infinity();
  for (size_t i = 0; i < result.Edges.size(); ++i)
  {
    auto sides = result.EdgeFaces[i];
    if (result.Sources[sides[0]] >= 0)
      std::swap(sides[0], sides[1]);
    if (result.Sources[sides[0]] >= 0
        || BRepAdaptor_Surface(result.Faces[sides[1]]).GetType() != type)
      continue;
    const auto& chain = result.Preview.EdgeNodes[i];
    for (size_t j = 1; j < chain.size(); ++j)
      distance = std::min(
        distance,
        segmentDistance(point, result.Preview.Nodes[chain[j - 1]], result.Preview.Nodes[chain[j]]));
  }
  return distance;
}

// Independent closest-triangle check for an analytic sample. This checks the
// interior of the field sheet, not just the shared curves. A witness within
// the advertised radius suffices, so most triangles need no projection.
bool sheetWithin(const Trim::Result& result, const gp_Pnt& p, double distance)
{
  const auto& d = result.Preview;
  for (size_t i = 0; i < d.Triangles.size(); ++i)
  {
    if (result.Sources[d.TriangleFaces[i]] != -1)
      continue;
    const auto& t        = d.Triangles[i];
    const auto& a        = d.Nodes[t[0]];
    const auto& b        = d.Nodes[t[1]];
    const auto& c        = d.Nodes[t[2]];
    const auto  excludes = [&](int j) {
      return p.Coord(j) + distance < std::min({a.Coord(j), b.Coord(j), c.Coord(j)})
             || p.Coord(j) - distance > std::max({a.Coord(j), b.Coord(j), c.Coord(j)});
    };
    if (excludes(1) || excludes(2) || excludes(3))
      continue;
    if (segmentDistance(p, a, b) <= distance || segmentDistance(p, b, c) <= distance
        || segmentDistance(p, c, a) <= distance)
      return true;
    const gp_Vec u(a, b), v(a, c), w(a, p);
    const auto   normal = u.Crossed(v);
    const auto   square = normal.SquareMagnitude();
    const double x      = w.Crossed(v).Dot(normal);
    const double y      = u.Crossed(w).Dot(normal);
    if (square > 0 && x >= 0 && y >= 0 && x + y <= square
        && std::abs(w.Dot(normal)) <= distance * std::sqrt(square))
      return true;
  }
  return false;
}

void checkFoldedSheet(const Trim::Result& result)
{
  const double k = Pi / 5., limit = result.TransportBound;
  int          roots = 0;
  // An analytic solution of the axial sinusoid at interior off-grid sites.
  for (int i = 0; i < 15; ++i)
    for (int j = 0; j < 15; ++j)
    {
      const double x = (i - 7.33) * .39, y = (j - 6.64) * .39;
      if (x * x + y * y >= 9.)
        continue;
      const double a = .21 - std::sin(k * x) * std::cos(k * y);
      const double b = std::sin(k * y), c = std::cos(k * x);
      const double ratio = a / std::hypot(b, c);
      if (std::abs(ratio) > 1.)
        continue;
      for (double sign : {-1., 1.})
      {
        const double z = std::remainder(std::atan2(c, b) + sign * std::acos(ratio), 2 * Pi) / k;
        ASSERT_TRUE(sheetWithin(result, gp_Pnt(x, y, z), limit)) << x << " " << y << " " << z;
        ++roots;
      }
    }
  ASSERT_GT(roots, 180);

  // Other direction: produce opposite signs on a segment inside the
  // cylinder, with both endpoints within the claimed distance of each
  // tested display sample. No field evaluator, projection or zero finder
  // from the implementation is used.
  const auto& d       = result.Preview;
  int         sampled = 0;
  for (size_t i = 0; i < d.Triangles.size(); ++i)
  {
    if (result.Sources[d.TriangleFaces[i]] != -1)
      continue;
    const auto&  t = d.Triangles[i];
    const gp_Pnt p((d.Nodes[t[0]].XYZ() + d.Nodes[t[1]].XYZ() + d.Nodes[t[2]].XYZ()) / 3.);
    const double x = p.X() * k, y = p.Y() * k, z = p.Z() * k;
    const auto   n = gp_Vec(std::cos(x) * std::cos(y) - std::sin(z) * std::sin(x),
                            std::cos(y) * std::cos(z) - std::sin(x) * std::sin(y),
                            std::cos(z) * std::cos(x) - std::sin(y) * std::sin(z))
                       .Normalized();
    for (double sign : {-1., 1.})
    {
      auto q = p.Translated(n * (sign * limit * .999));
      q.SetZ(std::clamp(q.Z(), -5., 5.));
      const double radius = std::hypot(q.X(), q.Y());
      if (radius > 3.)
      {
        q.SetX(2.999999999999 * q.X() / radius);
        q.SetY(2.999999999999 * q.Y() / radius);
      }
      ASSERT_LE(q.Distance(p), limit);
      const double value = std::sin(k * q.X()) * std::cos(k * q.Y())
                           + std::sin(k * q.Y()) * std::cos(k * q.Z())
                           + std::sin(k * q.Z()) * std::cos(k * q.X()) - .21;
      ASSERT_GT(sign * value, 1.e-12) << p.X() << " " << p.Y() << " " << p.Z();
    }
    ++sampled;
  }
  EXPECT_GT(sampled, 1000);
}
} // namespace

TEST(BRepClass3dImplicitTrim, FoldedCylinderCoversAllAnalyticAxialRootsBothSignsAndOrders)
{
  const auto solid  = cylinder(3., 10.);
  const auto field  = gyroid();
  const auto before = snapshot(solid, field);
  const auto a      = Trim::Build(solid, field, Op::Common, {});
  const auto b      = Trim::Build(field, solid, Op::Common, {});
  const auto c      = Trim::Build(solid, field, Op::Cut, {});
  ASSERT_TRUE(a.IsDone()) << a.Reason;
  ASSERT_TRUE(b.IsDone()) << b.Reason;
  ASSERT_TRUE(c.IsDone()) << c.Reason;
  audit(a, solid, field, Op::Common);
  audit(b, solid, field, Op::Common);
  audit(c, solid, field, Op::Cut);
  checkFoldedSheet(a);
  checkFoldedSheet(c);
  EXPECT_EQ(a.Sources, b.Sources);
  EXPECT_EQ(a.EdgeFaces, b.EdgeFaces);
  EXPECT_EQ(a.Preview.Triangles, b.Preview.Triangles);
  ASSERT_EQ(a.Preview.Nodes.size(), b.Preview.Nodes.size());
  for (size_t j = 0; j < a.Preview.Nodes.size(); ++j)
    ASSERT_EQ(a.Preview.Nodes[j].Distance(b.Preview.Nodes[j]), 0.);
  EXPECT_EQ(snapshot(solid, field), before);
  EXPECT_THROW(Trim::Build(field, solid, Op::Cut, {}), Standard_NotImplemented);
  // A + B cos(k z) + C sin(k z) = 0. No marching code or field calls.
  const double k       = Pi / 5.;
  int          doubles = 0, missing = 0;
  for (int i = 0; i < 256; ++i)
  {
    const double angle = 2 * Pi * i / 256.;
    const double x = 3 * std::cos(angle), y = 3 * std::sin(angle);
    const double A = std::sin(k * x) * std::cos(k * y) - .21, B = std::sin(k * y),
                 C     = std::cos(k * x);
    const double ratio = -A / std::hypot(B, C);
    if (std::abs(ratio) > 1.)
    {
      ++missing;
      continue;
    }
    ++doubles;
    for (double sign : {-1., 1.})
    {
      const double z = std::remainder(std::atan2(C, B) + sign * std::acos(ratio), 2 * Pi) / k;
      const gp_Pnt p(x, y, z);
      ASSERT_LE(boundaryDistance(a, p, GeomAbs_Cylinder), a.TransportBound);
      ASSERT_LE(boundaryDistance(c, p, GeomAbs_Cylinder), c.TransportBound);
    }
  }
  EXPECT_GT(doubles, 100);
  EXPECT_GT(missing, 5);
}

namespace
{
class Layers : public Geom_ImplicitField, public Geom_ImplicitDifferentialBounds
{
public:
  explicit Layers(double shift = 0.)
      : Shift(shift)
  {
  }

  double Value(const gp_Pnt& p) const override { return std::cos(K * p.Z()) - Shift; }

  gp_Vec Gradient(const gp_Pnt& p) const override { return gp_Vec(0, 0, -K * std::sin(K * p.Z())); }

  double LipschitzBound() const override { return K; }

  double HessianNormBound() const override { return K * K; }

  double ValueRoundoffBound() const override { return 1.e-13; }

  double GradientRoundoffBound() const override { return 2.e-13; }

private:
  const double K = Pi / 1.5;
  double       Shift;
};
} // namespace

TEST(BRepClass3dImplicitTrim, DisjointSelectorsAndMaterialComponentsOnRepeatedSheets)
{
  const auto field = makeField(new Layers);
  const auto solid = cylinder(1., 5.);
  for (const auto op : {Op::Common, Op::Cut})
  {
    const auto r = Trim::Build(solid, field, op, {});
    ASSERT_TRUE(r.IsDone()) << r.Reason;
    audit(r, solid, field, op);
    EXPECT_EQ(countLabels(r.FaceRegions), op == Op::Common ? 2 : 3);
    EXPECT_EQ(countLabels(r.FaceComponents), countLabels(r.FaceRegions));
    ASSERT_EQ(std::count(r.Sources.begin(), r.Sources.end(), -1), 4);
    std::set<int> selected;
    for (double z : {-2.25, -.75, .75, 2.25})
    {
      int matches = 0;
      for (size_t i = 0; i < r.Faces.size(); ++i)
      {
        if (r.Sources[i] >= 0)
          continue;
        const auto&  face = r.Faces[i];
        const gp_Pnt center(.2, .3, z);
        const auto   copy   = TopoDS::Face(face.EmptyCopied());
        const bool   inside = BRep_ImplicitTool::IsInDomain(face, center);
        EXPECT_EQ(BRep_ImplicitTool::IsInDomain(copy, center), inside);
        EXPECT_FALSE(BRep_ImplicitTool::IsInDomain(face, gp_Pnt(1.1, 0, z)));
        if (!inside)
          continue;
        selected.insert(int(i));
        ++matches;
        const auto foot =
          BRep_ImplicitTool::Project(face, center.Translated(gp_Vec(0, 0, .03)), .005, .1);
        ASSERT_TRUE(foot.Converged) << foot.Reason;
        EXPECT_LE(foot.Point.Distance(center), .005);
        const auto hits = BRep_ImplicitTool::IntersectRay(face,
                                                          gp_Pnt(.2, .3, -3),
                                                          gp_Vec(0, 0, 1),
                                                          0.,
                                                          6.,
                                                          23,
                                                          .003);
        ASSERT_EQ(hits.size(), 1u);
        EXPECT_LE(hits.front().Point.Distance(center), .003);
        for (int j = 0; j < 32; ++j)
        {
          const double t = 2 * Pi * j / 32.;
          ASSERT_TRUE(
            BRep_ImplicitTool::IsInDomain(face, gp_Pnt(.999 * std::cos(t), .999 * std::sin(t), z)));
          ASSERT_LE(boundaryDistance(r, gp_Pnt(std::cos(t), std::sin(t), z), GeomAbs_Cylinder),
                    r.TransportBound);
        }
      }
      EXPECT_EQ(matches, 1);
    }
    EXPECT_EQ(selected.size(), 4u);
  }
  Trim::Settings settings;
  settings.MaximumCoverCells = 3;
  const auto refused         = Trim::Build(solid, field, Op::Cut, settings);
  EXPECT_EQ(refused.State, Trim::Status::Budget);
  EXPECT_TRUE(refused.Boundary.IsNull());
  EXPECT_TRUE(refused.Preview.Nodes.empty());
}

TEST(BRepClass3dImplicitTrim, SparseComponentCoverChecksEveryLayerOfABracket)
{
  BRep_TImplicitRegion::Cover mask;
  mask.Step   = 1.;
  mask.Levels = {{{-1, 0, 0}, {1, 0, 0}}, {{0, 0, 0}}, {{2, 0, 0}}};
  const gp_Pnt a(-.2, .1, .1), b(.7, .1, .1), gap(.8, .1, .1), c(1.1, .1, .1);
  EXPECT_TRUE(mask.Contains(a));
  EXPECT_TRUE(mask.Contains(b));
  EXPECT_TRUE(mask.Contains(c));
  EXPECT_FALSE(mask.Contains(gap));
  EXPECT_TRUE(mask.ContainsBox(a, b));
  EXPECT_TRUE(mask.ContainsBox(b, a));
  EXPECT_FALSE(mask.ContainsBox(a, c));
  EXPECT_FALSE(mask.ContainsBox(c, a));
  EXPECT_FALSE(mask.Contains(gp_Pnt(1.e20, .1, .1)));
  mask.Step = 0.;
  EXPECT_FALSE(mask.Contains(a));
}

TEST(BRepClass3dImplicitTrim, CloselySpacedGyroidSheetsKeepDistinctAnalyticRoots)
{
  const auto   solid = BRepPrimAPI_MakeBox(10., 10., 10.).Solid();
  const double k     = 2 * Pi / 10;
  for (const double level : {.999, 1.4143})
  {
    const auto   field  = gyroid(level);
    const auto   before = snapshot(solid, field);
    const bool   saddle = level > 1.;
    const double offset =
      (saddle ? std::acos(std::sqrt(.5) + std::sqrt(1.5 - level)) : std::acos(level)) / k;
    // At the interior saddle, x=5*pi/4, y=pi+t, z=3*pi/2-t in phase units.
    // The field there is sqrt(2)*cos(t) + sin(t)^2. Along the box edge
    // only sin(x) remains. Neither root pair is found via the field API.
    const gp_Pnt mid   = saddle ? gp_Pnt(6.25, 5., 7.5) : gp_Pnt(2.5, 0., 0.);
    const gp_Vec shift = saddle ? gp_Vec(0., offset, -offset) : gp_Vec(offset, 0., 0.);
    EXPECT_EQ(2 * shift.Magnitude() < .1, saddle);
    for (const auto op : {Op::Common, Op::Cut})
    {
      const auto r = Trim::Build(solid, field, op, {});
      ASSERT_TRUE(r.IsDone()) << r.Reason;
      audit(r, solid, field, op);
      std::set<int> selected;
      for (double side : {-1., 1.})
      {
        const auto root    = mid.Translated(shift * side);
        int        matches = 0;
        for (size_t i = 0; i < r.Faces.size(); ++i)
        {
          if (r.Sources[i] != -1 || !BRep_ImplicitTool::IsInDomain(r.Faces[i], root))
            continue;
          ++matches;
          selected.insert(int(i));
          const auto region = occ::down_cast<BRep_TImplicitRegion>(r.Faces[i].TShape());
          ASSERT_FALSE(region.IsNull());
          EXPECT_GT(region->Component().Levels.size(), 1u);
          EXPECT_TRUE(region->Component().Contains(root));
          EXPECT_FALSE(region->Component().Contains(mid.Translated(shift * (-side))));
          EXPECT_TRUE(BRep_ImplicitTool::IsInDomain(TopoDS::Face(r.Faces[i].EmptyCopied()), root));
        }
        EXPECT_EQ(matches, 1);
        const auto query = r.Query(root, .001);
        ASSERT_EQ(query.State, TopAbs_ON) << level << " side " << side << " operation " << int(op);
        auto retained = [=](const gp_Pnt& p) {
          const double x = k * p.X(), y = k * p.Y(), z = k * p.Z();
          const double value = std::sin(x) * std::cos(y) + std::sin(y) * std::cos(z)
                               + std::sin(z) * std::cos(x) - level;
          return std::min({p.X(), p.Y(), p.Z()}) > 0 && std::max({p.X(), p.Y(), p.Z()}) < 10
                 && (op == Op::Common ? value < 0 : value > 0);
        };
        EXPECT_TRUE(retained(query.Inside));
        EXPECT_FALSE(retained(query.Outside));
        EXPECT_LE(root.Distance(query.Inside), .001);
        EXPECT_LE(root.Distance(query.Outside), .001);
        EXPECT_LE(query.Inside.Distance(query.Outside), .001 / 256);
      }
      EXPECT_EQ(selected.size(), 2u);
      if (saddle)
        EXPECT_EQ(r.Classify(mid, .00001), op == Op::Common ? TopAbs_IN : TopAbs_OUT);
      EXPECT_EQ(snapshot(solid, field), before);
    }
  }
}

TEST(BRepClass3dImplicitTrim, VeryUnevenChordLengthsKeepTheSmallCapWiresValid)
{
  const auto solid  = BRepPrimAPI_MakeBox(10., 10., 10.).Solid();
  const auto field  = gyroid(1.41421);
  const auto before = snapshot(solid, field);
  const auto result = Trim::Build(solid, field, Op::Cut, {});
  ASSERT_TRUE(result.IsDone()) << result.Reason;
  audit(result, solid, field, Op::Cut);
  bool uneven = false;
  for (const auto& chain : result.Preview.EdgeNodes)
  {
    double shortest = std::numeric_limits<double>::max(), longest = 0.;
    for (size_t i = 1; i < chain.size(); ++i)
    {
      const auto&  nodes  = result.Preview.Nodes;
      const double length = nodes[chain[i]].Distance(nodes[chain[i - 1]]);
      shortest            = std::min(shortest, length);
      longest             = std::max(longest, length);
    }
    uneven |= longest > 10000 * shortest;
  }
  EXPECT_TRUE(uneven);
  EXPECT_EQ(snapshot(solid, field), before);
}

TEST(BRepClass3dImplicitTrim, QueriesFollowTheMovedMaskAndRejectExternalRayBrackets)
{
  const auto field  = sphere(1.1);
  const auto solid  = cylinder(2., 1.);
  const auto result = Trim::Build(solid, field, Op::Common, {});
  ASSERT_TRUE(result.IsDone()) << result.Reason;
  const auto position = std::find(result.Sources.begin(), result.Sources.end(), -1);
  ASSERT_NE(position, result.Sources.end());
  const auto& face = result.Faces[position - result.Sources.begin()];
  gp_Trsf     transform;
  transform.SetRotation(gp_Ax1(gp_Pnt(), gp_Dir(.3, -.6, 1)), .64);
  transform.SetTranslationPart(gp_Vec(53., -22., 1.4));
  const auto moved = TopoDS::Face(face.Moved(TopLoc_Location(transform)));
  const auto query = [&](double x, double z) { return gp_Pnt(x, 0, z).Transformed(transform); };
  const auto axis  = gp_Vec(0, 0, 1).Transformed(transform);
  const auto rim   = query(std::sqrt(.96), .5);
  EXPECT_TRUE(BRep_ImplicitTool::IsInDomain(moved, rim));
  EXPECT_FALSE(BRep_ImplicitTool::IsInDomain(face, rim));
  EXPECT_FALSE(BRep_ImplicitTool::IsInDomain(moved, query(0, 1.1)));
  EXPECT_FALSE(BRep_ImplicitTool::Project(moved, query(0, 1.2)).Converged);
  const auto foot = BRep_ImplicitTool::Project(moved, query(1.2, 0), .005);
  ASSERT_TRUE(foot.Converged) << foot.Reason;
  EXPECT_LE(foot.Point.Distance(query(1.1, 0)), .005);

  // The final ordinary .1 mm midpoint would be on the wrong side of
  // the cap in each case. Test the bracket against the actual mask.
  const double outside = std::sqrt(1.21 - .501 * .501);
  EXPECT_TRUE(
    BRep_ImplicitTool::IntersectRay(moved, query(outside, 0), axis, 0, .9, 1, .1).empty());
  const double inside = std::sqrt(1.21 - .499 * .499);
  const auto   hits = BRep_ImplicitTool::IntersectRay(moved, query(inside, 0), axis, 0, 1.1, 1, .1);
  ASSERT_EQ(hits.size(), 1u);
  EXPECT_LE(hits.front().Point.Distance(query(inside, .499)), hits.front().BracketWidth);
  EXPECT_LT(hits.front().BracketWidth, .005);
}

TEST(BRepClass3dImplicitTrim, NestedWiresAndCavityLabels)
{
  const auto field = sphere(1.1);
  const auto solid = cylinder(2., 1.);
  for (const auto op : {Op::Common, Op::Cut})
  {
    const auto r = Trim::Build(solid, field, op, {});
    ASSERT_TRUE(r.IsDone()) << r.Reason;
    audit(r, solid, field, op);
    int caps = 0;
    for (const auto& face : r.Faces)
    {
      if (BRep_Tool::IsImplicit(face) || BRepAdaptor_Surface(face).GetType() != GeomAbs_Plane)
        continue;
      int wires = 0;
      for (TopExp_Explorer it(face, TopAbs_WIRE); it.More(); it.Next())
        ++wires;
      EXPECT_EQ(wires, op == Op::Common ? 1 : 2);
      ++caps;
    }
    ASSERT_EQ(caps, 2);
    const double radius = std::sqrt(1.1 * 1.1 - .25);
    for (int i = 0; i < 128; ++i)
      for (double z : {-.5, .5})
      {
        const double angle = 2 * Pi * i / 128.;
        ASSERT_LE(boundaryDistance(r,
                                   gp_Pnt(radius * std::cos(angle), radius * std::sin(angle), z),
                                   GeomAbs_Plane),
                  r.TransportBound);
      }
    for (size_t i = 0; i < r.Edges.size(); ++i)
    {
      const auto pair = r.EdgeFaces[i];
      if (r.Sources[pair[0]] >= 0 && r.Sources[pair[1]] >= 0)
        continue;
      double     first, last;
      const auto curve = BRep_Tool::Curve(r.Edges[i], first, last);
      for (double t = first; t < last; t += .25)
      {
        const auto   p = curve->Value(t);
        const double d = std::hypot(std::hypot(p.X(), p.Y()) - radius, std::abs(p.Z()) - .5);
        ASSERT_LE(d, r.TransportBound);
      }
    }
  }
  // An enclosed, off-grid sphere is invisible at all eight corners.
  const auto carrier = BRepPrimAPI_MakeSphere(2.).Solid();
  const auto tiny    = sphere(.18, gp_Pnt(.18, .37, -.43));
  for (const auto op : {Op::Common, Op::Cut})
  {
    const auto r = Trim::Build(carrier, tiny, op, {});
    ASSERT_TRUE(r.IsDone()) << r.Reason;
    audit(r, carrier, tiny, op);
    EXPECT_EQ(countLabels(r.FaceComponents), op == Op::Common ? 1 : 2);
    EXPECT_EQ(countLabels(r.FaceRegions), 1);
    ASSERT_EQ(std::count(r.Sources.begin(), r.Sources.end(), -1), 1);
    for (const auto& face : r.Faces)
      if (BRep_Tool::IsImplicit(face))
      {
        EXPECT_TRUE(face.Closed());
        EXPECT_FALSE(TopExp_Explorer(face, TopAbs_EDGE).More());
        std::ostringstream stream;
        EXPECT_THROW(BRep_ImplicitIO::Write(face, stream), Standard_NotImplemented);
      }
  }
}

TEST(BRepClass3dImplicitTrim, LocatedRotatedFieldFrustumAndConvexWedge)
{
  gp_Trsf move;
  move.SetRotation(gp_Ax1(gp_Pnt(), gp_Dir(.3, .2, 1.)), .833);
  move.SetTranslationPart(gp_Vec(21., -4.1, 14.8));
  const TopLoc_Location placement(move);
  auto                  field = gyroid();
  field.Move(placement);
  for (auto solid : {BRepPrimAPI_MakeCone(base(5), 3., 1., 5.).Solid(),
                     BRepPrimAPI_MakeWedge(4., 3., 5., 1.4).Solid(),
                     BRepPrimAPI_MakeSphere(2.5).Solid()})
  {
    solid.Move(placement);
    const auto before = snapshot(solid, field);
    for (const auto op : {Op::Common, Op::Cut})
    {
      const auto r = Trim::Build(solid, field, op, {});
      ASSERT_TRUE(r.IsDone()) << r.Reason;
      audit(r, solid, field, op);
      EXPECT_GE(std::count(r.Sources.begin(), r.Sources.end(), -1), 1);
      const auto& d = r.Preview;
      gp_Trsf     offset;
      offset.SetTranslation(gp_Vec(1., 2., 3.));
      int samples = 0;
      for (size_t j = 0; j < d.Triangles.size(); j += 19)
      {
        const auto& face = r.Faces[d.TriangleFaces[j]];
        if (!BRep_Tool::IsImplicit(face))
          continue;
        const auto& p     = d.Nodes[d.Triangles[j][0]];
        const auto  moved = TopoDS::Face(face.Moved(TopLoc_Location(offset)));
        ASSERT_NEAR(BRep_ImplicitTool::Value(moved, p.Transformed(offset)),
                    BRep_ImplicitTool::Value(field, p),
                    1.e-12);
        if (!BRep_ImplicitTool::IsInDomain(face, p))
          continue;
        ASSERT_TRUE(BRep_ImplicitTool::IsInDomain(moved, p.Transformed(offset)));
        ++samples;
      }
      ASSERT_GT(samples, 10);
      EXPECT_EQ(snapshot(solid, field), before);
    }
  }
}

TEST(BRepClass3dImplicitTrim, ScaleChangesWorldLengthErrorAndRefinement)
{
  const auto solid = cylinder(1.7, 1.2);
  auto       field = sphere(.6);
  gp_Trsf    scaling;
  scaling.SetScale(gp_Pnt(), 2.);
  field.Location(TopLoc_Location(scaling), false);
  Trim::Settings options;
  options.Tolerance = .035;
  const auto coarse = Trim::Build(solid, field, Op::Common, {});
  const auto fine   = Trim::Build(solid, field, Op::Common, options);
  ASSERT_TRUE(coarse.IsDone()) << coarse.Reason;
  ASSERT_TRUE(fine.IsDone()) << fine.Reason;
  audit(fine, solid, field, Op::Common, options.Tolerance);
  EXPECT_LT(fine.SurfaceBound, coarse.SurfaceBound);
  EXPECT_GT(fine.Preview.Triangles.size(), coarse.Preview.Triangles.size());
  for (int i = 0; i < 128; ++i)
  {
    const double r = std::sqrt(1.2 * 1.2 - .6 * .6), t = 2 * Pi * i / 128.;
    EXPECT_LE(boundaryDistance(fine, gp_Pnt(r * std::cos(t), r * std::sin(t), .6), GeomAbs_Plane),
              fine.TransportBound);
  }
  EXPECT_GT(fine.MinimumTransversality, 0.);
}

TEST(BRepClass3dImplicitTrim, EmptyAndUncutCarrierHaveExplicitHistory)
{
  const auto solid = cylinder(1., 2.);
  const auto field = gyroid(-2.);
  const auto empty = Trim::Build(field, solid, Op::Common, {});
  ASSERT_TRUE(empty.IsDone()) << empty.Reason;
  audit(empty, solid, field, Op::Common);
  EXPECT_TRUE(empty.Faces.empty());
  EXPECT_EQ(empty.TransportBound, 0.);
  EXPECT_EQ(empty.CurveBound, 0.);
  EXPECT_EQ(empty.SurfaceBound, 0.);
  EXPECT_TRUE(empty.History->IsRemoved(field));
  for (TopExp_Explorer it(solid, TopAbs_FACE); it.More(); it.Next())
    EXPECT_TRUE(empty.History->IsRemoved(it.Current()));
  const auto full = Trim::Build(solid, field, Op::Cut, {});
  ASSERT_TRUE(full.IsDone()) << full.Reason;
  audit(full, solid, field, Op::Cut);
  EXPECT_TRUE(full.History->IsRemoved(field));
  EXPECT_EQ(full.Faces.size(), 6u);
  EXPECT_EQ(std::count(full.ChartEdges.begin(), full.ChartEdges.end(), true), 4);
  EXPECT_EQ(countLabels(full.FaceRegions), 1);
  for (TopExp_Explorer it(solid, TopAbs_FACE); it.More(); it.Next())
    EXPECT_FALSE(full.History->Modified(it.Current()).IsEmpty());
}

namespace
{
void noPartialResult(const Trim::Result& result)
{
  EXPECT_FALSE(result.IsDone());
  EXPECT_FALSE(result.Reason.empty());
  EXPECT_TRUE(result.Boundary.IsNull());
  EXPECT_TRUE(result.Faces.empty());
  EXPECT_TRUE(result.Edges.empty());
  EXPECT_TRUE(result.Vertices.empty());
  EXPECT_TRUE(result.PointContacts.empty());
  EXPECT_TRUE(result.CurveContacts.empty());
  EXPECT_TRUE(result.History.IsNull());
  EXPECT_TRUE(result.Preview.Nodes.empty());
  EXPECT_TRUE(result.Preview.Triangles.empty());
}
} // namespace

TEST(BRepClass3dImplicitTrim, TangentCoincidentAndSingularRequireResolution)
{
  const auto     solid = BRepPrimAPI_MakeSphere(2.).Solid();
  Trim::Settings opts;
  opts.MaximumDepth               = 9;
  opts.RegularizeAnalyticContacts = false;
  for (const auto& field : {sphere(.5, gp_Pnt(2.5, 0, 0)),
                            sphere(1., gp_Pnt(1., 0, 0)),
                            sphere(2.),
                            makeField(new Layers(1.))})
    for (auto op : {Op::Common, Op::Cut})
    {
      const auto result = Trim::Build(solid, field, op, opts);
      noPartialResult(result);
      EXPECT_EQ(result.State, Trim::Status::Unresolved) << result.Reason;
    }
  const auto box = BRepPrimAPI_MakeBox(gp_Pnt(.5, .5, .5), 1.5, 1.5, 1.5).Solid();
  noPartialResult(Trim::Build(box, gyroid(1.5), Op::Common, opts));
  noPartialResult(Trim::Build(box, gyroid(1.5), Op::Cut, opts));
  opts.RegularizeAnalyticContacts = true;
  for (const auto& unresolved :
       {sphere(2.), sphere(.5, gp_Pnt(2.5 - 1.e-6, 0, 0)), makeField(new Layers(1.))})
    for (auto op : {Op::Common, Op::Cut})
      noPartialResult(Trim::Build(solid, unresolved, op, opts));
  const auto pinched = Trim::Build(solid, sphere(1., gp_Pnt(1., 0, 0)), Op::Cut, opts);
  noPartialResult(pinched);
  EXPECT_EQ(pinched.Reason, "nonmanifold_tangent_cavity");
}

TEST(BRepClass3dImplicitTrim, AnalyticTangencyKeepsOneContactAndTheRegularMaterialBoundary)
{
  const auto solid     = BRepPrimAPI_MakeSphere(2.).Solid();
  const auto side      = TopExp_Explorer(solid, TopAbs_FACE).Current();
  const auto external  = sphere(.5, gp_Pnt(2.5, 0, 0));
  const auto enclosing = sphere(3., gp_Pnt(-1., 0, 0));
  const auto enclosed  = sphere(1., gp_Pnt(1., 0, 0));
  for (const auto& field : {external, enclosing, enclosed})
  {
    const auto frozen = snapshot(solid, field);
    for (const auto op : {Op::Common, Op::Cut})
    {
      if (op == Op::Cut && field.IsSame(enclosed))
        continue;
      const auto r =
        op == Op::Common ? Trim::Build(field, solid, op, {}) : Trim::Build(solid, field, op, {});
      ASSERT_TRUE(r.IsDone()) << r.Reason;
      audit(r, solid, field, op);
      ASSERT_EQ(r.PointContacts.size(), 1u);
      const auto& v = r.PointContacts.front();
      EXPECT_TRUE(r.History->Generated(field).Contains(v));
      EXPECT_TRUE(r.History->Generated(side).Contains(v));
      EXPECT_EQ(BRep_Tool::Pnt(v).Distance(gp_Pnt(2., 0, 0)), 0.);
      const bool empty = (op == Op::Common) == field.IsSame(external);
      EXPECT_EQ(r.Faces.empty(), empty);
      EXPECT_EQ(r.Classify(gp_Pnt(1., 0, 0), .01), empty ? TopAbs_OUT : TopAbs_IN);
      EXPECT_EQ(r.Classify(gp_Pnt(2., 0, 0), .01), empty ? TopAbs_OUT : TopAbs_ON);
      if (!empty)
      {
        EXPECT_EQ(r.Faces.size(), field.IsSame(enclosed) ? 1u : 4u);
        EXPECT_EQ(r.Sources[0], field.IsSame(enclosed) ? -1 : 0);
      }
      EXPECT_EQ(snapshot(solid, field), frozen);
    }
  }
}

TEST(BRepClass3dImplicitTrim, PeriodicChartsCoverExactSheetsAndConverse)
{
  // Force the large-array choices in smaller models, including all
  // transitions from compact interior triangles to the exterior caps.
  struct Case
  {
    size_t Budget;
    double Level;
    double Period  = 10.;
    int    Repeats = 1;
  };

  for (const auto& test : {Case{600000, 0.},
                           Case{744, 0.},
                           Case{216, 0., 1.},
                           Case{3272, 0., .5, 3},
                           Case{3272, 0., 1., 3},
                           Case{600000, .23},
                           Case{600000, -1.42},
                           Case{600000, 1.49}})
  {
    const auto budget = test.Budget;
    const auto level  = test.Level;
    SCOPED_TRACE(level);
    SCOPED_TRACE(budget);
    const double   period = test.Period;
    const double   length = period * test.Repeats;
    const double   k      = 2 * Pi / period;
    const auto     solid  = BRepPrimAPI_MakeBox(length, length, length).Solid();
    const auto     field  = makeField(new Geom_ImplicitGyroid(period, level));
    Trim::Settings limits;
    limits.MaximumTriangles = budget;
    const auto r            = Trim::Build(field, solid, Op::Common, limits);
    ASSERT_NO_FATAL_FAILURE(audit(r, solid, field, Op::Common));
    ASSERT_TRUE(r.UsedPeriodicGyroid);
    EXPECT_LE(r.Preview.Triangles.size(), budget);
    EXPECT_LE(r.Cells, limits.MaximumCells);
    ASSERT_GT(r.TransportBound, 0.);
    int roots = 0;
    for (int i = 0; i < 29; ++i)
      for (int j = 0; j < 29; ++j)
      {
        const double x = k * length * (i + .33) / 29, y = k * length * (j + .63) / 29;
        const double b = std::sin(y), c = std::cos(x);
        const double ratio = (level - std::sin(x) * std::cos(y)) / std::hypot(b, c);
        if (std::abs(ratio) > 1.)
          continue;
        for (double sign : {-1., 1.})
        {
          double z = std::remainder(std::atan2(c, b) + sign * std::acos(ratio), 2 * Pi);
          if (z < 0.)
            z += 2 * Pi;
          for (int row = 0; row < test.Repeats; ++row)
          {
            ASSERT_TRUE(
              sheetWithin(r, gp_Pnt(x / k, y / k, z / k + row * period), r.TransportBound));
            ++roots;
          }
        }
      }
    EXPECT_GT(roots, std::abs(level) > 1. ? 8 : 1000 * test.Repeats);
    // Conversely bracket the analytic zero through triangle interiors and
    // edge midpoints. Stay on a box plane when testing a trimming chord.
    const auto& d = r.Preview;
    for (size_t i = 0; i < d.Triangles.size(); ++i)
    {
      if (r.Sources[d.TriangleFaces[i]] != -1)
        continue;
      const auto& t = d.Triangles[i];
      for (int skip = -1; skip < 3; ++skip)
      {
        gp_XYZ center;
        for (int j = 0; j < 3; ++j)
          if (j != skip)
            center += d.Nodes[t[j]].XYZ();
        const gp_Pnt p(center / (skip < 0 ? 3. : 2.));
        const double x = k * p.X(), y = k * p.Y(), z = k * p.Z();
        gp_Vec       n(std::cos(x) * std::cos(y) - std::sin(z) * std::sin(x),
                       std::cos(y) * std::cos(z) - std::sin(x) * std::sin(y),
                       std::cos(z) * std::cos(x) - std::sin(y) * std::sin(z));
        for (int a = 1; a <= 3; ++a)
          if (p.Coord(a) == 0. || p.Coord(a) == length)
            n.SetCoord(a, 0.);
        for (double sign : {-1., 1.})
        {
          auto q = p.Translated(n.Normalized() * (sign * r.TransportBound * .999));
          for (int a = 1; a <= 3; ++a)
            q.SetCoord(a, std::clamp(q.Coord(a), 0., length));
          const double f = std::sin(k * q.X()) * std::cos(k * q.Y())
                           + std::sin(k * q.Y()) * std::cos(k * q.Z())
                           + std::sin(k * q.Z()) * std::cos(k * q.X()) - level;
          ASSERT_GT(sign * f, 0.) << budget << " " << i << " " << skip;
        }
      }
    }
  }
}

TEST(BRepClass3dImplicitTrim, PeriodicWorkIsBoundedCancellableAndRequiresExactPhase)
{
  const auto solid       = BRepPrimAPI_MakeBox(10., 10., 10.).Solid();
  const auto field       = makeField(new Geom_ImplicitGyroid(1.));
  const auto before      = snapshot(solid, field);
  auto       cannotBuild = [&](Trim::Settings opts) {
    const auto rejected = Trim::Build(solid, field, Op::Common, opts);
    noPartialResult(rejected);
  };
  Trim::Settings opts;
  opts.MaximumCells = 64000;
  cannotBuild(opts);
  opts = {};
  // The compact layout fits a 1 mm pitch at 0.1 mm. Verify its exact
  // budget boundary and reject an accuracy request it cannot satisfy.
  constexpr size_t compact = 82008;
  for (size_t budget : {size_t(95000), compact})
  {
    opts.MaximumTriangles = budget;
    const auto accepted   = Trim::Build(solid, field, Op::Common, opts);
    ASSERT_NO_FATAL_FAILURE(audit(accepted, solid, field, Op::Common));
    EXPECT_EQ(accepted.Preview.Triangles.size(), compact);
    EXPECT_LE(accepted.SurfaceBound, .098);
  }
  opts.MaximumTriangles = compact - 1;
  const auto shortage   = Trim::Build(solid, field, Op::Common, opts);
  noPartialResult(shortage);
  EXPECT_EQ(shortage.Reason, "triangle_budget");
  opts.MaximumTriangles = 95000;
  opts.Tolerance        = .09;
  cannotBuild(opts);
  opts              = {};
  opts.MaximumDepth = 5;
  cannotBuild(opts);
  opts              = {};
  opts.MaximumCells = 500000;
  // A rounded pitch must never turn a tiny outer sliver into a corner.
  noPartialResult(Trim::Build(solid,
                              makeField(new Geom_ImplicitGyroid(std::nextafter(1., 2.))),
                              Op::Common,
                              opts));
  opts.RegularizeLatticeCorners = false;
  noPartialResult(Trim::Build(solid, field, Op::Common, opts));

  struct Stop : Work::Control
  {
    bool        active = false;
    mutable int ticks  = 0;

    bool IsCancelled() const override { return active && ++ticks > 256; }

    void EnterPhase(Work::Phase phase) override { active = phase == Work::Phase::Topology; }
  } stop;

  {
    Work::Scope scope(stop);
    EXPECT_THROW(Trim::Build(solid, field, Op::Common, {}), Standard_AbortiveTransaction);
  }
  EXPECT_GT(stop.ticks, 256);
  EXPECT_EQ(snapshot(solid, field), before);
}

TEST(BRepClass3dImplicitTrim, CriticalGyroidExtremaNeverGrowSpuriousFaces)
{
  const auto cube = BRepPrimAPI_MakeBox(10., 10., 10.).Solid();
  for (double level : {-1.5, 1.5})
    for (const auto op : {Op::Common, Op::Cut})
    {
      const auto field = gyroid(level);
      const auto r     = Trim::Build(cube, field, op, {});
      ASSERT_TRUE(r.IsDone()) << r.Reason;
      audit(r, cube, field, op);
      const bool empty = (op == Op::Common) == (level < 0);
      ASSERT_EQ(r.PointContacts.size(), 8u);
      EXPECT_EQ(r.Faces.size(), empty ? 0u : 6u);
      for (const auto& v : r.PointContacts)
      {
        const auto p = BRep_Tool::Pnt(v);
        EXPECT_TRUE(r.History->Generated(field).Contains(v));
        EXPECT_LT(std::abs(BRep_ImplicitTool::Value(field, p)), 1.e-13);
        EXPECT_LT(BRep_ImplicitTool::Gradient(field, p).Magnitude(), 1.e-13);
        EXPECT_EQ(r.Classify(p, .01), empty ? TopAbs_OUT : TopAbs_IN);
      }
    }
  const auto touching  = BRepPrimAPI_MakeBox(gp_Pnt(1.25, 0, 0), 4., 4., 4.).Solid();
  const auto uncertain = Trim::Build(touching, gyroid(1.5), Op::Common, {});
  noPartialResult(uncertain);
  EXPECT_EQ(uncertain.Reason, "extremum_on_carrier");
  Trim::Settings limits;
  limits.MaximumCells = 3;
  const auto budget   = Trim::Build(cube, gyroid(1.5), Op::Cut, limits);
  noPartialResult(budget);
  EXPECT_EQ(budget.State, Trim::Status::Budget);
}

TEST(BRepClass3dImplicitTrim, InputGuardsResourceLimitsAndCancellationAreAtomic)
{
  const auto     solid  = cylinder(1., 2.);
  const auto     field  = gyroid();
  const auto     before = snapshot(solid, field);
  Trim::Settings options;
  options.Tolerance = std::numeric_limits<double>::quiet_NaN();
  EXPECT_THROW(Trim::Build(solid, field, Op::Cut, options), Standard_DomainError);
  EXPECT_THROW(Trim::Build(solid, solid, Op::Common, {}), Standard_NotImplemented);
  EXPECT_THROW(Trim::Build(solid, field.Reversed(), Op::Common, {}), Standard_NotImplemented);
  EXPECT_THROW(Trim::Build(solid.Reversed(), field, Op::Cut, {}), Standard_NotImplemented);
  EXPECT_THROW(Trim::Build(solid, makeField(new Layers, .9), Op::Common, {}),
               Standard_NotImplemented);
  EXPECT_THROW(Trim::Build(BRepPrimAPI_MakeTorus(2., 1.).Solid(), field, Op::Cut, {}),
               Standard_NotImplemented);
  EXPECT_THROW(Trim::Build(BRepPrimAPI_MakeCylinder(1., 2., Pi).Solid(), field, Op::Common, {}),
               Standard_NotImplemented);
  EXPECT_THROW(Trim::Build(BRepPrimAPI_MakeCone(2., 0., 3.).Solid(), field, Op::Cut, {}),
               Standard_NotImplemented);
  for (int i = 0; i < 3; ++i)
  {
    options = {};
    if (i == 0)
      options.MaximumDepth = 1;
    if (i == 1)
      options.MaximumCells = 3;
    if (i == 2)
      options.MaximumTriangles = 7;
    const auto result = Trim::Build(solid, field, Op::Common, options);
    noPartialResult(result);
    EXPECT_EQ(result.State, i == 0 ? Trim::Status::Unresolved : Trim::Status::Budget);
  }

  struct Stop final : Work::Control
  {
    bool Cancelled = false;

    bool IsCancelled() const override { return Cancelled; }

    void EnterPhase(Work::Phase p) override { Cancelled = (p == Work::Phase::Meshing); }
  } stop;

  {
    Work::Scope scope(stop);
    EXPECT_THROW(Trim::Build(solid, field, Op::Common, {}), Standard_AbortiveTransaction);
  }
  EXPECT_TRUE(stop.Cancelled);
  EXPECT_EQ(snapshot(solid, field), before);
  EXPECT_TRUE(Trim::Build(solid, field, Op::Common, {}).IsDone());
}

TEST(BRepClass3dImplicitTrim, ClassificationUsesTheFrozenEquationsAndTwoSidedWitnesses)
{
  auto field   = sphere(1.1);
  auto solid   = cylinder(2., 1.);
  auto inside  = Trim::Build(field, solid, Op::Common, {});
  auto outside = Trim::Build(solid, field, Op::Cut, {});
  ASSERT_TRUE(inside.IsDone()) << inside.Reason;
  ASSERT_TRUE(outside.IsDone()) << outside.Reason;
  gp_Trsf move;
  move.SetTranslation(gp_Vec(1., 4., 5.));
  field.Move(TopLoc_Location(move));
  solid.Move(TopLoc_Location(move));
  inside.Preview  = {};
  outside.Preview = {};
  const double r  = std::sqrt(1.1 * 1.1 - .25);
  for (int i = 0; i < 128; ++i)
  {
    const double t  = 2 * Pi * i / 128.;
    const auto   at = [t](double radius, double z = 0.) {
      return gp_Pnt(radius * std::cos(t), radius * std::sin(t), z);
    };
    EXPECT_EQ(inside.Classify(at(.8), .05), TopAbs_IN);
    EXPECT_EQ(outside.Classify(at(.8), .05), TopAbs_OUT);
    EXPECT_EQ(inside.Classify(at(1.5), .05), TopAbs_OUT);
    EXPECT_EQ(outside.Classify(at(1.5), .05), TopAbs_IN);
    EXPECT_EQ(inside.Classify(at(2.), .05), TopAbs_OUT);
    EXPECT_EQ(outside.Classify(at(2.), .05), TopAbs_ON);
    EXPECT_EQ(outside.Classify(at(2., .5), .05), TopAbs_ON);
    EXPECT_EQ(outside.Classify(at(2.2, .5), .05), TopAbs_OUT);
    EXPECT_EQ(inside.Classify(at(.3, .5), .05), TopAbs_ON);
    EXPECT_EQ(outside.Classify(at(.3, .5), .05), TopAbs_OUT);
    for (const auto& region : {&inside, &outside})
    {
      ASSERT_EQ(region->Classify(at(1.105), .01), TopAbs_ON);
      const auto q = region->Query(at(r, .5), .01);
      ASSERT_EQ(q.State, TopAbs_ON);
      EXPECT_LE(q.WitnessBracketWidth, .01 / 256);
      EXPECT_GE(q.WitnessBracketWidth, q.Inside.Distance(q.Outside));
      EXPECT_LE(q.WitnessDistanceUpperBound, .01);
      EXPECT_GE(q.WitnessDistanceUpperBound, q.Inside.Distance(at(r, .5)));
      EXPECT_GE(q.WitnessDistanceUpperBound, q.Outside.Distance(at(r, .5)));
      const auto material = [&](const gp_Pnt& p) {
        return std::abs(p.Z()) < .5 && std::hypot(p.X(), p.Y()) < 2.
               && (p.Distance(gp_Pnt()) < 1.1) == (region == &inside);
      };
      EXPECT_TRUE(material(q.Inside));
      EXPECT_FALSE(material(q.Outside));
      EXPECT_LE(region->Query(at(.8), .05).DistanceLowerBound, .3);
      EXPECT_GT(region->Query(at(.8), .05).DistanceLowerBound, .05);
      EXPECT_EQ(region->Classify(at(1.1), 0.), TopAbs_UNKNOWN);
      EXPECT_EQ(region->Classify(at(1., 4.), .01), TopAbs_OUT);
    }
  }
  EXPECT_THROW(inside.Classify(gp_Pnt(), -1.), Standard_DomainError);
  EXPECT_THROW(inside.Classify(gp_Pnt(0., 0., std::numeric_limits<double>::quiet_NaN()), .1),
               Standard_DomainError);
  EXPECT_EQ(Trim::Result().Classify(gp_Pnt(), .01), TopAbs_UNKNOWN);
  auto sheets = Trim::Build(makeField(new Layers), cylinder(1., 5.), Op::Common, {});
  ASSERT_TRUE(sheets.IsDone()) << sheets.Reason;
  EXPECT_EQ(sheets.Classify(gp_Pnt(0., 0., .75), .01), TopAbs_ON);
  EXPECT_EQ(sheets.Classify(gp_Pnt(0., 0., 1.5), .01), TopAbs_IN);
  EXPECT_EQ(sheets.Classify(gp_Pnt(1., 0., 0.), .01), TopAbs_OUT);
}

TEST(BRepClass3dImplicitTrim, DefaultGyroidSharesAllBoxRootsAndRegularizesOnlyIsolatedCorners)
{
  const auto  solid = BRepPrimAPI_MakeBox(10., 10., 10.).Solid();
  TopoDS_Face field;
  BRep_Builder().MakeImplicitFace(field,
                                  new Geom_ImplicitGyroid(10., 0.),
                                  gp_Pnt(),
                                  gp_Pnt(10., 10., 10.),
                                  TopLoc_Location(),
                                  .1);
  const auto before = snapshot(solid, field);
  for (const auto op : {Op::Common, Op::Cut})
  {
    const auto r = Trim::Build(solid, field, op, {});
    ASSERT_TRUE(r.IsDone()) << r.Reason;
    audit(r, solid, field, op);
    EXPECT_EQ(r.Faces.size(), 13u);
    EXPECT_EQ(r.Edges.size(), 30u);
    ASSERT_EQ(r.Vertices.size(), 19u);
    ASSERT_EQ(r.PointContacts.size(), 2u);
    ASSERT_EQ(std::count(r.Sources.begin(), r.Sources.end(), -1), 1);
    const auto& sheet =
      r.Faces[std::find(r.Sources.begin(), r.Sources.end(), -1) - r.Sources.begin()];
    for (int i = 0; i < 8; ++i)
    {
      const gp_Pnt corner(i & 1 ? 10. : 0., i & 2 ? 10. : 0., i & 4 ? 10. : 0.);
      const bool   isolated = i == 0 || i == 7;
      const bool   retained = !isolated || (i == 7) == (op == Op::Common);
      EXPECT_EQ(BRep_ImplicitTool::IsInDomain(sheet, corner), !isolated);
      EXPECT_EQ(r.Classify(corner, .1), retained ? TopAbs_ON : TopAbs_OUT) << i;
      int count = 0;
      for (const auto& v : r.Vertices)
        count += BRep_Tool::Pnt(v).IsEqual(corner, 0.);
      EXPECT_EQ(count, int(retained));
      if (isolated)
      {
        const auto& v = r.PointContacts[i == 0 ? 0 : 1];
        EXPECT_TRUE(BRep_Tool::Pnt(v).IsEqual(corner, 0.));
        EXPECT_TRUE(r.History->Generated(field).Contains(v));
        EXPECT_EQ(indexOf(r.Vertices, v) >= 0, retained);
      }
    }
    for (TopExp_Explorer it(solid, TopAbs_EDGE); it.More(); it.Next())
    {
      const auto& edge = TopoDS::Edge(it.Current());
      double      low, high;
      const auto  curve = BRep_Tool::Curve(edge, low, high);
      const auto  p     = curve->Value(.5 * (low + high));
      // sin(2*pi*x/10) on each edge. One interior transverse root at 5.
      const auto& generated = r.History->Generated(edge);
      int         matches   = 0;
      for (const auto& v : r.Vertices)
        if (BRep_Tool::Pnt(v).Distance(p) <= r.TransportBound)
        {
          ++matches;
          EXPECT_TRUE(generated.Contains(v));
          EXPECT_TRUE(r.History->Generated(field).Contains(v));
        }
      EXPECT_EQ(matches, 1);
      EXPECT_FALSE(r.History->Modified(edge).IsEmpty());
    }
    EXPECT_EQ(snapshot(solid, field), before);
  }
  Trim::Settings strict;
  strict.RegularizeLatticeCorners = false;
  noPartialResult(Trim::Build(solid, field, Op::Common, strict));
  // A tiny level offset is not evidence that the field passes through a corner.
  noPartialResult(Trim::Build(solid, gyroid(1.e-14), Op::Common, {}));
}

TEST(BRepClass3dImplicitTrim, SphericalSegmentsAndConvexRevolutionSectors)
{
  const auto field = gyroid(.37);
  for (const auto& carrier : {BRepPrimAPI_MakeSphere(2., -.43, .56).Solid(),
                              BRepPrimAPI_MakeSphere(2., 0., Pi / 2).Solid(),
                              BRepPrimAPI_MakeCylinder(base(3.), 2., 3., Pi / 2).Solid(),
                              BRepPrimAPI_MakeCone(base(3.), 2., 1., 3., 2. * Pi / 3).Solid()})
  {
    const auto frozen = snapshot(carrier, field);
    for (const auto op : {Op::Common, Op::Cut})
    {
      const auto result = Trim::Build(carrier, field, op, {});
      ASSERT_TRUE(result.IsDone()) << result.Reason;
      audit(result, carrier, field, op);
      EXPECT_NE(std::find(result.Sources.begin(), result.Sources.end(), -1), result.Sources.end());
      EXPECT_EQ(result.Classify(gp_Pnt(.1, .1, .1), .001),
                op == Op::Common ? TopAbs_IN : TopAbs_OUT);
      EXPECT_EQ(result.Classify(gp_Pnt(.7, .5, .5), .001),
                op == Op::Common ? TopAbs_OUT : TopAbs_IN);
      EXPECT_EQ(snapshot(carrier, field), frozen);
    }
  }
  EXPECT_THROW(
    Trim::Build(BRepPrimAPI_MakeCylinder(1., 2., Pi * 1.1).Solid(), field, Op::Common, {}),
    Standard_NotImplemented);
  // A hemisphere with a matching half-domain must not need the omitted half of the ball.
  TopoDS_Face half;
  BRep_Builder().MakeImplicitFace(half,
                                  new Geom_ImplicitGyroid(10., .21),
                                  gp_Pnt(-2., -2., 0.),
                                  gp_Pnt(2., 2., 2.),
                                  TopLoc_Location(),
                                  .1);
  const auto upper  = BRepPrimAPI_MakeSphere(2., 0., Pi / 2).Solid();
  const auto result = Trim::Build(half, upper, Op::Common, {});
  ASSERT_TRUE(result.IsDone()) << result.Reason;
  EXPECT_EQ(result.Classify(gp_Pnt(0, 0, -.1), .01), TopAbs_OUT);
  EXPECT_EQ(result.Classify(gp_Pnt(0, 0, 0), .01), TopAbs_ON);
}

TEST(BRepClass3dImplicitTrim, SharedPlacementKeepsLatticeCornersAndOriginalSourceIdentities)
{
  gp_Trsf transform;
  transform.SetRotation(gp_Ax1(gp_Pnt(), gp_Dir(.3, -.4, 1.)), .57);
  transform.SetTranslationPart(gp_Vec(63., -21., 14.));
  const auto solid =
    TopoDS::Solid(BRepPrimAPI_MakeBox(10., 10., 10.).Solid().Moved(TopLoc_Location(transform)));
  TopoDS_Face field;
  BRep_Builder().MakeImplicitFace(field,
                                  new Geom_ImplicitGyroid(10., 0.),
                                  gp_Pnt(),
                                  gp_Pnt(10., 10., 10.),
                                  TopLoc_Location(),
                                  .1);
  field.Move(TopLoc_Location(transform));
  ASSERT_FALSE(field.Location().IsEqual(solid.Location()));
  const auto before = snapshot(solid, field);
  const auto r      = Trim::Build(field, solid, Op::Common, {});
  ASSERT_TRUE(r.IsDone()) << r.Reason;
  audit(r, solid, field, Op::Common);
  EXPECT_EQ(r.Faces.size(), 13u);
  EXPECT_EQ(r.Edges.size(), 30u);
  EXPECT_EQ(r.Vertices.size(), 19u);
  ASSERT_EQ(r.PointContacts.size(), 2u);
  for (const auto& v : r.PointContacts)
    EXPECT_TRUE(r.History->Generated(field).Contains(v));
  for (TopExp_Explorer it(solid, TopAbs_EDGE); it.More(); it.Next())
    EXPECT_FALSE(r.History->Modified(it.Current()).IsEmpty());
  EXPECT_EQ(r.Classify(gp_Pnt(1, 1, 1).Transformed(transform), .01), TopAbs_OUT);
  EXPECT_EQ(r.Classify(gp_Pnt(9, 9, 9).Transformed(transform), .01), TopAbs_IN);
  EXPECT_EQ(r.Classify(gp_Pnt(5, 5, 5).Transformed(transform), .01), TopAbs_ON);
  EXPECT_EQ(snapshot(solid, field), before);
  auto shifted = solid;
  transform.SetTranslationPart(gp_Vec(63. + 1.e-9, -21., 14.));
  shifted.Location(TopLoc_Location(transform));
  EXPECT_THROW(Trim::Build(shifted, field, Op::Common, {}), Standard_NotImplemented);
}

namespace
{
TopoDS_Solid drill(const TopoDS_Solid& stock, const gp_Pnt& start, double radius, double depth)
{
  const auto tool = BRepPrimAPI_MakeCylinder(gp_Ax2(start, gp_Dir(0, 0, 1)), radius, depth).Solid();
  BRepAlgoAPI_Cut cut(stock, tool);
  EXPECT_TRUE(cut.IsDone());
  TopExp_Explorer result(cut.Shape(), TopAbs_SOLID);
  EXPECT_TRUE(result.More());
  const auto solid = TopoDS::Solid(result.Current());
  result.Next();
  EXPECT_FALSE(result.More());
  return solid;
}
} // namespace

TEST(BRepClass3dImplicitTrim, BoreWallsUseTheInnerNormalAndBothExactIntersectionCircles)
{
  const double r = .97, sphereRadius = 2.2;
  const auto   tube   = drill(cylinder(3., 6.), gp_Pnt(0, 0, -4), r, 8.);
  const auto   field  = sphere(sphereRadius);
  const auto   before = snapshot(tube, field);
  const auto   z      = std::sqrt(sphereRadius * sphereRadius - r * r);
  for (auto op : {Op::Common, Op::Cut})
  {
    const auto result = Trim::Build(tube, field, op, {});
    ASSERT_TRUE(result.IsDone()) << result.Reason;
    audit(result, tube, field, op);
    EXPECT_EQ(countLabels(result.FaceRegions), 1);
    EXPECT_EQ(result.Classify(gp_Pnt(0., 0., 0.), .001), TopAbs_OUT);
    EXPECT_EQ(result.Classify(gp_Pnt(r, 0., 0.), .001), op == Op::Common ? TopAbs_ON : TopAbs_OUT);
    EXPECT_EQ(result.Classify(gp_Pnt(1.5, 0., 0.), .001),
              op == Op::Common ? TopAbs_IN : TopAbs_OUT);
    EXPECT_EQ(result.Classify(gp_Pnt(1.5, 0., 2.7), .001),
              op == Op::Common ? TopAbs_OUT : TopAbs_IN);
    int inward = 0, fieldFaces = 0;
    for (const auto& face : result.Faces)
    {
      if (BRep_Tool::IsImplicit(face))
      {
        ++fieldFaces;
        EXPECT_FALSE(BRep_ImplicitTool::IsInDomain(face, gp_Pnt(0., 0., sphereRadius)));
        EXPECT_TRUE(BRep_ImplicitTool::IsInDomain(face, gp_Pnt(sphereRadius, 0., 0.)));
        continue;
      }
      const BRepAdaptor_Surface surf(face);
      if (surf.GetType() != GeomAbs_Cylinder || surf.Cylinder().Radius() > 2.)
        continue;
      gp_Pnt p;
      gp_Vec du, dv;
      surf.D1(Pi, 0., p, du, dv);
      EXPECT_LT(du.Crossed(dv).Dot(gp_Vec(p.X(), p.Y(), 0.)), 0.);
      ++inward;
    }
    EXPECT_EQ(fieldFaces, 1);
    EXPECT_GE(inward, 4);
    for (double end : {-z, z})
      for (int i = 0; i < 128; ++i)
      {
        const double a = 2 * Pi * (i + .321) / 128;
        ASSERT_LE(
          boundaryDistance(result, gp_Pnt(r * std::cos(a), r * std::sin(a), end), GeomAbs_Cylinder),
          result.CurveBound);
      }
    EXPECT_EQ(snapshot(tube, field), before);
  }
}

TEST(BRepClass3dImplicitTrim, TwiceDrilledPlateGyroidAndBlindHoleRefusal)
{
  const auto blank  = BRepPrimAPI_MakeBox(gp_Pnt(-3., -2., -1.), 6., 4., 2.).Solid();
  const auto first  = drill(blank, gp_Pnt(-1.5, 0., -2.), .65, 4.);
  const auto stock  = drill(first, gp_Pnt(1.5, 0., -2.), .65, 4.);
  const auto field  = gyroid(.21);
  const auto before = snapshot(stock, field);
  for (auto op : {Op::Common, Op::Cut})
  {
    const auto result =
      op == Op::Common ? Trim::Build(field, stock, op, {}) : Trim::Build(stock, field, op, {});
    ASSERT_TRUE(result.IsDone()) << result.Reason;
    audit(result, stock, field, op);
    for (double x : {-1.5, 1.5})
      EXPECT_EQ(result.Classify(gp_Pnt(x, 0., 0.), .001), TopAbs_OUT);
    for (int x = -11; x <= 11; ++x)
      for (int y = -7; y <= 7; ++y)
      {
        const double u = x * .25, v = y * .25, w = .123;
        const double k = 2 * Pi / 10;
        const double f = std::sin(k * u) * std::cos(k * v) + std::sin(k * v) * std::cos(k * w)
                         + std::sin(k * w) * std::cos(k * u) - .21;
        if (std::abs(f) < .001)
          continue;
        const bool kept = std::hypot(std::abs(u) - 1.5, v) > .65 && (f <= 0) == (op == Op::Common);
        ASSERT_EQ(result.Classify(gp_Pnt(u, v, w), 1.e-5), kept ? TopAbs_IN : TopAbs_OUT);
      }
    EXPECT_EQ(snapshot(stock, field), before);
  }
  const auto blind = drill(blank, gp_Pnt(-1.5, 0., 0.), .65, 2.);
  EXPECT_THROW(Trim::Build(blind, field, Op::Common, {}), Standard_NotImplemented);
}

TEST(BRepClass3dImplicitTrim, ExactSphereLimitsRetainOnlyProvedPointContacts)
{
  const auto cube = BRepPrimAPI_MakeBox(gp_Pnt(-1., -1., -1.), 2., 2., 2.).Solid();
  const auto axis = cylinder(1., 3.);
  for (const auto& carrier : {cube, axis})
  {
    const auto outside = sphere(.5, gp_Pnt(1.5, 0., 0.));
    const auto before  = snapshot(carrier, outside);
    for (auto op : {Op::Common, Op::Cut})
    {
      const auto result = Trim::Build(carrier, outside, op, {});
      ASSERT_TRUE(result.IsDone()) << result.Reason;
      audit(result, carrier, outside, op);
      ASSERT_EQ(result.PointContacts.size(), 1u);
      const auto& vertex = result.PointContacts.front();
      EXPECT_EQ(BRep_Tool::Pnt(vertex).Distance(gp_Pnt(1., 0., 0.)), 0.);
      EXPECT_TRUE(result.History->Generated(outside).Contains(vertex));
      EXPECT_EQ(result.Faces.empty(), op == Op::Common);
      EXPECT_EQ(result.Classify(gp_Pnt(1., 0., 0.), .001),
                op == Op::Common ? TopAbs_OUT : TopAbs_ON);
    }
    EXPECT_EQ(snapshot(carrier, outside), before);
    const auto inside = sphere(.5, gp_Pnt(.5, 0., 0.));
    const auto result = Trim::Build(inside, carrier, Op::Common, {});
    ASSERT_TRUE(result.IsDone()) << result.Reason;
    ASSERT_EQ(result.PointContacts.size(), 1u);
    EXPECT_EQ(result.Sources, std::vector<int>{-1});
    const auto pinched = Trim::Build(carrier, inside, Op::Cut, {});
    noPartialResult(pinched);
    EXPECT_EQ(pinched.Reason, "nonmanifold_tangent_cavity");
    const auto near = sphere(.5, gp_Pnt(std::nextafter(1.5, 0.), 0., 0.));
    noPartialResult(Trim::Build(carrier, near, Op::Common, {}));
  }
  const auto ball      = sphere(1.);
  const auto inscribed = Trim::Build(cube, ball, Op::Common, {});
  ASSERT_TRUE(inscribed.IsDone()) << inscribed.Reason;
  ASSERT_EQ(inscribed.PointContacts.size(), 6u);
  EXPECT_EQ(inscribed.Sources, std::vector<int>{-1});
  for (TopExp_Explorer it(cube, TopAbs_FACE); it.More(); it.Next())
  {
    const auto& generated = inscribed.History->Generated(it.Current());
    ASSERT_EQ(generated.Size(), 1);
    EXPECT_GE(indexOf(inscribed.PointContacts, generated.First()), 0);
  }
  // The infinite support is tangent, but the point lies outside this cap.
  const auto past = Trim::Build(cube, sphere(.5, gp_Pnt(1.5, 2., 0.)), Op::Common, {});
  ASSERT_TRUE(past.IsDone()) << past.Reason;
  EXPECT_TRUE(past.PointContacts.empty());
  EXPECT_TRUE(past.Faces.empty());
}

TEST(BRepClass3dImplicitTrim, ExplicitIdentityLocationsPreserveExactContacts)
{
  auto       carrier = cylinder(1., 2.);
  const auto ball    = sphere(1.);
  carrier.Location(TopLoc_Location(gp_Trsf()));
  ASSERT_FALSE(carrier.Location().IsIdentity());
  const auto before = snapshot(carrier, ball);
  const auto result = Trim::Build(carrier, ball, Op::Common, {});
  ASSERT_TRUE(result.IsDone()) << result.Reason;
  audit(result, carrier, ball, Op::Common);
  EXPECT_EQ(result.CurveContacts.size(), 1u);
  EXPECT_EQ(result.PointContacts.size(), 2u);
  EXPECT_EQ(snapshot(carrier, ball), before);

  // A tiny but real translation cannot be discarded as an identity.
  gp_Trsf shift;
  shift.SetTranslation(gp_Vec(1.e-11, 0., 0.));
  carrier.Location(TopLoc_Location(shift));
  const auto moved = Trim::Build(carrier, ball, Op::Common, {});
  noPartialResult(moved);
}

TEST(BRepClass3dImplicitTrim, TangentCircleIsAnIndependentNativeEdge)
{
  const auto outer = cylinder(1., 2.);
  const auto tube  = drill(cylinder(2., 2.), gp_Pnt(0., 0., -2.), 1., 4.);
  const auto ball  = sphere(1.);
  for (const auto& carrier : {outer, tube})
  {
    const bool bore   = carrier.IsSame(tube);
    const auto before = snapshot(carrier, ball);
    for (auto op : {Op::Common, Op::Cut})
    {
      const auto result = Trim::Build(carrier, ball, op, {});
      if (!bore && op == Op::Cut)
      {
        noPartialResult(result);
        EXPECT_EQ(result.Reason, "nonmanifold_tangent_cavity");
        continue;
      }
      ASSERT_TRUE(result.IsDone()) << result.Reason;
      audit(result, carrier, ball, op);
      ASSERT_EQ(result.CurveContacts.size(), 1u);
      const auto& circle = result.CurveContacts.front();
      EXPECT_LT(indexOf(result.Edges, circle), 0);
      EXPECT_TRUE(BRepCheck_Analyzer(circle).IsValid());
      EXPECT_TRUE(BRep_Tool::IsClosed(circle));
      EXPECT_TRUE(result.History->Generated(ball).Contains(circle));
      int supports = 0;
      for (TopExp_Explorer it(carrier, TopAbs_FACE); it.More(); it.Next())
        if (result.History->Generated(it.Current()).Contains(circle))
          ++supports;
      EXPECT_EQ(supports, 1);
      double     a, b;
      const auto curve = BRep_Tool::Curve(circle, a, b);
      ASSERT_FALSE(curve.IsNull());
      EXPECT_NEAR(b - a, 2 * Pi, 1.e-14);
      for (int i = 0; i <= 64; ++i)
      {
        const auto p = curve->Value(a + (b - a) * i / 64);
        EXPECT_NEAR(p.Z(), 0., 1.e-14);
        EXPECT_NEAR(std::hypot(p.X(), p.Y()), 1., 1.e-14);
      }
      EXPECT_EQ(result.Faces.empty(), bore && op == Op::Common);
      EXPECT_EQ(result.PointContacts.size(), bore ? 0u : 2u);
      EXPECT_EQ(snapshot(carrier, ball), before);
    }
  }
}
