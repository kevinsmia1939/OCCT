// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#include "BRepClass3d_ImplicitBodyInternal.pxx"
#include <BRep_Builder.hxx>
#include <Standard_DomainError.hxx>
#include <TopoDS_Iterator.hxx>

namespace BRepClass3d_Body
{
namespace
{
void assembleSolids(Body::Result& result)
{
  BRep_Builder builder;
  for (size_t s = 0; s < result.Shells.size(); ++s)
  {
    const auto& shell   = result.Shells[s];
    auto&       indices = result.Solids[shell.Region].Shells;
    if (shell.Cavity)
      indices.push_back(int(s));
    else
      indices.insert(indices.begin(), int(s));
  }
  builder.MakeCompound(result.Shape);
  for (auto& solid : result.Solids)
  {
    Work::Checkpoint();
    check(!solid.Shells.empty() && solid.VolumeLower > 0 && solid.Clearance > 0,
          "unqualified_material_region");
    builder.MakeSolid(solid.Shape);
    for (int id : solid.Shells)
    {
      const auto& shell = result.Shells[id];
      check(shell.Shape.Closed() && shell.Cavity == (id != solid.Shells.front())
              && (!shell.Cavity || shell.Parent == solid.Shells.front()),
            "incorrect_shell_group");
      builder.Add(solid.Shape, shell.Shape);
    }
    TopoDS_Iterator actual(solid.Shape);
    for (int id : solid.Shells)
    {
      check(actual.More() && actual.Value().IsEqual(result.Shells[id].Shape), "lost_solid_shell");
      actual.Next();
    }
    check(!actual.More(), "extra_solid_shell");
    solid.Shape.Closed(true);
    builder.Add(result.Shape, solid.Shape);
  }
  TopoDS_Iterator actual(result.Shape);
  for (const auto& solid : result.Solids)
  {
    check(actual.More() && actual.Value().IsEqual(solid.Shape), "lost_material_solid");
    actual.Next();
  }
  check(!actual.More(), "extra_material_solid");
}
} // namespace
} // namespace BRepClass3d_Body

struct BRepClass3d_ImplicitBody::Locator
{
  std::shared_ptr<const Trim::Classifier> Source;
  BRepClass3d_Body::Partition             Owners;
  TopoDS_Compound                         BoundaryShape, MaterialShape;
  gp_Trsf                                 ToLocal;
  double                                  Reserve = 0;
  size_t                                  Count = 0, ShellCount = 0, FaceCount = 0;
};

void BRepClass3d_ImplicitBody::Result::adoptTopology(Result&& graph)
{
  // The reader has independently checked both the original and the
  // re-encoded graph against this private fresh construction. Keep every
  // newly computed numerical result and the locator's immutable equations.
  Boundary.Boundary      = std::move(graph.Boundary.Boundary);
  Boundary.Faces         = std::move(graph.Boundary.Faces);
  Boundary.Edges         = std::move(graph.Boundary.Edges);
  Boundary.Vertices      = std::move(graph.Boundary.Vertices);
  Boundary.PointContacts = std::move(graph.Boundary.PointContacts);
  Boundary.CurveContacts = std::move(graph.Boundary.CurveContacts);
  if (!myLocator)
    return;
  for (size_t i = 0; i < Shells.size(); ++i)
  {
    Shells[i].Shape = std::move(graph.Shells[i].Shape);
    Shells[i].Shape.Closed(true);
  }
  for (size_t i = 0; i < Solids.size(); ++i)
  {
    Solids[i].Shape = std::move(graph.Solids[i].Shape);
    Solids[i].Shape.Closed(true);
  }
  Shape                  = std::move(graph.Shape);
  auto locator           = std::make_shared<Locator>(*myLocator);
  locator->MaterialShape = Shape;
  locator->BoundaryShape = Boundary.Boundary;
  myLocator              = std::move(locator);
}

bool BRepClass3d_ImplicitBody::Result::IsValidated() const
{
  // Guard the association of the partition, classifier and native roots
  // in constant time, including on each point query. The disposable
  // preview may be released without affecting any of these identities.
  return myLocator && Boundary.IsDone() && myLocator->Source == Boundary.myClassifier
         && myLocator->MaterialShape.IsEqual(Shape)
         && myLocator->BoundaryShape.IsEqual(Boundary.Boundary) && myLocator->Count == Solids.size()
         && myLocator->ShellCount == Shells.size() && myLocator->FaceCount == Boundary.Faces.size()
         && FaceWitnesses == Boundary.Faces.size();
}

BRepClass3d_ImplicitBody::PointQuery BRepClass3d_ImplicitBody::Result::Query(const gp_Pnt& point,
                                                                             double tolerance,
                                                                             int    solid) const
{
  if (solid < -1 || (solid >= 0 && (!myLocator || size_t(solid) >= myLocator->Count)))
    throw Standard_DomainError("Native solid index out of range");
  PointQuery answer;
  if (!IsValidated())
    return answer;
  const auto query                       = Boundary.Query(point, tolerance);
  static_cast<Trim::PointQuery&>(answer) = query;
  if (query.State == TopAbs_OUT || query.State == TopAbs_UNKNOWN)
    return answer;
  const auto  interior = query.State == TopAbs_IN ? point : query.Inside;
  const auto& locator  = *myLocator;
  answer.Region        = locator.Owners.locate(interior.Transformed(locator.ToLocal));
  if (answer.Region < 0)
    return {};
  if (solid < 0 || solid == answer.Region)
    return answer;

  // Strictly inside another solid implies at least that much clearance
  // from every other component. Near another boundary the tolerance band
  // could also reach this solid, so require a separate exclusion proof.
  PointQuery outside;
  outside.State = TopAbs_OUT;
  if (query.State == TopAbs_IN)
    outside.DistanceLowerBound = query.DistanceLowerBound;
  else if (locator.Owners.excludes(solid,
                                   point.Transformed(locator.ToLocal),
                                   tolerance + 4 * locator.Reserve))
    outside.DistanceLowerBound = tolerance + locator.Reserve;
  else
  {
    // At a narrow gap the tolerance ball can meet more than one component.
    // Probe across the witnessed interface with a smaller, enclosed ball.
    // Only accept a fresh bracket whose interior belongs to the requested
    // solid. A miss cannot establish OUT.
    const gp_Vec through(query.Inside, query.Outside);
    const auto   length = through.Magnitude();
    if (!(length > 0) || !std::isfinite(length))
      return {};
    const auto   direction = through / length;
    const auto&  domain    = locator.Owners.Domain;
    const double radius    = std::min(tolerance, domain.Low.Distance(domain.High));
    for (double fraction : {.5, .25, .75, .125, .875, .0625, .9375})
    {
      BRepClass3d_Trim::Work::Checkpoint();
      const auto   probe  = point.Translated(direction * (fraction * radius));
      const double travel = point.Distance(probe) + 4 * locator.Reserve;
      if (!(travel < tolerance))
        continue;
      const auto candidate = Boundary.Query(probe, tolerance - travel);
      if (candidate.State == TopAbs_ON
          && locator.Owners.locate(candidate.Inside.Transformed(locator.ToLocal)) == solid
          && travel + candidate.WitnessDistanceUpperBound <= tolerance)
      {
        static_cast<Trim::PointQuery&>(answer) = candidate;
        answer.WitnessDistanceUpperBound += travel;
        answer.Region = solid;
        return answer;
      }
    }
    return {};
  }
  return outside;
}

TopAbs_State BRepClass3d_ImplicitBody::Result::Classify(const gp_Pnt& point,
                                                        double        tolerance,
                                                        int           solid) const
{
  return Query(point, tolerance, solid).State;
}

BRepClass3d_ImplicitBody::Result BRepClass3d_ImplicitBody::Build(const TopoDS_Shape& left,
                                                                 const TopoDS_Shape& right,
                                                                 Trim::Operation     op,
                                                                 const Settings&     settings)
{
  using namespace BRepClass3d_Body;
  if (!std::isfinite(settings.VolumeTolerance) || settings.VolumeTolerance < 0
      || settings.Boundary.Tolerance > .1 || settings.MaximumVolumeCells == 0
      || settings.MaximumVolumeCells > 4000000 || settings.MaximumContactTests == 0
      || settings.MaximumContactTests > 400000000)
    throw Standard_DomainError("Invalid native body accuracy or work limits");
  Result       result;
  Construction data;
  result.Boundary = Trim::build(left, right, op, settings.Boundary, &data);
  if (!result.Boundary.IsDone())
    return result;
  try
  {
    auto locator     = std::make_shared<Locator>();
    locator->ToLocal = data.ToLocal;
    locator->Reserve = data.Source.Reserve + data.PlacementError;
    Work::EnterPhase(Work::Phase::ShellAssembly);
    shells(data, settings, result);
    Work::EnterPhase(Work::Phase::ContactAudit);
    enclosures(data, settings, result, locator->Owners);
    Work::EnterPhase(Work::Phase::Coverage);
    material(data, settings, locator->Owners, result);
    Work::EnterPhase(Work::Phase::SolidAssembly);
    assembleSolids(result);
    locator->Source        = result.Boundary.myClassifier;
    locator->MaterialShape = result.Shape;
    locator->BoundaryShape = result.Boundary.Boundary;
    locator->Count         = result.Solids.size();
    locator->ShellCount    = result.Shells.size();
    locator->FaceCount     = result.Boundary.Faces.size();
    Work::Checkpoint();
    result.myLocator = std::move(locator);
    return result;
  }
  catch (const Failure& error)
  {
    Result failure;
    failure.Boundary.State       = error.State;
    failure.Boundary.Reason      = error.Reason;
    failure.Boundary.Cells       = result.Boundary.Cells;
    failure.Boundary.FinestLevel = result.Boundary.FinestLevel;
    return failure;
  }
}
