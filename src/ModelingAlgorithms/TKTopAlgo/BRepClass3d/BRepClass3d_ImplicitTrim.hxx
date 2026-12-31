// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#ifndef _BRepClass3d_ImplicitTrim_HeaderFile
#define _BRepClass3d_ImplicitTrim_HeaderFile

#include <BRepTools_History.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopAbs_State.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>
#include <array>
#include <memory>
#include <string>
#include <vector>

namespace BRepClass3d_Trim
{
struct Construction;
}

//! Native field-aware boundary splitting for conventional analytic solids.
//! The field supplies F<=0. Common is symmetric. Cut requires solid minus
//! field. The carrier, not the field's computational box, closes the region.
//! The result is a boundary complex. No generic solid validation is implied.
class BRepClass3d_ImplicitTrim
{
  struct Classifier;

public:
  enum class Operation
  {
    Common,
    Cut
  };
  enum class Status
  {
    Done,
    Unresolved,
    Budget,
    Precision,
    InvalidTopology
  };

  struct Settings
  {
    double Tolerance         = 0.1; //!< World model length. Upper bound on total geometric error.
    int    MaximumDepth      = 18;  //!< Limit spatial resolution to 2^depth along each axis.
    size_t MaximumCells      = 4000000;
    size_t MaximumTriangles  = 600000;
    size_t MaximumCoverCells = 2000000;
    bool   RegularizeLatticeCorners   = true; //!< Exact, monotone gyroid box corners only.
    bool   RegularizeAnalyticContacts = true; //!< Analytically proved point and circle contacts.
    bool   UsePeriodicGyroids = true; //!< Reuse certified sections on exact whole-period boxes.
  };

  //! Disposable display data. Topological indices refer to Result arrays.
  struct Display
  {
    std::vector<gp_Pnt>                Nodes;
    std::vector<std::array<int, 3>>    Triangles;
    std::vector<int>                   TriangleFaces;
    std::vector<std::array<gp_Vec, 3>> Normals;
    std::vector<std::vector<int>>      EdgeNodes;
    std::vector<int>                   VertexNodes;
  };

  //! Material clearance or a short segment with strictly opposite
  //! classifications. Unknown has neither distance nor witness claims.
  struct PointQuery
  {
    TopAbs_State State              = TopAbs_UNKNOWN;
    double       DistanceLowerBound = 0;
    gp_Pnt       Inside, Outside;
    double       WitnessDistanceUpperBound = 0, WitnessBracketWidth = 0;
  };

  struct Result
  {
    Status                     State = Status::Unresolved;
    std::string                Reason;
    TopoDS_Compound            Boundary;
    std::vector<TopoDS_Face>   Faces;
    std::vector<TopoDS_Edge>   Edges;
    std::vector<TopoDS_Vertex> Vertices;
    //! Isolated contacts and extrema, separate from the two-dimensional result.
    //! A retained box contact reuses its conventional corner vertex.
    std::vector<TopoDS_Vertex> PointContacts;
    //! Entire tangent circles, separate from the retained face boundaries.
    std::vector<TopoDS_Edge>        CurveContacts;
    std::vector<int>                Sources; //!< -1 = field, otherwise zero-based input face index.
    std::vector<int>                FaceComponents; //!< Connected closed boundary labels.
    std::vector<int>                FaceRegions;    //!< Adjacent retained material region.
    std::vector<std::array<int, 2>> EdgeFaces;      //!< Forward and reversed incidence.
    std::vector<bool>               ChartEdges;     //!< Auxiliary splits on one smooth support.
    occ::handle<BRepTools_History>  History;
    Display                         Preview;
    size_t                          Cells = 0, Leaves = 0;
    int                             FinestLevel        = 0;
    bool                            UsedPeriodicGyroid = false; //!< Diagnostic, never persisted.
    double                          TransportBound = 0, CurveBound = 0, SurfaceBound = 0;
    double                          MinimumTransversality = 0;

    bool IsDone() const { return State == Status::Done; }

    //! Query the retained mathematical region in construction coordinates.
    //! IN/OUT require a clearance proof. ON requires both an inside and
    //! outside witness within the given world length. Otherwise UNKNOWN.
    //! Independent of the mutable display cache and input shape locations.
    Standard_EXPORT TopAbs_State Classify(const gp_Pnt&, double theTolerance) const;
    Standard_EXPORT PointQuery   Query(const gp_Pnt&, double theTolerance) const;

  private:
    friend class BRepClass3d_ImplicitTrim;
    friend class BRepClass3d_ImplicitBody;
    std::shared_ptr<const Classifier> myClassifier;
  };

  //! Requires a childless bounded implicit field and a forward solid.
  //! Unsupported operands and malformed settings throw. Resolution failures
  //! return a diagnostic and no partial geometry. Cancellation propagates.
  Standard_EXPORT static Result Build(const TopoDS_Shape&,
                                      const TopoDS_Shape&,
                                      Operation,
                                      const Settings&);

private:
  friend class BRepClass3d_ImplicitBody;
  static Result build(const TopoDS_Shape&,
                      const TopoDS_Shape&,
                      Operation,
                      const Settings&,
                      BRepClass3d_Trim::Construction*);
};

#endif
