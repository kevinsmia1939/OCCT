// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#ifndef _BRepClass3d_ImplicitBody_HeaderFile
#define _BRepClass3d_ImplicitBody_HeaderFile

#include <BRepClass3d_ImplicitTrim.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>

//! Closed material regions of a freshly constructed native trim.
//! Validation uses the implicit-aware contract. No generic UV, BOP,
//! triangulation or BRepGProp support is implied for mathematical faces.
class BRepClass3d_ImplicitBody
{
  struct Locator;

public:
  using Trim = BRepClass3d_ImplicitTrim;

  struct Settings
  {
    Trim::Settings Boundary;
    //! Absolute interval width in model length cubed, independent of the
    //! boundary tolerance. Zero selects 1% of the carrier bounding box.
    double VolumeTolerance     = 0;
    size_t MaximumVolumeCells  = 1000000;
    size_t MaximumContactTests = 80000000;
  };

  struct Shell
  {
    TopoDS_Shell     Shape;
    std::vector<int> Faces;          //!< Zero-based indices in the retained boundary.
    int              Region    = -1; //!< Adjacent material solid.
    int              Parent    = -1; //!< Immediately enclosing shell, or -1 at the exterior.
    bool             Cavity    = false;
    int              Euler     = 0;
    size_t           Triangles = 0;
  };

  struct Solid
  {
    TopoDS_Solid     Shape;
    std::vector<int> Shells; //!< Outer shell first, followed by its cavity shells.
    gp_Pnt           Interior;
    double           Clearance   = 0; //!< Lower bound on bulk clearance at Interior.
    double           VolumeLower = 0, VolumeUpper = 0;
  };

  struct PointQuery : Trim::PointQuery
  {
    //! Solid containing the IN point or the strict interior witness for ON.
    int Region = -1;
  };

  struct Result
  {
    Trim::Result       Boundary;
    TopoDS_Compound    Shape; //!< One native TopoDS_Solid per material region.
    std::vector<Shell> Shells;
    std::vector<Solid> Solids;
    double             MaxTolerance = 0, MaxPCurveDeviation = 0;
    double             VolumeLower = 0, VolumeUpper = 0, VolumeTolerance = 0;
    size_t             SeamSegments = 0, ContactTests = 0, ContactPairs = 0;
    size_t             FaceWitnesses = 0, VolumeCells = 0, RegionCells = 0;

    //! True for a qualified construction, including proven empty material.
    //! As with other OCCT builders, edits to returned TShapes void the
    //! construction guarantee. Treat the native snapshot as read-only.
    Standard_EXPORT bool IsValidated() const;

    //! Query the union (-1) or one zero-based solid. Uses the mathematical
    //! equations and a separating partition, never the transient display.
    //! A point in a tolerance band needs a two-sided witness to return ON.
    Standard_EXPORT PointQuery   Query(const gp_Pnt& thePoint,
                                       double        theTolerance,
                                       int           theSolid = -1) const;
    Standard_EXPORT TopAbs_State Classify(const gp_Pnt& thePoint,
                                          double        theTolerance,
                                          int           theSolid = -1) const;

  private:
    friend class BRepClass3d_ImplicitBody;
    friend class BRepClass3d_ImplicitTrimIO;
    // Only the archive builder may substitute an exactly matched graph.
    void                           adoptTopology(Result&& theReadGraph);
    std::shared_ptr<const Locator> myLocator;
  };

  //! Always rebuild the private trim from the operands. A mutable trim
  //! result or a serialized success flag cannot be promoted. On refusal
  //! Boundary.State and Boundary.Reason describe the error and all native
  //! output is empty. Unsupported operands, invalid settings and cancellation
  //! propagate as exceptions, as in BRepClass3d_ImplicitTrim::Build.
  Standard_EXPORT static Result Build(const TopoDS_Shape& theLeft,
                                      const TopoDS_Shape& theRight,
                                      Trim::Operation     theOperation,
                                      const Settings&     theSettings);
};

#endif
