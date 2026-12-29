// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#ifndef _BRep_TImplicitRegion_HeaderFile
#define _BRep_TImplicitRegion_HeaderFile

#include <BRep_TImplicitFace.hxx>
#include <gp_Ax2.hxx>
#include <gp_Trsf.hxx>

//! One connected sheet of an implicit face clipped by analytic half-spaces.
//! Geometry is the original scalar field. A sparse separating cover is only
//! needed when different sheets live within the same analytic restrictions.
class BRep_TImplicitRegion : public BRep_TImplicitFace
{
public:
  struct Support
  {
    //! A bore keeps the exterior of a circular cylinder.
    enum class Kind
    {
      Plane,
      Ball,
      Revolution,
      Bore
    };
    Kind   Type = Kind::Plane;
    gp_Ax2 Frame;
    double Radius = 0;
    double Slope  = 0; //!< Radius(z) = Radius + Slope*z between the two caps.

    //! Negative inside. One-Lipschitz, including past a frustum's apex.
    Standard_EXPORT double SignedBound(const gp_Pnt&) const;
    Standard_EXPORT bool   Contains(const gp_Pnt&, double theRoundoff = 0.) const;
  };

  struct Cover
  {
    using Cell                     = std::array<int, 3>;
    static constexpr int MaxLevels = 8;
    gp_Pnt               Origin;
    double               Step = 0;
    //! Sorted disjoint leaves. Level d has spacing Step/2^d. Only cells
    //! claimed by multiple sheets are split. Empty for a single sheet.
    std::vector<std::vector<Cell>> Levels;
    Standard_EXPORT bool           Contains(const gp_Pnt&) const;
    //! Require every cell touched by the whole box, including both ends.
    Standard_EXPORT bool ContainsBox(const gp_Pnt&, const gp_Pnt&) const;
  };

  //! Supports and cover use the construction frame. The transform is frozen
  //! with the field so that moving the result also moves the restriction.
  Standard_EXPORT      BRep_TImplicitRegion(const occ::handle<Geom_ImplicitField>&,
                                            const gp_Pnt&,
                                            const gp_Pnt&,
                                            double,
                                            const gp_Trsf& theFieldToConstruction,
                                            const std::vector<Support>&,
                                            const Cover&,
                                            const std::vector<DomainBox>& theExcluded = {});
  Standard_EXPORT bool Contains(const gp_Pnt& theFieldPoint, double theLocalRoundoff = 0.) const;

  const std::vector<Support>& Supports() const { return mySupports; }

  const Cover& Component() const { return myCover; }

  const gp_Trsf& FieldToConstruction() const { return myTransform; }

  Standard_EXPORT occ::handle<TopoDS_TShape> EmptyCopy() const override;
  Standard_EXPORT void                       DumpJson(Standard_OStream&, int = -1) const override;
  DEFINE_STANDARD_RTTIEXT(BRep_TImplicitRegion, BRep_TImplicitFace)

private:
  gp_Trsf              myTransform;
  std::vector<Support> mySupports;
  Cover                myCover;
};
#endif
