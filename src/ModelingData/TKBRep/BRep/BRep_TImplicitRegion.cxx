// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#include <BRep_TImplicitRegion.hxx>
#include <Standard_DomainError.hxx>
#include <algorithm>
#include <cmath>
#include <limits>

IMPLEMENT_STANDARD_RTTIEXT(BRep_TImplicitRegion, BRep_TImplicitFace)

double BRep_TImplicitRegion::Support::SignedBound(const gp_Pnt& p) const
{
  const gp_Vec delta(Frame.Location(), p);
  const double z = delta.Dot(gp_Vec(Frame.Direction()));
  if (Type == Kind::Plane)
    return z;
  if (Type == Kind::Ball)
    return std::hypot(delta.X(), delta.Y(), delta.Z()) - Radius;
  const double radial =
    std::hypot(delta.Dot(gp_Vec(Frame.XDirection())), delta.Dot(gp_Vec(Frame.YDirection())));
  if (Type == Kind::Bore)
    return Radius - radial;
  return (radial - Radius - z * Slope) / std::hypot(1., Slope);
}

bool BRep_TImplicitRegion::Support::Contains(const gp_Pnt& p, double roundoff) const
{
  // Closed restrictions include their mathematical rim after a location
  // round trip. This allowance is for arithmetic, never face tolerance.
  const double scale     = 1. + Radius + p.XYZ().Modulus() + Frame.Location().XYZ().Modulus();
  const double allowance = roundoff + 128 * std::numeric_limits<double>::epsilon() * scale;
  return std::isfinite(allowance) && SignedBound(p) <= allowance;
}

bool BRep_TImplicitRegion::Cover::Contains(const gp_Pnt& p) const
{
  return ContainsBox(p, p);
}

bool BRep_TImplicitRegion::Cover::ContainsBox(const gp_Pnt& first, const gp_Pnt& last) const
{
  if (Levels.empty())
    return true;
  if (Levels.size() > MaxLevels || !(Step > 0) || !std::isfinite(Step))
    return false;

  std::array<double, 3> low, high;
  for (int i = 0; i < 3; ++i)
  {
    const double a = (first.Coord(i + 1) - Origin.Coord(i + 1)) / Step;
    const double b = (last.Coord(i + 1) - Origin.Coord(i + 1)) / Step;
    // Leave room for all child indices and one-past loop counters.
    constexpr double limit = std::numeric_limits<int>::max() >> MaxLevels;
    if (!(std::abs(a) < limit && std::abs(b) < limit))
      return false;
    low[i]  = std::min(a, b);
    high[i] = std::max(a, b);
  }

  // Descend only where no coarser leaf covers the required part of the
  // bracket. Inconclusive or excessively long brackets are inadmissible.
  int  visits = 0;
  auto visit  = [&](auto&& self, size_t depth, const Cell* parent) -> bool {
    if (depth >= Levels.size())
      return false;
    Cell start, end;
    for (int i = 0; i < 3; ++i)
    {
      start[i] = int(std::floor(std::ldexp(low[i], int(depth))));
      end[i]   = int(std::floor(std::ldexp(high[i], int(depth))));
      if (parent)
      {
        start[i] = std::max(start[i], 2 * (*parent)[i]);
        end[i]   = std::min(end[i], 2 * (*parent)[i] + 1);
      }
      if (end[i] < start[i] || end[i] - start[i] > 3)
        return false;
    }
    const auto& layer = Levels[depth];
    for (int x = start[0]; x <= end[0]; ++x)
      for (int y = start[1]; y <= end[1]; ++y)
        for (int z = start[2]; z <= end[2]; ++z)
        {
          const Cell index{x, y, z};
          if (++visits > 512
              || (!std::binary_search(layer.begin(), layer.end(), index)
                  && !self(self, depth + 1, &index)))
            return false;
        }
    return true;
  };
  return visit(visit, 0, nullptr);
}

BRep_TImplicitRegion::BRep_TImplicitRegion(const occ::handle<Geom_ImplicitField>& field,
                                           const gp_Pnt&                          low,
                                           const gp_Pnt&                          high,
                                           double                                 tolerance,
                                           const gp_Trsf&                         transform,
                                           const std::vector<Support>&            supports,
                                           const Cover&                           cover,
                                           const std::vector<DomainBox>&          excluded)
    : BRep_TImplicitFace(field, low, high, tolerance, excluded),
      myTransform(transform),
      mySupports(supports),
      myCover(cover)
{
  if (supports.empty() || !std::isfinite(transform.ScaleFactor()) || transform.ScaleFactor() == 0
      || (!cover.Levels.empty()
          && (!std::isfinite(cover.Step) || cover.Step <= 0
              || cover.Levels.size() > Cover::MaxLevels || cover.Levels.back().empty())))
    throw Standard_DomainError("Invalid implicit region mask or component cover");
  for (const auto& layer : cover.Levels)
    if (!std::is_sorted(layer.begin(), layer.end()))
      throw Standard_DomainError("Unsorted implicit region cover");
  for (int i = 1; i <= 3; ++i)
  {
    if (!std::isfinite(cover.Origin.Coord(i)))
      throw Standard_DomainError("Non-finite component cover origin");
    for (int j = 1; j <= 4; ++j)
      if (!std::isfinite(transform.Value(i, j)))
        throw Standard_DomainError("Non-finite implicit region placement");
  }
  for (const auto& support : supports)
  {
    if ((support.Type != Support::Kind::Plane && support.Type != Support::Kind::Revolution
         && support.Type != Support::Kind::Ball && support.Type != Support::Kind::Bore)
        || (support.Type == Support::Kind::Bore && support.Slope != 0)
        || (support.Type != Support::Kind::Plane && !(support.Radius > 0))
        || !std::isfinite(support.Radius) || !std::isfinite(support.Slope))
      throw Standard_DomainError("Invalid implicit region support");
    for (int i = 1; i <= 3; ++i)
      if (!std::isfinite(support.Frame.Location().Coord(i))
          || !std::isfinite(support.Frame.XDirection().Coord(i))
          || !std::isfinite(support.Frame.YDirection().Coord(i))
          || !std::isfinite(support.Frame.Direction().Coord(i)))
        throw Standard_DomainError("Non-finite implicit region frame");
  }
}

bool BRep_TImplicitRegion::Contains(const gp_Pnt& point, double roundoff) const
{
  const gp_Pnt p     = point.Transformed(myTransform);
  const double scale = std::abs(myTransform.ScaleFactor());
  const double error =
    scale * (roundoff + 128 * std::numeric_limits<double>::epsilon() * point.XYZ().Modulus());
  for (const auto& support : mySupports)
    if (!support.Contains(p, error))
      return false;
  return myCover.Contains(p);
}

occ::handle<TopoDS_TShape> BRep_TImplicitRegion::EmptyCopy() const
{
  occ::handle<BRep_TImplicitRegion> copy = new BRep_TImplicitRegion(Field(),
                                                                    Minimum(),
                                                                    Maximum(),
                                                                    Tolerance(),
                                                                    myTransform,
                                                                    mySupports,
                                                                    myCover,
                                                                    ExcludedDomains());
  copy->Location(Location());
  return copy;
}

void BRep_TImplicitRegion::DumpJson(Standard_OStream& out, int depth) const
{
  OCCT_DUMP_TRANSIENT_CLASS_BEGIN(out)
  OCCT_DUMP_BASE_CLASS(out, depth, BRep_TImplicitFace)
  const size_t supportCount = mySupports.size();
  size_t       cellCount    = 0;
  for (const auto& layer : myCover.Levels)
    cellCount += layer.size();
  OCCT_DUMP_FIELD_VALUE_NUMERICAL(out, supportCount)
  OCCT_DUMP_FIELD_VALUE_NUMERICAL(out, cellCount)
}
