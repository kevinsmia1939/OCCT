// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#include "BRepClass3d_ImplicitTrimInternal.pxx"

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Precision.hxx>
#include <TopLoc_Datum3D.hxx>
#include <gp_Circ.hxx>
#include <cfenv>

namespace BRepClass3d_Trim
{
namespace
{
// Part features can carry a nonempty location even at the origin.
// Check every datum independently. A rounded product of nontrivial
// placements could look like the identity and invalidate a contact proof.
bool untransformed(const TopLoc_Location& location)
{
  for (auto part = &location; !part->IsIdentity(); part = &part->NextLocation())
  {
    const auto& trsf = part->FirstDatum()->Transformation();
    if (trsf.ScaleFactor() != 1.)
      return false;
    for (int i = 1; i <= 3; ++i)
      for (int j = 1; j <= 4; ++j)
        if (trsf.Value(i, j) != (i == j ? 1. : 0.))
          return false;
  }
  return true;
}

// TwoSum recovers the rounding residual of a binary64 addition. Equality
// of two rounded coordinates alone cannot establish exact tangency.
bool exactSum(double a, double b, double expected)
{
  const double sum = a + b;
  if (!std::isfinite(sum) || sum != expected)
    return false;
  const double delta = sum - a;
  return (a - (sum - delta)) + (b - delta) == 0.;
}

int coordinateAxis(const gp_Dir& direction)
{
  for (int i = 1; i <= 3; ++i)
    if (std::abs(direction.Coord(i)) == 1. && direction.Coord(i % 3 + 1) == 0.
        && direction.Coord((i + 1) % 3 + 1) == 0.)
      return i;
  return 0;
}

// A cardinal plane, or a cylindrical generator in a cardinal direction,
// has an exact supporting plane. For a cylinder only use the generator on
// the same side of the axis as the center. Coincident axes give a circle.
struct Touch
{
  bool   External = false;
  bool   Circle   = false;
  gp_Pnt Point;
};

bool touches(const Support& s, const gp_Pnt& center, double r, Touch& touch)
{
  if (s.Type == Kind::Ball || s.Slope != 0.)
    return false;
  const int axis = coordinateAxis(s.Frame.Direction());
  if (!axis)
    return false;
  int    i      = axis;
  double wall   = s.Frame.Location().Coord(axis);
  double normal = s.Frame.Direction().Coord(axis);
  if (s.Type != Kind::Plane)
  {
    const auto& origin = s.Frame.Location();
    const int   first = axis % 3 + 1, second = (axis + 1) % 3 + 1;
    const bool  x = center.Coord(first) == origin.Coord(first);
    const bool  y = center.Coord(second) == origin.Coord(second);
    if (!x && !y)
      return false;
    if (x && y)
    {
      touch.Circle   = true;
      touch.External = s.Type == Kind::Bore;
      touch.Point    = center;
      return r == s.Radius;
    }
    i                 = x ? second : first;
    const double sign = center.Coord(i) > origin.Coord(i) ? 1. : -1.;
    wall              = origin.Coord(i) + sign * s.Radius;
    if (!exactSum(origin.Coord(i), sign * s.Radius, wall))
      return false;
    normal = s.Type == Kind::Bore ? -sign : sign;
  }
  touch.External = exactSum(center.Coord(i), -normal * r, wall);
  if (!touch.External && !exactSum(center.Coord(i), normal * r, wall))
    return false;
  touch.Point = center;
  touch.Point.SetCoord(i, wall);
  return true;
}

bool containedContact(const Input& input, size_t index, const Touch& touch, double radius)
{
  for (size_t j = 0; j < input.Supports.size(); ++j)
  {
    if (j == index)
      continue;
    const auto& s     = input.Supports[j];
    double      reach = 0.;
    if (touch.Circle)
    {
      reach = radius;
      if (s.Type == Kind::Plane)
      {
        const auto axis = input.Supports[index].Frame.Direction();
        reach *= gp_Vec(axis).Crossed(gp_Vec(s.Frame.Direction())).Magnitude();
      }
    }
    if (!(s.SignedBound(touch.Point) + reach < -16 * input.Reserve))
      return false;
  }
  return true;
}
} // namespace

void sphereSupportContacts(Input& input, double tolerance)
{
  using Active = Input::Restriction;
  // A common assembly transform has already been factored out. Do not
  // infer exact equality from separately transformed support coordinates.
  if (std::fegetround() != FE_TONEAREST)
    return;
  for (int i = 1; i <= 3; ++i)
    for (int j = 1; j <= 4; ++j)
      if (input.FieldTransform.Value(i, j) != (i == j ? 1. : 0.))
        return;
  const auto&                 ball   = input.Functions[0].Surface;
  const auto&                 center = ball.Frame.Location();
  const double                r      = ball.Radius;
  std::vector<Input::Contact> contacts;
  bool                        enclosed = true;
  for (size_t i = 0; i < input.Supports.size(); ++i)
  {
    Work::Checkpoint();
    const auto& s = input.Supports[i];
    // SignedBound is one-Lipschitz. This support cannot touch any
    // part of the sphere, even if its closest point falls on another cap.
    if (s.SignedBound(center) + r < -16 * input.Reserve)
      continue;
    TopLoc_Location location;
    BRep_Tool::Surface(input.Sources[i], location);
    Touch touch;
    if (!untransformed(location) || !touches(s, center, r, touch)
        || !containedContact(input, i, touch, r))
    {
      enclosed = false;
      continue;
    }
    const double precision = std::max(Precision::Confusion(), input.Reserve);
    check(tolerance >= precision && r > precision, "contact_precision", Trim::Status::Precision);
    Input::Contact contact;
    contact.SupportId = int(i);
    if (touch.Circle)
    {
      const auto              frame = gp_Ax2(center, s.Frame.Direction(), s.Frame.XDirection());
      BRepBuilderAPI_MakeEdge edge(gp_Circ(frame, r));
      check(edge.IsDone(), "invalid_tangent_circle");
      contact.Shape = edge.Edge();
    }
    else
    {
      TopoDS_Vertex vertex;
      BRep_Builder().MakeVertex(vertex, touch.Point, precision);
      contact.Shape = vertex;
    }
    if (touch.External)
    {
      // The material lies on the opposite side of this bound and the
      // complete contact is strictly internal to all remaining limits.
      input.Active = input.Negative ? Active::Empty : Active::CarrierOnly;
      input.Contacts.push_back(contact);
      return;
    }
    contacts.push_back(contact);
  }
  if (enclosed && !contacts.empty())
  {
    check(input.Negative, "nonmanifold_tangent_cavity", Trim::Status::Unresolved);
    input.Active   = Active::FieldOnly;
    input.Contacts = std::move(contacts);
  }
}
} // namespace BRepClass3d_Trim
