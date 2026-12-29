// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#ifndef _Geom_ImplicitDifferentialBounds_HeaderFile
#define _Geom_ImplicitDifferentialBounds_HeaderFile

//! Optional interface for custom Geom_ImplicitField implementations used
//! in certified subdivision. The field must be C2 on the evaluation domain,
//! including the padding used for clipping. All bounds are nonnegative, finite
//! and in FIELD-LOCAL units. Underestimation invalidates the geometric contract.
//! Implementations must also provide a finite positive LipschitzBound().
class Geom_ImplicitDifferentialBounds
{
public:
  virtual ~Geom_ImplicitDifferentialBounds()   = default;
  virtual double HessianNormBound() const      = 0;
  virtual double ValueRoundoffBound() const    = 0;
  virtual double GradientRoundoffBound() const = 0;
};
#endif
