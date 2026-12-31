// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#ifndef _BRepClass3d_ImplicitTrimIO_HeaderFile
#define _BRepClass3d_ImplicitTrimIO_HeaderFile

#include <BRepClass3d_ImplicitBody.hxx>
#include <Standard_IStream.hxx>
#include <Standard_OStream.hxx>

//! Versioned persistence of mixed boundaries and native material graphs.
//! For the field-aware builder only. No display, calculated error bounds,
//! stored validation decisions or arbitrary BRepTools input.
class BRepClass3d_ImplicitTrimIO
{
public:
  using Body = BRepClass3d_ImplicitBody;
  using Trim = Body::Trim;

  //! A structurally restored graph. Field contains the original primitive,
  //! even for an empty intersection. Face sources refer to the conventional
  //! operand owned by the document. No active classifier or solid validity
  //! is restored. Treat every returned TShape as read-only.
  struct Snapshot
  {
    TopoDS_Face     Field;
    Trim::Operation Operation = Trim::Operation::Common;
    bool            Material  = false;
    Body::Result    Topology;
  };

  static constexpr size_t MaximumBytes = 160 * 1024 * 1024;

  //! Write an entire checked result. A boundary-only caller supplies
  //! Body::Result with just Boundary set. Unsupported fields are rejected
  //! before writing any bytes to the caller's stream.
  Standard_EXPORT static void Write(const TopoDS_Face&  theField,
                                    Trim::Operation     theOperation,
                                    const Body::Result& theResult,
                                    Standard_OStream&   theStream);

  //! Consume one complete record through EOF, replacing the destination
  //! atomically. Reconstructs all shared topology without numerical trimming.
  //! Returns the bounded original record for deferred requalification.
  Standard_EXPORT static std::string Read(Standard_IStream& theStream, Snapshot& theResult);

  //! Independently rebuild from the live operands. Reuse the read graph only
  //! after exact correspondence of the stored data, reconstructed geometry
  //! and freshly qualified construction. Otherwise keep the fresh geometry.
  //! History, the classifier, the display and all bounds always come from
  //! the new build. Pass a null record for an ordinary new construction.
  //! On an exact-period gyroid, an older adaptive construction may be
  //! requalified under the same limits if the new section layout differs.
  Standard_EXPORT static Body::Result Build(const TopoDS_Shape&   theLeft,
                                            const TopoDS_Shape&   theRight,
                                            Trim::Operation       theOperation,
                                            const Body::Settings& theSettings,
                                            bool                  theMaterial,
                                            const std::string*    theRecord,
                                            bool&                 theReused);
};

#endif
