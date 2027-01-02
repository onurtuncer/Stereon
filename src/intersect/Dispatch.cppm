// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

module;

#include <array>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

export module Stereon.Intersect:Dispatch;

import Stereon.Surface;

/// The outcomes of an intersection (ADR-0029, accepted 2026-10-20): what a
/// complete, successful intersection returns. Success means the operation's
/// completeness and accuracy obligations are met over the requested domains
/// (ADR-0010), so a result with no components is a proved separation, never
/// "no seeds found". Anything less is a KernelError (IntersectionFailed,
/// CertificationFailed, NotSupported), never a partial success.
///
/// Components of different kinds may coexist. Exact analytic geometry stays
/// exact: a plane-plane branch is a Line, not a B-spline (ADR-0009).

export namespace Stereon {

/// How two surfaces meet along a branch (ADR-0010, ADR-0029 section 1).
enum class ContactType : std::uint8_t {
    /// Transverse: the surfaces cross.
    Crossing,
    /// The surfaces are tangent along the branch.
    Tangential,
    /// The surfaces coincide; see OverlapRegion. A branch of this kind is
    /// the boundary of an overlap.
    Overlap,
};

/// Whether the fragments on either side of a branch have the same
/// inside/outside state relative to the other solid (ADR-0029 section 3).
/// Established separately from the contact type: a tangency alone implies
/// neither relation.
enum class SideTransition : std::uint8_t {
    /// Not established. Classification must not propagate across it.
    Unresolved,
    /// The same state on both sides: a touch without a crossing.
    SameSide,
    /// Opposite states: a regular transverse crossing implies it.
    OppositeSide,
};

/// How a coincidence was established (ADR-0029 section 6).
enum class CoincidenceEvidence : std::uint8_t {
    /// The supports coincide exactly in the input doubles.
    Exact,
    /// The supports are exactly parallel and within the pair tolerance of
    /// each other: declared, logged, and no surface moved (Distance says how
    /// far apart they are).
    Tolerant,
};

/// An isolated point of contact (a tangent sphere's touch, say): where it
/// is, its parameters on both surfaces, and a bound on its distance from
/// the exact contact; infinite when not certified.
struct IntersectionPoint {
    Point3 Position;
    Point2 OnA;
    Point2 OnB;
    double Bound = std::numeric_limits<double>::infinity();
};

/// One branch of an intersection: its 3D curve, its pcurve on each surface
/// on the shared parameter (ADR-0009), the parameter range of the branch
/// inside the requested domains, how the surfaces meet along it, the side
/// transition across it, and the certified bound on its deviation from both
/// surfaces (ADR-0009 section 4; infinite when not certified) with what made
/// it that large: the tolerance an edge made from the branch must have, and
/// its cause (ADR-0050).
struct IntersectionBranch {
    Curve Curve3d;
    Curve2d OnA;
    Curve2d OnB;
    Interval Range;
    ContactType Contact = ContactType::Crossing;
    SideTransition Transition = SideTransition::Unresolved;
    double Bound = std::numeric_limits<double>::infinity();
    /// CertificateWidening: the Bound is the certified error of the curve
    /// computed or fitted, within the Context's resolution.
    /// TolerantCoincidence: the handler declared the branch within the pair
    /// tolerance (a tangency within it, ADR-0029 section 6), and the Bound,
    /// past the resolution, covers how far its curve lies from a surface by
    /// construction.
    ToleranceCause BoundCause = ToleranceCause::CertificateWidening;

    /// True when the bound is a proved one.
    [[nodiscard]] bool IsCertified() const noexcept
    {
        return Bound < std::numeric_limits<double>::infinity();
    }
};

/// An affine map of the parameter plane, uv' = Offset + u U + v V: how a
/// point of an overlap on surface A corresponds to its point on B. On a
/// periodic surface the image is taken modulo the period. Value-initialised
/// it is the zero map, not the identity: default member initialisers of
/// core's vector template here make GCC 16.2 write a module file its
/// importers cannot read once a std::vector holds the struct
/// (docs/toolchain/gcc16-feature-probe.md, "Bad file data").
struct ParameterMap {
    Vec2 U;
    Vec2 V;
    Vec2 Offset;
};

/// The image of uv under map. A free function defined in Dispatch.cpp
/// rather than a member: an importer of the module could not load the
/// member function's out-of-line declaration (the same compiler bug).
[[nodiscard]] Point2 Mapped(const ParameterMap& map, const Point2& uv) noexcept;

/// A region where the surfaces coincide (ADR-0029 section 1): its domain on
/// each surface, the correspondence of their parameters, whether their
/// normals agree, how the coincidence was established, and its boundary
/// branches inside the requested domains (none when the overlap fills
/// them), as indices into the result's Branches. Coincident supports do
/// not make overlapping faces: the faces' trims decide that.
struct OverlapRegion {
    Box2 OnA;
    Box2 OnB;
    ParameterMap AToB;
    bool SameOrientation = true;
    CoincidenceEvidence Evidence = CoincidenceEvidence::Exact;
    /// The distance between tolerantly coincident supports; 0 when exact.
    /// The gap the edges on the other side grow to cover, cause
    /// TolerantCoincidence (ADR-0050).
    double Distance = 0.0;
    /// True when the overlap fills both requested domains.
    bool FullDomain = false;
    std::vector<std::size_t> Boundary;
};

/// A complete intersection of two surfaces over the requested domains.
struct SurfaceSurfaceIntersection {
    std::vector<IntersectionPoint> Points;
    std::vector<IntersectionBranch> Branches;
    std::vector<OverlapRegion> Overlaps;

    /// True when the surfaces are proved separate over the requested
    /// domains: a successful result with no component.
    [[nodiscard]] bool IsEmpty() const noexcept
    {
        return Points.empty() && Branches.empty() && Overlaps.empty();
    }
};

/// A point where two curves meet: its parameter on each and its position.
struct CurveCurvePoint {
    double ParameterA = 0.0;
    double ParameterB = 0.0;
    Point3 Position;
};

/// A stretch where two curves coincide: its parameter interval on each, and
/// whether they run the same way along it.
struct CurveCurveOverlap {
    Interval OnA;
    Interval OnB;
    bool SameDirection = true;
};

/// A complete intersection of two curves: points and coincident stretches.
/// Test IsEmpty() on a successful result for separation over the requested
/// domains. Coincident stretches may have no isolated endpoint in Points.
struct CurveCurveIntersection {
    std::vector<CurveCurvePoint> Points;
    std::vector<CurveCurveOverlap> Overlaps;

    [[nodiscard]] bool IsEmpty() const noexcept { return Points.empty() && Overlaps.empty(); }
};

/// A point where a curve meets a surface: its parameter on the curve, its
/// parameters on the surface, where it is, how they meet there (Crossing:
/// the curve passes through the surface; Tangential: it touches and stays
/// on one side), and whether the count and the contact were decided
/// exactly on the input doubles (RS-0001 G5). A line's crossing of a plane
/// has a rational parameter, decided exactly against the domains; its
/// meetings with a sphere or a cylinder are decided in count and contact
/// and placed to rounding.
struct CurveSurfacePoint {
    double Parameter = 0.0;
    Point2 OnSurface;
    Point3 Position;
    ContactType Contact = ContactType::Crossing;
    bool Decided = true;
};

/// A stretch where the curve lies in the surface: its parameter interval on
/// the curve, inside the requested domains, and its pcurve on the surface
/// on the curve's own parameter (ADR-0009).
struct CurveSurfaceOverlap {
    Interval Range;
    Curve2d OnSurface;
};

/// A complete intersection of a curve and a surface over the requested
/// domains: the points where they meet, in order of the curve's parameter,
/// and the stretches where the curve lies in the surface. A result with no
/// component is a proved separation.
struct CurveSurfaceIntersection {
    std::vector<CurveSurfacePoint> Points;
    std::vector<CurveSurfaceOverlap> Overlaps;

    [[nodiscard]] bool IsEmpty() const noexcept { return Points.empty() && Overlaps.empty(); }
};

/// A point where two plane curves meet, the pcurves of a face's loop and of
/// an intersection branch in the face's parameter space (ADR-0009): its
/// parameter on each, where it is, how the curves meet there, and whether
/// the count and the contact were decided exactly on the input doubles
/// (RS-0001 G5). A line against a line or a conic, and two circles, decide
/// their crossings and tangencies exactly. Two other conics, or a B-spline
/// against anything, decide a crossing when it is proved a single simple
/// root and a contact at a double exactly, and otherwise bracket it to
/// rounding with Decided false. Contact says whether the curves change
/// sides: a tangency of odd order, which crosses, is a Crossing.
struct PlanarPoint {
    double ParameterA = 0.0;
    double ParameterB = 0.0;
    Point2 Position;
    ContactType Contact = ContactType::Crossing;
    bool Decided = true;
};

/// A stretch where two plane curves coincide: the parameter interval on
/// each, and whether they run the same way along it.
struct PlanarOverlap {
    Interval OnA;
    Interval OnB;
    bool SameDirection = true;
};

/// A complete intersection of two plane curves over the requested domains:
/// a result with no component is a proved separation.
struct PlanarIntersection {
    std::vector<PlanarPoint> Points;
    std::vector<PlanarOverlap> Overlaps;

    [[nodiscard]] bool IsEmpty() const noexcept { return Points.empty() && Overlaps.empty(); }
};

} // namespace Stereon

/// The type-pair dispatch of ADR-0003 for binary operations: one handler per
/// ordered pair of built-in types, in a table generated at compile time from
/// BuiltinCurveTypes and BuiltinSurfaceTypes, and one per curve–surface
/// pair, from both lists. A pair with a closed-form method gets an analytic
/// handler (ADR-0010): plane–plane, plane–cylinder and cylinder–cylinder
/// (the Boolean prototype's M3 and M3b), and a line or a B-spline curve
/// against a plane, a sphere or a cylinder (v0.2's curve–surface handlers)
/// so far. Every
/// other pair has a stub, which reports NotImplemented naming both types.
/// Types that are not built in report NotSupported: the generic subdivision
/// path needs tier 2 and 3 capabilities that no user type can declare yet.
///
/// The table is constant data, not a registry: nothing is added at run time,
/// so there is no global mutable state (ADR-0007).
///
/// Tier C (ADR-0015): the table is scaffolding for line-by-line review; the
/// analytic handlers are in the implementation units named below.

export namespace Stereon::Detail {

/// A handler: the two geometries, each with the parameter domain the
/// intersection is requested over (ADR-0029 section 1), and for surfaces
/// the pair tolerance within which exactly parallel supports count as
/// coincident (ADR-0029 section 6).
using CurveHandler = Result<CurveCurveIntersection> (*)(const Curve&, const Interval&, const Curve&,
                                                        const Interval&, const Context&);
using SurfaceHandler = Result<SurfaceSurfaceIntersection> (*)(const Surface&, const Box2&,
                                                              const Surface&, const Box2&, double,
                                                              const Context&);

/// Exact 3D line support decisions and domain clipping; rounded contact
/// positions must be representable within the Context resolution.
Result<CurveCurveIntersection> LineLine(const Curve&, const Interval&, const Curve&,
                                        const Interval&, const Context&);

/// Every pair of 3D curves but two lines: B-splines, and lines and conics
/// as enclosed Bezier pieces. Their meetings are the minima of the distance
/// over the domains within the Context's resolution, proved by subdivision
/// and Krawczyk's operator (SplineCurvePair.cpp).
Result<CurveCurveIntersection> CurvePair(const Curve&, const Interval&, const Curve&,
                                         const Interval&, const Context&);

/// The analytic handlers (ADR-0010's table, RS-0001 Tier A): every
/// configuration decision is the sign of a polynomial in the input doubles
/// and the tolerance, settled by Stereon.Robust (RS-0001 G5). Defined in
/// PlanePlane.cpp, PlaneCylinder.cpp and CylinderCylinder.cpp.
Result<SurfaceSurfaceIntersection> PlanePlane(const Surface&, const Box2&, const Surface&,
                                              const Box2&, double, const Context&);
Result<SurfaceSurfaceIntersection> PlaneCylinder(const Surface&, const Box2&, const Surface&,
                                                 const Box2&, double, const Context&);
Result<SurfaceSurfaceIntersection> CylinderPlane(const Surface&, const Box2&, const Surface&,
                                                 const Box2&, double, const Context&);
Result<SurfaceSurfaceIntersection> CylinderCylinder(const Surface&, const Box2&, const Surface&,
                                                    const Box2&, double, const Context&);
/// Cylinders whose axes are not parallel (RS-0001 Tier B, ADR-0010's
/// decisions on acceptance): the quartic as fitted, certified branches.
/// CylinderCylinder hands over to it; defined in CylinderCylinderSkew.cpp.
Result<SurfaceSurfaceIntersection> CylinderCylinderSkew(const Surface&, const Box2&, const Surface&,
                                                        const Box2&, double, const Context&);

/// Every other pair of planes, cylinders, cones, spheres and tori (v0.2's
/// analytic table): the closed forms where the configuration has one, the
/// parametric-implicit trace otherwise. An ellipsoid against any of them
/// but the plane, or against another ellipsoid, goes to the trace
/// (ADR-0048 §3.4). Defined in ElementaryPairs.cpp.
Result<SurfaceSurfaceIntersection> ElementaryPair(const Surface&, const Box2&, const Surface&,
                                                  const Box2&, double, const Context&);
/// A plane across a cone in an ellipse well inside the closed form's
/// region (issue #155): the exact ellipse, its exact pcurve on the plane
/// and a certified fitted pcurve on the cone, in either order; nothing,
/// for the caller's trace, outside that region or past the sample budget.
/// Defined in PlaneCone.cpp; ElementaryPair tries it.
Result<std::optional<SurfaceSurfaceIntersection>>
PlaneConeSection(const Surface&, const Box2&, const Surface&, const Box2&, double, const Context&);
/// A plane against an ellipsoid (ADR-0048 §3.3): the section decided
/// exactly, an exact ellipse with its exact pcurve on the plane and a
/// certified fitted pcurve on the ellipsoid, a touch, or a proved
/// separation. Defined in PlaneEllipsoid.cpp.
Result<SurfaceSurfaceIntersection> PlaneEllipsoid(const Surface&, const Box2&, const Surface&,
                                                  const Box2&, double, const Context&);
Result<SurfaceSurfaceIntersection> EllipsoidPlane(const Surface&, const Box2&, const Surface&,
                                                  const Box2&, double, const Context&);
/// The parametric-implicit trace: one surface's parametrisation against the
/// other's implicit equation, by certified interval subdivision, every
/// branch a fitted and certified transverse crossing; IntersectionFailed
/// where a box cannot be resolved. Defined in ImplicitTrace.cpp.
Result<SurfaceSurfaceIntersection> ImplicitTrace(const Surface&, const Box2&, const Surface&,
                                                 const Box2&, const Context&);

/// A B-spline surface against an analytic one, either order: the
/// parametric-implicit trace with the B-spline as the carrier, enclosed by
/// its interval Bezier patches, against the analytic surface's implicit
/// equation. Defined in ImplicitTrace.cpp.
Result<SurfaceSurfaceIntersection> SplineAnalytic(const Surface&, const Box2&, const Surface&,
                                                  const Box2&, double, const Context&);

/// A B-spline surface against an analytic one where the trace above cannot
/// resolve a box, either order: the generic search of two B-splines with
/// the analytic surface enclosed by rational Bezier patches of its own
/// chart (AnalyticChart.hpp), so that its touches and tangencies along a
/// curve are settled as two B-splines' are, and every branch certified
/// against the analytic surface. Defined in GenericSSI.cpp.
Result<SurfaceSurfaceIntersection> SplineAnalyticTangency(const Surface&, const Box2&,
                                                          const Surface&, const Box2&, double,
                                                          const Context&);

/// Certified convex-hull rejection for positive-weight NURBS pairs;
/// unknown overlaps fail closed until the Phase 2 solver is implemented.
Result<SurfaceSurfaceIntersection> NurbsHull(const Surface&, const Box2&, const Surface&,
                                             const Box2&, double, const Context&);

/// The plane curve handlers (the Boolean prototype's M6, face clipping),
/// one for every ordered pair of built-in plane curves: lines against
/// lines and conics, and circles against circles, with every configuration
/// decision the sign of a polynomial in the input doubles (PlanarLines.cpp);
/// two conics by the exact quartic of one's rational chart in the other's
/// equation (PlanarConics.cpp); a B-spline, polynomial or rational, against
/// any other curve by the Bernstein subdivision of the other's equation
/// along it (PlanarSpline.cpp), and two B-splines by subdivision with
/// Krawczyk's test (PlanarSplinePair.cpp). What cannot be proved fails
/// with IntersectionFailed.
using PlanarHandler = Result<PlanarIntersection> (*)(const Curve2d&, const Interval&,
                                                     const Curve2d&, const Interval&,
                                                     const Context&);
Result<PlanarIntersection> LineLine2d(const Curve2d&, const Interval&, const Curve2d&,
                                      const Interval&, const Context&);
Result<PlanarIntersection> LineCircle2d(const Curve2d&, const Interval&, const Curve2d&,
                                        const Interval&, const Context&);
Result<PlanarIntersection> CircleLine2d(const Curve2d&, const Interval&, const Curve2d&,
                                        const Interval&, const Context&);
Result<PlanarIntersection> CircleCircle2d(const Curve2d&, const Interval&, const Curve2d&,
                                          const Interval&, const Context&);
Result<PlanarIntersection> LineEllipse2d(const Curve2d&, const Interval&, const Curve2d&,
                                         const Interval&, const Context&);
Result<PlanarIntersection> EllipseLine2d(const Curve2d&, const Interval&, const Curve2d&,
                                         const Interval&, const Context&);
Result<PlanarIntersection> LineHyperbola2d(const Curve2d&, const Interval&, const Curve2d&,
                                           const Interval&, const Context&);
Result<PlanarIntersection> HyperbolaLine2d(const Curve2d&, const Interval&, const Curve2d&,
                                           const Interval&, const Context&);
Result<PlanarIntersection> LineParabola2d(const Curve2d&, const Interval&, const Curve2d&,
                                          const Interval&, const Context&);
Result<PlanarIntersection> ParabolaLine2d(const Curve2d&, const Interval&, const Curve2d&,
                                          const Interval&, const Context&);
/// Any two of circle, ellipse, hyperbola and parabola but two circles.
Result<PlanarIntersection> ConicConic2d(const Curve2d&, const Interval&, const Curve2d&,
                                        const Interval&, const Context&);
/// A B-spline against a line or a conic, and the other way round.
Result<PlanarIntersection> SplineCurve2d(const Curve2d&, const Interval&, const Curve2d&,
                                         const Interval&, const Context&);
Result<PlanarIntersection> CurveSpline2d(const Curve2d&, const Interval&, const Curve2d&,
                                         const Interval&, const Context&);
Result<PlanarIntersection> SplineSpline2d(const Curve2d&, const Interval&, const Curve2d&,
                                          const Interval&, const Context&);

/// A curve against a surface: the curve with the parameter domain and the
/// surface with the parameter box the intersection is requested over.
using CurveSurfaceHandler = Result<CurveSurfaceIntersection> (*)(const Curve&, const Interval&,
                                                                 const Surface&, const Box2&,
                                                                 const Context&);

/// A line against a plane, a sphere, a cylinder or an ellipsoid (v0.2's
/// first curve–surface handlers, and ADR-0048's first): every
/// configuration decision the sign of a polynomial in the input doubles, a
/// plane's crossing decided exactly against the requested domains, a
/// quadric's roots placed to rounding. Defined in LineSurface.cpp.
Result<CurveSurfaceIntersection> LinePlane(const Curve&, const Interval&, const Surface&,
                                           const Box2&, const Context&);
Result<CurveSurfaceIntersection> LineSphere(const Curve&, const Interval&, const Surface&,
                                            const Box2&, const Context&);
Result<CurveSurfaceIntersection> LineCylinder(const Curve&, const Interval&, const Surface&,
                                              const Box2&, const Context&);
Result<CurveSurfaceIntersection> LineEllipsoid(const Curve&, const Interval&, const Surface&,
                                               const Box2&, const Context&);

/// A B-spline curve, polynomial or rational, against a plane, a sphere or
/// a cylinder: the surface's implicit equation on each Bezier segment,
/// enclosed in Bernstein form and subdivided until every piece is proved
/// apart, a proved crossing, or an undecided root or touch; anything still
/// open fails with IntersectionFailed. Defined in SplineSurface.cpp.
Result<CurveSurfaceIntersection> SplinePlane(const Curve&, const Interval&, const Surface&,
                                             const Box2&, const Context&);
Result<CurveSurfaceIntersection> SplineSphere(const Curve&, const Interval&, const Surface&,
                                              const Box2&, const Context&);
Result<CurveSurfaceIntersection> SplineCylinder(const Curve&, const Interval&, const Surface&,
                                                const Box2&, const Context&);
/// The same against a cone, whose equation on a segment has degree 2p, a
/// torus, degree 4p, and an ellipsoid, degree 2p (ADR-0048 §3.2). Defined in
/// SplineSurface.cpp.
Result<CurveSurfaceIntersection> SplineCone(const Curve&, const Interval&, const Surface&,
                                            const Box2&, const Context&);
Result<CurveSurfaceIntersection> SplineTorus(const Curve&, const Interval&, const Surface&,
                                             const Box2&, const Context&);
Result<CurveSurfaceIntersection> SplineEllipsoid(const Curve&, const Interval&, const Surface&,
                                                 const Box2&, const Context&);

/// A line against a cone: over a bounded domain as a degree-1 Bezier segment
/// through the cone's equation, proved as a B-spline's roots are; over an
/// unbounded one through its quadratic, decided on enclosures formed about
/// the middle of its roots, so wherever along the line its origin lies,
/// failing for a line along a generator, through the apex or tangent within
/// rounding.
/// Against a torus: over the stretch within the torus's bounding sphere, as
/// a segment, its quartic proved the same way. Defined in SplineSurface.cpp.
Result<CurveSurfaceIntersection> LineCone(const Curve&, const Interval&, const Surface&,
                                          const Box2&, const Context&);
Result<CurveSurfaceIntersection> LineTorus(const Curve&, const Interval&, const Surface&,
                                           const Box2&, const Context&);

/// Any built-in curve against a B-spline surface: its enclosed Bezier pieces
/// against the surface's patches, crossings isolated by Krawczyk's operator
/// on C(s) - S(u, v); a tangent contact or a curve in the surface fails
/// closed. Defined in CurveSplineSurface.cpp.
Result<CurveSurfaceIntersection> CurveSplineSurface(const Curve&, const Interval&, const Surface&,
                                                    const Box2&, const Context&);

/// A circle or an ellipse against a plane, a cylinder, a cone, a sphere, a
/// torus or an ellipsoid: the conic cut into rational quadratic arcs of at
/// most a quarter
/// turn, their poles and middle weight enclosed, so that every proof holds
/// for the conic itself, and each arc searched as a B-spline's segment is.
/// A conic exactly in a plane is an overlap with its exact pcurve; one along
/// a curved surface fails with IntersectionFailed. Defined in
/// SplineSurface.cpp.
Result<CurveSurfaceIntersection> ConicSurface(const Curve&, const Interval&, const Surface&,
                                              const Box2&, const Context&);

template <typename A, typename B>
Result<SurfaceSurfaceIntersection> SurfaceStub(const Surface&, const Box2&, const Surface&,
                                               const Box2&, double, const Context&)
{
    // The names are read at compile time.
    constexpr std::string_view nameA = GeometryTypeName<A>;
    constexpr std::string_view nameB = GeometryTypeName<B>;
    std::string message(nameA);
    message += " x ";
    message += nameB;
    message += " intersection is not implemented yet (ADR-0010)";
    return Fail(ErrorCode::NotImplemented, std::move(message));
}

template <typename A, typename B>
Result<CurveSurfaceIntersection> CurveSurfaceStub(const Curve&, const Interval&, const Surface&,
                                                  const Box2&, const Context&)
{
    // The names are read at compile time.
    constexpr std::string_view nameA = GeometryTypeName<A>;
    constexpr std::string_view nameB = GeometryTypeName<B>;
    std::string message(nameA);
    message += " x ";
    message += nameB;
    message += " intersection is not implemented yet (ADR-0010)";
    return Fail(ErrorCode::NotImplemented, std::move(message));
}

/// One row of the table: type A against each of Ts.
template <typename Handler, template <typename, typename> typename Stub, typename A, typename... Ts>
consteval std::array<Handler, sizeof...(Ts)> MakePairRow(TypeList<Ts...>)
{
    return {Stub<A, Ts>::Call...};
}

/// table[i][j] handles type i of As against type j of Bs: the table of a
/// binary operation over two type lists, a curve against a surface.
template <typename Handler, template <typename, typename> typename Of, typename... As,
          typename... Bs>
consteval auto MakeMixedTable(TypeList<As...>, TypeList<Bs...> columns)
{
    return std::array<std::array<Handler, sizeof...(Bs)>, sizeof...(As)>{
        MakePairRow<Handler, Of, As>(columns)...};
}

/// table[i][j] handles type i of Ts against type j, generated by pack
/// expansion over the type list.
template <typename Handler, template <typename, typename> typename Stub, typename... Ts>
consteval auto MakePairTable(TypeList<Ts...> types)
{
    return std::array<std::array<Handler, sizeof...(Ts)>, sizeof...(Ts)>{
        MakePairRow<Handler, Stub, Ts>(types)...};
}

/// The handler of the ordered surface pair (A, B): an analytic one where
/// ADR-0010's table has it, the stub otherwise. A chain of if constexpr
/// rather than specialisations: GCC 16.2 and MSVC mishandle explicit
/// specialisations in module interfaces (docs/toolchain/gcc16-feature-probe.md).
template <typename T>
inline constexpr bool IsElementarySurface =
    std::same_as<T, Plane> || std::same_as<T, Cylinder> || std::same_as<T, Cone> ||
    std::same_as<T, Sphere> || std::same_as<T, Torus>;

/// The Boolean prototype's handlers (M3, M3b): planes and cylinders.
template <typename A, typename B>
consteval SurfaceHandler PlanarCylindricalHandlerFor()
{
    if constexpr (std::same_as<A, Plane> && std::same_as<B, Plane>) {
        return &PlanePlane;
    } else if constexpr (std::same_as<A, Plane> && std::same_as<B, Cylinder>) {
        return &PlaneCylinder;
    } else if constexpr (std::same_as<A, Cylinder> && std::same_as<B, Plane>) {
        return &CylinderPlane;
    } else {
        return &CylinderCylinder;
    }
}

template <typename T>
inline constexpr bool IsPlanarOrCylindrical = std::same_as<T, Plane> || std::same_as<T, Cylinder>;

/// The handlers of a pair with an ellipsoid (ADR-0048): the plane's closed
/// form, the trace against every other analytic surface.
template <typename A, typename B>
consteval SurfaceHandler EllipsoidHandlerFor()
{
    if constexpr (std::same_as<A, Plane>) {
        return &PlaneEllipsoid;
    } else if constexpr (std::same_as<B, Plane>) {
        return &EllipsoidPlane;
    } else if constexpr ((IsElementarySurface<A> || std::same_as<A, Ellipsoid>) &&
                         (IsElementarySurface<B> || std::same_as<B, Ellipsoid>)) {
        return &ElementaryPair;
    } else {
        return &SurfaceStub<A, B>;
    }
}

template <typename A, typename B>
consteval SurfaceHandler AnalyticSurfaceHandlerFor()
{
    if constexpr (IsPlanarOrCylindrical<A> && IsPlanarOrCylindrical<B>) {
        return PlanarCylindricalHandlerFor<A, B>();
    } else if constexpr (std::same_as<A, Ellipsoid> || std::same_as<B, Ellipsoid>) {
        return EllipsoidHandlerFor<A, B>();
    } else if constexpr (IsElementarySurface<A> && IsElementarySurface<B>) {
        return &ElementaryPair;
    } else {
        return &SurfaceStub<A, B>;
    }
}

template <typename A, typename B>
consteval SurfaceHandler SurfaceHandlerFor()
{
    if constexpr (std::same_as<A, BSplineSurface> && std::same_as<B, BSplineSurface>) {
        return &NurbsHull;
    } else if constexpr ((std::same_as<A, BSplineSurface> &&
                          (IsElementarySurface<B> || std::same_as<B, Ellipsoid>)) ||
                         (std::same_as<B, BSplineSurface> &&
                          (IsElementarySurface<A> || std::same_as<A, Ellipsoid>))) {
        return &SplineAnalytic;
    } else {
        return AnalyticSurfaceHandlerFor<A, B>();
    }
}

template <typename A, typename B>
Result<PlanarIntersection> PlanarStub(const Curve2d&, const Interval&, const Curve2d&,
                                      const Interval&, const Context&)
{
    // The names are read at compile time.
    constexpr std::string_view nameA = GeometryTypeName<A>;
    constexpr std::string_view nameB = GeometryTypeName<B>;
    std::string message(nameA);
    message += " x ";
    message += nameB;
    message += " intersection is not implemented yet (ADR-0010)";
    return Fail(ErrorCode::NotImplemented, std::move(message));
}

/// The built-in conics in the plane.
template <typename T>
concept PlanarConic = std::same_as<T, Circle2d> || std::same_as<T, Ellipse2d> ||
                      std::same_as<T, Hyperbola2d> || std::same_as<T, Parabola2d>;

/// The handlers of a line against each B but a B-spline.
template <typename B>
consteval PlanarHandler LineAgainst()
{
    if constexpr (std::same_as<B, Line2d>) {
        return &LineLine2d;
    } else if constexpr (std::same_as<B, Circle2d>) {
        return &LineCircle2d;
    } else if constexpr (std::same_as<B, Ellipse2d>) {
        return &LineEllipse2d;
    } else if constexpr (std::same_as<B, Hyperbola2d>) {
        return &LineHyperbola2d;
    } else if constexpr (std::same_as<B, Parabola2d>) {
        return &LineParabola2d;
    } else {
        return &PlanarStub<Line2d, B>;
    }
}

/// The handlers of each conic A against a line.
template <typename A>
consteval PlanarHandler AgainstLine()
{
    if constexpr (std::same_as<A, Circle2d>) {
        return &CircleLine2d;
    } else if constexpr (std::same_as<A, Ellipse2d>) {
        return &EllipseLine2d;
    } else if constexpr (std::same_as<A, Hyperbola2d>) {
        return &HyperbolaLine2d;
    } else if constexpr (std::same_as<A, Parabola2d>) {
        return &ParabolaLine2d;
    } else {
        return &PlanarStub<A, Line2d>;
    }
}

/// The handlers of two curves neither of which is a B-spline.
template <typename A, typename B>
consteval PlanarHandler AnalyticPlanarHandlerFor()
{
    if constexpr (std::same_as<A, Line2d>) {
        return LineAgainst<B>();
    } else if constexpr (std::same_as<B, Line2d>) {
        return AgainstLine<A>();
    } else if constexpr (std::same_as<A, Circle2d> && std::same_as<B, Circle2d>) {
        return &CircleCircle2d;
    } else if constexpr (PlanarConic<A> && PlanarConic<B>) {
        return &ConicConic2d;
    } else {
        return &PlanarStub<A, B>;
    }
}

/// The handler of the ordered plane curve pair (A, B); see SurfaceHandlerFor.
template <typename A, typename B>
consteval PlanarHandler PlanarHandlerFor()
{
    if constexpr (std::same_as<A, BSplineCurve2d> && std::same_as<B, BSplineCurve2d>) {
        return &SplineSpline2d;
    } else if constexpr (std::same_as<A, BSplineCurve2d>) {
        return &SplineCurve2d;
    } else if constexpr (std::same_as<B, BSplineCurve2d>) {
        return &CurveSpline2d;
    } else {
        return AnalyticPlanarHandlerFor<A, B>();
    }
}

/// The handlers of a curve of type A against a plane, a sphere or a
/// cylinder, each given; the stub for any other surface.
template <typename A, typename B, CurveSurfaceHandler OnPlane, CurveSurfaceHandler OnSphere,
          CurveSurfaceHandler OnCylinder>
consteval CurveSurfaceHandler AgainstQuadric()
{
    if constexpr (std::same_as<B, Plane>) {
        return OnPlane;
    } else if constexpr (std::same_as<B, Sphere>) {
        return OnSphere;
    } else if constexpr (std::same_as<B, Cylinder>) {
        return OnCylinder;
    } else {
        return &CurveSurfaceStub<A, B>;
    }
}

/// The line's handlers: AgainstQuadric's three, the cone, the torus and the
/// ellipsoid.
template <typename B>
consteval CurveSurfaceHandler LineAgainstSurface()
{
    if constexpr (std::same_as<B, Cone>) {
        return &LineCone;
    } else if constexpr (std::same_as<B, Torus>) {
        return &LineTorus;
    } else if constexpr (std::same_as<B, Ellipsoid>) {
        return &LineEllipsoid;
    } else {
        return AgainstQuadric<Line, B, &LinePlane, &LineSphere, &LineCylinder>();
    }
}

/// The B-spline curve's handlers: AgainstQuadric's three, the cone, the
/// torus and the ellipsoid.
template <typename B>
consteval CurveSurfaceHandler SplineAgainstSurface()
{
    if constexpr (std::same_as<B, Cone>) {
        return &SplineCone;
    } else if constexpr (std::same_as<B, Torus>) {
        return &SplineTorus;
    } else if constexpr (std::same_as<B, Ellipsoid>) {
        return &SplineEllipsoid;
    } else {
        return AgainstQuadric<BSplineCurve, B, &SplinePlane, &SplineSphere, &SplineCylinder>();
    }
}

/// A conic's handler (circle, ellipse, hyperbola, parabola): ConicSurface for every elementary
/// surface and the ellipsoid.
template <typename A, typename B>
consteval CurveSurfaceHandler ConicAgainstSurface()
{
    if constexpr (std::same_as<B, Plane> || std::same_as<B, Cylinder> || std::same_as<B, Cone> ||
                  std::same_as<B, Sphere> || std::same_as<B, Torus> || std::same_as<B, Ellipsoid>) {
        return &ConicSurface;
    } else {
        return &CurveSurfaceStub<A, B>;
    }
}

/// The handler of a curve of type A against a surface of type B; see
/// SurfaceHandlerFor.
template <typename A, typename B>
consteval CurveSurfaceHandler CurveSurfaceHandlerFor()
{
    if constexpr (std::same_as<B, BSplineSurface>) {
        return &CurveSplineSurface;
    } else if constexpr (std::same_as<A, Line>) {
        return LineAgainstSurface<B>();
    } else if constexpr (std::same_as<A, BSplineCurve>) {
        return SplineAgainstSurface<B>();
    } else if constexpr (std::same_as<A, Circle> || std::same_as<A, Ellipse> ||
                         std::same_as<A, Hyperbola> || std::same_as<A, Parabola>) {
        return ConicAgainstSurface<A, B>();
    } else {
        return &CurveSurfaceStub<A, B>;
    }
}

/// Class templates wrapping the handlers, so MakePairTable can take them as
/// a template template parameter.
template <typename A, typename B>
struct CurveStubOf {
    static constexpr CurveHandler Call = [] {
        if constexpr (std::same_as<A, Line> && std::same_as<B, Line>) {
            return &LineLine;
        } else {
            return &CurvePair;
        }
    }();
};
template <typename A, typename B>
struct SurfaceHandlerOf {
    static constexpr SurfaceHandler Call = SurfaceHandlerFor<A, B>();
};
template <typename A, typename B>
struct PlanarHandlerOf {
    static constexpr PlanarHandler Call = PlanarHandlerFor<A, B>();
};
template <typename A, typename B>
struct CurveSurfaceHandlerOf {
    static constexpr CurveSurfaceHandler Call = CurveSurfaceHandlerFor<A, B>();
};

inline constexpr auto CurvePairTable =
    MakePairTable<CurveHandler, CurveStubOf>(BuiltinCurveTypes{});
inline constexpr auto SurfacePairTable =
    MakePairTable<SurfaceHandler, SurfaceHandlerOf>(BuiltinSurfaceTypes{});
inline constexpr auto PlanarPairTable =
    MakePairTable<PlanarHandler, PlanarHandlerOf>(BuiltinCurve2dTypes{});
/// Row i: curve type i of BuiltinCurveTypes; column j: surface type j of
/// BuiltinSurfaceTypes.
inline constexpr auto CurveSurfaceTable =
    MakeMixedTable<CurveSurfaceHandler, CurveSurfaceHandlerOf>(BuiltinCurveTypes{},
                                                               BuiltinSurfaceTypes{});

} // namespace Stereon::Detail

export namespace Stereon {

/// The intersection of two curves over the requested parameter domains
/// (ADR-0029): a complete result, or the reason there is none. InvalidInput
/// for an empty curve, one with a value that is not finite or a domain that
/// is empty or NaN-bounded; NotSupported for a type that is not built in.
/// Built-in pairs dispatch through the pair table.
[[nodiscard]] Result<CurveCurveIntersection> Intersect(const Curve& a, const Interval& domainA,
                                                       const Curve& b, const Interval& domainB,
                                                       const Context& ctx);

/// Over the curves' whole domains.
[[nodiscard]] Result<CurveCurveIntersection> Intersect(const Curve& a, const Curve& b,
                                                       const Context& ctx);

/// The intersection of two plane curves over the requested parameter
/// domains (ADR-0029; the Boolean prototype's M6): the points where they
/// meet, in order of the parameter on `a`, and the stretches where they
/// coincide, or the reason there is none. A point is kept when both its
/// parameters lie in the requested domains, a periodic curve's taken
/// modulo its period and placed in its domain. InvalidInput for an empty
/// curve, one with a value that is not finite or a domain that is empty or
/// NaN-bounded; NotSupported for a type that is not built in, or a periodic
/// B-spline asked beyond its own domain; IntersectionFailed where a meeting cannot be proved a
/// crossing or isolated as a touch (a contact of higher order, a tangency or an overlap of two
/// B-splines): never an empty result that is not a proved separation. Every pair of built-in types
/// has a handler.
[[nodiscard]] Result<PlanarIntersection> Intersect(const Curve2d& a, const Interval& domainA,
                                                   const Curve2d& b, const Interval& domainB,
                                                   const Context& ctx);

/// Over the curves' whole domains.
[[nodiscard]] Result<PlanarIntersection> Intersect(const Curve2d& a, const Curve2d& b,
                                                   const Context& ctx);

/// The intersection of a curve and a surface over the requested parameter
/// domains (ADR-0029): the points where they meet, in order of the curve's
/// parameter, and the stretches where the curve lies in the surface, or
/// the reason there is none. A point is kept when its parameters lie in
/// the requested domains, a periodic surface's angle taken modulo its
/// period and placed in the box. InvalidInput for an empty curve or
/// surface, one with a value that is not finite or a domain that is empty
/// or NaN-bounded; NotSupported for a type that is not built in;
/// NotImplemented for a pair without a handler yet: lines, circles, ellipses and B-spline curves
/// against planes, spheres, cylinders, cones and tori have theirs. IntersectionFailed when a root
/// cannot be decided or placed: never an empty result that is not a proved separation
/// (tests/intersect/AdversarialTests.cpp).
[[nodiscard]] Result<CurveSurfaceIntersection> Intersect(const Curve& curve, const Interval& domain,
                                                         const Surface& surface, const Box2& box,
                                                         const Context& ctx);

/// Over the whole domains.
[[nodiscard]] Result<CurveSurfaceIntersection> Intersect(const Curve& curve, const Surface& surface,
                                                         const Context& ctx);

/// The intersection of two surfaces over the requested parameter domains
/// (ADR-0029); see Intersect(Curve, Interval, Curve, Interval). A face's
/// boxes bound what a face-level operation asks for, and `tolerance` is the
/// pair's: the larger of the two faces' (ADR-0001). Exactly parallel
/// supports within it are declared coincident, with nothing moved
/// (ADR-0029 section 6); every other decision is made on the input doubles
/// as they are. InvalidInput unless both surfaces' stored values are finite
/// and the tolerance is finite and not negative.
///
/// A branch's range is clipped to the requested domains with outward
/// rounding on the nominal curve: exactly for lines and for the angular
/// parameter of a cylinder's circles and ellipses, and otherwise only where
/// the branch's parameter box leaves the domain entirely. A face-level
/// operation restricts a branch to its loops itself. A box should include
/// the face's tolerance for the clip to keep every point within it.
[[nodiscard]] Result<SurfaceSurfaceIntersection> Intersect(const Surface& a, const Box2& domainA,
                                                           const Surface& b, const Box2& domainB,
                                                           double tolerance, const Context& ctx);

/// With the Context's resolution as the pair tolerance: the smallest any
/// entity has (ADR-0001).
[[nodiscard]] Result<SurfaceSurfaceIntersection> Intersect(const Surface& a, const Box2& domainA,
                                                           const Surface& b, const Box2& domainB,
                                                           const Context& ctx);

/// Over the surfaces' whole domains, at the Context's resolution.
[[nodiscard]] Result<SurfaceSurfaceIntersection> Intersect(const Surface& a, const Surface& b,
                                                           const Context& ctx);

} // namespace Stereon
