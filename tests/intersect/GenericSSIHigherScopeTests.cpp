// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// The 19 fixtures that bound the higher-order singularities blocker of
// v0.2 (owner, 2026-12-21; docs/planning/v0.2-supported-domain.md,
// *Decided*, "Blocker 4 scope"). Each is a B-spline graph z = h(u, v)
// against a plane, or against a curved polynomial graph over the same
// affine chart, with h exact: its Bernstein and B-spline coefficients are
// formed from exact rational blossoms, scaled by a common integer and a
// power of two, and every pole and weight is a double exactly. The oracle
// is h itself, the closed-form end of every half-branch and the singular
// point's parameters.
//
// Group A, general charts of the answered forms: a rank-zero quartic touch
// (Q0), the triple node xy(x - y) (T0) and the cusp y^2 - 2x^3 (C0) on a
// rational chart (R), a trimmed requested box (T) and a non-affine partner
// (N); Q0 and T0 off the centre (O). Group B, general cubic tangent cones:
// y(x - y)(x + 2y), x(x^2 - 2y^2), y(x - y^2)(x + y^2), (y - x)^2 - 2x^3.
// Group C, a valley ending inside both surfaces: y^2 + x_+^4 and
// y^2 + (x - 1/4)_+^4 + (-x - 1/4)_+^4. Group D, a tangency meeting a
// crossing: y^2 (x - y) and x y^2 + x_+^5.
//
// A fixture not yet answered is *pending*: it may fail closed with
// IntersectionFailed, but an answer is always held to the full oracle, so
// a wrong answer fails today. A fixture comes off pending in the PR that
// answers it, which also adds MR-01 to MR-04 and its offset controls.
// The five fixtures whose refusal takes the search 25 s or more are hidden
// ([.]) while pending.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <map>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

import Stereon.Intersect;

#include "Checks.hpp"

using Stereon::Box2;
using Stereon::BSplineSurface;
using Stereon::ErrorCode;
using Stereon::Interval;
using Stereon::Point2;
using Stereon::Point3;
using Stereon::Surface;

namespace {

const Stereon::Context& ctx = IntersectTest::ctx;
/// A pair tolerance ten resolutions wide, as for the other tangencies.
constexpr double tolerance = 1e-4;

// --- Exact rational arithmetic --------------------------------------------

__extension__ using Wide = __int128;

/// The non-negative greatest common divisor of a and b (Euclid).
[[nodiscard]] Wide Gcd(Wide a, Wide b)
{
    a = a < 0 ? -a : a;
    b = b < 0 ? -b : b;
    while (b != 0) {
        a = std::exchange(b, a % b);
    }
    return a;
}

/// A reduced fraction; the fixtures' sizes stay far inside 128 bits.
struct Q {
    Wide N = 0;
    Wide D = 1;

    Q() = default;
    /// The fraction n/d, reduced.
    Q(const long long n, const long long d = 1)
        : N(n)
        , D(d)
    {
        Reduce();
    }

    /// The fraction n/d from wide parts, reduced.
    [[nodiscard]] static Q Of(const Wide n, const Wide d)
    {
        Q q;
        q.N = n;
        q.D = d;
        q.Reduce();
        return q;
    }
    /// Moves the sign to the numerator and divides out the common factor.
    void Reduce()
    {
        if (D < 0) {
            N = -N;
            D = -D;
        }
        const Wide g = Gcd(N, D);
        if (g > 1) {
            N /= g;
            D /= g;
        }
    }
    /// The nearest double; exact when the fraction is dyadic.
    [[nodiscard]] double Value() const { return static_cast<double>(N) / static_cast<double>(D); }
    /// Whether the denominator is a power of two, so Value() is exact.
    [[nodiscard]] bool Dyadic() const { return (D & (D - 1)) == 0; }
};

/// The exact sum.
Q operator+(const Q& a, const Q& b)
{
    return Q::Of(a.N * b.D + b.N * a.D, a.D * b.D);
}
/// The exact difference.
Q operator-(const Q& a, const Q& b)
{
    return Q::Of(a.N * b.D - b.N * a.D, a.D * b.D);
}
/// The exact product.
Q operator*(const Q& a, const Q& b)
{
    return Q::Of(a.N * b.N, a.D * b.D);
}
/// The exact quotient; b is nonzero.
Q operator/(const Q& a, const Q& b)
{
    return Q::Of(a.N * b.D, a.D * b.N);
}

// --- Polynomials in (u, v) ------------------------------------------------

/// Power coefficients of u^i v^j, keyed by (i, j).
using Poly = std::map<std::pair<int, int>, Q>;

/// Adds c to the coefficient of u^i v^j.
void AddTerm(Poly& p, const int i, const int j, const Q& c)
{
    p[{i, j}] = p[{i, j}] + c;
}

/// The exact product of two polynomials.
[[nodiscard]] Poly Times(const Poly& a, const Poly& b)
{
    Poly r;
    for (const auto& [ka, ca] : a) {
        for (const auto& [kb, cb] : b) {
            AddTerm(r, ka.first + kb.first, ka.second + kb.second, ca * cb);
        }
    }
    return r;
}

/// The exact sum of two polynomials.
[[nodiscard]] Poly Plus(Poly a, const Poly& b)
{
    for (const auto& [k, c] : b) {
        AddTerm(a, k.first, k.second, c);
    }
    return a;
}

/// The polynomial a times the constant s.
[[nodiscard]] Poly Scaled(Poly a, const Q& s)
{
    for (auto& [k, c] : a) {
        c = c * s;
    }
    return a;
}

/// The polynomial a raised to the power n >= 0.
[[nodiscard]] Poly Power(const Poly& a, const int n)
{
    Poly r{{{0, 0}, Q(1)}};
    for (int i = 0; i < n; ++i) {
        r = Times(r, a);
    }
    return r;
}

/// a u + b v + c.
[[nodiscard]] Poly Linear(const Q& a, const Q& b, const Q& c)
{
    Poly p;
    AddTerm(p, 1, 0, a);
    AddTerm(p, 0, 1, b);
    AddTerm(p, 0, 0, c);
    return p;
}

/// Monomials x^i y^j of the centred coordinates x = u - cu, y = v - cv.
struct Centre {
    Q U{1, 2};
    Q V{1, 2};

    /// The monomial x^i y^j, expanded in u and v.
    [[nodiscard]] Poly M(const int i, const int j) const
    {
        return Times(Power(Linear(Q(1), Q(0), Q(0) - U), i),
                     Power(Linear(Q(0), Q(1), Q(0) - V), j));
    }
};

/// c (s (x - a))_+^e, a truncated power in u that a simple knot at
/// u = cu + a carries.
struct Truncated {
    Q C;
    int S = 1;
    Q A;
    int E = 4;
};

/// The height: a polynomial and truncated powers in u.
struct Height {
    Centre At;
    Poly Base;
    std::vector<Truncated> Cuts;

    /// The polynomial on the knot span containing u.
    [[nodiscard]] Poly On(const double u) const
    {
        Poly p = Base;
        for (const Truncated& t : Cuts) {
            if (t.S * (u - At.U.Value() - t.A.Value()) > 0.0) {
                const Poly lin = Linear(Q(t.S), Q(0), Q(0) - Q(t.S) * (At.U + t.A));
                p = Plus(p, Scaled(Power(lin, t.E), t.C));
            }
        }
        return p;
    }
    /// h(u, v) in double, on the knot span containing u.
    [[nodiscard]] double Eval(const double u, const double v) const
    {
        double s = 0.0;
        for (const auto& [k, c] : On(u)) {
            s += c.Value() * std::pow(u, k.first) * std::pow(v, k.second);
        }
        return s;
    }
};

/// The binomial coefficient C(n, k).
[[nodiscard]] long long Binomial(const int n, const int k)
{
    long long r = 1;
    for (int i = 1; i <= k; ++i) {
        r = r * (n - k + i) / i;
    }
    return r;
}

/// The elementary symmetric polynomial e_k of xs.
[[nodiscard]] Q Elementary(const std::vector<Q>& xs, const int k)
{
    std::vector<Q> e(xs.size() + 1, Q(0));
    e.front() = Q(1);
    for (std::size_t n = 0; n < xs.size(); ++n) {
        for (std::size_t j = n + 1; j >= 1; --j) {
            e[j] = e[j] + e[j - 1] * xs[n];
        }
    }
    return e[static_cast<std::size_t>(k)];
}

/// The tensor blossom of p at us x vs (de Boor-Fix): a B-spline coefficient.
[[nodiscard]] Q Blossom(const Poly& p, const std::vector<Q>& us, const std::vector<Q>& vs)
{
    const int du = static_cast<int>(us.size());
    const int dv = static_cast<int>(vs.size());
    Q r(0);
    for (const auto& [k, c] : p) {
        if (c.N == 0) {
            continue;
        }
        REQUIRE(k.first <= du);
        REQUIRE(k.second <= dv);
        r = r + c * Elementary(us, k.first) / Q(Binomial(du, k.first)) * Elementary(vs, k.second) /
                    Q(Binomial(dv, k.second));
    }
    return r;
}

/// Bezier knots of pole j of degree d, as blossom arguments.
[[nodiscard]] std::vector<Q> BezierArguments(const int d, const int j)
{
    std::vector<Q> r;
    for (int k = 0; k < d; ++k) {
        r.push_back(k < d - j ? Q(0) : Q(1));
    }
    return r;
}

// --- Fixtures --------------------------------------------------------------

/// One expected half-branch in the spline's parameters. A loose end is a
/// valley's end inside the surfaces, which the tolerance smears along it.
struct Branch {
    Point2 From;
    Point2 To;
    bool Tangential = false;
    bool LooseFrom = false;
    bool LooseTo = false;
};

struct Fixture {
    int DegreeU = 2;
    int DegreeV = 2;
    std::vector<Q> InteriorU;
    Height H;
    bool Rational = false;
    bool Partner = false;
    Box2 Domain = Box2::Everything();
    std::vector<Point2> Points;
    std::vector<Branch> Branches;
    bool Pending = true;
};

/// The non-affine partner g(u, v) = u^2 - v^2/2 + uv/4 over the spline's chart.
[[nodiscard]] Poly PartnerHeight()
{
    Poly g;
    AddTerm(g, 2, 0, Q(1));
    AddTerm(g, 0, 2, Q(-1, 2));
    AddTerm(g, 1, 1, Q(1, 4));
    return g;
}

/// The clamped knot vector in u: end knots of multiplicity p + 1 around the interior ones.
[[nodiscard]] std::vector<Q> KnotsU(const Fixture& f)
{
    std::vector<Q> k(static_cast<std::size_t>(f.DegreeU) + 1, Q(0));
    k.insert(k.end(), f.InteriorU.begin(), f.InteriorU.end());
    k.insert(k.end(), static_cast<std::size_t>(f.DegreeU) + 1, Q(1));
    return k;
}

/// Exact coefficients of h (plus g with a partner) and the chart x = p u*,
/// y = j, u* the Greville abscissa.
struct Net {
    std::vector<Q> Heights;
    std::vector<Q> Xs;
    int Rows = 0;
    int Columns = 0;
};

/// The first nonempty knot span in the support [k_i, k_(i+p+1)] of B-spline i.
[[nodiscard]] int SupportSpan(const std::vector<Q>& k, const int i, const int p)
{
    for (int j = i; j <= i + p; ++j) {
        if (k[static_cast<std::size_t>(j)].Value() < k[static_cast<std::size_t>(j + 1)].Value()) {
            return j;
        }
    }
    FAIL("a B-spline without a span");
    return -1;
}

/// The exact pole heights and Greville abscissae of the fixture's height in its chart.
[[nodiscard]] Net NetOf(const Fixture& f)
{
    const auto k = KnotsU(f);
    Net net{{}, {}, static_cast<int>(k.size()) - f.DegreeU - 1, f.DegreeV + 1};
    for (int i = 0; i < net.Rows; ++i) {
        const int span = SupportSpan(k, i, f.DegreeU);
        const auto lo = static_cast<std::size_t>(span);
        Poly p = f.H.On(0.5 * (k[lo].Value() + k[lo + 1].Value()));
        p = f.Partner ? Plus(p, PartnerHeight()) : p;
        const std::vector<Q> us(k.begin() + i + 1, k.begin() + i + 1 + f.DegreeU);
        Q x(0);
        for (const Q& t : us) {
            x = x + t;
        }
        net.Xs.push_back(x);
        for (int j = 0; j < net.Columns; ++j) {
            net.Heights.push_back(Blossom(p, us, BezierArguments(f.DegreeV, j)));
        }
    }
    return net;
}

/// The spline, its cover, and the factor taking h to the spline's z.
struct Built {
    BSplineSurface Spline;
    BSplineSurface Cover;
    double Lift = 1.0;
};

/// z is h times lcm / scale exactly: an integer over a power of two.
struct ZScale {
    Wide Lcm = 1;
    double Divisor = 1.0;
};

/// The common integer and power of two that make every pole height a dyadic double.
[[nodiscard]] ZScale ScaleOf(const std::vector<Q>& heights)
{
    ZScale s;
    for (const Q& q : heights) {
        s.Lcm = s.Lcm / Gcd(s.Lcm, q.D) * q.D;
    }
    double largest = 0.0;
    for (const Q& q : heights) {
        largest = std::max(largest, std::abs((q * Q::Of(s.Lcm, 1)).Value()));
    }
    while (largest / s.Divisor > 2.0) {
        s.Divisor *= 2.0;
    }
    return s;
}

/// The pole height h on the spline's z scale; it must be exactly a double.
[[nodiscard]] double ZOf(const Q& h, const ZScale& s)
{
    const Q z = h * Q::Of(s.Lcm, 1);
    REQUIRE(z.Dyadic());
    return z.Value() / s.Divisor;
}

/// Positive weights 1 and 2, alternating: the weighted numerator stays h.
[[nodiscard]] double WeightOf(const Fixture& f, const int i, const int j)
{
    return f.Rational && (i + j) % 2 != 0 ? 2.0 : 1.0;
}

/// The fixture's B-spline graph, rational when the fixture asks, from its exact net.
[[nodiscard]] BSplineSurface SplineOf(const Fixture& f, const Net& net, const ZScale& s)
{
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (int i = 0; i < net.Rows; ++i) {
        const Q& x = net.Xs[static_cast<std::size_t>(i)];
        REQUIRE(x.Dyadic());
        for (int j = 0; j < net.Columns; ++j) {
            const double w = WeightOf(f, i, j);
            const double z = ZOf(net.Heights[static_cast<std::size_t>(i * net.Columns + j)], s);
            poles.push_back({x.Value(), static_cast<double>(j), z / w});
            weights.push_back(w);
        }
    }
    std::vector<double> ku;
    for (const Q& q : KnotsU(f)) {
        ku.push_back(q.Value());
    }
    std::vector<double> kv(static_cast<std::size_t>(f.DegreeV) + 1, 0.0);
    kv.insert(kv.end(), static_cast<std::size_t>(f.DegreeV) + 1, 1.0);
    const auto made = Stereon::MakeBSplineSurface(f.DegreeU, f.DegreeV, ku, kv, poles,
                                                  f.Rational ? weights : std::vector<double>{});
    REQUIRE(made.has_value());
    return *made;
}

/// The plane z = 0 over three times the spline's chart.
[[nodiscard]] BSplineSurface PlaneOver(const double x, const double y)
{
    std::vector<Point3> poles;
    for (const double a : {-1.0, 2.0}) {
        for (const double b : {-1.0, 2.0}) {
            poles.push_back({a * x, b * y, 0.0});
        }
    }
    const std::vector<double> knots{0.0, 0.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(1, 1, knots, knots, poles, {});
    REQUIRE(made.has_value());
    return *made;
}

/// The biquadratic graph of g over u, v in [-1, 2] (u = 3u' - 1), in the
/// same chart and z scale as the spline.
[[nodiscard]] BSplineSurface PartnerOver(const double x, const double y, const ZScale& s)
{
    Poly g;
    for (const auto& [k, c] : PartnerHeight()) {
        const Poly term = Times(Power(Linear(Q(3), Q(0), Q(-1)), k.first),
                                Power(Linear(Q(0), Q(3), Q(-1)), k.second));
        g = Plus(g, Scaled(term, c));
    }
    std::vector<Point3> poles;
    for (int i = 0; i <= 2; ++i) {
        for (int j = 0; j <= 2; ++j) {
            const Q h = Blossom(g, BezierArguments(2, i), BezierArguments(2, j));
            poles.push_back({(-1.0 + 1.5 * i) * x, (-1.0 + 1.5 * j) * y, ZOf(h, s)});
        }
    }
    const std::vector<double> knots{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(2, 2, knots, knots, poles, {});
    REQUIRE(made.has_value());
    return *made;
}

/// The fixture's spline, its cover (plane or partner) and the lift from h to z.
[[nodiscard]] Built Build(const Fixture& f)
{
    const Net net = NetOf(f);
    const ZScale s = ScaleOf(net.Heights);
    const double x = f.DegreeU;
    const double y = f.DegreeV;
    return {SplineOf(f, net, s), f.Partner ? PartnerOver(x, y, s) : PlaneOver(x, y),
            static_cast<double>(s.Lcm) / s.Divisor};
}

// --- The oracle -------------------------------------------------------------

/// Parameter reach of an exact end, and of a valley's end inside the
/// surfaces: h = x^4 there, within the tolerance up to (tolerance/lift)^(1/4).
constexpr double ExactReach = 1e-4;

/// How far a valley's loose end may move along the valley within the tolerance.
[[nodiscard]] double LooseReach(const Built& b)
{
    return 2.0 * std::pow(tolerance / b.Lift, 0.25) + ExactReach;
}

/// The Euclidean distance between two parameter points.
[[nodiscard]] double Gap(const Point2& p, const Point2& q)
{
    return std::hypot(p.X - q.X, p.Y - q.Y);
}

/// Whether the branch from p to q joins the expected ends, in either direction.
[[nodiscard]] bool EndsMatch(const Branch& e, const Point2& p, const Point2& q, const double loose)
{
    const auto within = [&](const Point2& a, const Point2& b, const bool isLoose) {
        return Gap(a, b) <= (isLoose ? loose : ExactReach);
    };
    return (within(p, e.From, e.LooseFrom) && within(q, e.To, e.LooseTo)) ||
           (within(q, e.From, e.LooseFrom) && within(p, e.To, e.LooseTo));
}

struct Operands {
    const Surface& First;
    const Surface& Second;
    bool SplineFirst = true;
};

/// The spline's parameters at t on the branch, whichever operand the spline is.
[[nodiscard]] Point2 OnSpline(const Stereon::IntersectionBranch& br, const Operands& o,
                              const double t)
{
    return Eval(o.SplineFirst ? br.OnA : br.OnB, t);
}

/// h vanishes along the branch: within the resolution on a crossing, the
/// tolerance on a tangency.
void CheckOnZeroSet(const Fixture& f, const Built& b, const Stereon::IntersectionBranch& br,
                    const Operands& o)
{
    const double limit =
        br.Contact == Stereon::ContactType::Tangential ? tolerance : 8.0 * ctx.GetResolution();
    for (const double t : IntersectTest::SamplesOf(br.Range, 32)) {
        const Point2 uv = OnSpline(br, o, t);
        REQUIRE(std::abs(f.H.Eval(uv.X, uv.Y)) * b.Lift <= limit);
    }
}

/// Each branch is bounded, lies on the zero set of h and matches one expected half-branch.
void CheckBranches(const Fixture& f, const Built& b, const Stereon::SurfaceSurfaceIntersection& r,
                   const Operands& o)
{
    REQUIRE(r.Branches.size() == f.Branches.size());
    std::vector<bool> used(f.Branches.size(), false);
    for (const auto& br : r.Branches) {
        const bool tangent = br.Contact == Stereon::ContactType::Tangential;
        REQUIRE(br.Bound <=
                (tangent ? std::max(tolerance, ctx.GetResolution()) : ctx.GetResolution()));
        REQUIRE(IntersectTest::PcurveDeviation(br, o.First, o.Second, 64) <= br.Bound + 1e-12);
        CheckOnZeroSet(f, b, br, o);
        const Point2 p = OnSpline(br, o, br.Range.GetLower());
        const Point2 q = OnSpline(br, o, br.Range.GetUpper());
        bool found = false;
        for (std::size_t i = 0; i < f.Branches.size() && !found; ++i) {
            const Branch& e = f.Branches[i];
            if (!used[i] && e.Tangential == tangent && EndsMatch(e, p, q, LooseReach(b))) {
                used[i] = found = true;
            }
        }
        INFO("branch from (" << p.X << ", " << p.Y << ") to (" << q.X << ", " << q.Y << ")");
        REQUIRE(found);
    }
}

/// Each isolated point is bounded and lies at the expected singular point on both surfaces.
void CheckPoints(const Fixture& f, const Built& b, const Stereon::SurfaceSurfaceIntersection& r,
                 const Operands& o)
{
    REQUIRE(r.Points.size() == f.Points.size());
    for (const auto& point : r.Points) {
        const Point2 uv = o.SplineFirst ? point.OnA : point.OnB;
        REQUIRE(point.Bound <= ctx.GetResolution());
        REQUIRE(Gap(uv, f.Points.front()) <= ExactReach);
        REQUIRE(std::abs(f.H.Eval(uv.X, uv.Y)) * b.Lift <= 8.0 * ctx.GetResolution());
        const Point3 at = Eval(Surface{b.Spline}, f.Points.front());
        REQUIRE(Distance(point.Position, at) <= 8.0 * ctx.GetResolution());
    }
}

/// Both operand orders. A pending fixture may fail closed; any answer is
/// held to the oracle.
void Check(const Fixture& f)
{
    const Built b = Build(f);
    const Surface spline{b.Spline};
    const Surface cover{b.Cover};
    for (const bool swapped : {false, true}) {
        const Operands o{swapped ? cover : spline, swapped ? spline : cover, !swapped};
        const Box2 first = swapped ? Box2::Everything() : f.Domain;
        const Box2 second = swapped ? f.Domain : Box2::Everything();
        const auto r = Intersect(o.First, first, o.Second, second, tolerance, ctx);
        INFO((swapped ? "cover first: " : "spline first: ") << IntersectTest::ErrorText(r));
        if (f.Pending && !r.has_value()) {
            REQUIRE(r.error().GetCode() == ErrorCode::IntersectionFailed);
            continue;
        }
        REQUIRE(r.has_value());
        REQUIRE(r->Overlaps.empty());
        CheckPoints(f, b, *r, o);
        CheckBranches(f, b, *r, o);
    }
}

// --- The 19 fixtures ---------------------------------------------------------

using Form = std::function<Poly(const Centre&)>;

/// A fixture of degree (p, q) with height h centred at the given point.
[[nodiscard]] Fixture Make(const int p, const int q, const Form& h, const Centre at = {})
{
    Fixture f;
    f.DegreeU = p;
    f.DegreeV = q;
    f.H.At = at;
    f.H.Base = h(at);
    return f;
}

/// Q0: x^4 + y^4 + 9x^2y^2, an isolated touch at the centre.
[[nodiscard]] Fixture QuarticTouch(const Centre at = {})
{
    Fixture f = Make(
        4, 4,
        [](const Centre& c) { return Plus(Plus(c.M(4, 0), c.M(0, 4)), Scaled(c.M(2, 2), Q(9))); },
        at);
    f.Points = {{at.U.Value(), at.V.Value()}};
    return f;
}

/// Six half-branches from the node c to each end.
[[nodiscard]] std::vector<Branch> Star(const Point2 c, const std::vector<Point2>& ends,
                                       const bool tangential = false)
{
    std::vector<Branch> r;
    for (const Point2& e : ends) {
        r.push_back({c, e, tangential});
    }
    return r;
}

/// T0: xy(x - y), lines along u, v and the diagonal through the centre.
[[nodiscard]] Fixture TripleNode(const Centre at = {})
{
    Fixture f =
        Make(2, 2, [](const Centre& c) { return Plus(c.M(2, 1), Scaled(c.M(1, 2), Q(-1))); }, at);
    const double u = at.U.Value();
    const double v = at.V.Value();
    const double lo = std::max(0.0, u - v);
    const double hi = std::min(1.0, 1.0 + u - v);
    f.Branches = Star({u, v}, {{u, 0}, {u, 1}, {0, v}, {1, v}, {lo, lo - u + v}, {hi, hi - u + v}});
    return f;
}

/// C0: y^2 - 2x^3, the cusp y = +/- sqrt(2) x^(3/2), x >= 0.
[[nodiscard]] Fixture Cusp()
{
    Fixture f =
        Make(3, 2, [](const Centre& c) { return Plus(c.M(0, 2), Scaled(c.M(3, 0), Q(-2))); });
    f.Branches = Star({0.5, 0.5}, {{1, 0}, {1, 1}});
    return f;
}

constexpr double Root2 = std::numbers::sqrt2;

/// The trimmed requested box, the singular point strictly inside it.
[[nodiscard]] Box2 Trim()
{
    return Box2{Interval{0.125, 0.75}, Interval{0.25, 0.875}};
}

/// The fixture on a rational chart with alternating weights 1 and 2.
[[nodiscard]] Fixture Rational(Fixture f)
{
    f.Rational = true;
    return f;
}

/// The fixture against the curved partner graph instead of the plane.
[[nodiscard]] Fixture WithPartner(Fixture f)
{
    f.Partner = true;
    return f;
}

/// y = x + sqrt(2) x^(3/2) reaches y = 1/2: bisection of an increasing function.
[[nodiscard]] double ObliqueCuspTop()
{
    double lo = 0.0;
    double hi = 0.5;
    for (int i = 0; i < 200; ++i) {
        const double x = 0.5 * (lo + hi);
        (x + Root2 * x * std::sqrt(x) < 0.5 ? lo : hi) = x;
    }
    return 0.5 * (lo + hi);
}

/// The valley y = 1/2 from u0 to u1 on the spline of degree (4, 2).
[[nodiscard]] Fixture Valley(const std::vector<Q>& knots, const std::vector<Truncated>& cuts)
{
    Fixture f = Make(4, 2, [](const Centre& c) { return c.M(0, 2); });
    f.InteriorU = knots;
    f.H.Cuts = cuts;
    return f;
}

} // namespace

// Group A: general charts of the answered forms.

/// Q0 on a rational chart (fixture R): one isolated point at the centre.
TEST_CASE("blocker 4 scope: a rank-zero quartic touch on a rational chart",
          "[intersect][generic][higher-order][scope]")
{
    Fixture f = Rational(QuarticTouch());
    f.Pending = false;
    Check(f);
}

/// Q0 in the trimmed box (fixture T): the touch stays strictly inside.
TEST_CASE("blocker 4 scope: a rank-zero quartic touch in a trimmed box",
          "[intersect][generic][higher-order][scope]")
{
    Fixture f = QuarticTouch();
    f.Domain = Trim();
    f.Pending = false;
    Check(f);
}

/// The global quartic proof cannot publish its point outside a requested trim.
TEST_CASE("rank-zero quartic point outside the requested trim is not published",
          "[intersect][generic][higher-order][scope][near-event]")
{
    for (const bool rational : {false, true}) {
        Fixture f = QuarticTouch();
        f.Rational = rational;
        f.Domain = Box2{Interval{0.0, 0.125}, Interval{0.0, 0.125}};
        f.Points.clear();
        Check(f);
    }
}

namespace {

/// Cyclic axis permutation, dyadic scaling and translation preserve the
/// exact support-height zero set and its physical point witness.
void MoveQuarticChart(BSplineSurface& s, const double scale)
{
    for (Point3& p : s.Poles) {
        p = {scale * p.Z + 8.0, scale * p.X - 16.0, scale * p.Y + 4.0};
    }
}

/// Reverse a clamped unit chart along u, including its interior knots,
/// moving the homogeneous poles together with their weights.
void ReverseQuarticChart(BSplineSurface& s)
{
    const auto nv = s.KnotsV.size() - static_cast<std::size_t>(s.DegreeV) - 1;
    const auto nu = s.KnotsU.size() - static_cast<std::size_t>(s.DegreeU) - 1;
    std::reverse(s.KnotsU.begin(), s.KnotsU.end());
    for (double& k : s.KnotsU) {
        k = 1.0 - k;
    }
    for (std::size_t i = 0; i < nu / 2; ++i) {
        for (std::size_t j = 0; j < nv; ++j) {
            const std::size_t a = i * nv + j;
            const std::size_t b = (nu - 1 - i) * nv + j;
            std::swap(s.Poles[a], s.Poles[b]);
            if (!s.Weights.empty()) {
                std::swap(s.Weights[a], s.Weights[b]);
            }
        }
    }
}

/// Both operands retain the same certified isolated contact after a
/// rigid motion, a scale change and an exact chart reversal (MR-01--04).
void CheckMovedQuarticPoint(Built b, const Box2& domain, const double scale,
                            const Point2 at = {0.5, 0.5})
{
    ReverseQuarticChart(b.Spline);
    const Point2 reversed{1.0 - at.X, at.Y};
    MoveQuarticChart(b.Spline, scale);
    MoveQuarticChart(b.Cover, scale);
    const Surface spline{b.Spline};
    const Surface cover{b.Cover};
    const Point3 expected = Eval(spline, reversed);
    const double resolution = scale * ctx.GetResolution();
    const auto policy =
        ctx.WithToleranceCeiling(scale * ctx.GetToleranceCeiling()).WithResolution(resolution);
    for (const bool swapped : {false, true}) {
        const Surface& a = swapped ? cover : spline;
        const Surface& c = swapped ? spline : cover;
        const Box2 first = swapped ? Box2::Everything() : domain;
        const Box2 second = swapped ? domain : Box2::Everything();
        const auto r = Intersect(a, first, c, second, scale * tolerance, policy);
        INFO(IntersectTest::ErrorText(r));
        REQUIRE(r.has_value());
        REQUIRE(r->Points.size() == 1);
        REQUIRE(r->Branches.empty());
        REQUIRE(r->Overlaps.empty());
        const auto& p = r->Points.front();
        REQUIRE(p.Bound <= resolution);
        REQUIRE(Distance(p.Position, expected) <= resolution);
        REQUIRE(Gap(swapped ? p.OnB : p.OnA, reversed) <= ExactReach);
        REQUIRE(Distance(Eval(a, p.OnA), p.Position) <= resolution);
        REQUIRE(Distance(Eval(c, p.OnB), p.Position) <= resolution);
    }
}

} // namespace

/// Both rational and polynomial point charts preserve the geometric witness under motion.
TEST_CASE("rank-zero quartic chart extensions preserve the point under MR-01 to MR-04",
          "[intersect][generic][higher-order][scope][metamorphic]")
{
    for (const bool rational : {false, true}) {
        Fixture f = QuarticTouch();
        f.Rational = rational;
        for (const double scale : {1.0, 8.0}) {
            CheckMovedQuarticPoint(Build(f), Trim(), scale);
        }
    }
}

/// A signed offset changes the constant term, so a quartic height is
/// no longer a homogeneous isolated zero. Neither sign may yield a
/// lone point under the original point certificate.
TEST_CASE("rank-zero quartic chart extensions reject nonzero constant terms",
          "[intersect][generic][higher-order][scope][near-event]")
{
    for (const double offset : {-0.125, 0.125}) {
        Built b = Build(Rational(QuarticTouch()));
        for (Point3& p : b.Cover.Poles) {
            p.Z += offset;
        }
        const Surface s{b.Spline};
        const Surface c{b.Cover};
        for (const bool swapped : {false, true}) {
            const auto r = swapped ? Intersect(c, Box2::Everything(), s, Trim(), tolerance, ctx)
                                   : Intersect(s, Trim(), c, Box2::Everything(), tolerance, ctx);
            if (r) {
                REQUIRE(r->Points.empty());
                REQUIRE(r->Overlaps.empty());
                if (offset < 0.0) {
                    REQUIRE(r->Branches.empty());
                }
            } else {
                REQUIRE(r.error().GetCode() == ErrorCode::IntersectionFailed);
            }
        }
    }
}

/// The full residual against the curved graph has precisely one quartic zero.
TEST_CASE("blocker 4 scope: a rank-zero quartic touch against a curved graph",
          "[intersect][generic][higher-order][scope]")
{
    Fixture f = WithPartner(QuarticTouch());
    f.Pending = false;
    Check(f);
}

/// The chart proof is unchanged by a dyadic spatial transformation or
/// reversal of the source's affine parameter coordinate.
TEST_CASE("curved quartic contact survives chart reversal and spatial motion",
          "[intersect][generic][higher-order][scope][metamorphic]")
{
    const Fixture f = WithPartner(QuarticTouch());
    for (const double scale : {1.0, 8.0}) {
        CheckMovedQuarticPoint(Build(f), Trim(), scale);
    }
}

/// A signed displacement of the actual curved partner changes the
/// complete residual, so neither offset can certify a lone quartic point.
TEST_CASE("curved quartic contact rejects signed partner offsets",
          "[intersect][generic][higher-order][scope][near-event]")
{
    for (const double offset : {-0.125, 0.125}) {
        Built b = Build(WithPartner(QuarticTouch()));
        for (Point3& p : b.Cover.Poles) {
            p.Z += offset;
        }
        const Surface s{b.Spline};
        const Surface c{b.Cover};
        for (const bool swapped : {false, true}) {
            const auto r = swapped ? Intersect(c, Box2::Everything(), s, Trim(), tolerance, ctx)
                                   : Intersect(s, Trim(), c, Box2::Everything(), tolerance, ctx);
            if (r) {
                REQUIRE(r->Points.empty());
                REQUIRE(r->Overlaps.empty());
                if (offset < 0.0) {
                    REQUIRE(r->Branches.empty());
                }
            } else {
                REQUIRE(r.error().GetCode() == ErrorCode::IntersectionFailed);
            }
        }
    }
}

/// Q0 off the centre at (3/8, 5/8) (fixture O).
TEST_CASE("blocker 4 scope: a rank-zero quartic touch off the centre",
          "[intersect][generic][higher-order][scope]")
{
    Fixture f = QuarticTouch({Q(3, 8), Q(5, 8)});
    f.Pending = false;
    Check(f);
}

/// Exercise the recovered root together with the preceding chart
/// extensions, rather than testing only the original centered fixture.
TEST_CASE("off-centre quartic point survives chart reversal and spatial motion",
          "[intersect][generic][higher-order][scope][metamorphic]")
{
    const Point2 at{0.375, 0.625};
    for (const bool rational : {false, true}) {
        Fixture f = QuarticTouch({Q(3, 8), Q(5, 8)});
        f.Rational = rational;
        CheckMovedQuarticPoint(Build(f), Trim(), 8.0, at);
    }
}

/// The trim contains the old chart centre but not the true shifted root.
TEST_CASE("off-centre quartic point outside the trim is not published",
          "[intersect][generic][higher-order][scope][near-event]")
{
    Fixture f = QuarticTouch({Q(3, 8), Q(5, 8)});
    f.Domain = Box2{Interval{0.4375, 0.75}, Interval{0.25, 0.875}};
    f.Points.clear();
    Check(f);
}

/// T0 on a rational chart: six half-branches from the centre to the boundary.
TEST_CASE("blocker 4 scope: a triple node on a rational chart",
          "[intersect][generic][higher-order][scope]")
{
    Fixture f = Rational(TripleNode());
    f.Pending = false;
    Check(f);
}

/// T0 in the trimmed box: the six half-branches end on the trimmed boundary.
TEST_CASE("blocker 4 scope: a triple node in a trimmed box",
          "[intersect][generic][higher-order][scope]")
{
    Fixture f = TripleNode();
    f.Domain = Trim();
    f.Pending = false;
    f.Branches =
        Star({0.5, 0.5},
             {{0.5, 0.25}, {0.5, 0.875}, {0.125, 0.5}, {0.75, 0.5}, {0.25, 0.25}, {0.75, 0.75}});
    Check(f);
}

/// A curved common chart has the same six-ray residual topology.
TEST_CASE("blocker 4 scope: a triple node against a curved graph",
          "[intersect][generic][higher-order][scope]")
{
    Fixture f = WithPartner(TripleNode());
    f.Pending = false;
    Check(f);
}

/// T0 off the centre at (3/8, 5/8): the diagonal ends move with the node.
TEST_CASE("blocker 4 scope: a triple node off the centre",
          "[intersect][generic][higher-order][scope]")
{
    Fixture f = TripleNode({Q(3, 8), Q(5, 8)});
    f.Pending = false;
    Check(f);
}

/// Independently check all six original branch endpoints under an exact
/// source-chart reversal, operand exchange, rigid motion and dyadic scale.
TEST_CASE("triple-node chart extensions preserve six branches under motion",
          "[intersect][generic][higher-order][scope][metamorphic]")
{
    for (const int kind : {0, 1, 2, 3}) {
        const bool trimmed = kind == 0;
        Fixture f = kind == 1 ? TripleNode({Q(3, 8), Q(5, 8)}) : TripleNode();
        f.Rational = kind == 2;
        f.Partner = kind == 3;
        if (trimmed) {
            f.Domain = Trim();
            const std::vector<Point2> ends{{0.5, 0.25}, {0.5, 0.875}, {0.125, 0.5},
                                           {0.75, 0.5}, {0.25, 0.25}, {0.75, 0.75}};
            f.Branches = Star({0.5, 0.5}, ends);
        }
        Built b = Build(f);
        ReverseQuarticChart(b.Spline);
        constexpr double Scale = 8.0;
        MoveQuarticChart(b.Spline, Scale);
        MoveQuarticChart(b.Cover, Scale);
        const Surface s{b.Spline};
        const Surface c{b.Cover};
        const Box2 trim{Interval{0.25, 0.875}, Interval{0.25, 0.875}};
        const Box2 domain = trimmed ? trim : Box2::Everything();
        const auto scaled = ctx.WithToleranceCeiling(Scale * ctx.GetToleranceCeiling());
        const auto policy = scaled.WithResolution(Scale * ctx.GetResolution());
        for (const bool swapped : {false, true}) {
            const Surface& a = swapped ? c : s;
            const Surface& cover = swapped ? s : c;
            const auto first = swapped ? Box2::Everything() : domain;
            const auto second = swapped ? domain : Box2::Everything();
            const auto r = Intersect(a, first, cover, second, Scale * tolerance, policy);
            INFO(IntersectTest::ErrorText(r));
            REQUIRE(r.has_value());
            REQUIRE(r->Points.empty());
            REQUIRE(r->Overlaps.empty());
            REQUIRE(r->Branches.size() == 6);
            std::vector<bool> used(f.Branches.size(), false);
            for (const auto& br : r->Branches) {
                REQUIRE(br.Contact != Stereon::ContactType::Tangential);
                REQUIRE(br.Bound <= policy.GetResolution());
                REQUIRE(IntersectTest::PcurveDeviation(br, a, cover, 64) <= br.Bound + 1e-12);
                const auto original = [&](const double param) {
                    const Point2 uv = Eval(swapped ? br.OnB : br.OnA, param);
                    return Point2{1.0 - uv.X, uv.Y};
                };
                const auto from = original(br.Range.GetLower());
                const auto to = original(br.Range.GetUpper());
                bool found = false;
                for (std::size_t i = 0; i < f.Branches.size() && !found; ++i) {
                    if (!used[i] && EndsMatch(f.Branches[i], from, to, ExactReach)) {
                        used[i] = found = true;
                    }
                }
                REQUIRE(found);
                for (const double param : IntersectTest::SamplesOf(br.Range, 32)) {
                    const auto uv = original(param);
                    const double residual = std::abs(f.H.Eval(uv.X, uv.Y)) * b.Lift;
                    REQUIRE(residual <= 8.0 * ctx.GetResolution());
                }
            }
        }
    }
}

/// A nonzero signed height at the former node cannot create the six
/// incident half-branches of the exact factorization.
TEST_CASE("off-centre triple node rejects signed partner offsets",
          "[intersect][generic][higher-order][scope][near-event]")
{
    for (const double offset : {-0.125, 0.125}) {
        for (const int kind : {0, 1, 2}) {
            Fixture f = TripleNode({Q(3, 8), Q(5, 8)});
            f.Rational = kind == 1;
            f.Partner = kind == 2;
            const Point2 node{0.375, 0.625};
            Built b = Build(f);
            for (Point3& p : b.Cover.Poles) {
                p.Z += offset;
            }
            const Surface s{b.Spline};
            const Surface c{b.Cover};
            for (const bool swapped : {false, true}) {
                const Surface& a = swapped ? c : s;
                const Surface& cover = swapped ? s : c;
                const auto first = swapped ? Box2::Everything() : Trim();
                const auto second = swapped ? Trim() : Box2::Everything();
                const auto r = Intersect(a, first, cover, second, tolerance, ctx);
                if (!r) {
                    REQUIRE(r.error().GetCode() == ErrorCode::IntersectionFailed);
                    continue;
                }
                REQUIRE(r->Overlaps.empty());
                for (const auto& point : r->Points) {
                    REQUIRE(Gap(swapped ? point.OnB : point.OnA, node) > ExactReach);
                }
                for (const auto& br : r->Branches) {
                    for (const double t : {br.Range.GetLower(), br.Range.GetUpper()}) {
                        REQUIRE(Gap(Eval(swapped ? br.OnB : br.OnA, t), node) > ExactReach);
                    }
                }
            }
        }
    }
}

/// C0 on a rational chart: two half-branches from the cusp.
TEST_CASE("blocker 4 scope: a cusp on a rational chart",
          "[intersect][generic][higher-order][scope]")
{
    Fixture f = Rational(Cusp());
    f.Pending = false;
    Check(f);
}

/// C0 in the trimmed box: the cusp branches end at u = 3/4.
TEST_CASE("blocker 4 scope: a cusp in a trimmed box", "[intersect][generic][higher-order][scope]")
{
    Fixture f = Cusp();
    f.Domain = Trim();
    f.Pending = false;
    const double y = Root2 / 8.0;
    f.Branches = Star({0.5, 0.5}, {{0.75, 0.5 - y}, {0.75, 0.5 + y}});
    Check(f);
}

/// C0 against the curved partner graph.
TEST_CASE("blocker 4 scope: a cusp against a curved graph",
          "[intersect][generic][higher-order][scope]")
{
    Fixture f = WithPartner(Cusp());
    f.Pending = false;
    Check(f);
}

/// Test the three chart extensions in both operand orders after exact
/// chart reversal and dyadic spatial motion, with independent endpoints.
TEST_CASE("cusp chart extensions preserve both halves under motion",
          "[intersect][generic][higher-order][scope][metamorphic]")
{
    for (const int kind : {0, 1, 2}) {
        Fixture f = Cusp();
        f.Rational = kind == 0;
        f.Partner = kind == 2;
        const bool trimmed = kind == 1;
        if (trimmed) {
            const double y = Root2 / 8.0;
            f.Branches = Star({0.5, 0.5}, {{0.75, 0.5 - y}, {0.75, 0.5 + y}});
        }
        Built b = Build(f);
        ReverseQuarticChart(b.Spline);
        constexpr double Scale = 8.0;
        MoveQuarticChart(b.Spline, Scale);
        MoveQuarticChart(b.Cover, Scale);
        const Surface s{b.Spline};
        const Surface c{b.Cover};
        const Box2 trim{Interval{0.25, 0.875}, Interval{0.25, 0.875}};
        const Box2 domain = trimmed ? trim : Box2::Everything();
        const auto scaled = ctx.WithToleranceCeiling(Scale * ctx.GetToleranceCeiling());
        const auto policy = scaled.WithResolution(Scale * ctx.GetResolution());
        for (const bool swapped : {false, true}) {
            const Surface& a = swapped ? c : s;
            const Surface& cover = swapped ? s : c;
            const auto first = swapped ? Box2::Everything() : domain;
            const auto second = swapped ? domain : Box2::Everything();
            const auto r = Intersect(a, first, cover, second, Scale * tolerance, policy);
            INFO(IntersectTest::ErrorText(r));
            REQUIRE(r.has_value());
            REQUIRE(r->Points.empty());
            REQUIRE(r->Overlaps.empty());
            REQUIRE(r->Branches.size() == 2);
            std::vector<bool> used(2, false);
            for (const auto& br : r->Branches) {
                REQUIRE(br.Contact != Stereon::ContactType::Tangential);
                REQUIRE(br.Bound <= policy.GetResolution());
                REQUIRE(IntersectTest::PcurveDeviation(br, a, cover, 64) <= br.Bound + 1e-12);
                const auto original = [&](double param) {
                    const Point2 uv = Eval(swapped ? br.OnB : br.OnA, param);
                    return Point2{1.0 - uv.X, uv.Y};
                };
                const auto from = original(br.Range.GetLower());
                const auto to = original(br.Range.GetUpper());
                bool found = false;
                for (std::size_t i = 0; i < 2 && !found; ++i) {
                    if (!used[i] && EndsMatch(f.Branches[i], from, to, ExactReach)) {
                        used[i] = found = true;
                    }
                }
                REQUIRE(found);
                for (const double param : IntersectTest::SamplesOf(br.Range, 32)) {
                    const auto uv = original(param);
                    const double residual = std::abs(f.H.Eval(uv.X, uv.Y)) * b.Lift;
                    REQUIRE(residual <= 8.0 * ctx.GetResolution());
                }
            }
        }
    }
}

/// A signed partner displacement cannot leave an incident branch at
/// the former cusp. The generic fallback may return regular branches.
TEST_CASE("cusp chart extensions reject signed offsets at the old node",
          "[intersect][generic][higher-order][scope][near-event]")
{
    for (const int kind : {0, 1, 2}) {
        Fixture f = Cusp();
        f.Rational = kind == 0;
        f.Partner = kind == 2;
        for (const double offset : {-0.125, 0.125}) {
            Built b = Build(f);
            for (Point3& p : b.Cover.Poles) {
                p.Z += offset;
            }
            const Surface s{b.Spline};
            const Surface c{b.Cover};
            for (const bool swapped : {false, true}) {
                const Surface& a = swapped ? c : s;
                const Surface& cover = swapped ? s : c;
                const auto first = swapped ? Box2::Everything() : Trim();
                const auto second = swapped ? Trim() : Box2::Everything();
                const auto r = Intersect(a, first, cover, second, tolerance, ctx);
                if (!r) {
                    REQUIRE(r.error().GetCode() == ErrorCode::IntersectionFailed);
                    continue;
                }
                REQUIRE(r->Overlaps.empty());
                const Point2 node{0.5, 0.5};
                for (const auto& point : r->Points) {
                    REQUIRE(Gap(swapped ? point.OnB : point.OnA, node) > ExactReach);
                }
                for (const auto& br : r->Branches) {
                    for (const double param : {br.Range.GetLower(), br.Range.GetUpper()}) {
                        REQUIRE(Gap(Eval(swapped ? br.OnB : br.OnA, param), node) > ExactReach);
                    }
                }
            }
        }
    }
}

// Group B: general cubic tangent cones.

namespace {

/// Independent endpoint and height oracle after a dyadic rigid motion,
/// uniform scale and operand exchange. Reversal is used for the line
/// and tacnode families whose exact scalar forms admit that symmetry.
void CheckConeMotion(const Fixture& f, const bool reverse)
{
    Built b = Build(f);
    if (reverse) {
        ReverseQuarticChart(b.Spline);
    }
    constexpr double Scale = 8.0;
    MoveQuarticChart(b.Spline, Scale);
    MoveQuarticChart(b.Cover, Scale);
    const Surface s{b.Spline};
    const Surface c{b.Cover};
    const auto scaled = ctx.WithToleranceCeiling(Scale * ctx.GetToleranceCeiling());
    const auto policy = scaled.WithResolution(Scale * ctx.GetResolution());
    const Box2 domain = Box2::Everything();
    for (const bool swapped : {false, true}) {
        const Surface& a = swapped ? c : s;
        const Surface& cover = swapped ? s : c;
        const auto r = Intersect(a, domain, cover, domain, Scale * tolerance, policy);
        INFO(IntersectTest::ErrorText(r));
        REQUIRE(r.has_value());
        REQUIRE(r->Points.empty());
        REQUIRE(r->Overlaps.empty());
        REQUIRE(r->Branches.size() == f.Branches.size());
        std::vector<bool> used(f.Branches.size(), false);
        for (const auto& br : r->Branches) {
            REQUIRE(br.Contact != Stereon::ContactType::Tangential);
            REQUIRE(br.Bound <= policy.GetResolution());
            REQUIRE(IntersectTest::PcurveDeviation(br, a, cover, 64) <= br.Bound + 1e-12);
            const auto original = [&](double param) {
                const Point2 uv = Eval(swapped ? br.OnB : br.OnA, param);
                return reverse ? Point2{1.0 - uv.X, uv.Y} : uv;
            };
            const auto from = original(br.Range.GetLower());
            const auto to = original(br.Range.GetUpper());
            bool found = false;
            for (std::size_t i = 0; i < f.Branches.size() && !found; ++i) {
                if (!used[i] && EndsMatch(f.Branches[i], from, to, ExactReach)) {
                    used[i] = found = true;
                }
            }
            REQUIRE(found);
            for (const double param : IntersectTest::SamplesOf(br.Range, 32)) {
                const auto uv = original(param);
                const double residual = std::abs(f.H.Eval(uv.X, uv.Y)) * b.Lift;
                REQUIRE(residual <= 8.0 * ctx.GetResolution());
            }
        }
    }
}

/// A nonzero signed partner offset invalidates the complete centered
/// factorization. Regular branches or a typed refusal remain admissible,
/// but no branch or isolated point may be incident at the former node.
void CheckConeOffsets(const Fixture& f)
{
    for (const double offset : {-0.125, 0.125}) {
        Built b = Build(f);
        for (Point3& p : b.Cover.Poles) {
            p.Z += offset;
        }
        const Surface s{b.Spline};
        const Surface c{b.Cover};
        const Box2 domain = Box2::Everything();
        for (const bool swapped : {false, true}) {
            const Surface& a = swapped ? c : s;
            const Surface& cover = swapped ? s : c;
            const auto r = Intersect(a, domain, cover, domain, tolerance, ctx);
            if (!r) {
                REQUIRE(r.error().GetCode() == ErrorCode::IntersectionFailed);
                continue;
            }
            REQUIRE(r->Overlaps.empty());
            const Point2 node{0.5, 0.5};
            for (const auto& point : r->Points) {
                REQUIRE(Gap(swapped ? point.OnB : point.OnA, node) > ExactReach);
            }
            for (const auto& br : r->Branches) {
                for (const double param : {br.Range.GetLower(), br.Range.GetUpper()}) {
                    REQUIRE(Gap(Eval(swapped ? br.OnB : br.OnA, param), node) > ExactReach);
                }
            }
        }
    }
}

} // namespace

TEST_CASE("blocker 4 scope: three distinct lines y(x - y)(x + 2y)",
          "[intersect][generic][higher-order][scope]")
{
    Fixture f = Make(2, 3, [](const Centre& c) {
        return Plus(Plus(c.M(2, 1), c.M(1, 2)), Scaled(c.M(0, 3), Q(-2)));
    });
    f.Branches = Star({0.5, 0.5}, {{0, 0.5}, {1, 0.5}, {0, 0}, {1, 1}, {0, 0.75}, {1, 0.25}});
    f.Pending = false;
    Check(f);
    CheckConeMotion(f, true);
    CheckConeOffsets(f);
}

/// Group B: three lines, two of irrational slope +/- 1/sqrt(2).
TEST_CASE("blocker 4 scope: three lines of irrational slope x(x^2 - 2y^2)",
          "[intersect][generic][higher-order][scope]")
{
    Fixture f =
        Make(3, 2, [](const Centre& c) { return Plus(c.M(3, 0), Scaled(c.M(1, 2), Q(-2))); });
    const double d = 0.5 / Root2;
    f.Branches = Star({0.5, 0.5},
                      {{0.5, 0}, {0.5, 1}, {0, 0.5 - d}, {0, 0.5 + d}, {1, 0.5 - d}, {1, 0.5 + d}});
    f.Pending = false;
    Check(f);
    CheckConeMotion(f, true);
    CheckConeOffsets(f);
}

/// Two tangent parabolas and a transverse line have six certified half-branches.
TEST_CASE("blocker 4 scope: a tacnode and a line y(x - y^2)(x + y^2)",
          "[intersect][generic][higher-order][scope]")
{
    Fixture f =
        Make(2, 5, [](const Centre& c) { return Plus(c.M(2, 1), Scaled(c.M(0, 5), Q(-1))); });
    f.Branches = Star({0.5, 0.5}, {{0, 0.5}, {1, 0.5}, {0.75, 0}, {0.75, 1}, {0.25, 0}, {0.25, 1}});
    f.Pending = false;
    Check(f);
    CheckConeMotion(f, true);
    CheckConeOffsets(f);
}

/// Group B: a cusp whose tangent is the diagonal, not an axis.
TEST_CASE("blocker 4 scope: a cusp with an oblique tangent (y - x)^2 - 2x^3",
          "[intersect][generic][higher-order][scope]")
{
    Fixture f = Make(3, 2, [](const Centre& c) {
        return Plus(Plus(c.M(0, 2), Scaled(c.M(1, 1), Q(-2))),
                    Plus(c.M(2, 0), Scaled(c.M(3, 0), Q(-2))));
    });
    f.Branches = Star({0.5, 0.5}, {{0.5 + ObliqueCuspTop(), 1}, {1, 0.5}});
    f.Pending = false;
    Check(f);
    CheckConeMotion(f, false);
    CheckConeOffsets(f);
}

// Group C: a valley ending inside both surfaces, on an interior knot.

namespace {

/// Require the exact knot endpoints (not the looser tolerance-based
/// historical oracle), also after chart reversal, rigid motion and scale.
void CheckValleyMotion(const Fixture& f)
{
    for (const bool reverse : {false, true}) {
        Built b = Build(f);
        if (reverse) {
            ReverseQuarticChart(b.Spline);
        }
        constexpr double Scale = 8.0;
        MoveQuarticChart(b.Spline, Scale);
        MoveQuarticChart(b.Cover, Scale);
        const Surface s{b.Spline};
        const Surface c{b.Cover};
        const auto scaled = ctx.WithToleranceCeiling(Scale * ctx.GetToleranceCeiling());
        const auto policy = scaled.WithResolution(Scale * ctx.GetResolution());
        const Box2 domain = Box2::Everything();
        for (const bool swapped : {false, true}) {
            const Surface& a = swapped ? c : s;
            const Surface& cover = swapped ? s : c;
            const auto r = Intersect(a, domain, cover, domain, Scale * tolerance, policy);
            INFO(IntersectTest::ErrorText(r));
            REQUIRE(r.has_value());
            REQUIRE(r->Points.empty());
            REQUIRE(r->Overlaps.empty());
            REQUIRE(r->Branches.size() == 1);
            const auto& br = r->Branches.front();
            REQUIRE(br.Contact == Stereon::ContactType::Tangential);
            REQUIRE(br.Transition == Stereon::SideTransition::SameSide);
            REQUIRE(br.Bound <= policy.GetResolution());
            REQUIRE(IntersectTest::PcurveDeviation(br, a, cover, 64) <= br.Bound + 1e-12);
            const auto original = [&](double param) {
                const Point2 uv = Eval(swapped ? br.OnB : br.OnA, param);
                return reverse ? Point2{1.0 - uv.X, uv.Y} : uv;
            };
            const auto from = original(br.Range.GetLower());
            const auto to = original(br.Range.GetUpper());
            REQUIRE(EndsMatch(f.Branches.front(), from, to, ExactReach));
            for (const double param : IntersectTest::SamplesOf(br.Range, 32)) {
                const auto uv = original(param);
                const double residual = std::abs(f.H.Eval(uv.X, uv.Y)) * b.Lift;
                REQUIRE(residual <= 8.0 * ctx.GetResolution());
            }
        }
    }
}

/// Nonzero offsets destroy the original same-side zero interval.
/// An answer must satisfy the displaced height, not the old valley.
void CheckValleyOffsets(const Fixture& f)
{
    for (const double offset : {-0.125, 0.125}) {
        Built b = Build(f);
        for (Point3& p : b.Cover.Poles) {
            p.Z += offset;
        }
        const Surface s{b.Spline};
        const Surface c{b.Cover};
        const Box2 domain = Box2::Everything();
        for (const bool swapped : {false, true}) {
            const Surface& a = swapped ? c : s;
            const Surface& cover = swapped ? s : c;
            const auto r = Intersect(a, domain, cover, domain, tolerance, ctx);
            if (!r) {
                REQUIRE(r.error().GetCode() == ErrorCode::IntersectionFailed);
                continue;
            }
            REQUIRE(r->Overlaps.empty());
            if (offset < 0.0) {
                REQUIRE(r->Branches.empty());
                REQUIRE(r->Points.empty());
            }
            for (const auto& point : r->Points) {
                const Point2 uv = swapped ? point.OnB : point.OnA;
                REQUIRE(std::abs(f.H.Eval(uv.X, uv.Y) * b.Lift - offset) <= tolerance);
            }
            for (const auto& br : r->Branches) {
                for (const double param : IntersectTest::SamplesOf(br.Range, 32)) {
                    const Point2 uv = Eval(swapped ? br.OnB : br.OnA, param);
                    REQUIRE(std::abs(f.H.Eval(uv.X, uv.Y) * b.Lift - offset) <= tolerance);
                }
            }
        }
    }
}

/// The two-ended fixture has distinct left and right truncated-power
/// anchors at u=1/4 and u=3/4, respectively.
[[nodiscard]] Fixture TwoEndedValley()
{
    Fixture f = Valley({Q(1, 4), Q(3, 4)}, {{Q(1), 1, Q(1, 4)}, {Q(1), -1, Q(-1, 4)}});
    f.Branches = {{{0.25, 0.5}, {0.75, 0.5}, true, true, true}};
    return f;
}

} // namespace

/// The maximal zero interval ends exactly at the interior midpoint.
TEST_CASE("blocker 4 scope: a valley y^2 + x_+^4 ending inside",
          "[intersect][generic][higher-order][scope]")
{
    Fixture f = Valley({Q(1, 2)}, {{Q(1), 1, Q(0)}});
    f.Branches = {{{0, 0.5}, {0.5, 0.5}, true, false, true}};
    f.Pending = false;
    Check(f);
    CheckValleyMotion(f);
}

/// Both interior endpoints are certified from the actual stored spline.
TEST_CASE("blocker 4 scope: a valley with both ends inside",
          "[intersect][generic][higher-order][scope]")
{
    Fixture f = TwoEndedValley();
    REQUIRE(f.H.Eval(0.25, 0.5) == 0.0);
    REQUIRE(f.H.Eval(0.5, 0.5) == 0.0);
    REQUIRE(f.H.Eval(0.75, 0.5) == 0.0);
    REQUIRE(f.H.Eval(0.125, 0.5) > 0.0);
    REQUIRE(f.H.Eval(0.875, 0.5) > 0.0);
    f.Pending = false;
    Check(f);
    CheckValleyMotion(f);
}

/// Near-event controls use independent height evaluation after offsetting
/// the actual cover. Keep this potentially costly fallback test opt-in.
TEST_CASE("terminating valleys reject signed offsets of the original zero interval",
          "[.][intersect][generic][higher-order][scope][near-event][slow]")
{
    CheckValleyOffsets(Valley({Q(1, 2)}, {{Q(1), 1, Q(0)}}));
    CheckValleyOffsets(TwoEndedValley());
}

// Group D: a tangency meeting a crossing.

namespace {

/// Require per-edge multiplicity, exact endpoint incidence and the
/// independent residual after reversing the source chart, rigid motion,
/// dyadic scaling and operand exchange.
void CheckMixedMotion(const Fixture& f)
{
    for (const bool reverse : {false, true}) {
        Built b = Build(f);
        if (reverse) {
            ReverseQuarticChart(b.Spline);
        }
        constexpr double Scale = 8.0;
        MoveQuarticChart(b.Spline, Scale);
        MoveQuarticChart(b.Cover, Scale);
        const Surface s{b.Spline};
        const Surface c{b.Cover};
        const auto scaled = ctx.WithToleranceCeiling(Scale * ctx.GetToleranceCeiling());
        const auto policy = scaled.WithResolution(Scale * ctx.GetResolution());
        const Box2 domain = Box2::Everything();
        for (const bool swapped : {false, true}) {
            const Surface& a = swapped ? c : s;
            const Surface& cover = swapped ? s : c;
            const auto r = Intersect(a, domain, cover, domain, Scale * tolerance, policy);
            INFO(IntersectTest::ErrorText(r));
            REQUIRE(r.has_value());
            REQUIRE(r->Points.empty());
            REQUIRE(r->Overlaps.empty());
            REQUIRE(r->Branches.size() == f.Branches.size());
            std::vector<bool> used(f.Branches.size(), false);
            for (const auto& br : r->Branches) {
                const bool tangent = br.Contact == Stereon::ContactType::Tangential;
                if (tangent) {
                    REQUIRE(br.Transition == Stereon::SideTransition::SameSide);
                }
                REQUIRE(br.Bound <= policy.GetResolution());
                REQUIRE(IntersectTest::PcurveDeviation(br, a, cover, 64) <= br.Bound + 1e-12);
                const auto original = [&](double param) {
                    const Point2 uv = Eval(swapped ? br.OnB : br.OnA, param);
                    return reverse ? Point2{1.0 - uv.X, uv.Y} : uv;
                };
                const auto from = original(br.Range.GetLower());
                const auto to = original(br.Range.GetUpper());
                bool found = false;
                for (std::size_t i = 0; i < f.Branches.size() && !found; ++i) {
                    const auto& expected = f.Branches[i];
                    if (!used[i] && expected.Tangential == tangent &&
                        EndsMatch(expected, from, to, ExactReach)) {
                        used[i] = found = true;
                    }
                }
                REQUIRE(found);
                for (const double param : IntersectTest::SamplesOf(br.Range, 32)) {
                    const auto uv = original(param);
                    const double residual = std::abs(f.H.Eval(uv.X, uv.Y)) * b.Lift;
                    REQUIRE(residual <= 8.0 * ctx.GetResolution());
                }
            }
        }
    }
}

/// The repeated horizontal line and simple diagonal intersect at the node.
[[nodiscard]] Fixture ObliqueMixedFixture()
{
    Fixture f =
        Make(2, 3, [](const Centre& c) { return Plus(c.M(1, 2), Scaled(c.M(0, 3), Q(-1))); });
    f.Branches = Star({0.5, 0.5}, {{0, 0.5}, {1, 0.5}}, true);
    const auto crossing = Star({0.5, 0.5}, {{0, 0}, {1, 1}});
    f.Branches.insert(f.Branches.end(), crossing.begin(), crossing.end());
    return f;
}

/// A quintic truncated power terminates the tangency at the crossing.
[[nodiscard]] Fixture KnotMixedFixture()
{
    Fixture f = Make(5, 2, [](const Centre& c) { return c.M(1, 2); });
    f.InteriorU = {Q(1, 2)};
    f.H.Cuts = {{Q(1), 1, Q(0), 5}};
    f.Branches = Star({0.5, 0.5}, {{0.5, 0}, {0.5, 1}});
    f.Branches.push_back({{0.5, 0.5}, {0, 0.5}, true});
    return f;
}

} // namespace

/// Certify the four half-branches and distinguish repeated from simple factors.
TEST_CASE("blocker 4 scope: a valley meeting an oblique crossing y^2 (x - y)",
          "[intersect][generic][higher-order][scope]")
{
    Fixture f = ObliqueMixedFixture();
    f.Pending = false;
    Check(f);
    CheckMixedMotion(f);
}

/// Certify the three half-branches, with one exact interior valley termination.
TEST_CASE("blocker 4 scope: a valley ending at a crossing x y^2 + x_+^5",
          "[intersect][generic][higher-order][scope]")
{
    Fixture f = KnotMixedFixture();
    f.Pending = false;
    Check(f);
    CheckMixedMotion(f);
}

/// A signed displacement cannot retain the original mixed singular node.
TEST_CASE("mixed tangencies reject signed offsets at the former node",
          "[.][intersect][generic][higher-order][scope][near-event][slow]")
{
    CheckConeOffsets(ObliqueMixedFixture());
    CheckConeOffsets(KnotMixedFixture());
}
