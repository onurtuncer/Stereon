// Measurement probe, not for commit: what the kernel answers on tangent
// configurations of analytic pairs, in both operand orders.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <numbers>
#include <string>
#include <vector>

import Stereon.Intersect;

#include "Checks.hpp"

using IntersectTest::ctx;
using Stereon::Box2;
using Stereon::Cone;
using Stereon::ContactType;
using Stereon::Cylinder;
using Stereon::Ellipsoid;
using Stereon::Interval;
using Stereon::Plane;
using Stereon::Point3;
using Stereon::Sphere;
using Stereon::Surface;
using Stereon::Torus;
using Stereon::Vec3;

namespace {

constexpr double pi = std::numbers::pi;
const Vec3 X{1.0, 0.0, 0.0};
const Vec3 Y{0.0, 1.0, 0.0};
const Vec3 Z{0.0, 0.0, 1.0};
// A rational rotation: the tilted frame of the corpus.
const Vec3 TX{0.6, 0.8, 0.0};
const Vec3 TY{-0.48, 0.36, 0.8};
const Point3 O{};

struct Side {
    Surface S;
    Box2 Box;
};

const Box2 All = Box2::Everything();
const Box2 Ruled{Interval{0.0, 2.0 * pi}, Interval{-8.0, 8.0}};

Side Pl(const Point3& o, const Vec3& x, const Vec3& y)
{
    return {Surface{Plane{o, x, y}}, All};
}
Side Cy(const Point3& o, const double r, const Vec3& x = X, const Vec3& y = Y)
{
    return {Surface{Cylinder{o, r, x, y, true}}, Ruled};
}
Side Co(const Point3& o, const double r, const double a, const Vec3& x = X, const Vec3& y = Y)
{
    return {Surface{Cone{o, r, a, x, y, true}}, Ruled};
}
Side Sp(const Point3& c, const double r, const Vec3& x = X, const Vec3& y = Y)
{
    return {Surface{Sphere{c, r, x, y, true}}, All};
}
Side To(const Point3& c, const double major, const double minor, const Vec3& x = X,
        const Vec3& y = Y)
{
    return {Surface{Torus{c, major, minor, x, y, true}}, All};
}
Side El(const Point3& c, const double a, const double b, const double cc, const Vec3& x = X,
        const Vec3& y = Y)
{
    return {Surface{Ellipsoid{c, a, b, cc, x, y, true}}, All};
}

std::string Outcome(const Side& a, const Side& b)
{
    const auto result = Intersect(a.S, a.Box, b.S, b.Box, 1e-5, ctx);
    if (!result) {
        std::string message(result.error().GetMessage());
        if (message.size() > 70) {
            message.resize(70);
        }
        return "REFUSED " + std::string(ToString(result.error().GetCode())) + " [" + message + "]";
    }
    std::size_t tangent = 0;
    std::size_t exact = 0;
    for (const auto& branch : result->Branches) {
        tangent += branch.Contact == ContactType::Tangential ? 1U : 0U;
        exact += branch.Curve3d.Target<Stereon::BSplineCurve>() == nullptr ? 1U : 0U;
    }
    const auto shape = IntersectTest::ConnectivityOf(*result);
    return "points=" + std::to_string(result->Points.size()) +
           " branches=" + std::to_string(result->Branches.size()) + " (tangential " +
           std::to_string(tangent) + ", exact " + std::to_string(exact) + ", curves " +
           std::to_string(shape.Curves) + ", nodes " + std::to_string(shape.Nodes) +
           ") overlaps=" + std::to_string(result->Overlaps.size());
}

void Row(const char* pair, const char* name, const char* expect, const Side& a, const Side& b)
{
    const std::string ab = Outcome(a, b);
    const std::string ba = Outcome(b, a);
    std::printf("%s | %s | %s\n    AB: %s\n    BA: %s\n", pair, name, expect, ab.c_str(),
                ba.c_str());
    std::fflush(stdout);
}

} // namespace

TEST_CASE("probe: tangent configurations of analytic pairs", "[.][probe]")
{
    const double q = pi / 4.0;
    const double h = std::sqrt(0.5);
    const Side torus = To(O, 3.0, 1.0);
    const Side cone = Co(O, 0.0, q);
    const Side tri = El(O, 4.0, 3.0, 2.0);
    const Side oblate = El(O, 3.0, 3.0, 2.0);

    // plane
    Row("plane-cylinder", "tangent-ruling", "1 tangent line", Pl({1, 0, 0}, Y, Z), Cy(O, 1.0));
    Row("plane-cone", "tangent-generator", "1 tangent line", Pl(O, Y, Vec3{h, 0, h}), cone);
    Row("plane-sphere", "touch", "1 point", Pl({0, 0, 1}, X, Y), Sp(O, 1.0));
    Row("plane-sphere", "touch, sphere's poles tilted", "1 point", Pl({0, 0, 1}, X, Y),
        Sp(O, 1.0, TX, TY));
    Row("plane-sphere", "crossing circle, poles tilted", "1 circle", Pl({0, 0, 0.5}, X, Y),
        Sp(O, 1.0, TX, TY));
    Row("plane-torus", "top circle (coaxial)", "1 tangent circle", Pl({0, 0, 1}, X, Y), torus);
    Row("plane-torus", "outer equator touch", "1 point", Pl({4, 0, 0}, Y, Z), torus);
    Row("plane-torus", "inner equator node", "figure-eight, 1 node", Pl({2, 0, 0}, Y, Z), torus);
    Row("plane-torus", "oblique support touch", "1 point",
        Pl({(3.0 * h + 1.0) * h, 0, (3.0 * h + 1.0) * h}, Y, Vec3{h, 0, -h}), torus);
    {
        // Villarceau: the bitangent plane through the centre, sin(t) = r / R.
        const double s = 1.0 / 3.0;
        const double c = std::sqrt(1.0 - s * s);
        Row("plane-torus", "bitangent (Villarceau)", "2 circles, 2 nodes", Pl(O, Y, Vec3{c, 0, s}),
            torus);
    }
    Row("plane-ellipsoid", "touch at a vertex", "1 point", Pl({4, 0, 0}, Y, Z), tri);
    Row("plane-ellipsoid", "touch at a pole", "1 point", Pl({0, 0, 2}, X, Y), tri);

    // cylinder-cylinder
    Row("cylinder-cylinder", "parallel, external", "1 tangent line", Cy(O, 1.0),
        Cy({2, 0, 0}, 1.0));
    Row("cylinder-cylinder", "parallel, internal", "1 tangent line", Cy(O, 2.0),
        Cy({1, 0, 0}, 1.0));
    Row("cylinder-cylinder", "skew, external touch", "1 point", Cy(O, 1.0),
        Cy({0, 2, 0}, 1.0, Y, Z));
    Row("cylinder-cylinder", "crossing, internal touch", "figure-eight, 1 node", Cy(O, 2.0),
        Cy({0, 1, 0}, 1.0, Y, Z));
    Row("cylinder-cylinder", "crossing axes, equal radii", "2 ellipses, 2 nodes", Cy(O, 1.0),
        Cy(O, 1.0, Y, Z));

    // cylinder-cone (cone: apex at O, 45 degrees, about Z)
    Row("cylinder-cone", "external touches, both nappes", "2 points",
        Cy({2, 0, 0}, std::sqrt(2.0), Z, X), cone);
    Row("cylinder-cone", "inscribed across the axis", "2 conics, 2 nodes",
        Cy({0, 0, 2}, std::sqrt(2.0), Z, X), cone);
    Row("cylinder-cone", "tangent along a generator", "1 tangent line (+ residual conic)",
        Cy({h, 0, -h}, 1.0, Y, Vec3{-h, 0, h}), cone);
    Row("cylinder-cone", "apex on the cylinder", "curve through the apex", Cy({1, 0, 0}, 1.0),
        cone);

    // cylinder-sphere
    Row("cylinder-sphere", "coaxial, equal radii", "1 tangent circle", Cy(O, 1.0), Sp(O, 1.0));
    Row("cylinder-sphere", "coaxial, equal radii, poles tilted", "1 tangent circle", Cy(O, 1.0),
        Sp(O, 1.0, TX, TY));
    Row("cylinder-sphere", "coaxial crossing, poles tilted", "2 circles", Cy(O, 1.0),
        Sp(O, 2.0, TX, TY));
    Row("cylinder-sphere", "inside touch", "1 point", Cy(O, 2.0), Sp({1, 0, 0}, 1.0));
    Row("cylinder-sphere", "outside touch", "1 point", Cy(O, 2.0), Sp({3, 0, 0}, 1.0));
    Row("cylinder-sphere", "far wall touch (Viviani)", "figure-eight, 1 node", Cy(O, 1.0),
        Sp({1, 0, 0}, 2.0));
    Row("cylinder-sphere", "far wall touch, centre outside", "figure-eight, 1 node", Cy(O, 1.0),
        Sp({3, 0, 0}, 4.0));

    // cylinder-torus
    Row("cylinder-torus", "coaxial outer", "1 tangent circle", Cy(O, 4.0), torus);
    Row("cylinder-torus", "parallel, outside touch", "1 point", Cy({4.5, 0, 0}, 0.5), torus);
    Row("cylinder-torus", "parallel, in the hole", "1 point", Cy({0.5, 0, 0}, 1.5), torus);
    Row("cylinder-torus", "in the tube (meridian circle)", "1 tangent circle (+ residual)",
        Cy({3, 0, 0}, 1.0, Z, X), torus);
    Row("cylinder-torus", "across, on the crest", "2 points", Cy({0, 0, 2}, 1.0, Y, Z), torus);

    // cylinder-ellipsoid
    Row("cylinder-ellipsoid", "touching the long axis", "2 points", Cy(O, 4.0), tri);
    Row("cylinder-ellipsoid", "middle axis nodes", "2 curves, 2 nodes", Cy(O, 3.0), tri);
    Row("cylinder-ellipsoid", "coaxial spheroid equator (A = B)", "1 tangent circle", Cy(O, 3.0),
        oblate);
    Row("cylinder-ellipsoid", "coaxial spheroid crossing (A = B)", "2 circles", Cy(O, 2.0),
        oblate);
    Row("cylinder-ellipsoid", "coaxial spheroid equator (B = C, about X)", "1 tangent circle",
        Cy(O, 2.0, Y, Z), El(O, 3.0, 2.0, 2.0));
    Row("cylinder-ellipsoid", "coaxial spheroid crossing (B = C, about X)", "2 circles",
        Cy(O, 1.5, Y, Z), El(O, 3.0, 2.0, 2.0));

    // cone-cone
    Row("cone-cone", "one apex, axes at right angles", "2 tangent lines", cone,
        Co(O, 0.0, q, Y, Z));
    Row("cone-cone", "coaxial, one apex, unequal angles", "1 point (apex)", cone,
        Co(O, 0.0, pi / 6.0));

    // cone-sphere
    Row("cone-sphere", "inscribed (coaxial)", "1 tangent circle", cone, Sp({0, 0, 2}, std::sqrt(2.0)));
    Row("cone-sphere", "inscribed, poles tilted", "1 tangent circle", cone,
        Sp({0, 0, 2}, std::sqrt(2.0), TX, TY));
    Row("cone-sphere", "off-axis nearest touch", "1 point", cone, Sp({3, 0, 2}, h));
    Row("cone-sphere", "far generator touch", "curve with 1 node", cone, Sp({3, 0, 2}, 5.0 * h));
    Row("cone-sphere", "through the apex, off the axis", "curve through the apex", cone,
        Sp({1, 0, 2}, std::sqrt(5.0)));

    // cone-torus
    Row("cone-torus", "coaxial touching", "1 tangent circle", cone,
        To({0, 0, 3.0 + std::sqrt(2.0)}, 3.0, 1.0));
    Row("cone-torus", "parallel axes, outside touch", "1 point",
        Co({8, 0, -5.0 + std::sqrt(2.0)}, 0.0, q), torus);

    // cone-ellipsoid
    Row("cone-ellipsoid", "coaxial spheroid touching", "1 tangent circle",
        Co({0, 0, -std::sqrt(13.0)}, 0.0, q), oblate);
    Row("cone-ellipsoid", "coaxial spheroid crossing", "2 circles", Co({0, 0, -3}, 0.0, q), oblate);

    // sphere-sphere
    Row("sphere-sphere", "external touch", "1 point", Sp(O, 1.0), Sp({3, 0, 0}, 2.0));
    Row("sphere-sphere", "internal touch", "1 point", Sp(O, 3.0), Sp({1, 0, 0}, 2.0));
    Row("sphere-sphere", "external touch, poles tilted", "1 point", Sp(O, 1.0, TX, TY),
        Sp({3, 0, 0}, 2.0));
    Row("sphere-sphere", "crossing, poles tilted", "1 circle", Sp(O, 2.0, TX, TY),
        Sp({3, 0, 0}, 2.0));

    // sphere-torus
    Row("sphere-torus", "concentric outer circle", "1 tangent circle", Sp(O, 4.0), torus);
    Row("sphere-torus", "concentric outer circle, poles tilted", "1 tangent circle",
        Sp(O, 4.0, TX, TY), torus);
    Row("sphere-torus", "concentric inner circle, poles tilted", "1 tangent circle",
        Sp(O, 2.0, TX, TY), torus);
    Row("sphere-torus", "concentric crossing, poles tilted", "2 circles", Sp(O, 3.0, TX, TY),
        torus);
    Row("sphere-torus", "outside touch", "1 point", Sp({6, 0, 0}, 2.0), torus);
    Row("sphere-torus", "in the hole, off the axis", "1 point", Sp({0.5, 0, 0}, 1.5), torus);
    Row("sphere-torus", "in the tube (meridian circle)", "1 tangent circle", Sp({3, 0, 0}, 1.0),
        torus);
    Row("sphere-torus", "enclosing touch", "1 point", Sp({6, 0, 0}, 10.0), torus);
    Row("sphere-torus", "saddle touch", "curve with 1 node", Sp({6, 0, 0}, 4.0), torus);

    // sphere-ellipsoid
    Row("sphere-ellipsoid", "inside, short axis", "2 points", Sp(O, 2.0), tri);
    Row("sphere-ellipsoid", "middle axis", "2 curves, 2 nodes", Sp(O, 3.0), tri);
    Row("sphere-ellipsoid", "around, long axis", "2 points", Sp(O, 4.0), tri);
    Row("sphere-ellipsoid", "outside touch", "1 point", Sp({6, 0, 0}, 2.0), tri);
    Row("sphere-ellipsoid", "spheroid equator (A = B)", "1 tangent circle", Sp(O, 3.0), oblate);
    Row("sphere-ellipsoid", "spheroid poles (A = B)", "2 points", Sp(O, 2.0), oblate);
    Row("sphere-ellipsoid", "spheroid crossing (A = B)", "2 circles", Sp(O, 2.5), oblate);

    // torus-torus
    Row("torus-torus", "coaxial, shifted touching", "1 tangent circle", torus,
        To({0, 0, 2}, 3.0, 1.0));
    Row("torus-torus", "parallel axes, outside touch", "1 point", torus, To({8, 0, 0}, 3.0, 1.0));
    Row("torus-torus", "crossed axes, outside touch", "1 point", torus,
        To({8, 0, 0}, 3.0, 1.0, Z, X));

    // torus-ellipsoid
    Row("torus-ellipsoid", "coaxial spheroid in the hole", "1 tangent circle", torus,
        El(O, 2.0, 2.0, 1.5));
    Row("torus-ellipsoid", "coaxial spheroid crossing", "2 circles", torus, El(O, 3.0, 3.0, 1.5));
    Row("torus-ellipsoid", "outside touch", "1 point", torus, El({8, 0, 0}, 4.0, 3.0, 2.0));

    // ellipsoid-ellipsoid
    Row("ellipsoid-ellipsoid", "outside touch", "1 point", tri, El({8, 0, 0}, 4.0, 3.0, 2.0));
    Row("ellipsoid-ellipsoid", "nested, touching at the long axis", "2 points", tri,
        El(O, 4.0, 2.0, 1.0));
    Row("ellipsoid-ellipsoid", "coaxial spheroids, equator", "1 tangent circle", oblate,
        El(O, 3.0, 3.0, 1.0));
    Row("ellipsoid-ellipsoid", "coaxial spheroids, crossing", "2 circles", oblate,
        El(O, 2.0, 2.0, 3.0));
    Row("ellipsoid-ellipsoid", "coaxial spheroids, shifted crossing", "1 circle", oblate,
        El({0, 0, 2}, 3.0, 3.0, 2.0));
    Row("ellipsoid-ellipsoid", "coaxial spheroids, pole to pole", "1 point", oblate,
        El({0, 0, 4}, 3.0, 3.0, 2.0));
    Row("ellipsoid-ellipsoid", "coaxial spheroids, tangent circle off the equator",
        "1 tangent circle", oblate,
        El({0, 0, 2}, std::sqrt(81.0 / 8.0), std::sqrt(81.0 / 8.0), 2.0 * std::sqrt(81.0 / 8.0)));
    Row("sphere-ellipsoid", "spheroid, tangent circle off the equator", "1 tangent circle",
        Sp({0, 0, 1}, std::sqrt(10.8)), oblate);
    SUCCEED();
}
