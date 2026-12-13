// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0

#include <iomanip>
#include <iostream>
#include <limits>

import Stereon.Surface;

namespace {

using Stereon::Vec3;

/// Stream one exact binary64 vector from the Python reference case.
void Read(Vec3& v)
{
    std::cin >> v.X >> v.Y >> v.Z;
}

/// Stream a map in the same order as the rational oracle.
void Read(Stereon::Detail::AnalyticOvalCoefficients& map)
{
    Read(map.Constant);
    Read(map.Cosine);
    Read(map.Sine);
}

/// Write round-trip binary64 coefficients for exact-rational checking.
void Write(const Vec3& v)
{
    std::cout << ' ' << v.X << ' ' << v.Y << ' ' << v.Z;
}

} // namespace

/// The executable never treats a refused proof as success.
int main()
{
    using Stereon::Detail::AnalyticOvalCoefficients;
    using Stereon::Detail::AnalyticOvalData;
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10);
    int count = 0;
    std::cin >> count;
    for (int i = 0; i < count; ++i) {
        AnalyticOvalData data{};
        std::cin >> data.Center.X >> data.Center.Y >> data.Center.Z;
        for (Vec3& column : data.Frame) {
            Read(column);
        }
        std::cin >> data.OvalCenter.X >> data.OvalCenter.Y >> data.OvalCenter.Z;
        Read(data.Cosine);
        Read(data.Sine);
        double target = 0.0;
        int overrideMap = 0;
        std::cin >> target >> overrideMap;
        AnalyticOvalCoefficients stored{};
        if (overrideMap != 0) {
            Read(stored);
        }
        if (!std::cin) {
            return 2;
        }
        const auto proof =
            ProveAnalyticOval(data, target, overrideMap != 0 ? &stored : nullptr);
        if (!proof) {
            std::cout << "fallback\n";
            continue;
        }
        std::cout << "certified " << proof->Bound << ' ' << proof->RadialSquaredLower;
        Write(proof->Map.Constant);
        Write(proof->Map.Cosine);
        Write(proof->Map.Sine);
        std::cout << '\n';
    }
}
