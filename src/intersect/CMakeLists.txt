# SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
# SPDX-License-Identifier: MPL-2.0
#
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.

stereon_add_library(intersect
    MODULES
        Capabilities.cppm
        ClosestApproach.cppm
        Dispatch.cppm
        Intersect.cppm
        Linearization.cppm
    SOURCES
        ClosestApproach.cpp
        ClosestApproachLinearization.cpp
        CylinderCylinder.cpp
        CylinderCylinderSkew.cpp
        Dispatch.cpp
        ElementaryPairs.cpp
        GenericSSI.cpp
        ImplicitTrace.cpp
        LineLine.cpp
        LineSurface.cpp
        Linearization.cpp
        PlanarConics.cpp
        PlanarLinearization.cpp
        PlanarLines.cpp
        PlanarSpline.cpp
        PlanarSplinePair.cpp
        PlaneCone.cpp
        PlaneCylinder.cpp
        PlaneEllipsoid.cpp
        PlanePlane.cpp
        SplineCurvePair.cpp
        CurveSplineSurface.cpp
        SplineSurface.cpp
    DEPENDS
        surface)

