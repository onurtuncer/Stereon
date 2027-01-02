.. SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
.. SPDX-License-Identifier: MPL-2.0
..
.. This Source Code Form is subject to the terms of the Mozilla Public
.. License, v. 2.0. If a copy of the MPL was not distributed with this
.. file, You can obtain one at https://mozilla.org/MPL/2.0/.

Geometric oracles, mutation testing and corpus replay
=====================================================

Analytic fixtures compute expectations independently of the handler. Metamorphic tests transform a known input and check how the result changes under rigid motion, scaling, operand exchange or a change of chart. A transformation alone cannot expose a shared wrong answer, so the tests also need geometric witnesses. Mutation replay first runs the baseline, introduces one historical fault, rebuilds, and repeats the selected tests. It records whether the intended diagnostic was observed. Fuzz and differential tests exercise different failure modes. Compiler reproducers, tooling checks, corpus generators and test-support code below implement the project-specific experiments.

Method references: :cite:p:`segura2016metamorphic,kettner2008classroom`.

Detailed treatment: :doc:`/testing`.

Compiler Explorer probes
------------------------

The standalone contract and reflection fixtures compile only on the reference compiler. The module fixture compiles a named module to an archive, imports it in a separate consumer and checks both a constant expression and the linked non-inline symbol. The diagnostics script records compiler identity, assembly and provenance; its offline tests exercise refusal and unavailable outcomes without uploading kernel code. See :doc:`/testing`.

Routine inventory: ``Double``, ``Increment``, ``main``, ``increment``, ``identity``, ``request_json``, ``compilers``, ``select_compiler``, ``compile_probe``, ``revision``, ``probe_record``, ``write_record``, ``test_discovery_and_exact_selection``, ``test_malformed_inventory``, ``test_compile_assembly_only``, ``test_missing_assembly_is_not_success``, ``test_timeout_is_not_compiler_refusal``, ``test_unapproved_probe_never_reads_or_uploads``, ``test_refusal_with_provenance`` and ``test_unavailable_not_success``.

The public module probe reads only the committed fixture files, checks language evidence against the revision, requests a CMake build without execution and classifies build/disassembly evidence. Its unit tests cover the bounded payload, missing evidence and failed stages. Routines: ``committed_files``, ``request_body``, ``check_language_evidence``, ``classify``, ``main``, ``test_payload_is_bounded_and_no_execution``, ``test_only_committed_fixture_files``, ``test_prior_language_results_required``, ``test_failed_stage_cannot_pass``, ``test_incomplete_evidence_cannot_pass`` and ``test_build_success_is_not_execution_evidence``.

Implementation notes
--------------------

The ADR-0063 automated AD evidence check consumes CTest JUnit XML.
``failures`` indexes test cases by their exact registered name and requires
exactly one passing result for each named mandatory case and every reported
case whose name starts with ``ad: ``. Missing or duplicate results, skipped
cases, failures, errors and unexpected status values are rejected.
``self_test`` exercises the passing case and seeded skipped, missing,
duplicate and failed results. ``main`` reads the report or runs the
self-test, returning a nonzero exit status on rejected evidence. This check
is only the automated minimum; it does not establish full family coverage,
platform qualification, derivative performance or owner sign-off.

.. algorithm-sources::
   tools/compiler_explorer/test_run_module_probe.py
   tools/compiler_explorer/run_module_probe.py
   tools/compiler_explorer/test_run_probes.py
   tools/compiler_explorer/run_probes.py
   probes/compiler_explorer/modules/main.cpp
   probes/compiler_explorer/modules/Probe.cppm
   probes/compiler_explorer/modules/CMakeLists.txt
   probes/compiler_explorer/reflection.cpp
   probes/compiler_explorer/contracts.cpp
   tests/ad/CppADTests.cpp
   tests/boolean/AssembleTests.cpp
   tests/boolean/BodiesTests.cpp
   tests/boolean/CapabilityTests.cpp
   tests/boolean/ClassifyTests.cpp
   tests/boolean/ClipTests.cpp
   tests/boolean/CorpusTests.cpp
   tests/boolean/Fixtures.hpp
   tests/boolean/ImprintTests.cpp
   tests/boolean/IntegrationTests.cpp
   tests/boolean/MeasureTests.cpp
   tests/boolean/SamplingTests.cpp
   tests/boolean/SpeedupTests.cpp
   tests/boolean/TierTests.cpp
   tests/boolean/ToleranceTests.cpp
   tests/boolean/WindingTests.cpp
   tests/build/PrimitiveTests.cpp
   tests/core/ArenaTests.cpp
   tests/core/BoxPairsTests.cpp
   tests/core/BoxTests.cpp
   tests/core/ContextTests.cpp
   tests/core/ContractTests.cpp
   tests/core/ErrorTests.cpp
   tests/core/ExecTests.cpp
   tests/core/GeometryChecksTests.cpp
   tests/core/HandleTests.cpp
   tests/core/IntervalTests.cpp
   tests/core/MatrixTests.cpp
   tests/core/ParallelTests.cpp
   tests/core/SensitivityTests.cpp
   tests/core/SimdTests.cpp
   tests/core/SmallBufferTests.cpp
   tests/core/VectorTests.cpp
   tests/core/VersionTests.cpp
   tests/curve/BSplineOperationsAuditTests.cpp
   tests/curve/BSplineOperationsTests.cpp
   tests/curve/BSplineTests.cpp
   tests/curve/BatchEvaluationTests.cpp
   tests/curve/ConicTests.cpp
   tests/curve/ConversionTests.cpp
   tests/curve/CurveTests.cpp
   tests/curve/EllipseTests.cpp
   tests/curve/FastBatchEvaluationTests.cpp
   tests/curve/FittingTests.cpp
   tests/curve/InterchangeTests.cpp
   tests/curve/PeriodicBSplineTests.cpp
   tests/curve/PeriodicFittingTests.cpp
   tests/curve/PoleSensitivityTests.cpp
   tests/curve/PropertiesTests.cpp
   tests/curve/TrimmedTests.cpp
   tests/curve/VisitTests.cpp
   tests/debugger/DebuggerTarget.cpp
   tests/debugger/check_printers.py
   tests/determinism/DeterminismRun.cpp
   tests/fuzz/BSplineFuzz.cpp
   tests/fuzz/StandaloneMain.cpp
   tests/fuzz/StnReadFuzz.cpp
   tests/intersect/AdversarialTests.cpp
   tests/intersect/AnalyticPairsOracleTests.cpp
   tests/intersect/BranchLinearizationTests.cpp
   tests/intersect/CertificationTests.cpp
   tests/intersect/Checks.hpp
   tests/intersect/ClosestApproachProofTests.cpp
   tests/intersect/ClosestApproachTests.cpp
   tests/intersect/CoaxialSpheroidTests.cpp
   tests/intersect/ConicArcCutTests.cpp
   tests/intersect/ConicSurfaceTests.cpp
   tests/intersect/CorpusTests.cpp
   tests/intersect/CurveCorpusRelationTests.cpp
   tests/intersect/CurveCorpusTests.cpp
   tests/intersect/CurvePairTests.cpp
   tests/intersect/CurveSplineSurfaceTests.cpp
   tests/intersect/CurveSurfaceCorpusTests.cpp
   tests/intersect/CurveSurfaceRelationTests.cpp
   tests/intersect/CurveWitnessChecks.hpp
   tests/intersect/CylinderCylinderSkewSeamTests.cpp
   tests/intersect/CylinderCylinderSkewTests.cpp
   tests/intersect/CylinderCylinderTests.cpp
   tests/intersect/DispatchTests.cpp
   tests/intersect/ElementaryPairsTests.cpp
   tests/intersect/EllipsePlaneReplayTests.cpp
   tests/intersect/GenericSSICutNodeTests.cpp
   tests/intersect/GenericSSIFittedTests.cpp
   tests/intersect/GenericSSIHigherScopeTests.cpp
   tests/intersect/GenericSSINodeTests.cpp
   tests/intersect/GenericSSIOracleTests.cpp
   tests/intersect/GenericSSIParallelTests.cpp
   tests/intersect/GenericSSITangentMultiPatchTests.cpp
   tests/intersect/GenericSSITangentTests.cpp
   tests/intersect/GenericSSITangentSeamTests.cpp
   tests/intersect/GenericSSITests.cpp
   tests/intersect/GenericSSITouchTests.cpp
   tests/intersect/GenericSSITranslationTests.cpp
   tests/intersect/ImplicitTraceTests.cpp
   tests/intersect/IsolatedContactTests.cpp
   tests/intersect/LineLineTests.cpp
   tests/intersect/LineRevolutionTests.cpp
   tests/intersect/LineSurfaceTests.cpp
   tests/intersect/LinearizationTests.cpp
   tests/intersect/MetamorphicRegressionTests.cpp
   tests/intersect/NodeLinearizationTests.cpp
   tests/intersect/NonFiniteInputTests.cpp
   tests/intersect/OpenConicLinearizationTests.cpp
   tests/intersect/OpenConicSurfaceTests.cpp
   tests/intersect/OutcomeTests.cpp
   tests/intersect/PlanarConicFarRootTests.cpp
   tests/intersect/PlanarCorpusTests.cpp
   tests/intersect/PlanarLinearizationTests.cpp
   tests/intersect/PlanarPairTests.cpp
   tests/intersect/PlanarSensitivityMatrixTests.cpp
   tests/intersect/PlanarSplineEndTests.cpp
   tests/intersect/PlanarSplineKnotTests.cpp
   tests/intersect/PlanarSplineOsculationTests.cpp
   tests/intersect/PlanarSplineTangencyTests.cpp
   tests/intersect/PlanarTests.cpp
   tests/intersect/PlaneConeTests.cpp
   tests/intersect/PlaneCylinderTests.cpp
   tests/intersect/PlaneEllipsoidTests.cpp
   tests/intersect/PlanePlaneTests.cpp
   tests/intersect/SensitivityMatrixTests.cpp
   tests/intersect/SkewOrderTests.cpp
   tests/intersect/SplineAnalyticTangencyTests.cpp
   tests/intersect/SplineAnalyticTests.cpp
   tests/intersect/SplineClosestApproachTests.cpp
   tests/intersect/SplineCurvePairTests.cpp
   tests/intersect/SplineJointLinearizationTests.cpp
   tests/intersect/SplineSplitPointTests.cpp
   tests/intersect/SplineSurfaceTests.cpp
   tests/intersect/SsiCorpusGateTests.cpp
   tests/intersect/SurfaceCorpusTests.cpp
   tests/intersect/SurfaceRelationTests.cpp
   tests/intersect/TiltedChartCircleTests.cpp
   tests/intersect/TorusNodeTests.cpp
   tests/intersect/TouchingNurbsTests.cpp
   tests/io/DumpTests.cpp
   tests/io/GeometryArchiveTests.cpp
   tests/mesh/SamplingTests.cpp
   tests/occt/BooleanDifferentialTests.cpp
   tests/occt/CorpusDifferentialTests.cpp
   tests/occt/CurveSurfaceDifferentialTests.cpp
   tests/occt/GeometryDifferentialTests.cpp
   tests/occt/IntersectionDifferentialTests.cpp
   tests/occt/OcctConversion.hpp
   tests/occt/OcctRobustnessTests.cpp
   tests/occt/PlanarDifferentialTests.cpp
   tests/occt/ReferenceLengths.hpp
   tests/occt/RobustnessHunt.cpp
   tests/probes/ContractProbe.cpp
   tests/profiling/PrimitiveWorkload.cpp
   tests/profiling/ProfilingTests.cpp
   tests/robust/DistanceTests.cpp
   tests/robust/DomainTests.cpp
   tests/robust/ExpansionTests.cpp
   tests/robust/FilterTests.cpp
   tests/robust/PredicateTests.cpp
   tests/robust/RobustModuleTests.cpp
   tests/serialize/SerializeTests.cpp
   tests/support/BooleanCases.hpp
   tests/support/CurveCorpus.hpp
   tests/support/DeterminismCases.hpp
   tests/support/Dual.hpp
   tests/support/ExactDeterminant.hpp
   tests/support/FaultGeometry.hpp
   tests/support/Formatting.hpp
   tests/support/Json.hpp
   tests/support/RapidCheck.hpp
   tests/support/RobustFormatting.hpp
   tests/support/ShapeMeasures.hpp
   tests/surface/AnalyticSurfaceTests.cpp
   tests/surface/BSplineSurfaceTests.cpp
   tests/surface/BorrowingTests.cpp
   tests/surface/CertifyOracleTests.cpp
   tests/surface/CertifyTests.cpp
   tests/surface/ConversionTests.cpp
   tests/surface/DeterminismTests.cpp
   tests/surface/EllipsoidTests.cpp
   tests/surface/FittingTests.cpp
   tests/surface/GridEvaluationTests.cpp
   tests/surface/PropertiesTests.cpp
   tests/surface/SurfaceTests.cpp
   tests/surface/TrigonometryReference.hpp
   tests/surface/SweptTests.cpp
   tests/surface/TrimmedSurfaceTests.cpp
   tests/surface/VisitTests.cpp
   tests/topo/AdjacencyTests.cpp
   tests/topo/Bodies.hpp
   tests/topo/BodiesStd.hpp
   tests/topo/BodyTests.cpp
   tests/topo/BuilderTests.cpp
   tests/topo/CompactTests.cpp
   tests/topo/EditTests.cpp
   tests/topo/EulerCompletionTests.cpp
   tests/topo/EulerTests.cpp
   tests/topo/FaultTests.cpp
   tests/topo/FreezeTests.cpp
   tests/topo/GeometricValidityTests.cpp
   tests/topo/GeometryPoolTests.cpp
   tests/topo/OperationTests.cpp
   tests/topo/PropertyTests.cpp
   tests/topo/RangeTests.cpp
   tests/topo/RecordLayoutTests.cpp
   tests/topo/ValidatorTests.cpp
   tests/topo/ValidityCorpusTests.cpp
   tests/viewer/SceneTests.cpp
   tools/check_ad_release.py
   tools/check_adrs.py
   tools/check_algorithm_docs.py
   tools/check_capabilities.py
   tools/check_complexity.py
   tools/check_corpus.py
   tools/check_dependencies.py
   tools/check_epsilon.py
   tools/check_layering.py
   tools/check_literals.py
   tools/check_metamorphic.py
   tools/check_tolerance_writes.py
   tools/check_torus_node_oracle.py
   tools/generate_corpus.py
   tools/generate_curve_corpus.py
   tools/generate_curve_surface_corpus.py
   tools/generate_nurbs_corpus.py
   tools/generate_planar_corpus.py
   tools/generate_surface_corpus.py
   tools/generate_trigonometry_reference.py
   tools/mutate.py
   tools/test_algorithm_docs.py
   tools/test_metamorphic.py
   tools/test_mutation_evidence.py
   tools/test_release_benchmarks.py
