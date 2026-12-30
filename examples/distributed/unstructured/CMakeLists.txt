if(NOT MARS_ENABLE_FEM_EXAMPLES)
    return()
endif()

if(NOT MARS_ENABLE_UNSTRUCTURED OR NOT (MARS_ENABLE_CUDA OR MARS_ENABLE_HIP))
    message(STATUS "Skipping FEM examples (requires UNSTRUCTURED + CUDA or HIP)")
    return()
endif()

# CUDA and HIP build the same drivers. Source-file properties are directory-scoped, so the top-level
# LANGUAGE HIP setting does not reach the sources here.
if(MARS_ENABLE_HIP)
    file(GLOB _mars_example_sources CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/*.cu)
    set_source_files_properties(${_mars_example_sources} PROPERTIES LANGUAGE HIP)
endif()

# Poisson example - simple user-facing template
add_executable(mars_ex1_poisson mars_ex1_poisson.cu)

# Link against mars library (public API only)
target_link_libraries(mars_ex1_poisson PRIVATE mars)

# Install
install(TARGETS mars_ex1_poisson RUNTIME DESTINATION bin/examples)

# Step-by-step tutorial: one idea per program, walked through in docs/step-*.md
foreach(_step mars_step01_mesh mars_step02_volume mars_step03_poisson mars_step04_cvfem mars_step05_galerkin mars_step06_heat)
    add_executable(${_step} ${_step}.cu)
    target_link_libraries(${_step} PRIVATE mars)
    install(TARGETS ${_step} RUNTIME DESTINATION bin/examples)
endforeach()

# Beam-tet mesh example - MFEM validation test
add_executable(mars_ex_beam_tet mars_ex_beam_tet.cu)
target_link_libraries(mars_ex_beam_tet PRIVATE mars)
install(TARGETS mars_ex_beam_tet RUNTIME DESTINATION bin/examples)

# Distributed GPU beam-tet example
add_executable(mars_ex_beam_tet_distributed mars_ex_beam_tet_distributed.cu)
target_link_libraries(mars_ex_beam_tet_distributed PRIVATE mars)
install(TARGETS mars_ex_beam_tet_distributed RUNTIME DESTINATION bin/examples)

# CVFEM example - full element-based assembly (27 NNZ/row, mathematically consistent)
add_executable(mars_cvfem_full mars_cvfem_full.cu)
target_link_libraries(mars_cvfem_full PRIVATE mars)
install(TARGETS mars_cvfem_full RUNTIME DESTINATION bin/examples)

# CVFEM matrix-free vs matrix-based (assembled CSR + cuSPARSE SpMV) comparison
add_executable(mars_cvfem_matfree_compare mars_cvfem_matfree_compare.cu)
target_link_libraries(mars_cvfem_matfree_compare PRIVATE mars)
install(TARGETS mars_cvfem_matfree_compare RUNTIME DESTINATION bin/examples)

# HO matrix-free CVFEM (Knaus Alg 2) vs assembled CSR + cuSPARSE SpMV (p=1 order comparison)
add_executable(mars_cvfem_ho_compare mars_cvfem_ho_compare.cu)
target_link_libraries(mars_cvfem_ho_compare PRIVATE mars)
install(TARGETS mars_cvfem_ho_compare RUNTIME DESTINATION bin/examples)

# CVFEM weak-scaling with procedural per-rank cube generation (no mesh file) -> trillions
add_executable(mars_cvfem_scale mars_cvfem_scale.cu)
target_link_libraries(mars_cvfem_scale PRIVATE mars)
install(TARGETS mars_cvfem_scale RUNTIME DESTINATION bin/examples)

# HO matrix-free CVFEM distributed weak-scaling apply (multi-rank halo matvec, p=1)
add_executable(mars_cvfem_ho_weakscale mars_cvfem_ho_weakscale.cu)
target_link_libraries(mars_cvfem_ho_weakscale PRIVATE mars)
install(TARGETS mars_cvfem_ho_weakscale RUNTIME DESTINATION bin/examples)

# CVFEM example - graph-based assembly matching STK (7 NNZ/row, optimized sparsity)
add_executable(mars_cvfem_graph mars_cvfem_graph.cu)
if(TARGET CUDA::nvToolsExt)
    target_link_libraries(mars_cvfem_graph PRIVATE mars CUDA::nvToolsExt)
else()
    target_link_libraries(mars_cvfem_graph PRIVATE mars)
    target_compile_definitions(mars_cvfem_graph PRIVATE MARS_DISABLE_NVTX)
endif()
install(TARGETS mars_cvfem_graph RUNTIME DESTINATION bin/examples)

if(MARS_ENABLE_MPI)
    if(MARS_ENABLE_HYPRE)
        add_executable(mars_mixed_nonconformal_flow mars_mixed_nonconformal_flow.cu)
        target_link_libraries(mars_mixed_nonconformal_flow PRIVATE mars MPI::MPI_CXX)
        if(MARS_ENABLE_PETSC)
            include(${CMAKE_SOURCE_DIR}/cmake/MarsPetsc.cmake)
            target_link_libraries(mars_mixed_nonconformal_flow PRIVATE mars_petsc)
            target_compile_definitions(mars_mixed_nonconformal_flow PRIVATE MARS_MIXED_PETSC)
        endif()
        install(TARGETS mars_mixed_nonconformal_flow RUNTIME DESTINATION bin/examples)
    endif()
    add_executable(mars_nonconformal_flow mars_nonconformal_flow.cu)
    target_link_libraries(mars_nonconformal_flow PRIVATE mars MPI::MPI_CXX)
    install(TARGETS mars_nonconformal_flow RUNTIME DESTINATION bin/examples)
    add_executable(mars_nonconformal_mesh mars_nonconformal_mesh.cu)
    target_link_libraries(mars_nonconformal_mesh PRIVATE mars MPI::MPI_CXX)
    install(TARGETS mars_nonconformal_mesh RUNTIME DESTINATION bin/examples)
    install(PROGRAMS ${CMAKE_CURRENT_SOURCE_DIR}/../../../scripts/prepare_nonconformal_mesh.py
                     ${CMAKE_CURRENT_SOURCE_DIR}/../../../scripts/prepare_mixed_nonconformal_mesh.py
                     ${CMAKE_CURRENT_SOURCE_DIR}/../../../scripts/partition_nonconformal_mesh.py
            DESTINATION bin/examples)
endif()

if(MARS_ENABLE_TESTS)
    add_executable(mars_nonconformal_scalar_check mars_nonconformal_scalar_check.cu)
    target_link_libraries(mars_nonconformal_scalar_check PRIVATE mars)
    if(MARS_ENABLE_MPI)
        add_executable(mars_nonconformal_flow_accuracy mars_nonconformal_flow_accuracy.cu)
        target_link_libraries(mars_nonconformal_flow_accuracy PRIVATE mars MPI::MPI_CXX)
        add_executable(mars_nonconformal_channel_check mars_nonconformal_channel_check.cu)
        target_link_libraries(mars_nonconformal_channel_check PRIVATE mars MPI::MPI_CXX)
        add_executable(mars_nonconformal_distributed_check mars_nonconformal_distributed_check.cu)
        target_link_libraries(mars_nonconformal_distributed_check PRIVATE mars MPI::MPI_CXX)
    endif()
endif()

if(MARS_ENABLE_TESTS AND MARS_ENABLE_HIP)
    add_executable(mars_cvfem_tensor_early_check mars_cvfem_tensor_early_check.cu)
    target_link_libraries(mars_cvfem_tensor_early_check PRIVATE mars)
endif()

option(MARS_ENABLE_TENSOR_BASELINE_CHECK "Build the previous HIP tensor kernel for comparisons" OFF)
if(MARS_ENABLE_TENSOR_BASELINE_CHECK AND MARS_ENABLE_HIP)
    add_executable(mars_cvfem_graph_tensor_baseline mars_cvfem_graph.cu)
    target_link_libraries(mars_cvfem_graph_tensor_baseline PRIVATE mars)
    target_compile_definitions(mars_cvfem_graph_tensor_baseline PRIVATE MARS_DISABLE_NVTX MARS_CVFEM_TENSOR_BASELINE_CHECK)
endif()

# Matrix-free high-order Laplacian, Stage 0 element-local parity test
add_executable(mars_ho_laplacian_test mars_ho_laplacian_test.cu)
target_link_libraries(mars_ho_laplacian_test PRIVATE mars)
install(TARGETS mars_ho_laplacian_test RUNTIME DESTINATION bin/examples)

# High-order TET Laplacian (collapsed sum-factorization), Stage 0 GPU parity test
add_executable(mars_ho_laplacian_tet_test mars_ho_laplacian_tet_test.cu)
target_link_libraries(mars_ho_laplacian_tet_test PRIVATE mars)
install(TARGETS mars_ho_laplacian_tet_test RUNTIME DESTINATION bin/examples)

# High-order TET Laplacian distributed gate: C0 assembly, multi-rank GPU apply
add_executable(mars_ho_dist_apply_tet_test mars_ho_dist_apply_tet_test.cu)
target_link_libraries(mars_ho_dist_apply_tet_test PRIVATE mars)
install(TARGETS mars_ho_dist_apply_tet_test RUNTIME DESTINATION bin/examples)

# High-order TET CVFEM (box-partition collapsed sum-fac, quadrature-exact) GPU + distributed gate
add_executable(mars_cvfem_ho_tet_test mars_cvfem_ho_tet_test.cu)
target_link_libraries(mars_cvfem_ho_tet_test PRIVATE mars)
install(TARGETS mars_cvfem_ho_tet_test RUNTIME DESTINATION bin/examples)

# High-order TET single-GPU perf sweep (throughput + B/DOF, hex-talk counterpart numbers)
add_executable(mars_ho_tet_perf mars_ho_tet_perf.cu)
target_link_libraries(mars_ho_tet_perf PRIVATE mars)
install(TARGETS mars_ho_tet_perf RUNTIME DESTINATION bin/examples)

# Optimized HO-CVFEM matrix-free diffusion apply: GPU bit-exact + patch + perf gate
add_executable(mars_cvfem_ho_matfree_test mars_cvfem_ho_matfree_test.cu)
target_link_libraries(mars_cvfem_ho_matfree_test PRIVATE mars)
install(TARGETS mars_cvfem_ho_matfree_test RUNTIME DESTINATION bin/examples)

# Matrix-free high-order Laplacian, Stage 1 single-rank CG (lattice DOF map)
add_executable(mars_ho_cg_test mars_ho_cg_test.cu)
target_link_libraries(mars_ho_cg_test PRIVATE mars)
install(TARGETS mars_ho_cg_test RUNTIME DESTINATION bin/examples)

# Matrix-free high-order Laplacian, Stage 1b topological DOF handler validation
add_executable(mars_ho_dof_test mars_ho_dof_test.cu)
target_link_libraries(mars_ho_dof_test PRIVATE mars)
install(TARGETS mars_ho_dof_test RUNTIME DESTINATION bin/examples)

add_executable(mars_ho_dist_dof_test mars_ho_dist_dof_test.cu)
target_link_libraries(mars_ho_dist_dof_test PRIVATE mars)
install(TARGETS mars_ho_dist_dof_test RUNTIME DESTINATION bin/examples)

add_executable(mars_ho_dist_apply_test mars_ho_dist_apply_test.cu)
target_link_libraries(mars_ho_dist_apply_test PRIVATE mars)
install(TARGETS mars_ho_dist_apply_test RUNTIME DESTINATION bin/examples)

if(MARS_ENABLE_CUDA AND MARS_ENABLE_MPI AND MARS_ENABLE_TESTS)
    add_executable(mars_q21_test mars_q21_test.cu)
    target_link_libraries(mars_q21_test PRIVATE mars MPI::MPI_CXX)
    add_executable(mars_q21_bench EXCLUDE_FROM_ALL mars_q21_bench.cu)
    target_link_libraries(mars_q21_bench PRIVATE mars MPI::MPI_CXX)
endif()

# Matrix-free high-order Laplacian, FP64 tensor-core (DMMA) parity vs scalar
add_executable(mars_ho_dmma_test mars_ho_dmma_test.cu)
target_link_libraries(mars_ho_dmma_test PRIVATE mars)
install(TARGETS mars_ho_dmma_test RUNTIME DESTINATION bin/examples)

# Matrix-free high-order Laplacian, FP64 tensor-core (DMMA) throughput benchmark
add_executable(mars_ho_dmma_bench mars_ho_dmma_bench.cu)
target_link_libraries(mars_ho_dmma_bench PRIVATE mars)
install(TARGETS mars_ho_dmma_bench RUNTIME DESTINATION bin/examples)

# Matrix-free high-order Laplacian, Stage 2 orientation-aware DOF handler (relabeled cube)
add_executable(mars_ho_orient_test mars_ho_orient_test.cu)
target_link_libraries(mars_ho_orient_test PRIVATE mars)
install(TARGETS mars_ho_orient_test RUNTIME DESTINATION bin/examples)

# Matrix-free high-order Laplacian, Stage 1c HO DOF handler on a real ElementDomain mesh
add_executable(mars_ho_domain_test mars_ho_domain_test.cu)
target_link_libraries(mars_ho_domain_test PRIVATE mars)
install(TARGETS mars_ho_domain_test RUNTIME DESTINATION bin/examples)

# CVFEM tet driver: graph-based assembly for linear tetrahedra
add_executable(mars_cvfem_graph_tet mars_cvfem_graph_tet.cu)
if(TARGET CUDA::nvToolsExt)
    target_link_libraries(mars_cvfem_graph_tet PRIVATE mars CUDA::nvToolsExt)
else()
    target_link_libraries(mars_cvfem_graph_tet PRIVATE mars)
    target_compile_definitions(mars_cvfem_graph_tet PRIVATE MARS_DISABLE_NVTX)
endif()
install(TARGETS mars_cvfem_graph_tet RUNTIME DESTINATION bin/examples)

# CVFEM Poisson solver
add_executable(mars_cvfem_poisson mars_cvfem_poisson.cu)
target_link_libraries(mars_cvfem_poisson PRIVATE mars)
install(TARGETS mars_cvfem_poisson RUNTIME DESTINATION bin/examples)

# AMR Poisson solver - adaptive mesh refinement with CVFEM
add_executable(mars_amr_poisson mars_amr_poisson.cu)
target_link_libraries(mars_amr_poisson PRIVATE mars)
target_include_directories(mars_amr_poisson PRIVATE
    ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/amr
)
install(TARGETS mars_amr_poisson RUNTIME DESTINATION bin/examples)

# AMR CVFEM Graph solver - adaptive mesh refinement with graph-based assembly
add_executable(mars_amr_cvfem_graph mars_amr_cvfem_graph.cu)
target_link_libraries(mars_amr_cvfem_graph PRIVATE mars)
target_include_directories(mars_amr_cvfem_graph PRIVATE
    ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/amr
)
install(TARGETS mars_amr_cvfem_graph RUNTIME DESTINATION bin/examples)

# AMR + CVFEM Poisson for linear tetrahedra (full 4x4 assembly + CG)
add_executable(mars_amr_cvfem_graph_tet mars_amr_cvfem_graph_tet.cu)
target_link_libraries(mars_amr_cvfem_graph_tet PRIVATE mars)
target_include_directories(mars_amr_cvfem_graph_tet PRIVATE
    ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/amr
)
install(TARGETS mars_amr_cvfem_graph_tet RUNTIME DESTINATION bin/examples)

# AMR pressure-Poisson solver: same CVFEM operator + AMR loop as
# mars_amr_cvfem_graph, but with f = -div(v . grad v) for a prescribed
# free-stream + 2D tip-vortex velocity field. NASA wing-tip demo target.
# When MARS_ENABLE_HYPRE=ON, --solver=hypre selects PCG+BoomerAMG; the
# MARS_ENABLE_HYPRE define and Hypre link flags arrive transitively through
# the mars target (mars_config.hpp + MARS_DEP_LIBRARIES), same as
# mars_ex_beam_tet_distributed -- no extra CMake plumbing needed here.
add_executable(mars_amr_pressure_poisson mars_amr_pressure_poisson.cu)
target_link_libraries(mars_amr_pressure_poisson PRIVATE mars)
target_include_directories(mars_amr_pressure_poisson PRIVATE
    ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/amr
)
install(TARGETS mars_amr_pressure_poisson RUNTIME DESTINATION bin/examples)

# Advection-diffusion validator: fixed cube mesh, backward Euler, Gaussian IC
# transported by a prescribed solid-body rotation. Phase B.2 of the
# NS-projection plan -- reuses CvfemHexAssembler::assembleFull with gamma=nu
# and nonzero mdot to verify the advection branch before building a full NS
# driver. omega=0 falls back to the Phase B.1 heat-equation regression.
# Picks up Hypre transitively through the mars target.
add_executable(mars_amr_advdiff mars_amr_advdiff.cu)
target_link_libraries(mars_amr_advdiff PRIVATE mars)
target_include_directories(mars_amr_advdiff PRIVATE
    ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/amr
)
install(TARGETS mars_amr_advdiff RUNTIME DESTINATION bin/examples)

# Divergence operator validator: fixed cube mesh, prescribed velocity field,
# compares CVFEM SCS-face discrete div(u) against analytical references
# (rotation -> 0, sinx -> pi*cos(pi*x)). Phase B.3 of the NS-projection plan
# -- validates the RHS of the pressure Poisson equation before wiring it into
# a full projection driver.
add_executable(mars_amr_div mars_amr_div.cu)
target_link_libraries(mars_amr_div PRIVATE mars)
target_include_directories(mars_amr_div PRIVATE
    ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/amr
)
install(TARGETS mars_amr_div RUNTIME DESTINATION bin/examples)

# Gradient operator validator: fixed cube mesh, prescribed scalar p field,
# compares CVFEM SCS-face discrete grad(p) against analytical references
# (linear -> (a,b,c), sin -> pi-products, constant -> 0). Phase B.4 of the
# NS-projection plan -- dual of B.3; validates the pressure-correction
# operator u^{n+1} = u* - dt * grad p.
add_executable(mars_amr_grad mars_amr_grad.cu)
target_link_libraries(mars_amr_grad PRIVATE mars)
target_include_directories(mars_amr_grad PRIVATE
    ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/amr
)
install(TARGETS mars_amr_grad RUNTIME DESTINATION bin/examples)

# Galerkin Laplacian A = D M^{-1} D^T standalone validator (Phase E, Stage 1).
# Matrix-free SpMV with the same per-node + reverse-halo D / D^T scatter as the
# NS driver. Runs five correctness tests (linear, symmetry, nullspace, psd, cg)
# in isolation so the operator math can be locked down before any NS wiring.
add_executable(mars_amr_ddt mars_amr_ddt.cu)
target_link_libraries(mars_amr_ddt PRIVATE mars)
target_include_directories(mars_amr_ddt PRIVATE
    ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/amr
)
install(TARGETS mars_amr_ddt RUNTIME DESTINATION bin/examples)

# Chorin projection NS driver (Phase C): ties B.1-B.4 together into an
# unsteady incompressible Navier-Stokes solver. Per step: explicit predictor
# (advection + grad p^n), implicit diffusion (3 CG/Hypre solves), pressure
# Poisson (1 solve), corrector (subtract dt/rho * grad phi), pressure update.
# Test case: lid-driven cavity / channel flow. The solver kernels and
# NSStepper struct live in backend/.../fem/mars_ns_solver.hpp so other
# drivers (TGV, future flow-past-sphere) can reuse them. Picks up Hypre
# transitively through mars.
add_executable(mars_amr_ns_projection mars_amr_ns_projection.cu)
target_link_libraries(mars_amr_ns_projection PRIVATE mars)
target_include_directories(mars_amr_ns_projection PRIVATE
    ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/amr
)
install(TARGETS mars_amr_ns_projection RUNTIME DESTINATION bin/examples)

# Poiseuille channel flow, the incompressible Navier-Stokes example of
# docs/poiseuille_tutorial.md (solver: fem/mars_navier_stokes.hpp). Both linear
# systems are solved with Hypre BoomerAMG, so it needs a Hypre build.
if(MARS_ENABLE_HYPRE)
    add_executable(mars_poiseuille_flow mars_poiseuille_flow.cu)
    target_link_libraries(mars_poiseuille_flow PRIVATE mars)
    install(TARGETS mars_poiseuille_flow RUNTIME DESTINATION bin/examples)
endif()

# Taylor-Green vortex in a triply periodic box (docs/periodic_tgv_tutorial.md) and the
# lid-driven cavity: the same Navier-Stokes solver as the Poiseuille example, with
# Hypre BoomerAMG for both linear systems.
if(MARS_ENABLE_HYPRE)
    add_executable(mars_tgv mars_tgv.cu)
    target_link_libraries(mars_tgv PRIVATE mars)
    target_include_directories(mars_tgv PRIVATE
        ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/amr
    )
    install(TARGETS mars_tgv RUNTIME DESTINATION bin/examples)

    add_executable(mars_lid_driven_cavity mars_lid_driven_cavity.cu)
    target_link_libraries(mars_lid_driven_cavity PRIVATE mars)
    install(TARGETS mars_lid_driven_cavity RUNTIME DESTINATION bin/examples)
endif()

# Galerkin Poisson on adapted non-conforming hex and tet meshes: hanging-node constraints (HangingNodes,
# DofSpace) and P^T A P solved with Hypre BoomerAMG.
if(MARS_ENABLE_HYPRE)
    add_executable(mars_amr_galerkin mars_amr_galerkin.cu)
    target_link_libraries(mars_amr_galerkin PRIVATE mars)
    install(TARGETS mars_amr_galerkin RUNTIME DESTINATION bin/examples)

    # CVFEM diffusion on the same meshes: tied hanging nodes plus the flux pieces of split faces, GMRES + BoomerAMG.
    add_executable(mars_amr_cvfem_hanging mars_amr_cvfem_hanging.cu)
    target_link_libraries(mars_amr_cvfem_hanging PRIVATE mars)
    install(TARGETS mars_amr_cvfem_hanging RUNTIME DESTINATION bin/examples)

    # Steady Navier-Stokes (fem/mars_navier_stokes.hpp) on the same meshes, against a manufactured flow.
    add_executable(mars_amr_ns_hanging mars_amr_ns_hanging.cu)
    target_link_libraries(mars_amr_ns_hanging PRIVATE mars)
    install(TARGETS mars_amr_ns_hanging RUNTIME DESTINATION bin/examples)
endif()

# Development drivers, not part of the v0.1 docs, so off by default (-DMARS_ENABLE_DEV_EXAMPLES=ON).
if(MARS_ENABLE_DEV_EXAMPLES)
    # Coupled collocated solver, phase 0 model operator. Its solve paths use HypreGMRESSolver directly,
    # so it needs a Hypre build.
    if(MARS_ENABLE_HYPRE)
        add_executable(mars_coupled_model_operator mars_coupled_model_operator.cu)
        target_link_libraries(mars_coupled_model_operator PRIVATE mars)
        target_include_directories(mars_coupled_model_operator PRIVATE
            ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/amr
        )
        install(TARGETS mars_coupled_model_operator RUNTIME DESTINATION bin/examples)
    endif()

    # Pump driver: transient projection (BDF2 + Chorin) on a tet pump mesh, with pressure-driven
    # opening boundaries. Uses the pump fork mars_ns_pump_solver.hpp.
    add_executable(mars_pump mars_pump.cu)
    target_link_libraries(mars_pump PRIVATE mars)
    target_include_directories(mars_pump PRIVATE
        ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/amr
    )
    install(TARGETS mars_pump RUNTIME DESTINATION bin/examples)
endif()

# The pump solver's hex pieces on one element (lumped mass, convection, SUPG against closed forms)
# and its hex instantiation: a CTest gate, built with the tests as well as with the dev examples.
if(MARS_ENABLE_DEV_EXAMPLES OR MARS_ENABLE_TESTS)
    add_executable(mars_pump_hex_gate mars_pump_hex_gate.cu)
    target_link_libraries(mars_pump_hex_gate PRIVATE mars)
    target_include_directories(mars_pump_hex_gate PRIVATE
        ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/amr
    )
    install(TARGETS mars_pump_hex_gate RUNTIME DESTINATION bin/examples)
    if(MARS_ENABLE_TESTS)
        add_test(NAME marsPumpHexGate COMMAND mars_pump_hex_gate)
        set_tests_properties(marsPumpHexGate PROPERTIES LABELS "gpu" TIMEOUT 120)
    endif()
endif()

# Segregated SIMPLE solver (experimental), and the gates that compare it and the pump solver's
# outlet treatment with OpenAccel on public cases. Development only, so off by default.
if(MARS_ENABLE_SEGREGATED)
    # Frozen element replay has no dependency on the MARS mesh or linear solvers.
    add_executable(mars_segregated_replay mars_segregated_replay.cu)
    target_compile_definitions(mars_segregated_replay PRIVATE MARS_REPLAY_CUDA)
    target_include_directories(mars_segregated_replay PRIVATE
        ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/fem/segregated)
    set_target_properties(mars_segregated_replay PROPERTIES CUDA_STANDARD 20 CUDA_STANDARD_REQUIRED ON)
    install(TARGETS mars_segregated_replay RUNTIME DESTINATION bin/examples)

    add_executable(mars_segregated_algebra_check
        ${CMAKE_SOURCE_DIR}/tests/reference/openaccel/replay/algebra_check.cpp)
    target_include_directories(mars_segregated_algebra_check PRIVATE
        ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/fem/segregated)
    target_compile_features(mars_segregated_algebra_check PRIVATE cxx_std_20)
    if(MARS_ENABLE_TESTS)
        add_test(NAME marsSegregatedInteriorAlgebra COMMAND mars_segregated_algebra_check)
    endif()

    add_executable(mars_segregated_node_replay mars_segregated_node_replay.cu)
    target_compile_definitions(mars_segregated_node_replay PRIVATE MARS_REPLAY_CUDA)
    target_include_directories(mars_segregated_node_replay PRIVATE
        ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/fem/segregated)
    set_target_properties(mars_segregated_node_replay PROPERTIES CUDA_STANDARD 20 CUDA_STANDARD_REQUIRED ON)

    add_executable(mars_segregated_node_algebra_check
        ${CMAKE_SOURCE_DIR}/tests/reference/openaccel/node_replay/algebra_check.cpp)
    target_include_directories(mars_segregated_node_algebra_check PRIVATE
        ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/fem/segregated)
    target_compile_features(mars_segregated_node_algebra_check PRIVATE cxx_std_20)
    if(MARS_ENABLE_TESTS)
        add_test(NAME marsSegregatedNodeAlgebra COMMAND mars_segregated_node_algebra_check)
    endif()

    add_executable(mars_segregated_boundary_replay mars_segregated_boundary_replay.cu)
    target_compile_definitions(mars_segregated_boundary_replay PRIVATE MARS_REPLAY_CUDA)
    target_include_directories(mars_segregated_boundary_replay PRIVATE
        ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/fem/segregated)
    set_target_properties(mars_segregated_boundary_replay PROPERTIES CUDA_STANDARD 20 CUDA_STANDARD_REQUIRED ON)

    add_executable(mars_segregated_boundary_algebra_check
        ${CMAKE_SOURCE_DIR}/tests/reference/openaccel/boundary_replay/algebra_check.cpp)
    target_include_directories(mars_segregated_boundary_algebra_check PRIVATE
        ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/fem/segregated)
    target_compile_features(mars_segregated_boundary_algebra_check PRIVATE cxx_std_20)
    if(MARS_ENABLE_TESTS)
        add_test(NAME marsSegregatedBoundaryAlgebra COMMAND mars_segregated_boundary_algebra_check)
    endif()

    add_executable(mars_segregated_update_replay mars_segregated_update_replay.cu)
    target_compile_definitions(mars_segregated_update_replay PRIVATE MARS_REPLAY_CUDA)
    target_include_directories(mars_segregated_update_replay PRIVATE
        ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/fem/segregated
        ${CMAKE_SOURCE_DIR}/tests/reference/openaccel/update_replay)
    set_target_properties(mars_segregated_update_replay PROPERTIES CUDA_STANDARD 20 CUDA_STANDARD_REQUIRED ON)

    add_executable(mars_segregated_update_algebra_check
        ${CMAKE_SOURCE_DIR}/tests/reference/openaccel/update_replay/algebra_check.cpp)
    target_include_directories(mars_segregated_update_algebra_check PRIVATE
        ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/fem/segregated)
    target_compile_features(mars_segregated_update_algebra_check PRIVATE cxx_std_20)
    if(MARS_ENABLE_TESTS)
        add_test(NAME marsSegregatedUpdateAlgebra COMMAND mars_segregated_update_algebra_check)
    endif()

    add_executable(mars_segregated_geometry_check mars_segregated_geometry_check.cu)
    target_compile_definitions(mars_segregated_geometry_check PRIVATE MARS_REPLAY_CUDA)
    target_include_directories(mars_segregated_geometry_check PRIVATE
        ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/fem/segregated)
    set_target_properties(mars_segregated_geometry_check PROPERTIES CUDA_STANDARD 20 CUDA_STANDARD_REQUIRED ON)

    add_executable(mars_segregated_geometry_algebra_check
        ${CMAKE_SOURCE_DIR}/tests/reference/openaccel/geometry/algebra_check.cpp)
    target_include_directories(mars_segregated_geometry_algebra_check PRIVATE
        ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/fem/segregated)
    target_compile_features(mars_segregated_geometry_algebra_check PRIVATE cxx_std_20)
    if(MARS_ENABLE_TESTS)
        add_test(NAME marsSegregatedGeometryAlgebra COMMAND mars_segregated_geometry_algebra_check)
    endif()

    add_executable(mars_segregated_assembly_check mars_segregated_assembly_check.cu)
    target_compile_definitions(mars_segregated_assembly_check PRIVATE MARS_REPLAY_CUDA)
    target_include_directories(mars_segregated_assembly_check PRIVATE
        ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/fem/segregated)
    set_target_properties(mars_segregated_assembly_check PROPERTIES CUDA_STANDARD 20 CUDA_STANDARD_REQUIRED ON)

    add_executable(mars_segregated_assembly_algebra_check
        ${CMAKE_SOURCE_DIR}/tests/reference/openaccel/assembly/algebra_check.cpp)
    target_include_directories(mars_segregated_assembly_algebra_check PRIVATE
        ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/fem/segregated)
    target_compile_features(mars_segregated_assembly_algebra_check PRIVATE cxx_std_20)
    if(MARS_ENABLE_TESTS)
        add_test(NAME marsSegregatedAssemblyAlgebra COMMAND mars_segregated_assembly_algebra_check)
    endif()

    add_executable(mars_segregated_simple_algebra_check
        ${CMAKE_SOURCE_DIR}/tests/reference/openaccel/simple/algebra_check.cpp)
    target_include_directories(mars_segregated_simple_algebra_check PRIVATE
        ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/fem/segregated)
    target_compile_features(mars_segregated_simple_algebra_check PRIVATE cxx_std_20)
    if(MARS_ENABLE_TESTS)
        add_test(NAME marsSegregatedSimpleAlgebra COMMAND mars_segregated_simple_algebra_check)
    endif()
    if(MARS_ENABLE_HYPRE)
        add_executable(mars_segregated_simple mars_segregated_simple.cu)
        target_link_libraries(mars_segregated_simple PRIVATE mars)
        if(MARS_ENABLE_PETSC)
            include(${CMAKE_SOURCE_DIR}/cmake/MarsPetsc.cmake)
            target_link_libraries(mars_segregated_simple PRIVATE mars_petsc)
            target_compile_definitions(mars_segregated_simple PRIVATE MARS_SIMPLE_PETSC)
        endif()
        target_compile_definitions(mars_segregated_simple PRIVATE MARS_REPLAY_CUDA)
        target_include_directories(mars_segregated_simple PRIVATE
            ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/fem/segregated)
        set_target_properties(mars_segregated_simple PROPERTIES CUDA_STANDARD 20 CUDA_STANDARD_REQUIRED ON
            CUDA_SEPARABLE_COMPILATION ON)
        install(TARGETS mars_segregated_simple RUNTIME DESTINATION bin/examples)
        add_executable(mars_simple_pressure_replay mars_simple_pressure_replay.cu)
        target_link_libraries(mars_simple_pressure_replay PRIVATE mars ${CMAKE_DL_LIBS})
        set_target_properties(mars_simple_pressure_replay PROPERTIES CUDA_STANDARD 20 CUDA_STANDARD_REQUIRED ON)
        add_executable(mars_simple_pressure_residual_check
            ${CMAKE_SOURCE_DIR}/tests/reference/openaccel/simple_performance/pressure_residual_check.cpp)
        target_compile_features(mars_simple_pressure_residual_check PRIVATE cxx_std_17)
        target_compile_options(mars_simple_pressure_residual_check PRIVATE -ffp-contract=off)
        add_executable(mars_segregated_simple_check mars_segregated_simple_check.cu)
        target_link_libraries(mars_segregated_simple_check PRIVATE mars)
        target_compile_definitions(mars_segregated_simple_check PRIVATE MARS_REPLAY_CUDA)
        target_include_directories(mars_segregated_simple_check PRIVATE
            ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/fem/segregated
            ${CMAKE_SOURCE_DIR}/tests/reference/openaccel/simple)
        set_target_properties(mars_segregated_simple_check PROPERTIES CUDA_STANDARD 20 CUDA_STANDARD_REQUIRED ON)
    endif()

    add_executable(mars_outlet_boundary_gate mars_outlet_boundary_gate.cu)
    target_link_libraries(mars_outlet_boundary_gate PRIVATE mars)
    install(TARGETS mars_outlet_boundary_gate RUNTIME DESTINATION bin/examples)

    add_executable(mars_outlet_kernel_gate mars_outlet_kernel_gate.cu)
    target_link_libraries(mars_outlet_kernel_gate PRIVATE mars)
    target_include_directories(mars_outlet_kernel_gate PRIVATE
        ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/amr
    )
    install(TARGETS mars_outlet_kernel_gate RUNTIME DESTINATION bin/examples)
    if(MARS_ENABLE_HYPRE)
        add_executable(mars_outlet_hypre_gate mars_outlet_hypre_gate.cu)
        target_link_libraries(mars_outlet_hypre_gate PRIVATE mars)
        target_include_directories(mars_outlet_hypre_gate PRIVATE
            ${CMAKE_SOURCE_DIR}/backend/distributed/unstructured/amr
        )
        install(TARGETS mars_outlet_hypre_gate RUNTIME DESTINATION bin/examples)
        if(MARS_ENABLE_TESTS)
            add_test(NAME marsOutletHypreReuse COMMAND mars_outlet_hypre_gate)
        endif()
    endif()
    if(MARS_ENABLE_TESTS)
        add_test(NAME marsOutletBoundaryEvaluator COMMAND mars_outlet_boundary_gate)
        add_test(NAME marsOutletKernels COMMAND mars_outlet_kernel_gate)
    endif()
endif()

# MARSIR parity gate: the generated Laplacian apply (from marsir-compiler/) vs the
# hand-written HO matrix-free kernel, same mesh/elemDof/metric. Opt-in via
# -DMARS_ENABLE_MARSIR=ON; the generated header is committed under
# backend/distributed/unstructured/marsir/generated/.
if(MARS_ENABLE_MARSIR)
    # The MARSIR loaders use the CUDA driver API; HIP's module API comes with the HIP runtime.
    if(MARS_ENABLE_HIP)
        set(MARS_MARSIR_DRIVER_LIB "")
    else()
        set(MARS_MARSIR_DRIVER_LIB CUDA::cuda_driver)
    endif()

    # One generated Galerkin operator (PTX or a gfx942 code object) against host quadrature.
    add_executable(mars_marsir_galerkin_gate mars_marsir_galerkin_gate.cu)
    target_link_libraries(mars_marsir_galerkin_gate PRIVATE mars ${MARS_MARSIR_DRIVER_LIB})
    install(TARGETS mars_marsir_galerkin_gate RUNTIME DESTINATION bin/examples)

    add_executable(mars_marsir_ho_apply mars_marsir_ho_apply.cu)
    target_link_libraries(mars_marsir_ho_apply PRIVATE mars)
    install(TARGETS mars_marsir_ho_apply RUNTIME DESTINATION bin/examples)

    # JVP gate: generated Jacobian-action kernel vs finite difference (nonlinear).
    add_executable(mars_marsir_jvp_test mars_marsir_jvp_test.cu)
    target_link_libraries(mars_marsir_jvp_test PRIVATE mars)
    install(TARGETS mars_marsir_jvp_test RUNTIME DESTINATION bin/examples)

    # Element-local (cell-wise) solve: the MLIR-generated operator (PTX, loaded at
    # run time through the driver API) with the hand-written DSS and BiCGStab of
    # solvers/mars_cellwise_krylov.hpp.
    add_executable(mars_marsir_cellwise_solve mars_marsir_cellwise_solve.cu)
    target_link_libraries(mars_marsir_cellwise_solve PRIVATE mars ${MARS_MARSIR_DRIVER_LIB})
    install(TARGETS mars_marsir_cellwise_solve RUNTIME DESTINATION bin/examples)

    # The unstructured element-local DSS (solvers/mars_cellwise_topology.hpp) on a cube
    # with randomly rotated element frames, against an oracle and the structured DSS;
    # with --dss-ptx, also the MARSIR-generated DSS against it.
    add_executable(mars_cellwise_unstructured_dss mars_cellwise_unstructured_dss.cu)
    target_link_libraries(mars_cellwise_unstructured_dss PRIVATE mars ${MARS_MARSIR_DRIVER_LIB})
    install(TARGETS mars_cellwise_unstructured_dss RUNTIME DESTINATION bin/examples)

    # CEED BP1 / BP3 from their MARSIR specs (Galerkin form) on element-local vectors,
    # with the unstructured DSS and communication-free flexible CG
    # (solvers/mars_cellwise_fcg.hpp).
    add_executable(mars_marsir_bp mars_marsir_bp.cu)
    target_link_libraries(mars_marsir_bp PRIVATE mars ${MARS_MARSIR_DRIVER_LIB})
    target_compile_definitions(mars_marsir_bp PRIVATE MARS_MARSIR_KERNEL_DIR="${MARS_MARSIR_KERNEL_DIR}")
    if(MARS_BP3_COARSE_REQUESTED)
        include(${CMAKE_SOURCE_DIR}/cmake/MarsBP3Coarse.cmake)
    endif()
    install(TARGETS mars_marsir_bp RUNTIME DESTINATION bin/examples)
    # The MARSIR-generated collapsed-tet Laplacian (PTX, so CUDA only) against the hand-written
    # CUDA kernel and the host reference.
    if(MARS_ENABLE_CUDA AND NOT MARS_ENABLE_HIP)
        add_executable(mars_marsir_tet_apply mars_marsir_tet_apply.cu)
        target_link_libraries(mars_marsir_tet_apply PRIVATE mars ${MARS_MARSIR_DRIVER_LIB})
        target_compile_definitions(mars_marsir_tet_apply PRIVATE MARS_MARSIR_KERNEL_DIR="${MARS_MARSIR_KERNEL_DIR}")
        install(TARGETS mars_marsir_tet_apply RUNTIME DESTINATION bin/examples)
        # The generated tet Helmholtz K + M on Nektar++'s collapsed quadrature, against the host apply.
        add_executable(mars_marsir_tet_helmholtz mars_marsir_tet_helmholtz.cu)
        target_link_libraries(mars_marsir_tet_helmholtz PRIVATE mars ${MARS_MARSIR_DRIVER_LIB})
        target_compile_definitions(mars_marsir_tet_helmholtz PRIVATE MARS_MARSIR_KERNEL_DIR="${MARS_MARSIR_KERNEL_DIR}")
        install(TARGETS mars_marsir_tet_helmholtz RUNTIME DESTINATION bin/examples)
        if(MARS_ENABLE_HYPRE)
            add_executable(mars_marsir_tet_solve tet_pmg/solve.cu)
            target_link_libraries(mars_marsir_tet_solve PRIVATE mars ${MARS_MARSIR_DRIVER_LIB})
            target_compile_definitions(mars_marsir_tet_solve PRIVATE MARS_MARSIR_KERNEL_DIR="${MARS_MARSIR_KERNEL_DIR}")
            install(TARGETS mars_marsir_tet_solve RUNTIME DESTINATION bin/examples)
        endif()
    endif()
    if(MARS_ENABLE_TESTS)
        include(${CMAKE_SOURCE_DIR}/tests/marsir/MarsirGpuTests.cmake)
    endif()
endif()

# End-to-end release checks on generated meshes (`ctest -L release`).
if(MARS_ENABLE_TESTS)
    include(${CMAKE_SOURCE_DIR}/tests/release/ReleaseTests.cmake)
endif()
