# marsir-gpu: small BP solves of mars_marsir_bp with the hand-written and the generated V-cycle
# stages, on one rank and on MARS_MARSIR_GPU_TEST_RANKS ranks.
#
#   ctest -L marsir-gpu      (needs a GPU and MPI; a few seconds per test)
#
# Included from examples/distributed/unstructured/CMakeLists.txt after mars_marsir_bp. Launcher
# flags go in MPIEXEC_PREFLAGS as for the release tests, e.g. on Alps:
#   -DMPIEXEC_EXECUTABLE=$(which srun) "-DMPIEXEC_PREFLAGS=--account=X;--time=00:10:00;--export=ALL"

find_package(Python3 COMPONENTS Interpreter)
if(NOT Python3_Interpreter_FOUND OR NOT MPIEXEC_EXECUTABLE)
    message(STATUS "MARSIR GPU tests skipped: they need python3 and an MPI launcher (MPIEXEC_EXECUTABLE)")
    return()
endif()

set(MARS_MARSIR_GPU_TEST_RANKS 4 CACHE STRING "Rank count for the multi-rank MARSIR GPU tests")
set(_mg_dir ${MARS_MARSIR_KERNEL_DIR})
# The backward-error gate of the scaling campaign needs its solver tolerance: at FCG's default the
# backward error stays near 1e-12 and the gate fails (job 5561360).
set(_mg_common --spec bp3 --ne 8 --reps 1 --tol 1e-13 --true-tol 1e-10 --gate backward --backward-tol 1e-14)
# The generated stages need the p-multigrid with the AMG bottom, so hypre.
set(_mg_vcycle --mg --amg --pre 2 --post 2)

# marsir_gpu_test(NAME RANKS REGEXES ARGS...): REGEXES is a CMake list of lines the output must
# contain; ctest_gate.py also needs exit code 0 and no FAIL line.
function(marsir_gpu_test name ranks regexes)
    add_test(NAME marsir.gpu.${name}
             COMMAND ${Python3_EXECUTABLE} -B ${PROJECT_SOURCE_DIR}/marsir-mlir/test/ctest_gate.py ${regexes} --
                     ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:mars_marsir_bp> ${MPIEXEC_POSTFLAGS} ${ARGN})
    # Several ranks need GPU-aware MPI (the driver refuses MPICH without it).
    set_tests_properties(marsir.gpu.${name} PROPERTIES LABELS marsir-gpu TIMEOUT 300
                         ENVIRONMENT "MPICH_GPU_SUPPORT_ENABLED=1")
endfunction()

# Every run must also report the default kernel directory (no test passes --ptx-dir).
set(_mg_pass "\\bPASS\\b" "BP3 kernels: ${_mg_dir}")
# A generated run must say that it used the generated DSS, AMG gather and V-cycle stages; an
# exact DSS comparison and an accurate solve alone do not show which code ran.
set(_mg_generated "${_mg_pass}" "generated DSS vs hand: 0 differing copies"
    "AMG row gather and correction use generated degree-one DSS"
    "polynomial transfers and default Chebyshev updates use generated PMG stages")

foreach(np 1 ${MARS_MARSIR_GPU_TEST_RANKS})
    marsir_gpu_test(bp3_p3.hand.np${np} ${np} "${_mg_pass}" --p 3 ${_mg_common})
    if(MARS_ENABLE_HYPRE)
        marsir_gpu_test(bp3_p3.vcycle_hand.np${np} ${np} "${_mg_pass}" --p 3 ${_mg_common} ${_mg_vcycle})
    endif()
    # The generated V-cycle stages are SM90 PTX; the HIP driver rejects --pmg-ptx.
    if(MARS_ENABLE_HYPRE AND MARS_ENABLE_CUDA AND NOT MARS_ENABLE_HIP)
        foreach(p 3 7)
            marsir_gpu_test(bp3_p${p}.vcycle_generated.np${np} ${np} "${_mg_generated}"
                            --p ${p} ${_mg_common} ${_mg_vcycle} --pmg-ptx
                            --dss-ptx ${_mg_dir}/dss_p${p}_sm90.ptx --amg-dss-ptx ${_mg_dir}/dss_p1_sm90.ptx)
            # Exercise both polynomial schedules with generated FCG and geometric transfers.
            if(p EQUAL 3)
                set(_mg_extra --pmg-two-step --pmg-fused-restrict)
                set(_mg_calls "p3 two-step launches [1-9][0-9]*.*fused restrictions [1-9]")
            else()
                set(_mg_extra --pmg-masked-residual)
                set(_mg_calls "residual generated [1-9][0-9]* hand 0")
            endif()
            set(_mg_full "${_mg_generated}" "${_mg_calls}" "generated FCG stages: [1-9]"
                "generated h stages: .*restrict [1-9][0-9]* prolong [1-9]")
            marsir_gpu_test(bp3_p${p}.generated_solver.np${np} ${np} "${_mg_full}"
                            --p ${p} ${_mg_common} ${_mg_vcycle} --h-levels 1 --pmg-ptx ${_mg_extra}
                            --fcg-ptx --h-ptx --dss-ptx ${_mg_dir}/dss_p${p}_sm90.ptx
                            --amg-dss-ptx ${_mg_dir}/dss_p1_sm90.ptx)
        endforeach()
        # One geometric level, as in the cube runs (at ne = 8 the automatic choice is none).
        marsir_gpu_test(bp3_p3.vcycle_generated_h1.np${np} ${np} "${_mg_generated};BP3 geometric levels: 1,"
                        --p 3 ${_mg_common} ${_mg_vcycle} --h-levels 1 --pmg-ptx
                        --dss-ptx ${_mg_dir}/dss_p3_sm90.ptx --amg-dss-ptx ${_mg_dir}/dss_p1_sm90.ptx)
    endif()
endforeach()

# The generated collapsed tet (p = 3), unscheduled and scheduled (--cellwise), against the
# hand-written CUDA kernel and the host apply.
if(TARGET mars_marsir_tet_apply)
    foreach(kernel tet_laplacian tet_cellwise_p3)
        add_test(NAME marsir.gpu.${kernel}.apply
                 COMMAND ${Python3_EXECUTABLE} -B ${PROJECT_SOURCE_DIR}/marsir-mlir/test/ctest_gate.py "TET APPLY: PASS" --
                         ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
                         $<TARGET_FILE:mars_marsir_tet_apply> ${MPIEXEC_POSTFLAGS}
                         --ptx ${MARS_MARSIR_KERNEL_DIR}/${kernel}_sm90.ptx --elements 4096 --reps 10)
        set_tests_properties(marsir.gpu.${kernel}.apply PROPERTIES LABELS marsir-gpu TIMEOUT 300)
    endforeach()

    add_executable(marsir_check_tet_dss ${PROJECT_SOURCE_DIR}/marsir-mlir/tools/check_tet_dss.cu)
    target_link_libraries(marsir_check_tet_dss PRIVATE mars ${MARS_MARSIR_DRIVER_LIB})
    foreach(np 1 ${MARS_MARSIR_GPU_TEST_RANKS})
        foreach(p 3 4)
            add_test(NAME marsir.gpu.tet_dss_p${p}.np${np}
                     COMMAND ${Python3_EXECUTABLE} -B ${PROJECT_SOURCE_DIR}/marsir-mlir/test/ctest_gate.py
                             "PASS native tet DSS p=${p} ranks=${np}" --
                             ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${MPIEXEC_PREFLAGS}
                             $<TARGET_FILE:marsir_check_tet_dss> ${MPIEXEC_POSTFLAGS}
                             ${p} ${MARS_MARSIR_KERNEL_DIR}/tet_dss_p${p}_sm90.ptx)
            set_tests_properties(marsir.gpu.tet_dss_p${p}.np${np} PROPERTIES LABELS marsir-gpu TIMEOUT 300)
        endforeach()
    endforeach()
endif()

if(TARGET mars_marsir_tet_solve)
    foreach(np 1 ${MARS_MARSIR_GPU_TEST_RANKS})
        math(EXPR _tet_cells "2 * ${np} + 2")
        add_test(NAME marsir.gpu.tet_pmg.np${np}
                 COMMAND ${Python3_EXECUTABLE} -B ${PROJECT_SOURCE_DIR}/marsir-mlir/test/ctest_gate.py "TET PMG SOLVE: PASS" --
                         ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${MPIEXEC_PREFLAGS}
                         $<TARGET_FILE:mars_marsir_tet_solve> ${MPIEXEC_POSTFLAGS}
                         ${_tet_cells} ${MARS_MARSIR_KERNEL_DIR})
        set_tests_properties(marsir.gpu.tet_pmg.np${np} PROPERTIES LABELS marsir-gpu TIMEOUT 600
                             ENVIRONMENT "MPICH_GPU_SUPPORT_ENABLED=1")
    endforeach()
endif()

# The generated tet Helmholtz (p = 3, Nektar++'s collapsed quadrature) against the host apply.
if(TARGET mars_marsir_tet_helmholtz)
    add_test(NAME marsir.gpu.tet_helmholtz_p3.apply
             COMMAND ${Python3_EXECUTABLE} -B ${PROJECT_SOURCE_DIR}/marsir-mlir/test/ctest_gate.py "TET HELMHOLTZ: PASS" --
                     ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:mars_marsir_tet_helmholtz> ${MPIEXEC_POSTFLAGS} --elements 4096 --reps 10)
    set_tests_properties(marsir.gpu.tet_helmholtz_p3.apply PROPERTIES LABELS marsir-gpu TIMEOUT 300)
endif()
