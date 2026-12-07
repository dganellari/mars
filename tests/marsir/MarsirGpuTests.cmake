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

# marsir_gpu_test(NAME RANKS REGEX ARGS...): ctest_gate.py needs exit code 0, REGEX and no FAIL.
function(marsir_gpu_test name ranks regex)
    add_test(NAME marsir.gpu.${name}
             COMMAND ${Python3_EXECUTABLE} -B ${PROJECT_SOURCE_DIR}/marsir-mlir/test/ctest_gate.py "${regex}" --
                     ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:mars_marsir_bp> ${MPIEXEC_POSTFLAGS} ${ARGN})
    # Several ranks need GPU-aware MPI (the driver refuses MPICH without it).
    set_tests_properties(marsir.gpu.${name} PROPERTIES LABELS marsir-gpu TIMEOUT 300
                         ENVIRONMENT "MPICH_GPU_SUPPORT_ENABLED=1")
endfunction()

foreach(np 1 ${MARS_MARSIR_GPU_TEST_RANKS})
    marsir_gpu_test(bp3_p3.hand.np${np} ${np} "\\bPASS\\b" --p 3 ${_mg_common})
    if(MARS_ENABLE_HYPRE)
        marsir_gpu_test(bp3_p3.vcycle_hand.np${np} ${np} "\\bPASS\\b" --p 3 ${_mg_common} ${_mg_vcycle})
        foreach(p 3 7)
            # The bitwise DSS comparison and the PASS of the accuracy gate, both required.
            marsir_gpu_test(bp3_p${p}.vcycle_generated.np${np} ${np}
                            "generated DSS vs hand: 0 differing copies(.|\\n)*\\bPASS\\b"
                            --p ${p} ${_mg_common} ${_mg_vcycle} --pmg-ptx
                            --dss-ptx ${_mg_dir}/dss_p${p}_sm90.ptx --amg-dss-ptx ${_mg_dir}/dss_p1_sm90.ptx)
        endforeach()
        # One geometric level, as in the cube runs (at ne = 8 the automatic choice is none).
        marsir_gpu_test(bp3_p3.vcycle_generated_h1.np${np} ${np}
                        "generated DSS vs hand: 0 differing copies(.|\\n)*\\bPASS\\b"
                        --p 3 ${_mg_common} ${_mg_vcycle} --h-levels 1 --pmg-ptx
                        --dss-ptx ${_mg_dir}/dss_p3_sm90.ptx --amg-dss-ptx ${_mg_dir}/dss_p1_sm90.ptx)
    endif()
endforeach()
