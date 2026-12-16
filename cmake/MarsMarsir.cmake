# MARSIR inside the MARS build.
#
# MARS_ENABLE_MARSIR (MarsOptions.cmake) builds the drivers. They load the committed kernels in
# marsir-mlir/generated; MARS_MARSIR_KERNEL_DIR is their default --ptx-dir.
#
# MARS_BUILD_MARSIR_COMPILER also builds the compiler, mir-opt, and lets CTest regenerate the
# kernels into the build tree and run the emulator gates. mir-opt is built as a separate CMake
# project (ExternalProject): it needs MLIR 19, and LLVM's CMake modules change the global
# compiler flags, which must not leak into the MARS build. Machines without MLIR, such as Alps,
# leave it OFF and keep using the committed kernels.
#
# CTest labels (MARS_ENABLE_TESTS):
#   marsir-host   Python references and host C++ checks; python3 + numpy, no MLIR
#   marsir-emu    compiler gates: lowered kernels executed on the CPU, with and without
#                 ThreadSanitizer (needs MARS_BUILD_MARSIR_COMPILER)
#   marsir-regen  regenerate every kernel into the build tree, compare with the committed files
#   marsir-gpu    small solves of the BP driver (tests/marsir/MarsirGpuTests.cmake)

option(MARS_BUILD_MARSIR_COMPILER "Build the MARSIR compiler mir-opt (needs MLIR 19) and its kernel checks" OFF)
set(MARS_MARSIR_KERNEL_DIR "${PROJECT_SOURCE_DIR}/marsir-mlir/generated" CACHE PATH
    "Default kernel directory of the MARSIR drivers (--ptx-dir)")

if(MARS_ENABLE_MARSIR)
    install(DIRECTORY ${PROJECT_SOURCE_DIR}/marsir-mlir/generated/ DESTINATION share/mars/marsir-kernels
            FILES_MATCHING PATTERN "*.ptx" PATTERN "*_gfx942.s")
endif()

if(NOT MARS_ENABLE_MARSIR AND NOT MARS_BUILD_MARSIR_COMPILER)
    return()
endif()

set(_marsir_src ${PROJECT_SOURCE_DIR}/marsir-mlir)
set(_marsir_env "")

if(MARS_BUILD_MARSIR_COMPILER)
    set(MARS_MARSIR_LLVM "" CACHE PATH "LLVM/MLIR 19 install prefix for mir-opt (bin/mlir-opt, lib/cmake/mlir)")
    if(NOT MARS_MARSIR_LLVM)
        find_program(_marsir_mlir_opt mlir-opt HINTS /opt/homebrew/opt/llvm/bin /usr/local/opt/llvm/bin)
        if(NOT _marsir_mlir_opt)
            message(FATAL_ERROR "MARS_BUILD_MARSIR_COMPILER: mlir-opt not found; set MARS_MARSIR_LLVM to an LLVM 19 prefix with MLIR")
        endif()
        get_filename_component(_marsir_llvm_bin "${_marsir_mlir_opt}" DIRECTORY)
        get_filename_component(_marsir_llvm "${_marsir_llvm_bin}" DIRECTORY)
        set(MARS_MARSIR_LLVM "${_marsir_llvm}" CACHE PATH "LLVM/MLIR 19 install prefix for mir-opt" FORCE)
    endif()
    if(NOT EXISTS "${MARS_MARSIR_LLVM}/lib/cmake/mlir/MLIRConfig.cmake")
        message(FATAL_ERROR "MARS_BUILD_MARSIR_COMPILER: no MLIR CMake package in ${MARS_MARSIR_LLVM}/lib/cmake/mlir")
    endif()
    # The committed kernels were generated with LLVM 19; another major version changes the PTX.
    execute_process(COMMAND ${MARS_MARSIR_LLVM}/bin/mlir-opt --version OUTPUT_VARIABLE _marsir_llvm_version
                    ERROR_QUIET OUTPUT_STRIP_TRAILING_WHITESPACE)
    if(NOT _marsir_llvm_version MATCHES "LLVM version 19\\.")
        message(WARNING "MARSIR compiler: ${MARS_MARSIR_LLVM} is not LLVM 19 (${_marsir_llvm_version}); "
                        "the regenerated kernels will differ from the committed ones")
    endif()
    message(STATUS "MARSIR compiler: building mir-opt against ${MARS_MARSIR_LLVM}")

    include(ExternalProject)
    set(_marsir_bin ${CMAKE_BINARY_DIR}/marsir-mlir)
    ExternalProject_Add(marsir_compiler
        SOURCE_DIR ${_marsir_src}
        BINARY_DIR ${_marsir_bin}
        CMAKE_ARGS -DMLIR_DIR=${MARS_MARSIR_LLVM}/lib/cmake/mlir -DCMAKE_BUILD_TYPE=Release
        BUILD_COMMAND ${CMAKE_COMMAND} --build ${_marsir_bin} --target mir-opt
        INSTALL_COMMAND ""
        # ExternalProject does not see edits to the compiler's sources; let its own build decide.
        BUILD_ALWAYS ON
        USES_TERMINAL_BUILD ON)
    set(MARS_MARSIR_MIR_OPT ${_marsir_bin}/tools/mir-opt/mir-opt)
    set(_marsir_env
        MARSIR_LLVM=${MARS_MARSIR_LLVM}
        MARSIR_MIR_OPT=${MARS_MARSIR_MIR_OPT}
        MARSIR_GENERATED=${CMAKE_BINARY_DIR}/marsir-kernels)

    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    add_custom_target(marsir_kernels
        COMMAND ${CMAKE_COMMAND} -E env ${_marsir_env} ${Python3_EXECUTABLE} -B test/check_generated.py
        WORKING_DIRECTORY ${_marsir_src}
        DEPENDS marsir_compiler
        USES_TERMINAL
        COMMENT "MARSIR: regenerating the kernels into ${CMAKE_BINARY_DIR}/marsir-kernels and comparing with the committed files")
endif()

if(NOT MARS_ENABLE_TESTS)
    return()
endif()

find_package(Python3 COMPONENTS Interpreter)
if(NOT Python3_Interpreter_FOUND)
    message(STATUS "MARSIR tests skipped: python3 not found")
    return()
endif()
execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy" RESULT_VARIABLE _marsir_numpy OUTPUT_QUIET ERROR_QUIET)
if(NOT _marsir_numpy EQUAL 0)
    message(STATUS "MARSIR host tests skipped: ${Python3_EXECUTABLE} has no numpy")
    return()
endif()

# marsir_test(NAME LABEL REGEX TIMEOUT SCRIPT [ARGS...]): run a script from marsir-mlir/ through
# test/ctest_gate.py, which needs exit code 0, a line matching REGEX and no FAIL line. Each test
# gets its own emulator scratch directory, so the tests can run in parallel (ctest -j).
function(marsir_test name label regex timeout script)
    add_test(NAME marsir.${name}
             COMMAND ${CMAKE_COMMAND} -E env ${_marsir_env} MARSIR_WORK=${CMAKE_BINARY_DIR}/marsir-work/${name}
                     ${Python3_EXECUTABLE} -B ${_marsir_src}/test/ctest_gate.py "${regex}" --
                     ${Python3_EXECUTABLE} -B ${script} ${ARGN}
             WORKING_DIRECTORY ${_marsir_src})
    set_tests_properties(marsir.${name} PROPERTIES LABELS ${label} TIMEOUT ${timeout})
endfunction()

# The references that check themselves. cellwise_bp_ref, _bp_mg_ref, _mixed_ref, _pmg_ref and
# cellwise_fem are libraries and demos without a pass/fail result.
marsir_test(ref.krylov       marsir-host "KRYLOV REFERENCE: PASS"       120 test/cellwise_krylov_ref.py)
marsir_test(ref.multigrid    marsir-host "MULTIGRID REFERENCE: PASS"    120 test/cellwise_multigrid_ref.py)
marsir_test(ref.unstructured marsir-host "UNSTRUCTURED REFERENCE: PASS" 120 test/cellwise_unstructured_ref.py)
marsir_test(ref.distributed  marsir-host "DISTRIBUTED REFERENCE: PASS"  600 test/cellwise_distributed_ref.py)
marsir_test(validate.host    marsir-host "ALL PASS \\(generated == oracle\\)" 300
            ${PROJECT_SOURCE_DIR}/marsir-compiler/tests/validate_host.py)
marsir_test(validate.jvp     marsir-host "ALL PASS \\(symbolic Jacobian" 300
            ${PROJECT_SOURCE_DIR}/marsir-compiler/tests/validate_jvp.py)
marsir_test(validate.tet     marsir-host "ALL PASS \\(generated tet apply == dense oracle == hand apply\\)" 300
            ${PROJECT_SOURCE_DIR}/marsir-compiler/tests/validate_tet.py)

if(NOT MARS_BUILD_MARSIR_COMPILER)
    return()
endif()

# Each emulator gate lowers with mir-opt, executes the kernel on the CPU (one thread per GPU
# thread) and compares bit for bit with the host formulas; --emu-tsan repeats it under
# ThreadSanitizer, which reports any shared-memory access no barrier orders.
set(_emu "WARP EMULATION.*: PASS")
marsir_test(gate.exec          marsir-emu "ALL PASS \\(mir lowering"  600 test/exec_gate.py)
marsir_test(gate.chain_handoff marsir-emu "CHAIN HAND-OFF GATE: PASS" 600 test/chain_handoff_gate.py)
marsir_test(gate.dynamic_shared marsir-emu "DYNAMIC SHARED GATE: PASS" 300 test/dynamic_shared_gate.py)
marsir_test(gate.lane_owned    marsir-emu "LANE-OWNED GATE: PASS"     300 test/lane_owned_gate.py)
marsir_test(gate.loop_phases   marsir-emu "LOOP-OF-PHASES GATE: PASS" 300 test/warp_loop_phases_gate.py)
marsir_test(gate.even_odd      marsir-emu "PASS"                      300 test/even_odd_gate.py)
foreach(p 1 3 7)
    marsir_test(emu.dss_p${p}      marsir-emu "${_emu}" 600 test/dss_gpu_pipeline.py ${p} --emulate)
    marsir_test(emu.dss_p${p}.tsan marsir-emu "${_emu}" 900 test/dss_gpu_pipeline.py ${p} --emulate --emu-tsan)
endforeach()
foreach(kind precond bicgstab)
    marsir_test(emu.${kind}_p7      marsir-emu "${_emu}" 600 test/dss_gpu_pipeline.py 7 --${kind} --emulate)
    marsir_test(emu.${kind}_p7.tsan marsir-emu "${_emu}" 900 test/dss_gpu_pipeline.py 7 --${kind} --emulate --emu-tsan)
endforeach()
marsir_test(emu.pmg      marsir-emu "${_emu}" 900  test/dss_gpu_pipeline.py --pmg --emulate)
marsir_test(emu.pmg.tsan marsir-emu "${_emu}" 1200 test/dss_gpu_pipeline.py --pmg --emulate --emu-tsan)
foreach(p 3 7)
    marsir_test(emu.lines_p${p}      marsir-emu "${_emu}" 600 test/dss_gpu_pipeline.py ${p} --lines --emulate)
    marsir_test(emu.lines_p${p}.tsan marsir-emu "${_emu}" 900 test/dss_gpu_pipeline.py ${p} --lines --emulate --emu-tsan)
endforeach()

# At degree four a triangular face has three interior nodes, so permuting an
# interior face node is observable independently of the shared edges.
foreach(p 1 3 4)
    marsir_test(emu.tet_dss_p${p} marsir-emu "TET DSS p=${p}.*: PASS" 600 test/dss_gpu_pipeline.py ${p} --tet --emulate)
endforeach()
marsir_test(emu.tet_dss_p4.tsan marsir-emu "TET DSS p=4.*: PASS" 900 test/dss_gpu_pipeline.py 4 --tet --emulate --emu-tsan)

# The scheduled tet operator (masked simplex sweeps) against MARS's hand-written host apply,
# 9 elements so the last 8-element block is partial.
marsir_test(emu.tet_p3      marsir-emu "TET WARP EMULATION.*: PASS" 900  test/tet_gpu_pipeline.py --cellwise --emulate --emu-e=9)
marsir_test(emu.tet_p3.tsan marsir-emu "TET WARP EMULATION.*: PASS" 1800 test/tet_gpu_pipeline.py --cellwise --emulate --emu-tsan --emu-e=9)
# The tet Helmholtz K + M on Nektar++'s collapsed quadrature (the NektarIR comparison's operator).
marsir_test(emu.tet_helmholtz_p3      marsir-emu "TET WARP EMULATION.*: PASS" 900  test/tet_gpu_pipeline.py --helmholtz --emulate --emu-e=9)
marsir_test(emu.tet_helmholtz_p3.tsan marsir-emu "TET WARP EMULATION.*: PASS" 1800 test/tet_gpu_pipeline.py --helmholtz --emulate --emu-tsan --emu-e=9)

foreach(p 3 7)
    marsir_test(emu.fcg_p${p} marsir-emu "PASS generated FCG" 300 test/bp_solver_pipeline.py fcg ${p} --emulate)
    marsir_test(emu.fcg_p${p}.tsan marsir-emu "PASS generated FCG" 300 test/bp_solver_pipeline.py fcg ${p} --emu-tsan)
endforeach()
marsir_test(emu.h_levels marsir-emu "PASS generated Q1" 300 test/bp_solver_pipeline.py h_levels --emulate)
marsir_test(emu.h_levels.tsan marsir-emu "PASS generated Q1" 300 test/bp_solver_pipeline.py h_levels --emu-tsan)
marsir_test(emu.pmg_p3 marsir-emu "PASS" 300 test/bp_solver_pipeline.py pmg_p3 --emulate)
marsir_test(emu.pmg_p3.tsan marsir-emu "PASS" 300 test/bp_solver_pipeline.py pmg_p3 --emu-tsan)
foreach(stage p3_two_step pmg_residual)
    marsir_test(emu.${stage} marsir-emu "PASS generated ${stage}" 300 test/bp_solver_pipeline.py ${stage} --emulate)
    marsir_test(emu.${stage}.tsan marsir-emu "PASS generated ${stage}" 300 test/bp_solver_pipeline.py ${stage} --emu-tsan)
endforeach()
marsir_test(emu.tet_mass_p3      marsir-emu "tet BP1 warp emulation.*: PASS" 900  test/tet_gpu_pipeline.py --mass --emulate --emu-e=9)
marsir_test(emu.tet_mass_p3.tsan marsir-emu "tet BP1 warp emulation.*: PASS" 1800 test/tet_gpu_pipeline.py --mass --emulate --emu-tsan --emu-e=9)

marsir_test(regen marsir-regen "GENERATED CHECK: PASS" 3600 test/check_generated.py)
