# Concrete, the exact B-rep kernel: library, brep-bench runner, C++ API and Python module.
# One build description for MSVC, gcc and clang.
#
#   Windows:  bouw.cmd [test]                     (MSVC + Ninja from Visual Studio)
#   Linux:    cmake -S native/kern -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j 2
#
# Every source is compiled with strict IEEE arithmetic (MSVC /fp:strict; gcc/clang without FMA
# contraction and without fast-math), so every number is the same double on every platform;
# std::fma only where the code asks for it. Layout: docs/ARCHITECTURE.md.
cmake_minimum_required(VERSION 3.20)
project(concrete CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

# Public name (runner --version, STL header) and file name of the runner.
set(KERNEL_NAME "kern" CACHE STRING "Public name of the kernel")
set(KERNEL_BINARY "kern_brepbench" CACHE STRING "File name of the brep-bench runner")
option(KERNEL_TESTS "Also build the self-checking test programs (ctest)" OFF)

set(KERNEL_DIR ${CMAKE_CURRENT_SOURCE_DIR})
set(NATIVE ${KERNEL_DIR}/..)
if(MSVC)
    set(CMAKE_MSVC_RUNTIME_LIBRARY MultiThreaded) # self-contained executables
    add_compile_options(/utf-8 /EHsc /fp:strict /W4)
else()
    add_compile_options(-ffp-contract=off -fno-fast-math -Wall -Wno-unused-variable -Wno-unused-function
                        -Wno-sign-compare)
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64|amd64")
        add_compile_options(-msse2 -mfpmath=sse)
    endif()
endif()
add_compile_definitions(KERNEL_NAME="${KERNEL_NAME}")

# Arithmetic layers: exact integers, polynomials and Miller integrals (algebra), surfaces of revolution (torus).
file(GLOB ALGEBRA_SOURCES CONFIGURE_DEPENDS ${NATIVE}/algebra/src/*.cpp)
add_library(algebra STATIC ${ALGEBRA_SOURCES})
target_include_directories(algebra PUBLIC ${NATIVE}/algebra/src)

file(GLOB TORUS_SOURCES CONFIGURE_DEPENDS ${NATIVE}/torus/src/*.cpp)
add_library(torus STATIC ${TORUS_SOURCES})
target_include_directories(torus PUBLIC ${NATIVE}/torus/src)
target_link_libraries(torus PUBLIC algebra)

# Deterministic parallel work (src/core/threads.h); pthread on Linux.
set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)

# The kernel library: src/<module>/, included as "module/file.h"; semi-static filters from frans.
file(GLOB_RECURSE KERNEL_SOURCES CONFIGURE_DEPENDS src/*.cpp)
add_library(kernel STATIC ${KERNEL_SOURCES})
target_include_directories(kernel PUBLIC src ${NATIVE}/frans/src)
target_link_libraries(kernel PUBLIC torus algebra Threads::Threads)

# clang with the MSVC target needs the compiler-rt builtins for 128-bit division (libgcc does this elsewhere).
if(WIN32 AND CMAKE_CXX_COMPILER_ID MATCHES "Clang" AND NOT MSVC)
    execute_process(COMMAND ${CMAKE_CXX_COMPILER} --print-resource-dir OUTPUT_VARIABLE RES OUTPUT_STRIP_TRAILING_WHITESPACE)
    find_file(CLANG_BUILTINS NAMES clang_rt.builtins-x86_64.lib clang_rt.builtins.lib
              PATHS "${RES}/lib/windows" "${RES}/lib/x86_64-pc-windows-msvc" NO_DEFAULT_PATH REQUIRED)
    target_link_libraries(kernel PUBLIC "${CLANG_BUILTINS}")
endif()

# The brep-bench runner and the libm helper of proeven/kern/wisproef.py (wkern::dmath over a row of arguments).
add_executable(brepbench apps/brepbench.cpp)
set_target_properties(brepbench PROPERTIES OUTPUT_NAME ${KERNEL_BINARY})
target_link_libraries(brepbench PRIVATE kernel)
add_executable(libm_row apps/libm_row.cpp)
set_target_properties(libm_row PROPERTIES OUTPUT_NAME wkern_wisrij)
target_link_libraries(libm_row PRIVATE kernel)

# The C++ API (api/concrete.h, model.h, project.h): bodies and operations for drawing programs.
file(GLOB CONCRETE_SOURCES CONFIGURE_DEPENDS api/concrete*.cpp)
add_library(concrete STATIC ${CONCRETE_SOURCES} api/model.cpp api/project.cpp api/recipe_shapes.cpp)
target_include_directories(concrete PUBLIC api)
target_link_libraries(concrete PUBLIC kernel)

# Python module concrete (api/python_*.cpp + api/python/concrete): stable Python C API (abi3), no other
# dependency. KERNEL_PYTHON = python.exe whose headers and python3.lib are used (empty: not built).
# Output: <runtime dir>/python/concrete/ (_concrete.pyd and __init__.py).
set(KERNEL_PYTHON "" CACHE FILEPATH "python.exe for the module concrete (empty: not built)")
if(KERNEL_PYTHON)
    execute_process(COMMAND "${KERNEL_PYTHON}" -I -c
        "import sysconfig,sys;print(sysconfig.get_paths()['include']);print(sys.base_prefix)"
        OUTPUT_VARIABLE PY_OUT OUTPUT_STRIP_TRAILING_WHITESPACE RESULT_VARIABLE PY_ERROR)
    if(PY_ERROR EQUAL 0)
        string(REPLACE "\n" ";" PY_OUT "${PY_OUT}")
        list(GET PY_OUT 0 PY_HEADERS)
        list(GET PY_OUT 1 PY_BASE)
        # Without CMAKE_RUNTIME_OUTPUT_DIRECTORY into the build directory (not the root of the drive).
        if(CMAKE_RUNTIME_OUTPUT_DIRECTORY)
            set(PY_OUT_DIR ${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/python/concrete)
        else()
            set(PY_OUT_DIR ${CMAKE_CURRENT_BINARY_DIR}/python/concrete)
        endif()
        add_library(concrete_python MODULE api/python_module.cpp api/python_body.cpp)
        target_include_directories(concrete_python PRIVATE "${PY_HEADERS}")
        target_link_directories(concrete_python PRIVATE "${PY_BASE}/libs")
        target_compile_definitions(concrete_python PRIVATE Py_LIMITED_API=0x030C0000)
        target_link_libraries(concrete_python PRIVATE concrete)
        set_target_properties(concrete_python PROPERTIES OUTPUT_NAME _concrete PREFIX ""
            LIBRARY_OUTPUT_DIRECTORY ${PY_OUT_DIR})
        if(WIN32)
            set_target_properties(concrete_python PROPERTIES SUFFIX ".pyd")
        else()
            set_target_properties(concrete_python PROPERTIES SUFFIX ".abi3.so")
        endif()
        add_custom_target(concrete_python_files ALL
            COMMAND ${CMAKE_COMMAND} -E make_directory ${PY_OUT_DIR}
            COMMAND ${CMAKE_COMMAND} -E copy_if_different ${KERNEL_DIR}/api/python/concrete/__init__.py
                    ${PY_OUT_DIR}/__init__.py)
    endif()
endif()

# Test programs (the public export has a small tests/CMakeLists.txt of its own: public/).
if(EXISTS ${KERNEL_DIR}/tests/CMakeLists.txt)
    if(KERNEL_TESTS)
        enable_testing()
    endif()
    add_subdirectory(tests)
endif()
