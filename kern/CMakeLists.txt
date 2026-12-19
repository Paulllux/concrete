# De kern, de brep-bench-runner en de proefprogramma's: één bouwbeschrijving voor MSVC, gcc en clang.
#
#   Windows:  bouw.cmd [test]                     (MSVC + Ninja uit Visual Studio)
#   Linux:    cmake -S native/kern -B bouw -DCMAKE_BUILD_TYPE=Release && cmake --build bouw -j 2
#
# Alle bronnen met strikte IEEE-rekenregels (MSVC /fp:strict; gcc/clang zonder FMA-samentrekking en
# zonder fast-math). Elk getal is dan op elk platform dezelfde dubbele precisie; std::fma alleen waar
# de code het zelf vraagt.
cmake_minimum_required(VERSION 3.20)
project(kern CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

# Publieke naam (runner --version, STL-kop) en bestandsnaam van de runner.
set(KERN_NAAM "kern" CACHE STRING "Publieke naam van de kern")
set(KERN_BINAIR "kern_brepbench" CACHE STRING "Bestandsnaam van de brep-bench-runner")
option(KERN_PROEVEN "Ook de proefprogramma's bouwen (ctest)" OFF)

set(NATIVE ${CMAKE_CURRENT_SOURCE_DIR}/..)
if(MSVC)
    set(CMAKE_MSVC_RUNTIME_LIBRARY MultiThreaded) # zelfstandige exe, zoals cl zonder /MD
    add_compile_options(/utf-8 /EHsc /fp:strict /W4)
else()
    add_compile_options(-ffp-contract=off -fno-fast-math -Wall -Wno-unused-variable -Wno-unused-function
                        -Wno-sign-compare)
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64|amd64")
        add_compile_options(-msse2 -mfpmath=sse)
    endif()
endif()
add_compile_definitions(KERN_NAAM="${KERN_NAAM}")

file(GLOB ALGEBRA_BRON CONFIGURE_DEPENDS ${NATIVE}/algebra/src/*.cpp)
add_library(algebra STATIC ${ALGEBRA_BRON})
target_include_directories(algebra PUBLIC ${NATIVE}/algebra/src)

file(GLOB TORUS_BRON CONFIGURE_DEPENDS ${NATIVE}/torus/src/*.cpp)
add_library(torus STATIC ${TORUS_BRON})
target_include_directories(torus PUBLIC ${NATIVE}/torus/src)
target_link_libraries(torus PUBLIC algebra)

file(GLOB KERN_BRON CONFIGURE_DEPENDS src/*.cpp)
add_library(kernbron STATIC ${KERN_BRON} tools/invoer.cpp)
target_include_directories(kernbron PUBLIC src tools)
target_link_libraries(kernbron PUBLIC torus algebra)

# clang met het MSVC-doel heeft voor 128-bitdeling de builtins van compiler-rt nodig (libgcc doet dat elders).
if(WIN32 AND CMAKE_CXX_COMPILER_ID MATCHES "Clang" AND NOT MSVC)
    execute_process(COMMAND ${CMAKE_CXX_COMPILER} --print-resource-dir OUTPUT_VARIABLE RES OUTPUT_STRIP_TRAILING_WHITESPACE)
    find_file(CLANG_BUILTINS NAMES clang_rt.builtins-x86_64.lib clang_rt.builtins.lib
              PATHS "${RES}/lib/windows" "${RES}/lib/x86_64-pc-windows-msvc" NO_DEFAULT_PATH REQUIRED)
    target_link_libraries(kernbron PUBLIC "${CLANG_BUILTINS}")
endif()

add_executable(brepbench tools/brepbench.cpp)
set_target_properties(brepbench PROPERTIES OUTPUT_NAME ${KERN_BINAIR})
target_link_libraries(brepbench PRIVATE kernbron)

# Hulpprogramma van proeven/kern/wisproef.py: wkern::wis (src/wis.cpp) over een rij argumenten.
add_executable(wisrij tools/wisrij.cpp)
set_target_properties(wisrij PROPERTIES OUTPUT_NAME wkern_wisrij)
target_link_libraries(wisrij PRIVATE kernbron)

# De API (Concrete, api/concrete.h): lichamen en bewerkingen voor tekenprogramma's,
# los van de runner. De proef bouwt een put en vergelijkt met gesloten formules.
file(GLOB CONCRETE_BRON CONFIGURE_DEPENDS api/concrete*.cpp)
add_library(concrete STATIC ${CONCRETE_BRON})
target_include_directories(concrete PUBLIC api)
target_link_libraries(concrete PUBLIC kernbron)
add_executable(concrete_proef api/proef_concrete.cpp)
set_target_properties(concrete_proef PROPERTIES OUTPUT_NAME wkern_concrete_proef)
target_link_libraries(concrete_proef PRIVATE concrete)

if(NOT KERN_PROEVEN)
    return()
endif()

# Hulpprogramma's (geen proef op zich).
foreach(p bank meetproef stapmeting draaitijd netbytes streknet paarproef boogproef)
    add_executable(${p} tools/${p}.cpp)
    target_link_libraries(${p} PRIVATE kernbron)
endforeach()
set_target_properties(bank PROPERTIES OUTPUT_NAME wkern_bank)

# Zelfcontrolerende proeven: <naam> [argumenten].
enable_testing()
set(PK ${NATIVE}/../proeven/kern)
set(V ${PK}/varianten)
function(proef naam)
    if(NOT TARGET ${naam})
        add_executable(${naam} tools/${naam}.cpp)
        target_link_libraries(${naam} PRIVATE kernbron)
    endif()
    set(id ${naam})
    if(ARGC GREATER 1)
        get_filename_component(eerste "${ARGV1}" NAME_WE)
        set(id ${naam}_${eerste})
    endif()
    add_test(NAME ${id} COMMAND ${naam} ${ARGN} WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
endfunction()

foreach(p uitvoerproef drieproef raakproef invloedproef rekenproef proef rondproef rondnetproef)
    proef(${p})
endforeach()
foreach(p filterproef hornerproef)
    proef(${p} ${V}/klasse_oorsprong.json ${V}/klasse_verschoven.json)
endforeach()
proef(vrijproef ${V}/klasse_oorsprong.json ${V}/klasse_verschoven.json ${V}/gedraaid.json ${V}/verstoord.json)
# bank.json en bank_randen.json worden gegenereerd (niet in git); zonder die bestanden vallen de proeven weg.
set(KERN_BANKMAP ${PK} CACHE PATH "Map met de gegenereerde bank.json en bank_randen.json")
if(EXISTS ${KERN_BANKMAP}/bank.json)
    foreach(p integraalproef netproef formuleproef latproef malproef malnetproef)
        proef(${p} ${KERN_BANKMAP}/bank.json)
    endforeach()
endif()
if(EXISTS ${KERN_BANKMAP}/bank_randen.json)
    foreach(p latproef formuleproef malproef malnetproef)
        proef(${p} ${KERN_BANKMAP}/bank_randen.json)
    endforeach()
endif()
