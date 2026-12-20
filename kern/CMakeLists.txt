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

# Draden (src/draden.h: deterministisch parallel werk); op Linux pthread.
set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)

file(GLOB KERN_BRON CONFIGURE_DEPENDS src/*.cpp)
add_library(kernbron STATIC ${KERN_BRON} tools/invoer.cpp)
target_include_directories(kernbron PUBLIC src tools)
target_link_libraries(kernbron PUBLIC torus algebra Threads::Threads)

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
# Allplan-pariteit (concrete.h, laatste sectie; docs/ALLPLAN_API.md): elke functie tegen een onafhankelijke controle.
add_executable(pariteit_proef api/proef_pariteit.cpp)
set_target_properties(pariteit_proef PROPERTIES OUTPUT_NAME wkern_pariteit_proef)
target_link_libraries(pariteit_proef PRIVATE concrete)
# Bewerkbaar model (api/model.h): bouwboom met stabiele namen; proef met de put (docs/BEWERKBAAR.md).
target_sources(concrete PRIVATE api/model.cpp)
# Project (api/project.h): veel elementen, instanties, draden, ruimtelijke index (docs/SNELHEID.md).
target_sources(concrete PRIVATE api/project.cpp)
# Stresstoets (api/zwaar.cpp): synthetisch prefabproject van n elementen; --toets D vergelijkt 1 en D draden.
add_executable(zwaar api/zwaar.cpp)
set_target_properties(zwaar PROPERTIES OUTPUT_NAME wkern_zwaar)
target_link_libraries(zwaar PRIVATE concrete)
# Proef van het project: 1, 2 en 4 draden bit voor bit gelijk, instanties = losse bouw, instantie = kopie op haar plaats.
add_executable(project_proef api/proef_project.cpp)
set_target_properties(project_proef PROPERTIES OUTPUT_NAME wkern_project_proef)
target_link_libraries(project_proef PRIVATE concrete)
add_executable(model_proef api/proef_model.cpp)
set_target_properties(model_proef PROPERTIES OUTPUT_NAME wkern_model_proef)
target_link_libraries(model_proef PRIVATE concrete)
# Python-module concrete (api/python_concrete.cpp + api/python/concrete): stabiele C-API van Python (abi3),
# zonder afhankelijkheid. KERN_PYTHON = python.exe waarvan de koppen en python3.lib gebruikt worden (leeg:
# niet bouwen). Uitvoer: bin/python/concrete/ (_concrete.pyd en __init__.py).
set(KERN_PYTHON "" CACHE FILEPATH "python.exe voor de module concrete (leeg: niet bouwen)")
if(KERN_PYTHON)
    execute_process(COMMAND "${KERN_PYTHON}" -I -c
        "import sysconfig,sys;print(sysconfig.get_paths()['include']);print(sys.base_prefix)"
        OUTPUT_VARIABLE PY_UIT OUTPUT_STRIP_TRAILING_WHITESPACE RESULT_VARIABLE PY_FOUT)
    if(PY_FOUT EQUAL 0)
        string(REPLACE "\n" ";" PY_UIT "${PY_UIT}")
        list(GET PY_UIT 0 PY_KOPPEN)
        list(GET PY_UIT 1 PY_BASIS)
        # Zonder CMAKE_RUNTIME_OUTPUT_DIRECTORY in de bouwmap (anders kwam de module in de wortel van de schijf).
        if(CMAKE_RUNTIME_OUTPUT_DIRECTORY)
            set(PY_UITMAP ${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/python/concrete)
        else()
            set(PY_UITMAP ${CMAKE_CURRENT_BINARY_DIR}/python/concrete)
        endif()
        add_library(concrete_python MODULE api/python_concrete.cpp api/python_lichaam.cpp)
        target_include_directories(concrete_python PRIVATE "${PY_KOPPEN}")
        target_link_directories(concrete_python PRIVATE "${PY_BASIS}/libs")
        target_compile_definitions(concrete_python PRIVATE Py_LIMITED_API=0x030C0000)
        target_link_libraries(concrete_python PRIVATE concrete)
        set_target_properties(concrete_python PROPERTIES OUTPUT_NAME _concrete PREFIX ""
            LIBRARY_OUTPUT_DIRECTORY ${PY_UITMAP})
        if(WIN32)
            set_target_properties(concrete_python PROPERTIES SUFFIX ".pyd")
        else()
            set_target_properties(concrete_python PROPERTIES SUFFIX ".abi3.so")
        endif()
        add_custom_target(concrete_python_bron ALL
            COMMAND ${CMAKE_COMMAND} -E make_directory ${PY_UITMAP}
            COMMAND ${CMAKE_COMMAND} -E copy_if_different ${CMAKE_CURRENT_SOURCE_DIR}/api/python/concrete/__init__.py
                    ${PY_UITMAP}/__init__.py)
    endif()
endif()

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

foreach(p uitvoerproef drieproef raakproef invloedproef rekenproef proef rondproef rondnetproef lappenproef)
    proef(${p})
endforeach()
# Raken in de algemene booleaanse bewerking via de API (api/proef_raken.cpp): exact goed of geweigerd.
add_executable(rakenproef api/proef_raken.cpp)
target_link_libraries(rakenproef PRIVATE concrete)
add_test(NAME rakenproef COMMAND rakenproef WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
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
