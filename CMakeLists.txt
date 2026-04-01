cmake_minimum_required(VERSION 3.10)
project(PAM)
enable_language(Fortran)

add_compile_options(-o3 -march=native)

add_library(AERF STATIC gen/fpdef_mod.F90
                        gen/mbnds_mod.F90
                        gen/sdparm_mod.F90
                        gen/sdcode_mod.F90)

# Test Executables
add_executable(TestAerfAccuracy tests/test_erf_accuracy.f90)
target_link_libraries(TestAerfAccuracy AERF)

add_executable(TestAerfSpeed tests/test_erf_speed.f90)
target_link_libraries(TestAerfSpeed AERF)

include(CTest)
enable_testing()

add_test(NAME TestErrorFunctionAccuracy COMMAND TestAerfAccuracy)
add_test(NAME TestErrorFunctionSpeed COMMAND TestAerfSpeed)