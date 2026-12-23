# The stress test: a synthetic precast project of n elements; --check D compares 1 and D threads bit for bit.
# The cases (cases/) and their outcomes (outcomes.json) belong to tools/platform_test.py.
add_executable(stress_test stress_test.cpp)
target_link_libraries(stress_test PRIVATE concrete)
add_executable(project_test project_test.cpp)
target_link_libraries(project_test PRIVATE concrete)
