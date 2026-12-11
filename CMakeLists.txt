cmake_minimum_required(VERSION 3.12)
project(eigenvalues C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

add_executable(eigenvalues
    main.c
    LU.c
    InverseIteration.c
    Matrixs.c
    MemoryManager.c
        NormalizationExperiment.c
)

# Результаты экспериментов всегда сохраняются в Data внутри исходного проекта,
# независимо от текущей рабочей директории запускаемой программы.
target_compile_definitions(eigenvalues PRIVATE
    PROJECT_ROOT_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
)

if(MSVC)
    target_compile_options(eigenvalues PRIVATE /W4)
else()
    target_compile_options(eigenvalues PRIVATE -Wall -Wextra -Wpedantic)
    target_link_libraries(eigenvalues PRIVATE m)
endif()

include(CTest)
if(BUILD_TESTING)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
        add_test(NAME generate_experiment_data
                 COMMAND $<TARGET_FILE:eigenvalues>)
        add_test(NAME validate_experiment_csv
                 COMMAND ${Python3_EXECUTABLE}
                         ${CMAKE_CURRENT_SOURCE_DIR}/tests/validate_results.py
                         ${CMAKE_CURRENT_SOURCE_DIR}/Data)
        set_tests_properties(validate_experiment_csv PROPERTIES
                             DEPENDS generate_experiment_data)
    else()
        message(STATUS "Python 3 not found: CSV validation test is disabled")
    endif()
endif()
