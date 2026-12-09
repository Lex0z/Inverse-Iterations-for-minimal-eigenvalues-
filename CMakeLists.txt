cmake_minimum_required(VERSION 3.5)
project(eigenvalues C)

set(CMAKE_C_STANDARD 11)

add_executable(eigenvalues main.c
                LU.h
                LU.c
                InverseIteration.h
                InverseIteration.c
                Matrixs.h
                Matrixs.c
                MemoryManager.h
                MemoryManager.c
        InverseIteration.c)


# Передаем путь к корню проекта в код как макрос PROJECT_ROOT_DIR
target_compile_definitions(${PROJECT_NAME} PRIVATE
        PROJECT_ROOT_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
)

if(NOT MSVC)
    target_link_libraries(${PROJECT_NAME} PRIVATE m)
endif()