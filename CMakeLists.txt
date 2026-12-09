cmake_minimum_required(VERSION 4.3)
project(eigenvalues C)

set(CMAKE_C_STANDARD 11)

add_executable(eigenvalues main.c
                LU.h
                LU.c
                Matrixs.h
                Matrixs.c
                MemoryManager.h
                MemoryManager.c
        MemoryManager.c)


# Передаем путь к корню проекта в код как макрос PROJECT_ROOT_DIR
target_compile_definitions(${PROJECT_NAME} PRIVATE
        PROJECT_ROOT_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
)
