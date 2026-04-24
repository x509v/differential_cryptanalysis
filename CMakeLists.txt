cmake_minimum_required(VERSION 3.16)
project(differential_crypta C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)

find_package(OpenMP REQUIRED)

add_executable(differential_crypta
    main.c
    src/cryptanalysis.c
    src/io.c
    src/sbox.c
)

target_include_directories(differential_crypta PRIVATE include)
target_link_libraries(differential_crypta PRIVATE OpenMP::OpenMP_C m)
