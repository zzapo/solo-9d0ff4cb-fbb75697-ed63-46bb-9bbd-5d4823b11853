# =============================================================================
# CMake 构建（可选；Docker 与脚本默认使用 Makefile，二者产物等价）。
#   cmake -S . -B build-cmake -DCMAKE_BUILD_TYPE=Release
#   cmake --build build-cmake -j
#   ctest --test-dir build-cmake --output-on-failure
# 台架程序可链接 acoustic_solver（静态）或 acoustic_solver_shared（动态）。
# =============================================================================
cmake_minimum_required(VERSION 3.10)
project(acoustic_placement_bench LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

# 核心求解库：公开头文件只有 include/acoustic_solver.hpp
add_library(acoustic_solver STATIC
    src/acoustic_solver.cpp
    src/harmonic_solver.cpp)
target_include_directories(acoustic_solver PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>)
target_compile_options(acoustic_solver PRIVATE -O2 -Wall -Wextra)

add_library(acoustic_solver_shared SHARED
    src/acoustic_solver.cpp
    src/harmonic_solver.cpp)
target_include_directories(acoustic_solver_shared PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>)
target_compile_options(acoustic_solver_shared PRIVATE -O2 -Wall -Wextra)

find_package(Threads REQUIRED)

# HTTP 试算服务（链接同一求解库）
add_executable(acoustic-server apps/acoustic_server.cpp)
target_include_directories(acoustic-server PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(acoustic-server PRIVATE acoustic_solver Threads::Threads)

# 台架命令行程序（链接同一求解库）
add_executable(acoustic-bench apps/acoustic_bench.cpp)
target_include_directories(acoustic-bench PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(acoustic-bench PRIVATE acoustic_solver Threads::Threads)

# 外部台架链接示例（只依赖公开头文件 + 静态库）
add_executable(link_example examples/link_example.cpp)
target_link_libraries(link_example PRIVATE acoustic_solver)

# 谐响应标定/扫频库链接示例
add_executable(harmonic_example examples/harmonic_example.cpp)
target_link_libraries(harmonic_example PRIVATE acoustic_solver)

enable_testing()
add_test(NAME acceptance_selftest COMMAND acoustic-bench selftest)
add_test(NAME harmonic_acceptance COMMAND acoustic-bench harmonic-test)
add_test(NAME rss_limit COMMAND acoustic-bench rss)
add_test(NAME harmonic_rss_limit COMMAND acoustic-bench rss-harmonic)

install(TARGETS acoustic_solver acoustic_solver_shared acoustic-bench acoustic-server
        RUNTIME DESTINATION bin
        LIBRARY DESTINATION lib
        ARCHIVE DESTINATION lib)
install(FILES include/acoustic_solver.hpp DESTINATION include)
