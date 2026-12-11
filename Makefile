# =============================================================================
# 声学台架布点 API —— 零第三方依赖构建
#   make            构建静态库 + 台架程序 + HTTP 服务
#   make test       构建并运行任务书验收自检
#   make rss        构建并运行 32 格峰值 RSS <= 32 MiB 判定
#   make server     构建并启动 HTTP 服务（PORT 环境变量可改端口，默认 8080）
#   make clean
# =============================================================================

CXX      ?= g++
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra -Wno-unused-parameter -g -fPIC
CPPFLAGS += -Iinclude -Isrc
LDFLAGS  ?=
# 可执行文件静态链接 C++ 运行时，便于在精简运行镜像（debian-slim）中直接运行
RUNTIME_LDFLAGS := -static-libstdc++ -static-libgcc
LDLIBS   ?= -lpthread

BUILD    := build
LIB_A    := $(BUILD)/libacoustic_solver.a
LIB_SO   := $(BUILD)/libacoustic_solver.so
BENCH    := $(BUILD)/acoustic-bench
SERVER   := $(BUILD)/acoustic-server

SOLVER_SRC := src/acoustic_solver.cpp src/harmonic_solver.cpp
SOLVER_OBJ := $(BUILD)/acoustic_solver.o $(BUILD)/harmonic_solver.o
BENCH_OBJ  := $(BUILD)/acoustic_bench.o
SERVER_OBJ := $(BUILD)/acoustic_server.o

.PHONY: all clean test rss rss-harmonic server lib

all: lib $(BENCH) $(SERVER)

lib: $(LIB_A) $(LIB_SO)

$(BUILD):
	mkdir -p $(BUILD)

$(BUILD)/acoustic_solver.o: src/acoustic_solver.cpp include/acoustic_solver.hpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -c $< -o $@

$(BUILD)/harmonic_solver.o: src/harmonic_solver.cpp include/acoustic_solver.hpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -c $< -o $@

$(LIB_A): $(SOLVER_OBJ)
	ar rcs $@ $^

$(LIB_SO): $(SOLVER_OBJ)
	$(CXX) $(CXXFLAGS) -shared -fPIC $^ -o $@

$(BENCH_OBJ): apps/acoustic_bench.cpp src/api_json.hpp src/harmonic_api.hpp src/minjson.hpp \
              include/acoustic_solver.hpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -c $< -o $@

$(SERVER_OBJ): apps/acoustic_server.cpp src/api_json.hpp src/harmonic_api.hpp src/minjson.hpp \
               include/acoustic_solver.hpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -c $< -o $@

$(BENCH): $(BENCH_OBJ) $(LIB_A)
	$(CXX) $(CXXFLAGS) $< $(LIB_A) $(LDFLAGS) $(RUNTIME_LDFLAGS) $(LDLIBS) -o $@

$(SERVER): $(SERVER_OBJ) $(LIB_A)
	$(CXX) $(CXXFLAGS) $< $(LIB_A) $(LDFLAGS) $(RUNTIME_LDFLAGS) $(LDLIBS) -o $@

test: $(BENCH)
	./$(BENCH) selftest

harmonic-test: $(BENCH)
	./$(BENCH) harmonic-test

rss: $(BENCH)
	./$(BENCH) rss

rss-harmonic: $(BENCH)
	./$(BENCH) rss-harmonic

server: $(SERVER)
	PORT=$${PORT:-8080} ./$(SERVER)

clean:
	rm -rf $(BUILD)
