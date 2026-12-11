# =============================================================================
# 声学台架布点 API —— Docker 镜像（多阶段构建，仅需 g++/make 构建）。
# 构建：docker compose build   或   docker build -t acoustic-bench-api .
# 运行：docker compose up -d   （服务监听容器内 8080，映射到宿主 8080）
# =============================================================================

FROM gcc:12-bookworm AS build
WORKDIR /src

# 先拷贝构建描述与头文件/源码（依赖不变时可复用层缓存）
COPY Makefile ./
COPY include ./include
COPY src ./src
COPY apps ./apps
COPY examples ./examples

# 零第三方依赖；可执行文件静态链接 libstdc++/libgcc，运行阶段只需 glibc
RUN make clean && make all

FROM debian:12-slim AS runtime

# 运行时不需要任何额外包（C++ 运行时已静态链接）；仅创建非特权用户
RUN useradd --system --uid 1001 --create-home app

WORKDIR /app
COPY --from=build /src/build/acoustic-server /app/acoustic-server
COPY --from=build /src/build/acoustic-bench /app/acoustic-bench
RUN chmod 0755 /app/acoustic-server /app/acoustic-bench && chown -R app:app /app

USER app
ENV PORT=8080
EXPOSE 8080

# 容器内自检：
#   docker run --rm acoustic-bench-api /app/acoustic-bench selftest
#   docker run --rm acoustic-bench-api /app/acoustic-bench rss
CMD ["/app/acoustic-server"]
