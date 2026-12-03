# syntax=docker/dockerfile:1
# PHYSim container image: build -> test -> minimal runtime.
# No MATLAB and no Python are needed at build or run time.

FROM gcc:14-bookworm AS build

RUN apt-get update \
 && apt-get install -y --no-install-recommends cmake \
 && rm -rf /var/lib/apt/lists/*

WORKDIR /src
COPY . .

# The `web/` directory may be empty in a fresh checkout (git does not track
# empty directories); create it so the runtime COPY below always succeeds.
RUN mkdir -p /src/web

# PHY_NATIVE_ARCH=OFF keeps the binary portable across build/runtime hosts.
RUN cmake -S . -B build \
      -DCMAKE_BUILD_TYPE=Release \
      -DPHY_NATIVE_ARCH=OFF \
 && cmake --build build --parallel \
 && ctest --test-dir build --output-on-failure

FROM debian:trixie-slim AS runtime

# The CLI is linked against the GCC 14 C++ runtime; trixie provides a matching
# libstdc++6, so no compiler toolchain is needed in the final image.
COPY --from=build /src/build/bin/phy_sim /usr/local/bin/phy_sim
COPY --from=build /src/configs /opt/physim/configs
COPY --from=build /src/web /opt/physim/web

WORKDIR /opt/physim
ENTRYPOINT ["/usr/local/bin/phy_sim"]
CMD ["--help"]
