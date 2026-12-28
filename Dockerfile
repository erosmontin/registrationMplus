# Optional native CLI image. This builds ITK; allow time/memory accordingly.
# The Python automatic/calibration coordinator is installed separately (README).
FROM ubuntu:24.04
ARG ITK_VERSION=5.4.8
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential cmake ninja-build git ca-certificates && rm -rf /var/lib/apt/lists/*
RUN git clone --depth 1 --branch v${ITK_VERSION} https://github.com/InsightSoftwareConsortium/ITK.git /opt/itk-source \
 && cmake -S /opt/itk-source -B /opt/itk-build -G Ninja \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/opt/itk \
    -DCMAKE_CXX_STANDARD=17 -DBUILD_TESTING=OFF -DBUILD_EXAMPLES=OFF \
 && cmake --build /opt/itk-build --parallel 2 \
 && cmake --install /opt/itk-build \
 && rm -rf /opt/itk-source /opt/itk-build
COPY src /opt/mplus/src
RUN cmake -S /opt/mplus/src -B /opt/mplus/workspace/builds/native -G Ninja \
    -DCMAKE_BUILD_TYPE=Release -DITK_DIR=/opt/itk/lib/cmake/ITK-5.4 \
    -DBUILD_TESTING=OFF -DMPLUS_BUILD_PYTHON=OFF \
 && cmake --build /opt/mplus/workspace/builds/native --target mplus mplus-debug --parallel 2 \
 && cmake --install /opt/mplus/workspace/builds/native --prefix /usr/local
ENTRYPOINT ["mplus"]
CMD ["--help"]
