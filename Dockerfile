# pmm_uav_planner (RAL 2024, "Real-Time Planning of Minimum-Time Trajectories for Agile UAV Flight")
# Pure C++17 library + example (Eigen, yaml-cpp), Python/matplotlib plotting. No ROS, no GPU.
#
# Build:   docker build --progress=plain -t osrr/ctu-mrs__pmm_uav_planner:demo .
#
# Headless demo (upstream race example + PNG plots + 5-map benchmark vs. paper Tables I/II):
#          docker run --rm --name osrr_pmm -v $PWD/out:/out osrr/ctu-mrs__pmm_uav_planner:demo
#          -> prints "[demo] RESULT: PASS|FAIL"; plots/logs written to /out
#
# Upstream example only (paths are relative to the repo root, ROOT_DIR=/pmm):
#          docker run --rm osrr/ctu-mrs__pmm_uav_planner:demo ./build/main \
#              config/planner/planner_config.yaml config/waypoints/eight.yaml
# Paper-era build (commit 3b247c8) of the same benchmark: /pmm_paper/build/bench (config in /pmm_paper/config)
# Single benchmark run:  ./build/bench <planner.yaml> <waypoints.yaml> equal|ltd|ltd_drag g0|g <out.csv|->
#
# Note: upstream CMakeLists uses -O3 -march=native, so the image is tuned to the build host CPU.
FROM ubuntu:20.04

ENV DEBIAN_FRONTEND=noninteractive MPLBACKEND=Agg
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential cmake libeigen3-dev libyaml-cpp-dev \
        python3 python3-pip python3-yaml git ca-certificates \
    && rm -rf /var/lib/apt/lists/*
# Ubuntu 20.04 matplotlib 3.1 lacks Axes3D(computed_zorder=...) used by scripts/plot_trajectory.py
RUN pip3 install --no-cache-dir "numpy==1.24.4" "matplotlib==3.7.5"

# Paper-era snapshot of the same repository (commit 3b247c8, 2024-09-30, the version the RAL
# tables were produced with) built side by side, to compare with the paper; HEAD has later bugfixes.
ARG PAPER_COMMIT=3b247c8
RUN git clone -q https://github.com/ctu-mrs/pmm_uav_planner.git /pmm_paper \
    && cd /pmm_paper && git checkout -q ${PAPER_COMMIT} && rm -rf .git

WORKDIR /pmm
COPY . /pmm
ARG JOBS=3
RUN mkdir -p build && cd build && cmake -DCMAKE_BUILD_TYPE=Release .. && make -j${JOBS} \
    && g++ -std=c++17 -O3 -march=native -DROOT_DIR=\"/pmm/\" -I/pmm/include -I/usr/include/eigen3 \
           /pmm/docker/bench.cpp -o /pmm/build/bench -L/pmm/build -lPMM_UAV_Planner -lyaml-cpp -lpthread \
    && cd /pmm_paper && mkdir -p build && g++ -std=c++17 -O3 -march=native -DROOT_DIR=\"/pmm_paper/\" \
           -Iinclude -I/usr/include/eigen3 src/common.cpp src/pmm_trajectory.cpp src/pmm_trajectory3d.cpp \
           src/pmm_mg_trajectory3d.cpp /pmm/docker/bench.cpp -o build/bench -lyaml-cpp -lpthread

CMD ["bash", "/pmm/docker/run_demo.sh"]
