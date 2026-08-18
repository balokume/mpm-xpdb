# mpm-xpdb

Base repository for MPM + XPBD soft-body tasks, created from `lmma-long-horizon/mpm-core` oracle (Step 4 - Integrated Deterministic Simulation Loop).

This repo contains the full Task 1 `hybrid_sim` static library that is the foundation for future XPBD extensions.

## Contents (oracle from mpm-core Step 4)

- `include/hybrid_sim/` — public headers (math, ids, errors, diagnostics, snapshot, world, particle, grid, material, boundary, mpm)
- `src/` — implementation (math, errors, grid, material, snapshot, world)
- `CMakeLists.txt` — CMake 3.25+, target `hybrid_sim` with ALIAS `hybrid_sim::hybrid_sim`, C++20 via `target_compile_features(PUBLIC cxx_std_20)`, must build Debug and Release.

## Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -G Ninja
cmake --build build
# Debug
cmake -S . -B build-debug -DCMAKE_BUILD_TYPE=Debug -G Ninja
cmake --build build-debug
```

## Origin

Copied from `/data/repos/lmma-long-horizon/mpm-core` oracle solution (`steps/4_integrated_simulation/solution/solve.sh` at commit with Box per-face restitution fix Option 1).

Pinned behaviors from audit:
- Material force: `sigma = (1/J) P F^T` with anisotropic `anisotropy_weight` in [1,2.5]
- Particle-level Box: per violated face clamp to [min, max-1e-9) with restitution/friction per face (inward normals), sequential
- Snapshot strong exception guarantee, schema_version==1
- Material-free invariant: active particle without material skips F/current_volume update (same prominence as inactive)
- Debug + Release build, exported target `hybrid_sim::hybrid_sim` consumable via add_subdirectory

## Future tasks

This repo is intended as base under https://github.com/balokume/mpm-xpdb for building Task 2 (XPBD constraints) on top.

## Remote

Intended GitHub: https://github.com/balokume/mpm-xpdb
