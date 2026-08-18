#pragma once
#include "grid.hpp"
#include "math.hpp"
#include <cstdint>

namespace hybrid_sim {
enum class TransferScheme { apic };

struct MpmConfig {
  GridSpec grid;
  TransferScheme transfer{TransferScheme::apic};
  std::uint32_t grid_iterations{1};
  Vec3 anisotropy_weight{1.0,1.0,1.0};
};
}


