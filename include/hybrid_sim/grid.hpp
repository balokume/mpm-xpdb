#pragma once
#include "math.hpp"
#include <array>
#include <vector>

namespace hybrid_sim {

struct GridSpec {
  Bounds3 bounds;
  double spacing{};
  std::array<std::size_t,3> resolution{};
  bool is_valid() const noexcept;
};

struct GridNodeState {
  std::array<std::size_t,3> index{};
  double mass{};
  Vec3 momentum{};
  Vec3 velocity{};
  Vec3 force{};
  bool active{};
};

}


