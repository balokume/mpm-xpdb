#pragma once
#include "math.hpp"
#include <variant>
#include <vector>

namespace hybrid_sim {

struct PlaneBoundary {
  Vec3 point;
  Vec3 outward_normal;
  double friction{};
  double restitution{};
};

struct BoxBoundary {
  Bounds3 bounds;
  double friction{};
  double restitution{};
};

using StaticBoundary = std::variant<PlaneBoundary, BoxBoundary>;

}


