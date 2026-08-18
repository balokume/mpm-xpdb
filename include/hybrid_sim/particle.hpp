#pragma once
#include "math.hpp"
#include "ids.hpp"

namespace hybrid_sim {

struct ParticleDesc {
  Vec3 position;
  Vec3 velocity{};
  double mass{};
  double reference_volume{};
  MaterialId material{};
  Mat3 deformation_gradient{Mat3::identity()};
  bool active{true};
};

struct ParticleState {
  ParticleId id;
  Vec3 position;
  Vec3 velocity;
  double mass{};
  double reference_volume{};
  double current_volume{};
  MaterialId material;
  Mat3 deformation_gradient;
  Mat3 affine_velocity;
  bool active{};
};

}


