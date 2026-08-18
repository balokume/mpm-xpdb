#pragma once
#include "math.hpp"
#include <cstddef>
namespace hybrid_sim {
struct StepDiagnostics {
  double time{};
  std::uint64_t step_index{};
  double total_mass{};
  Vec3 linear_momentum{};
  double kinetic_energy{};
  double elastic_energy{};
  double dissipated_energy{};
  std::size_t active_contacts{};
  std::size_t active_fragments{};
  std::size_t active_debris{};
};
}


