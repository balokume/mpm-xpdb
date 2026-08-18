#pragma once
#include <cstdint>
#include <compare>

namespace hybrid_sim {
template<class Tag>
struct Id {
  std::uint64_t value{};
  auto operator<=>(const Id&) const = default;
  bool operator==(const Id&) const = default;
  explicit operator bool() const noexcept { return value != 0; }
};
struct ParticleTag{}; struct MaterialTag{}; struct ConstraintTag{}; struct RigidBodyTag{}; struct FragmentTag{}; struct DebrisTag{}; struct EventTag{};
using ParticleId = Id<ParticleTag>;
using MaterialId = Id<MaterialTag>;
using ConstraintId = Id<ConstraintTag>;
using RigidBodyId = Id<RigidBodyTag>;
using FragmentId = Id<FragmentTag>;
using DebrisId = Id<DebrisTag>;
using EventId = Id<EventTag>;
}


