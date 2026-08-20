#pragma once
#include "math.hpp"
#include "ids.hpp"
#include "diagnostics.hpp"
#include "snapshot.hpp"
#include "particle.hpp"
#include "grid.hpp"
#include <vector>
#include <memory>

namespace hybrid_sim {

struct WorldConfig {
  Vec3 gravity{0.0, -9.81, 0.0};
  std::uint32_t substeps{1};
  std::uint64_t seed{0};
};

struct MpmConfig {
  GridSpec grid;
};

class SimulationWorld {
 public:
  explicit SimulationWorld(const WorldConfig& config);
  SimulationWorld(SimulationWorld&&) noexcept;
  SimulationWorld& operator=(SimulationWorld&&) noexcept;
  SimulationWorld(const SimulationWorld&) = delete;
  SimulationWorld& operator=(const SimulationWorld&) = delete;
  ~SimulationWorld();

  double time() const noexcept;
  std::uint64_t step_index() const noexcept;
  const WorldConfig& config() const noexcept;

  ParticleId add_particle(const ParticleDesc&);
  bool contains_particle(ParticleId) const noexcept;
  ParticleState particle_state(ParticleId) const;
  std::vector<ParticleId> particle_ids() const;
  void set_particle_active(ParticleId, bool);

  void set_mpm_config(const MpmConfig& config);
  const MpmConfig& mpm_config() const;
  std::vector<GridNodeState> active_grid_nodes() const;

  Snapshot snapshot() const;
  void restore(const Snapshot& snapshot);
  StepDiagnostics diagnostics() const;

 private:
  class Impl;
  std::unique_ptr<Impl> impl_;
};

}

