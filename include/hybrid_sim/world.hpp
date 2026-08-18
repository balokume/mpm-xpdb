#pragma once
#include "math.hpp"
#include "ids.hpp"
#include "diagnostics.hpp"
#include "snapshot.hpp"
#include "particle.hpp"
#include "grid.hpp"
#include "boundary.hpp"
#include "mpm.hpp"
#include "material.hpp"
#include <vector>
#include <memory>

namespace hybrid_sim {

struct WorldConfig {
  Vec3 gravity{0.0, -9.81, 0.0};
  std::uint32_t substeps{1};
  std::uint64_t seed{0};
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

  MaterialId add_material(std::unique_ptr<MaterialModel> material);
  bool contains_material(MaterialId id) const noexcept;

  ParticleId add_particle(const ParticleDesc& particle);
  bool contains_particle(ParticleId id) const noexcept;
  ParticleState particle_state(ParticleId id) const;
  std::vector<ParticleId> particle_ids() const;
  void set_particle_active(ParticleId id, bool active);

  void set_mpm_config(const MpmConfig& config);
  const MpmConfig& mpm_config() const;
  void set_static_boundaries(const std::vector<StaticBoundary>& boundaries);
  const std::vector<StaticBoundary>& static_boundaries() const;
  std::vector<GridNodeState> active_grid_nodes() const;

  StepDiagnostics step(double dt);
  std::vector<StepDiagnostics> simulate(double dt, std::size_t step_count);
  Snapshot snapshot() const;
  void restore(const Snapshot& snapshot);
  StepDiagnostics diagnostics() const;

 private:
  class Impl;
  std::unique_ptr<Impl> impl_;
};

}


