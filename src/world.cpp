#include "hybrid_sim/world.hpp"
#include "hybrid_sim/errors.hpp"
#include <map>
#include <cmath>
#include <cstring>
#include <algorithm>

namespace hybrid_sim {

struct ParticleEntry { ParticleState state; };

class SimulationWorld::Impl {
 public:
  WorldConfig config_;
  MpmConfig mpm_config_;
  std::map<uint64_t, ParticleEntry> particles_;
  std::vector<GridNodeState> grid_nodes_;
  double time_{0};
  uint64_t step_index_{0};
  uint64_t next_particle_{1};
  uint64_t next_material_{1};

  Impl(const WorldConfig& cfg): config_(cfg) {
    if(!(cfg.substeps>=1)) throw SimulationError(ErrorCode::invalid_argument, "substeps>=1");
  }
  const GridSpec& grid_spec() const { return mpm_config_.grid; }
  GridSpec& grid_spec() { return mpm_config_.grid; }
};

SimulationWorld::SimulationWorld(const WorldConfig& cfg): impl_(std::make_unique<Impl>(cfg)){}
SimulationWorld::SimulationWorld(SimulationWorld&&) noexcept = default;
SimulationWorld& SimulationWorld::operator=(SimulationWorld&&) noexcept = default;
SimulationWorld::~SimulationWorld()=default;
double SimulationWorld::time() const noexcept { return impl_->time_; }
std::uint64_t SimulationWorld::step_index() const noexcept { return impl_->step_index_; }
const WorldConfig& SimulationWorld::config() const noexcept { return impl_->config_; }
ParticleId SimulationWorld::add_particle(const ParticleDesc& desc){
  if(!desc.position.is_finite() || !desc.velocity.is_finite()) throw SimulationError(ErrorCode::invalid_argument, "non-finite");
  if(!(desc.mass>0 && std::isfinite(desc.mass))) throw SimulationError(ErrorCode::invalid_argument, "mass>0");
  if(!(desc.reference_volume>0 && std::isfinite(desc.reference_volume))) throw SimulationError(ErrorCode::invalid_argument, "ref vol");
  if(!desc.deformation_gradient.is_finite() || desc.deformation_gradient.det() <=1e-12) throw SimulationError(ErrorCode::invalid_argument, "bad F");
  uint64_t id=impl_->next_particle_++;
  ParticleState st; st.id=ParticleId{id}; st.position=desc.position; st.velocity=desc.velocity; st.mass=desc.mass; st.reference_volume=desc.reference_volume; st.current_volume=desc.reference_volume*desc.deformation_gradient.det(); st.material=desc.material; st.deformation_gradient=desc.deformation_gradient; st.affine_velocity=Mat3::identity(); st.affine_velocity.value={0,0,0,0,0,0,0,0,0}; st.active=desc.active;
  impl_->particles_[id]=ParticleEntry{st};
  return ParticleId{id};
}
bool SimulationWorld::contains_particle(ParticleId id) const noexcept { return impl_->particles_.find(id.value)!=impl_->particles_.end(); }
ParticleState SimulationWorld::particle_state(ParticleId id) const {
  auto it=impl_->particles_.find(id.value);
  if(it==impl_->particles_.end()) throw SimulationError(ErrorCode::out_of_range, "unknown particle");
  return it->second.state;
}
std::vector<ParticleId> SimulationWorld::particle_ids() const {
  std::vector<ParticleId> out;
  for(auto& [k,v]: impl_->particles_) out.push_back(ParticleId{k});
  return out;
}
void SimulationWorld::set_particle_active(ParticleId id, bool active){
  auto it=impl_->particles_.find(id.value);
  if(it==impl_->particles_.end()) throw SimulationError(ErrorCode::out_of_range, "unknown");
  it->second.state.active=active;
}
void SimulationWorld::set_mpm_config(const MpmConfig& cfg){
  if(!cfg.grid.is_valid()) throw SimulationError(ErrorCode::invalid_argument, "invalid grid");
  if(!(cfg.grid.spacing>0)) throw SimulationError(ErrorCode::invalid_argument, "spacing");
  impl_->mpm_config_=cfg;
}
const MpmConfig& SimulationWorld::mpm_config() const { return impl_->mpm_config_; }
std::vector<GridNodeState> SimulationWorld::active_grid_nodes() const { return {}; }

Snapshot SimulationWorld::snapshot() const {
  Snapshot snap; snap.schema_version=1; snap.time=impl_->time_; snap.step_index=impl_->step_index_;
  std::vector<std::byte> payload;
  auto append_bytes=[&](const void* data, size_t sz){ const std::byte* p=reinterpret_cast<const std::byte*>(data); payload.insert(payload.end(), p, p+sz); };
  auto append_val=[&](auto& val){ append_bytes(&val, sizeof(val)); };
  append_val(impl_->next_particle_);
  append_val(impl_->next_material_);
  append_bytes(&impl_->config_.gravity, sizeof(Vec3));
  append_val(impl_->config_.substeps);
  append_val(impl_->config_.seed);
  append_bytes(&impl_->mpm_config_.grid.bounds.min, sizeof(Vec3));
  append_bytes(&impl_->mpm_config_.grid.bounds.max, sizeof(Vec3));
  append_val(impl_->mpm_config_.grid.spacing);
  append_val(impl_->mpm_config_.grid.resolution);
  size_t pcount=impl_->particles_.size();
  append_val(pcount);
  for(auto& [id, entry]: impl_->particles_){
    auto& st=entry.state;
    uint64_t pid=st.id.value;
    append_val(pid);
    append_bytes(&st.position, sizeof(Vec3));
    append_bytes(&st.velocity, sizeof(Vec3));
    append_val(st.mass);
    append_val(st.reference_volume);
    append_val(st.current_volume);
    uint64_t mid=st.material.value;
    append_val(mid);
    append_bytes(&st.deformation_gradient, sizeof(Mat3));
    append_bytes(&st.affine_velocity, sizeof(Mat3));
    append_val(st.active);
  }
  snap.payload=payload;
  return snap;
}

void SimulationWorld::restore(const Snapshot& snap){
  if(snap.schema_version!=1) throw SimulationError(ErrorCode::invalid_argument, "unknown schema");
  const std::byte* data=snap.payload.data();
  size_t offset=0;
  auto read_bytes=[&](void* out, size_t sz){ if(offset+sz>snap.payload.size()) throw SimulationError(ErrorCode::invalid_argument, "truncated"); std::memcpy(out, data+offset, sz); offset+=sz; };
  auto read_val=[&](auto& out){ read_bytes(&out, sizeof(out)); };
  // Parse into temporaries first for strong guarantee
  uint64_t np,nm; read_val(np); read_val(nm);
  Vec3 grav; read_bytes(&grav, sizeof(Vec3));
  uint32_t substeps; read_val(substeps);
  uint64_t seed; read_val(seed);
  GridSpec gs;
  read_bytes(&gs.bounds.min, sizeof(Vec3));
  read_bytes(&gs.bounds.max, sizeof(Vec3));
  read_val(gs.spacing);
  read_val(gs.resolution);
  size_t pcount; read_val(pcount);
  std::map<uint64_t, ParticleEntry> tmp_particles;
  for(size_t i=0;i<pcount;i++){
    uint64_t pid; read_val(pid);
    ParticleState st; st.id=ParticleId{pid};
    read_bytes(&st.position, sizeof(Vec3));
    read_bytes(&st.velocity, sizeof(Vec3));
    read_val(st.mass); read_val(st.reference_volume); read_val(st.current_volume);
    uint64_t mid; read_val(mid); st.material=MaterialId{mid};
    read_bytes(&st.deformation_gradient, sizeof(Mat3));
    read_bytes(&st.affine_velocity, sizeof(Mat3));
    read_val(st.active);
    tmp_particles[pid]=ParticleEntry{st};
  }
  // All parsed successfully, now commit atomically
  impl_->time_=snap.time;
  impl_->step_index_=snap.step_index;
  impl_->next_particle_=np;
  impl_->next_material_=nm;
  impl_->config_.gravity=grav;
  impl_->config_.substeps=substeps;
  impl_->config_.seed=seed;
  impl_->mpm_config_.grid=gs;
  impl_->particles_=std::move(tmp_particles);
}

StepDiagnostics SimulationWorld::diagnostics() const {
  StepDiagnostics d; d.time=impl_->time_; d.step_index=impl_->step_index_;
  double total_mass=0; Vec3 mom{0,0,0}; double ke=0;
  for(auto& [id, entry]: impl_->particles_){ if(!entry.state.active) continue; total_mass+=entry.state.mass; mom+=entry.state.velocity*entry.state.mass; ke+=0.5*entry.state.mass*entry.state.velocity.norm2(); }
  d.total_mass=total_mass; d.linear_momentum=mom; d.kinetic_energy=ke;
  return d;
}

}

