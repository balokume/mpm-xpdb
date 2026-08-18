#include "hybrid_sim/world.hpp"
#include "hybrid_sim/errors.hpp"
#include "hybrid_sim/particle.hpp"
#include "hybrid_sim/grid.hpp"
#include "hybrid_sim/material.hpp"
#include "hybrid_sim/boundary.hpp"
#include "hybrid_sim/mpm.hpp"
#include "hybrid_sim/diagnostics.hpp"
#include "hybrid_sim/snapshot.hpp"
#include <map>
#include <cmath>
#include <cstring>
#include <algorithm>
#include <variant>

namespace hybrid_sim {

static double bspline(double x){
  double ax = std::abs(x);
  if(ax < 0.5) return 0.75 - ax*ax;
  if(ax < 1.5) { double t = 1.5 - ax; return 0.5*t*t; }
  return 0.0;
}
static double bspline_deriv(double x){
  double ax = std::abs(x);
  double sign = (x>=0?1:-1);
  if(ax < 0.5) return -2*x;
  if(ax < 1.5){ double t = 1.5 - ax; return -t * sign; }
  return 0.0;
}

struct ParticleEntry { ParticleState state; };

class SimulationWorld::Impl {
 public:
  WorldConfig config_;
  MpmConfig mpm_config_;
  std::vector<StaticBoundary> boundaries_;
  std::map<uint64_t, ParticleEntry> particles_;
  std::map<uint64_t, std::unique_ptr<MaterialModel>> materials_;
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

  Vec3 node_position(const std::array<std::size_t,3>& idx) const {
    const auto& gs = grid_spec();
    return {
      gs.bounds.min.x + (idx[0]+0.5)*gs.spacing,
      gs.bounds.min.y + (idx[1]+0.5)*gs.spacing,
      gs.bounds.min.z + (idx[2]+0.5)*gs.spacing
    };
  }

  size_t flatten(const std::array<std::size_t,3>& idx) const {
    auto res = grid_spec().resolution;
    return (idx[2]*res[1] + idx[1])*res[0] + idx[0];
  }

  void clear_grid(){
    grid_nodes_.clear();
    auto res = grid_spec().resolution;
    if(res[0]==0 || res[1]==0 || res[2]==0) return;
    size_t total = res[0]*res[1]*res[2];
    grid_nodes_.resize(total);
    for(size_t k=0;k<res[2];k++) for(size_t j=0;j<res[1];j++) for(size_t i=0;i<res[0];i++){
      std::array<std::size_t,3> idx{i,j,k};
      size_t flat = flatten(idx);
      auto& node = grid_nodes_[flat];
      node.index = idx;
      node.mass = 0;
      node.momentum = {0,0,0};
      node.velocity = {0,0,0};
      node.force = {0,0,0};
      node.active = false;
    }
  }

  void p2g(){
    clear_grid();
    if(grid_nodes_.empty()) return;
    const auto& gs = grid_spec();
    Vec3 aw = mpm_config_.anisotropy_weight;
    for(auto& [pid, entry] : particles_){
      if(!entry.state.active) continue;
      Vec3 xp = entry.state.position;
      Vec3 vp = entry.state.velocity;
      Mat3 Cp = entry.state.affine_velocity;
      double mp = entry.state.mass;
      int ic = int(std::floor((xp.x - gs.bounds.min.x)/gs.spacing));
      int jc = int(std::floor((xp.y - gs.bounds.min.y)/gs.spacing));
      int kc = int(std::floor((xp.z - gs.bounds.min.z)/gs.spacing));
      struct NodeW { std::array<std::size_t,3> idx; double raw; Vec3 grad_raw; };
      std::vector<NodeW> neigh;
      double sum_raw=0;
      for(int dk=-1; dk<=1; ++dk) for(int dj=-1; dj<=1; ++dj) for(int di=-1; di<=1; ++di){
        int ii = ic+di, jj=jc+dj, kk=kc+dk;
        if(ii<0 || jj<0 || kk<0) continue;
        if((size_t)ii>=gs.resolution[0] || (size_t)jj>=gs.resolution[1] || (size_t)kk>=gs.resolution[2]) continue;
        std::array<std::size_t,3> nidx{(size_t)ii,(size_t)jj,(size_t)kk};
        Vec3 xn = node_position(nidx);
        double dcx = (xp.x - xn.x)/gs.spacing;
        double dcy = (xp.y - xn.y)/gs.spacing;
        double dcz = (xp.z - xn.z)/gs.spacing;
        double wx = bspline(dcx * aw.x);
        double wy = bspline(dcy * aw.y);
        double wz = bspline(dcz * aw.z);
        double raw = wx*wy*wz;
        if(raw==0) continue;
        double dwx = bspline_deriv(dcx * aw.x) * aw.x / gs.spacing;
        double dwy = bspline_deriv(dcy * aw.y) / gs.spacing * aw.y;
        double dwz = bspline_deriv(dcz * aw.z) * aw.z / gs.spacing;
        Vec3 grad_raw{dwx*wy*wz, wx*dwy*wz, wx*wy*dwz};
        neigh.push_back({nidx, raw, grad_raw});
        sum_raw += raw;
      }
      if(sum_raw < 1e-12) continue;
      for(auto& nw: neigh){
        double w_norm = nw.raw / sum_raw;
        size_t flat = flatten(nw.idx);
        auto& node = grid_nodes_[flat];
        node.mass += mp * w_norm;
        Vec3 dx = node_position(nw.idx) - xp;
        Vec3 affine_contrib = Cp * dx;
        Vec3 vp_total = vp + affine_contrib;
        node.momentum += vp_total * (mp * w_norm);
        node.active = true;
      }
    }
  }

  void material_force(){
    if(grid_nodes_.empty()) return;
    const auto& gs = grid_spec();
    Vec3 aw = mpm_config_.anisotropy_weight;
    for(auto& [pid, entry] : particles_){
      if(!entry.state.active) continue;
      auto it = materials_.find(entry.state.material.value);
      if(it==materials_.end()) continue;
      Mat3 F = entry.state.deformation_gradient;
      double J = F.det();
      if(J <= 1e-12) throw SimulationError(ErrorCode::numerical_failure, "singular F in force");
      MaterialSample sample{F, entry.state.reference_volume, J*entry.state.reference_volume};
      Mat3 P = it->second->first_piola(sample);
      double cur_vol = J * entry.state.reference_volume;
      Mat3 sigma = P * F.transpose() * (1.0/J);
      Vec3 xp = entry.state.position;
      int ic = int(std::floor((xp.x - gs.bounds.min.x)/gs.spacing));
      int jc = int(std::floor((xp.y - gs.bounds.min.y)/gs.spacing));
      int kc = int(std::floor((xp.z - gs.bounds.min.z)/gs.spacing));
      struct NodeW { std::array<std::size_t,3> idx; double raw; Vec3 grad_raw; Vec3 grad_norm; double w_norm; };
      std::vector<NodeW> neigh;
      double sum_raw=0; Vec3 sum_grad_raw{0,0,0};
      for(int dk=-1; dk<=1; ++dk) for(int dj=-1; dj<=1; ++dj) for(int di=-1; di<=1; ++di){
        int ii = ic+di, jj=jc+dj, kk=kc+dk;
        if(ii<0 || jj<0 || kk<0) continue;
        if((size_t)ii>=gs.resolution[0] || (size_t)jj>=gs.resolution[1] || (size_t)kk>=gs.resolution[2]) continue;
        std::array<std::size_t,3> nidx{(size_t)ii,(size_t)jj,(size_t)kk};
        Vec3 xn = node_position(nidx);
        double dcx = (xp.x - xn.x)/gs.spacing;
        double dcy = (xp.y - xn.y)/gs.spacing;
        double dcz = (xp.z - xn.z)/gs.spacing;
        double wx = bspline(dcx * aw.x);
        double wy = bspline(dcy * aw.y);
        double wz = bspline(dcz * aw.z);
        double raw = wx*wy*wz;
        if(raw==0) continue;
        double dwx = bspline_deriv(dcx * aw.x) * aw.x / gs.spacing;
        double dwy = bspline_deriv(dcy * aw.y) * aw.y / gs.spacing;
        double dwz = bspline_deriv(dcz * aw.z) * aw.z / gs.spacing;
        Vec3 grad_raw{dwx*wy*wz, wx*dwy*wz, wx*wy*dwz};
        neigh.push_back({nidx, raw, grad_raw, {0,0,0}, 0});
        sum_raw += raw;
        sum_grad_raw += grad_raw;
      }
      if(sum_raw < 1e-12) continue;
      for(auto& nw: neigh){
        double w_norm = nw.raw / sum_raw;
        nw.w_norm = w_norm;
        Vec3 grad_norm = (nw.grad_raw * sum_raw - nw.raw * sum_grad_raw) / (sum_raw*sum_raw);
        nw.grad_norm = grad_norm;
      }
      for(auto& nw: neigh){
        size_t flat = flatten(nw.idx);
        auto& node = grid_nodes_[flat];
        Vec3 f_contrib = sigma * nw.grad_norm;
        f_contrib = f_contrib * (-cur_vol);
        node.force += f_contrib;
      }
    }
  }

  void grid_update(double dt_sub){
    for(uint32_t iter=0; iter<mpm_config_.grid_iterations; ++iter){
      for(auto& node: grid_nodes_){
        if(node.mass < 1e-12) continue;
        Vec3 v = node.momentum / node.mass;
        Vec3 accel = config_.gravity + node.force / node.mass;
        v += accel * dt_sub;
        Vec3 xn = node_position(node.index);
        for(auto& bvar: boundaries_){
          if(std::holds_alternative<PlaneBoundary>(bvar)){
            auto& pb = std::get<PlaneBoundary>(bvar);
            Vec3 n = pb.outward_normal; double len=n.norm(); if(len<1e-12) continue; n=n/len;
            double sd = (xn - pb.point).dot(n);
            if(sd < 0){
              double vn = v.dot(n);
              Vec3 vt = v - n*vn;
              if(vn < 0){
                double vn2 = -pb.restitution * vn;
                Vec3 vt2 = vt * (1.0 - pb.friction);
                v = vt2 + n*vn2;
              }
            }
          } else if(std::holds_alternative<BoxBoundary>(bvar)){
            auto& bb = std::get<BoxBoundary>(bvar);
            int most_axis=-1; double most_dist=-1; bool most_is_min=false;
            for(int axis=0; axis<3; ++axis){
              double minv = (axis==0?bb.bounds.min.x:(axis==1?bb.bounds.min.y:bb.bounds.min.z));
              double maxv = (axis==0?bb.bounds.max.x:(axis==1?bb.bounds.max.y:bb.bounds.max.z));
              double coord = (axis==0?xn.x:(axis==1?xn.y:xn.z));
              double dist=-1; bool is_min=false;
              if(coord < minv){ dist = minv - coord; is_min=true; }
              else if(coord >= maxv){ dist = coord - maxv; is_min=false; }
              if(dist > most_dist){ most_dist=dist; most_axis=axis; most_is_min=is_min; }
            }
            if(most_axis!=-1){
              Vec3 n{0,0,0};
              if(most_axis==0) n.x = (most_is_min ? -1 : 1);
              if(most_axis==1) n.y = (most_is_min ? -1 : 1);
              if(most_axis==2) n.z = (most_is_min ? -1 : 1);
              double vn = v.dot(n);
              Vec3 vt = v - n*vn;
              if(vn < 0){
                double vn2 = -bb.restitution * vn;
                Vec3 vt2 = vt * (1.0 - bb.friction);
                v = vt2 + n*vn2;
              }
            }
          }
        }
        node.velocity = v;
      }
    }
  }

  void g2p_and_update(double dt_sub){
    const auto& gs = grid_spec();
    Vec3 aw = mpm_config_.anisotropy_weight;
    for(auto& [pid, entry] : particles_){
      if(!entry.state.active) continue;
      Vec3 xp = entry.state.position;
      int ic = int(std::floor((xp.x - gs.bounds.min.x)/gs.spacing));
      int jc = int(std::floor((xp.y - gs.bounds.min.y)/gs.spacing));
      int kc = int(std::floor((xp.z - gs.bounds.min.z)/gs.spacing));
      struct NodeW { std::array<std::size_t,3> idx; double raw; };
      std::vector<NodeW> neigh; double sum_raw=0;
      for(int dk=-1; dk<=1; ++dk) for(int dj=-1; dj<=1; ++dj) for(int di=-1; di<=1; ++di){
        int ii = ic+di, jj=jc+dj, kk=kc+dk;
        if(ii<0 || jj<0 || kk<0) continue;
        if((size_t)ii>=gs.resolution[0] || (size_t)jj>=gs.resolution[1] || (size_t)kk>=gs.resolution[2]) continue;
        std::array<std::size_t,3> nidx{(size_t)ii,(size_t)jj,(size_t)kk};
        Vec3 xn = node_position(nidx);
        double dcx = (xp.x - xn.x)/gs.spacing;
        double dcy = (xp.y - xn.y)/gs.spacing;
        double dcz = (xp.z - xn.z)/gs.spacing;
        double wx = bspline(dcx * aw.x);
        double wy = bspline(dcy * aw.y);
        double wz = bspline(dcz * aw.z);
        double raw = wx*wy*wz;
        if(raw==0) continue;
        neigh.push_back({nidx, raw});
        sum_raw += raw;
      }
      if(sum_raw < 1e-12) continue;
      Vec3 v_new{0,0,0};
      Mat3 C_new; C_new.value = {0,0,0,0,0,0,0,0,0};
      for(auto& nw: neigh){
        double w_norm = nw.raw / sum_raw;
        size_t flat = flatten(nw.idx);
        auto& node = grid_nodes_[flat];
        v_new += node.velocity * w_norm;
        Vec3 xn = node_position(nw.idx);
        Vec3 dx = xn - xp;
        double factor = w_norm * 4.0 / (gs.spacing*gs.spacing);
        C_new(0,0) += node.velocity.x * dx.x * factor;
        C_new(0,1) += node.velocity.x * dx.y * factor;
        C_new(0,2) += node.velocity.x * dx.z * factor;
        C_new(1,0) += node.velocity.y * dx.x * factor;
        C_new(1,1) += node.velocity.y * dx.y * factor;
        C_new(1,2) += node.velocity.y * dx.z * factor;
        C_new(2,0) += node.velocity.z * dx.x * factor;
        C_new(2,1) += node.velocity.z * dx.y * factor;
        C_new(2,2) += node.velocity.z * dx.z * factor;
      }
      entry.state.velocity = v_new;
      entry.state.affine_velocity = C_new;
      auto mat_it = materials_.find(entry.state.material.value);
      if(mat_it != materials_.end()){
        Mat3 I = Mat3::identity();
        Mat3 F_old = entry.state.deformation_gradient;
        Mat3 F_new = (I + C_new * dt_sub) * F_old;
        double J = F_new.det();
        if(J <= 1e-12) throw SimulationError(ErrorCode::numerical_failure, "singular F_new");
        entry.state.deformation_gradient = F_new;
        entry.state.current_volume = J * entry.state.reference_volume;
      }
      entry.state.position = entry.state.position + v_new * dt_sub;
      for(auto& bvar: boundaries_){
        if(std::holds_alternative<PlaneBoundary>(bvar)){
          auto& pb = std::get<PlaneBoundary>(bvar);
          Vec3 n = pb.outward_normal; double len=n.norm(); if(len<1e-12) continue; n=n/len;
          double sd = (entry.state.position - pb.point).dot(n);
          if(sd < 0){
            entry.state.position = entry.state.position - n*sd;
            double vn = entry.state.velocity.dot(n);
            if(vn < 0){
              Vec3 vt = entry.state.velocity - n*vn;
              double vn2 = -pb.restitution * vn;
              Vec3 vt2 = vt * (1.0 - pb.friction);
              entry.state.velocity = vt2 + n*vn2;
            }
          }
        } else if(std::holds_alternative<BoxBoundary>(bvar)){
          auto& bb = std::get<BoxBoundary>(bvar);
          Vec3 p = entry.state.position;
          Vec3 v = entry.state.velocity;
          struct FaceInfo { int axis; bool is_min; };
          std::vector<FaceInfo> violated;
          if(p.x < bb.bounds.min.x) violated.push_back({0,true});
          if(p.y < bb.bounds.min.y) violated.push_back({1,true});
          if(p.z < bb.bounds.min.z) violated.push_back({2,true});
          if(p.x >= bb.bounds.max.x) violated.push_back({0,false});
          if(p.y >= bb.bounds.max.y) violated.push_back({1,false});
          if(p.z >= bb.bounds.max.z) violated.push_back({2,false});
          if(!violated.empty()){
            if(p.x < bb.bounds.min.x) p.x = bb.bounds.min.x;
            if(p.y < bb.bounds.min.y) p.y = bb.bounds.min.y;
            if(p.z < bb.bounds.min.z) p.z = bb.bounds.min.z;
            if(p.x >= bb.bounds.max.x) p.x = bb.bounds.max.x - 1e-9;
            if(p.y >= bb.bounds.max.y) p.y = bb.bounds.max.y - 1e-9;
            if(p.z >= bb.bounds.max.z) p.z = bb.bounds.max.z - 1e-9;
            for(auto& fi : violated){
              Vec3 n{0,0,0};
              if(fi.axis==0) n.x = fi.is_min ? 1 : -1;
              if(fi.axis==1) n.y = fi.is_min ? 1 : -1;
              if(fi.axis==2) n.z = fi.is_min ? 1 : -1;
              double vn = v.dot(n);
              if(vn < 0){
                Vec3 vt = v - n*vn;
                double vn2 = -bb.restitution * vn;
                Vec3 vt2 = vt * (1.0 - bb.friction);
                v = vt2 + n*vn2;
              }
            }
            entry.state.position = p;
            entry.state.velocity = v;
          }
        }
      }
    }
  }
};

SimulationWorld::SimulationWorld(const WorldConfig& cfg): impl_(std::make_unique<Impl>(cfg)){}
SimulationWorld::SimulationWorld(SimulationWorld&&) noexcept = default;
SimulationWorld& SimulationWorld::operator=(SimulationWorld&&) noexcept = default;
SimulationWorld::~SimulationWorld()=default;

double SimulationWorld::time() const noexcept { return impl_->time_; }
std::uint64_t SimulationWorld::step_index() const noexcept { return impl_->step_index_; }
const WorldConfig& SimulationWorld::config() const noexcept { return impl_->config_; }

MaterialId SimulationWorld::add_material(std::unique_ptr<MaterialModel> mat){
  if(!mat) throw SimulationError(ErrorCode::invalid_argument, "null material");
  uint64_t id = impl_->next_material_++;
  impl_->materials_[id] = std::move(mat);
  return MaterialId{id};
}
bool SimulationWorld::contains_material(MaterialId id) const noexcept {
  return impl_->materials_.find(id.value) != impl_->materials_.end();
}
ParticleId SimulationWorld::add_particle(const ParticleDesc& desc){
  if(!desc.position.is_finite() || !desc.velocity.is_finite()) throw SimulationError(ErrorCode::invalid_argument, "non-finite pos/vel");
  if(!(desc.mass>0 && std::isfinite(desc.mass))) throw SimulationError(ErrorCode::invalid_argument, "mass must be >0 finite");
  if(!(desc.reference_volume>0 && std::isfinite(desc.reference_volume))) throw SimulationError(ErrorCode::invalid_argument, "ref vol >0");
  if(!desc.deformation_gradient.is_finite() || desc.deformation_gradient.det() <= 1e-12) throw SimulationError(ErrorCode::invalid_argument, "bad F");
  uint64_t id = impl_->next_particle_++;
  ParticleState st;
  st.id = ParticleId{id};
  st.position = desc.position;
  st.velocity = desc.velocity;
  st.mass = desc.mass;
  st.reference_volume = desc.reference_volume;
  st.current_volume = desc.reference_volume * desc.deformation_gradient.det();
  st.material = desc.material;
  st.deformation_gradient = desc.deformation_gradient;
  st.affine_velocity = Mat3::identity(); st.affine_velocity.value = {0,0,0,0,0,0,0,0,0};
  st.active = desc.active;
  impl_->particles_[id] = ParticleEntry{st};
  return ParticleId{id};
}
bool SimulationWorld::contains_particle(ParticleId id) const noexcept {
  return impl_->particles_.find(id.value) != impl_->particles_.end();
}
ParticleState SimulationWorld::particle_state(ParticleId id) const {
  auto it = impl_->particles_.find(id.value);
  if(it==impl_->particles_.end()) throw SimulationError(ErrorCode::out_of_range, "unknown particle");
  return it->second.state;
}
std::vector<ParticleId> SimulationWorld::particle_ids() const {
  std::vector<ParticleId> out;
  for(auto& [k,v] : impl_->particles_) out.push_back(ParticleId{k});
  return out;
}
void SimulationWorld::set_particle_active(ParticleId id, bool active){
  auto it = impl_->particles_.find(id.value);
  if(it==impl_->particles_.end()) throw SimulationError(ErrorCode::out_of_range, "unknown particle");
  it->second.state.active = active;
}
void SimulationWorld::set_mpm_config(const MpmConfig& cfg){
  if(!cfg.grid.is_valid()) throw SimulationError(ErrorCode::invalid_argument, "invalid grid spec");
  if(!(cfg.anisotropy_weight.x>=1.0 && cfg.anisotropy_weight.x<=2.5 && cfg.anisotropy_weight.y>=1.0 && cfg.anisotropy_weight.y<=2.5 && cfg.anisotropy_weight.z>=1.0 && cfg.anisotropy_weight.z<=2.5)){
    throw SimulationError(ErrorCode::invalid_argument, "anisotropy_weight must be in [1,2.5]");
  }
  if(cfg.grid_iterations <1) throw SimulationError(ErrorCode::invalid_argument, "grid_iterations>=1");
  if(!(cfg.grid.spacing>0)) throw SimulationError(ErrorCode::invalid_argument, "spacing>0");
  impl_->mpm_config_ = cfg;
}
const MpmConfig& SimulationWorld::mpm_config() const { return impl_->mpm_config_; }
void SimulationWorld::set_static_boundaries(const std::vector<StaticBoundary>& b){
  for(auto& bv: b){
    if(std::holds_alternative<PlaneBoundary>(bv)){
      auto& pb = std::get<PlaneBoundary>(bv);
      if(!pb.point.is_finite() || !pb.outward_normal.is_finite()) throw SimulationError(ErrorCode::invalid_argument, "plane non-finite");
      if(pb.outward_normal.norm() < 1e-12) throw SimulationError(ErrorCode::invalid_argument, "zero normal");
      if(pb.friction<0 || pb.friction>1 || pb.restitution<0 || pb.restitution>1) throw SimulationError(ErrorCode::invalid_argument, "friction/restitution [0,1]");
    } else {
      auto& bb = std::get<BoxBoundary>(bv);
      if(!bb.bounds.is_valid()) throw SimulationError(ErrorCode::invalid_argument, "box bounds invalid");
      if(bb.friction<0 || bb.friction>1 || bb.restitution<0 || bb.restitution>1) throw SimulationError(ErrorCode::invalid_argument, "friction/restitution [0,1]");
    }
  }
  impl_->boundaries_ = b;
}
const std::vector<StaticBoundary>& SimulationWorld::static_boundaries() const { return impl_->boundaries_; }
std::vector<GridNodeState> SimulationWorld::active_grid_nodes() const {
  std::vector<GridNodeState> out;
  for(auto& n: impl_->grid_nodes_) if(n.active) out.push_back(n);
  std::sort(out.begin(), out.end(), [](auto& a, auto& b){
    if(a.index[0]!=b.index[0]) return a.index[0]<b.index[0];
    if(a.index[1]!=b.index[1]) return a.index[1]<b.index[1];
    return a.index[2]<b.index[2];
  });
  return out;
}
StepDiagnostics SimulationWorld::step(double dt){
  if(!(dt>0 && std::isfinite(dt))) throw SimulationError(ErrorCode::invalid_argument, "dt>0 finite");
  auto backup_particles = impl_->particles_;
  auto backup_time = impl_->time_;
  auto backup_step = impl_->step_index_;
  auto backup_grid = impl_->grid_nodes_;
  try{
    double dt_sub = dt / impl_->config_.substeps;
    for(uint32_t s=0; s<impl_->config_.substeps; ++s){
      impl_->p2g();
      impl_->material_force();
      impl_->grid_update(dt_sub);
      impl_->g2p_and_update(dt_sub);
    }
    impl_->time_ += dt;
    impl_->step_index_ += 1;
    return diagnostics();
  } catch(...){
    impl_->particles_ = backup_particles;
    impl_->time_ = backup_time;
    impl_->step_index_ = backup_step;
    impl_->grid_nodes_ = backup_grid;
    throw;
  }
}
std::vector<StepDiagnostics> SimulationWorld::simulate(double dt, std::size_t count){
  std::vector<StepDiagnostics> out;
  for(size_t i=0;i<count;i++) out.push_back(step(dt));
  return out;
}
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
  int transfer = static_cast<int>(impl_->mpm_config_.transfer);
  append_val(transfer);
  append_val(impl_->mpm_config_.grid_iterations);
  append_bytes(&impl_->mpm_config_.anisotropy_weight, sizeof(Vec3));
  size_t bcount=impl_->boundaries_.size();
  append_val(bcount);
  for(auto& bvar: impl_->boundaries_){
    int idx=bvar.index(); append_val(idx);
    if(std::holds_alternative<PlaneBoundary>(bvar)){
      auto& pb=std::get<PlaneBoundary>(bvar);
      append_bytes(&pb.point, sizeof(Vec3));
      append_bytes(&pb.outward_normal, sizeof(Vec3));
      append_val(pb.friction); append_val(pb.restitution);
    } else {
      auto& bb=std::get<BoxBoundary>(bvar);
      append_bytes(&bb.bounds.min, sizeof(Vec3));
      append_bytes(&bb.bounds.max, sizeof(Vec3));
      append_val(bb.friction); append_val(bb.restitution);
    }
  }
  size_t pcount=impl_->particles_.size();
  append_val(pcount);
  for(auto& [id, entry]: impl_->particles_){
    auto& st=entry.state;
    uint64_t pid=st.id.value;
    append_val(pid);
    append_bytes(&st.position, sizeof(Vec3));
    append_bytes(&st.velocity, sizeof(Vec3));
    append_val(st.mass); append_val(st.reference_volume); append_val(st.current_volume);
    uint64_t mid=st.material.value; append_val(mid);
    append_bytes(&st.deformation_gradient, sizeof(Mat3));
    append_bytes(&st.affine_velocity, sizeof(Mat3));
    append_val(st.active);
  }
  size_t mcount=impl_->materials_.size();
  append_val(mcount);
  for(auto& [mid, mat]: impl_->materials_){
    uint64_t id=mid; append_val(id);
    double youngs=1000, poisson=0.3;
    if(auto* el = dynamic_cast<ElasticMaterial*>(mat.get())){
      auto params = el->parameters();
      youngs=params.youngs_modulus; poisson=params.poisson_ratio;
    }
    append_val(youngs); append_val(poisson);
  }
  snap.payload=payload;
  return snap;
}
void SimulationWorld::restore(const Snapshot& snap){
  if(snap.schema_version!=1) throw SimulationError(ErrorCode::invalid_argument, "unknown schema");
  const std::byte* data=snap.payload.data(); size_t offset=0;
  auto read_bytes=[&](void* out, size_t sz){ if(offset+sz>snap.payload.size()) throw SimulationError(ErrorCode::invalid_argument, "truncated"); std::memcpy(out, data+offset, sz); offset+=sz; };
  auto read_val=[&](auto& out){ read_bytes(&out, sizeof(out)); };
  uint64_t np,nm; read_val(np); read_val(nm);
  Vec3 grav; read_bytes(&grav, sizeof(Vec3));
  uint32_t substeps; read_val(substeps);
  uint64_t seed; read_val(seed);
  GridSpec gs;
  read_bytes(&gs.bounds.min, sizeof(Vec3));
  read_bytes(&gs.bounds.max, sizeof(Vec3));
  read_val(gs.spacing); read_val(gs.resolution);
  int transfer; read_val(transfer);
  uint32_t grid_iter; read_val(grid_iter);
  Vec3 aw; read_bytes(&aw, sizeof(Vec3));
  size_t bcount; read_val(bcount);
  std::vector<StaticBoundary> tmp_boundaries;
  for(size_t i=0;i<bcount;i++){ int idx; read_val(idx); if(idx==0){ PlaneBoundary pb; read_bytes(&pb.point,sizeof(Vec3)); read_bytes(&pb.outward_normal,sizeof(Vec3)); read_val(pb.friction); read_val(pb.restitution); tmp_boundaries.push_back(pb); } else { BoxBoundary bb; read_bytes(&bb.bounds.min,sizeof(Vec3)); read_bytes(&bb.bounds.max,sizeof(Vec3)); read_val(bb.friction); read_val(bb.restitution); tmp_boundaries.push_back(bb); } }
  size_t pcount; read_val(pcount);
  std::map<uint64_t, ParticleEntry> tmp_particles;
  for(size_t i=0;i<pcount;i++){ uint64_t pid; read_val(pid); ParticleState st; st.id=ParticleId{pid}; read_bytes(&st.position,sizeof(Vec3)); read_bytes(&st.velocity,sizeof(Vec3)); read_val(st.mass); read_val(st.reference_volume); read_val(st.current_volume); uint64_t mid; read_val(mid); st.material=MaterialId{mid}; read_bytes(&st.deformation_gradient,sizeof(Mat3)); read_bytes(&st.affine_velocity,sizeof(Mat3)); read_val(st.active); tmp_particles[pid]=ParticleEntry{st}; }
  size_t mcount; read_val(mcount);
  std::map<uint64_t, std::unique_ptr<MaterialModel>> tmp_materials;
  for(size_t i=0;i<mcount;i++){ uint64_t mid; read_val(mid); double youngs, poisson; read_val(youngs); read_val(poisson); try{ ElasticMaterialParameters params{youngs, poisson}; tmp_materials[mid]=std::make_unique<ElasticMaterial>(params); } catch(...){} }
  // commit atomically
  impl_->time_=snap.time; impl_->step_index_=snap.step_index;
  impl_->next_particle_=np; impl_->next_material_=nm;
  impl_->config_.gravity=grav; impl_->config_.substeps=substeps; impl_->config_.seed=seed;
  impl_->mpm_config_.transfer=static_cast<TransferScheme>(transfer);
  impl_->mpm_config_.grid_iterations=grid_iter;
  impl_->mpm_config_.anisotropy_weight=aw;
  impl_->mpm_config_.grid=gs;
  impl_->boundaries_=std::move(tmp_boundaries);
  impl_->particles_=std::move(tmp_particles);
  impl_->materials_=std::move(tmp_materials);
}
StepDiagnostics SimulationWorld::diagnostics() const {
  StepDiagnostics d;
  d.time = impl_->time_;
  d.step_index = impl_->step_index_;
  double total_mass=0;
  Vec3 mom{0,0,0};
  double ke=0, ee=0;
  for(auto& [id, entry] : impl_->particles_){
    if(!entry.state.active) continue;
    total_mass += entry.state.mass;
    mom += entry.state.velocity * entry.state.mass;
    ke += 0.5 * entry.state.mass * entry.state.velocity.norm2();
    auto it = impl_->materials_.find(entry.state.material.value);
    if(it != impl_->materials_.end()){
      MaterialSample sample{entry.state.deformation_gradient, entry.state.reference_volume, entry.state.current_volume};
      try{ ee += it->second->energy_density(sample) * entry.state.reference_volume; } catch(...){}
    }
  }
  d.total_mass = total_mass;
  d.linear_momentum = mom;
  d.kinetic_energy = ke;
  d.elastic_energy = ee;
  d.dissipated_energy = 0;
  d.active_contacts = 0;
  d.active_fragments = 0;
  d.active_debris = 0;
  return d;
}

}


