#pragma once
#include "math.hpp"
#include "ids.hpp"
#include <memory>

namespace hybrid_sim {

struct MaterialSample {
  Mat3 deformation_gradient;
  double reference_volume{};
  double current_volume{};
};

class MaterialModel {
 public:
  virtual ~MaterialModel() = default;
  virtual Mat3 first_piola(const MaterialSample& sample) const = 0;
  virtual double energy_density(const MaterialSample& sample) const = 0;
  virtual std::unique_ptr<MaterialModel> clone() const = 0;
};

struct ElasticMaterialParameters {
  double youngs_modulus{};
  double poisson_ratio{};
};

class ElasticMaterial final : public MaterialModel {
 public:
  explicit ElasticMaterial(const ElasticMaterialParameters& params);
  Mat3 first_piola(const MaterialSample& sample) const override;
  double energy_density(const MaterialSample& sample) const override;
  std::unique_ptr<MaterialModel> clone() const override;
  ElasticMaterialParameters parameters() const noexcept { return params_; }
 private:
  ElasticMaterialParameters params_;
  double mu_{}, lam_{};
  Mat3 closest_rotation(const Mat3& F) const;
};

std::pair<double,double> lame_parameters(double youngs, double poisson);

}

