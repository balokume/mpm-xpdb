#pragma once
#include <stdexcept>
#include <string>

namespace hybrid_sim {
enum class ErrorCode {
  invalid_argument,
  out_of_range,
  invalid_state,
  numerical_failure,
  capacity_exceeded,
  unsupported_operation
};

class SimulationError : public std::runtime_error {
 public:
  SimulationError(ErrorCode code, std::string message) : std::runtime_error(message), code_(code), msg_(message) {}
  ErrorCode code() const noexcept { return code_; }
 private:
  ErrorCode code_;
  std::string msg_;
};
}


