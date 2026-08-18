#pragma once
#include "ids.hpp"
#include <vector>
#include <cstdint>
#include <iostream>

namespace hybrid_sim {
struct Snapshot {
  std::uint32_t schema_version{1};
  double time{};
  std::uint64_t step_index{};
  std::vector<std::byte> payload;
};

enum class EventKind {
  contact_started,
  contact_ended,
  damage_threshold_crossed,
  fracture_created,
  representation_transitioned,
  debris_created,
  entity_deactivated
};

struct EventRecord {
  EventId id;
  EventKind kind;
  double time{};
  std::uint64_t step_index{};
  std::vector<std::uint64_t> entity_ids;
};

void write_snapshot(const Snapshot& snapshot, std::ostream& output);
Snapshot read_snapshot(std::istream& input);
}


