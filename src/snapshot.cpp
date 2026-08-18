#include "hybrid_sim/snapshot.hpp"
namespace hybrid_sim {
void write_snapshot(const Snapshot& snapshot, std::ostream& output){
  output.write(reinterpret_cast<const char*>(&snapshot.schema_version), sizeof(snapshot.schema_version));
  output.write(reinterpret_cast<const char*>(&snapshot.time), sizeof(snapshot.time));
  output.write(reinterpret_cast<const char*>(&snapshot.step_index), sizeof(snapshot.step_index));
  uint64_t sz = snapshot.payload.size();
  output.write(reinterpret_cast<const char*>(&sz), sizeof(sz));
  if(sz>0) output.write(reinterpret_cast<const char*>(snapshot.payload.data()), sz);
}
Snapshot read_snapshot(std::istream& input){
  Snapshot s;
  input.read(reinterpret_cast<char*>(&s.schema_version), sizeof(s.schema_version));
  input.read(reinterpret_cast<char*>(&s.time), sizeof(s.time));
  input.read(reinterpret_cast<char*>(&s.step_index), sizeof(s.step_index));
  uint64_t sz;
  input.read(reinterpret_cast<char*>(&sz), sizeof(sz));
  s.payload.resize(sz);
  if(sz>0) input.read(reinterpret_cast<char*>(s.payload.data()), sz);
  return s;
}
}


