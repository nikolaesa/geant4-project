#pragma once

#include <atomic>
#include <filesystem>
#include <mutex>

// A small atomic status file lets the local browser show actual completed
// events without changing the particle transport or its scoring.
class ProgressReporter final {
public:
  static void Configure(const std::filesystem::path& path, long long total);
  // Running relative errors are deliberately a stack-wide preliminary
  // estimate. Final layer-wise errors are produced by RadiationRun after the
  // Geant4 merge; this keeps the progress file lightweight and transparent.
  static void MarkEventComplete(double ionizing_MeV, double transport_niel_MeV);

private:
  static void Write();
  static void WriteLocked();
  static std::atomic<long long> fCompleted;
  static long long fTotal;
  static long long fInterval;
  static std::filesystem::path fPath;
  static std::mutex fMutex;
  static double fIonizingSum;
  static double fIonizingSquaredSum;
  static double fNielSum;
  static double fNielSquaredSum;
};
