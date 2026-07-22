#pragma once

#include <atomic>
#include <filesystem>
#include <mutex>

// A small atomic status file lets the local browser show actual completed
// events without changing the particle transport or its scoring.
class ProgressReporter final {
public:
  static void Configure(const std::filesystem::path& path, long long total);
  static void MarkEventComplete();

private:
  static void Write();
  static std::atomic<long long> fCompleted;
  static long long fTotal;
  static long long fInterval;
  static std::filesystem::path fPath;
  static std::mutex fMutex;
};
