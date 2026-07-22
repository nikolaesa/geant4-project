#include "ProgressReporter.hh"

#include <algorithm>
#include <fstream>
#include <system_error>

std::atomic<long long> ProgressReporter::fCompleted{0};
long long ProgressReporter::fTotal = 0;
long long ProgressReporter::fInterval = 1;
std::filesystem::path ProgressReporter::fPath;
std::mutex ProgressReporter::fMutex;

void ProgressReporter::Configure(const std::filesystem::path& path, long long total) {
  {
    std::lock_guard<std::mutex> lock(fMutex);
    fPath = path;
    fTotal = std::max(0LL, total);
    fInterval = std::max(10LL, fTotal / 100);
    fCompleted.store(0);
  }
  Write();
}

void ProgressReporter::MarkEventComplete() {
  const auto completed = fCompleted.fetch_add(1) + 1;
  if (completed == fTotal || completed % fInterval == 0) Write();
}

void ProgressReporter::Write() {
  std::lock_guard<std::mutex> lock(fMutex);
  const auto completed = std::min(fCompleted.load(), fTotal);
  const auto temporary = fPath.string() + ".tmp";
  {
    std::ofstream output(temporary, std::ios::trunc);
    if (!output) return;
    output << "{\"completed\":" << completed << ",\"total\":" << fTotal
           << ",\"percent\":" << (fTotal > 0 ? 100.0 * completed / fTotal : 100.0)
           << "}\n";
  }
  std::error_code error;
  std::filesystem::rename(temporary, fPath, error);
  if (error) {
    std::filesystem::remove(fPath, error);
    std::filesystem::rename(temporary, fPath, error);
  }
}
