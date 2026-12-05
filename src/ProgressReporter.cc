#include "ProgressReporter.hh"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <system_error>

std::atomic<long long> ProgressReporter::fCompleted{0};
long long ProgressReporter::fTotal = 0;
long long ProgressReporter::fInterval = 1;
std::filesystem::path ProgressReporter::fPath;
std::mutex ProgressReporter::fMutex;
double ProgressReporter::fIonizingSum = 0.;
double ProgressReporter::fIonizingSquaredSum = 0.;
double ProgressReporter::fNielSum = 0.;
double ProgressReporter::fNielSquaredSum = 0.;

void ProgressReporter::Configure(const std::filesystem::path& path, long long total) {
  {
    std::lock_guard<std::mutex> lock(fMutex);
    fPath = path;
    fTotal = std::max(0LL, total);
    fInterval = std::max(10LL, fTotal / 100);
    fCompleted.store(0);
    fIonizingSum = fIonizingSquaredSum = fNielSum = fNielSquaredSum = 0.;
  }
  Write();
}

void ProgressReporter::MarkEventComplete(double ionizing_MeV, double transport_niel_MeV) {
  std::lock_guard<std::mutex> lock(fMutex);
  const auto completed = fCompleted.fetch_add(1) + 1;
  fIonizingSum += ionizing_MeV;
  fIonizingSquaredSum += ionizing_MeV * ionizing_MeV;
  fNielSum += transport_niel_MeV;
  fNielSquaredSum += transport_niel_MeV * transport_niel_MeV;
  if (completed == fTotal || completed % fInterval == 0) WriteLocked();
}

void ProgressReporter::Write() {
  std::lock_guard<std::mutex> lock(fMutex);
  WriteLocked();
}

void ProgressReporter::WriteLocked() {
  const auto completed = std::min(fCompleted.load(), fTotal);
  const auto relative_error = [completed](double sum, double sumsq) {
    if (completed < 2 || std::abs(sum) < 1e-300) return -1.0;
    const auto n = static_cast<double>(completed);
    const auto variance = std::max(0., (sumsq - sum * sum / n) / (n - 1.));
    return 100. * std::sqrt(variance / n) / std::abs(sum / n);
  };
  const auto temporary = fPath.string() + ".tmp";
  {
    std::ofstream output(temporary, std::ios::trunc);
    if (!output) return;
    output << "{\"completed\":" << completed << ",\"total\":" << fTotal
           << ",\"percent\":" << (fTotal > 0 ? 100.0 * completed / fTotal : 100.0)
           << ",\"tid_relative_error_percent\":" << relative_error(fIonizingSum, fIonizingSquaredSum)
           << ",\"niel_transport_relative_error_percent\":" << relative_error(fNielSum, fNielSquaredSum)
           << "}\n";
  }
  std::error_code error;
  std::filesystem::rename(temporary, fPath, error);
  if (error) {
    std::filesystem::remove(fPath, error);
    std::filesystem::rename(temporary, fPath, error);
  }
}
