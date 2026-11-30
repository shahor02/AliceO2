// Copyright 2019-2026 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file TPCClusterSearch.h
/// \brief Fast CPU search of TPC clusters compatible (after distortion correction) with a query point

#ifndef ALICEO2_TPCCLUSTERSEARCH_H
#define ALICEO2_TPCCLUSTERSEARCH_H

#include <vector>
#include <cstdint>
#include <cstddef>
#include "DataFormatsTPC/ClusterNative.h"

namespace o2::gpu
{
class TPCFastTransformPOD;
}

namespace o2::tpc
{

/// Helper for fast access to the TPC clusters of a given sector / pad-row, compatible with the corrected
/// (Y, Z) +- (dY, dZ) window in the sector frame for the collision at time tColl (in \mus wrt the TF start).
///
/// The query point is mapped to the nominal (uncorrected) coordinates with the inverse correction map
/// (TPCFastTransformPOD::InverseTransformYZtoNominalYZ), and the clusters are searched in the pad/time window
/// (enlarged by the margins) in the time-sorted per-row arrays. Optionally (default), each candidate is
/// transformed forward and the exact |ycorr - Y| <= dY, |zcorr - Z| <= dZ condition is checked.
///
/// Usage:
///   TPCClusterSearch srch;
///   srch.init(clusterNativeAccess, corrMap);   // once per TF, not thread-safe
///   std::vector<uint32_t> found;
///   srch.find(sector, row, tColl, y, z, dy, dz, found); // thread-safe
///   for (auto id : found) { const auto& cl = srch.getCluster(id); ... }
///
/// The returned indices are absolute, i.e. indices in ClusterNativeAccess::clustersLinear.
/// The ClusterNativeAccess and TPCFastTransformPOD objects must outlive the helper (or the next init).
/// Note: the find method is thread-safe as long as the fast-transform debug streamer is not enabled.
class TPCClusterSearch
{
 public:
  struct Settings {
    float marginY = 0.2f; ///< cm, extra pre-selection window on top of dY (covers inverse-map imprecision)
    float marginZ = 0.2f; ///< cm, same for Z
    bool verify = true;   ///< forward-transform each candidate and apply the exact cut on the corrected position
    int nThreads = 1;     ///< number of threads used in init
  };

  void setSettings(const Settings& s) { mSettings = s; }
  const Settings& getSettings() const { return mSettings; }

  /// build the time-sorted index of the clusters, cache the transformation, not thread-safe
  void init(const ClusterNativeAccess& clAcc, const o2::gpu::TPCFastTransformPOD& transform);

  /// find clusters of sector (0-17 : A, 18-35 : C) / row, compatible with corrected y+-dy, z+-dz for the collision at tCollMUS.
  /// Absolute cluster indices are stored in the out vector (cleared unless append is true).
  /// Returns the number of clusters added. Thread-safe.
  size_t find(int sector, int row, float tCollMUS, float y, float z, float dy, float dz, std::vector<uint32_t>& out, bool append = false) const;

  const ClusterNative& getCluster(uint32_t absIdx) const { return mClAcc->clustersLinear[absIdx]; }
  const ClusterNativeAccess* getClusterAccess() const { return mClAcc; }
  const o2::gpu::TPCFastTransformPOD* getTransform() const { return mTransform; }
  bool isInitialized() const { return mClAcc != nullptr; }

 private:
  static constexpr int NSectors = constants::MAXSECTOR;
  static constexpr int NRows = constants::MAXGLOBALPADROW;

  const ClusterNativeAccess* mClAcc = nullptr;
  const o2::gpu::TPCFastTransformPOD* mTransform = nullptr;
  float mVDrift = 0.f;    ///< cm / time bin
  float mInvVDrift = 0.f; ///< time bin / cm
  float mT0 = 0.f;        ///< time bins
  bool mCorrOn = false;   ///< are corrections applied by the transform
  // SoA, sorted by time inside each row; the row layout is that of ClusterNativeAccess::clusterOffset
  std::vector<float> mTime;
  std::vector<float> mPad;
  std::vector<uint32_t> mAbsIdx;
  Settings mSettings;
};

} // namespace o2::tpc

#endif
