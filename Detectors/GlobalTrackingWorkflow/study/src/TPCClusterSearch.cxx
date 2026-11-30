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

/// \file TPCClusterSearch.cxx
/// \brief Fast CPU search of TPC clusters compatible (after distortion correction) with a query point

#include "GlobalTrackingStudy/TPCClusterSearch.h"
#include "TPCFastTransformPOD.h"
#include "CommonConstants/LHCConstants.h"
#include "Framework/Logger.h"
#include <algorithm>
#include <numeric>
#include <cmath>
#ifdef WITH_OPENMP
#include <omp.h>
#endif

using namespace o2::tpc;

void TPCClusterSearch::init(const ClusterNativeAccess& clAcc, const o2::gpu::TPCFastTransformPOD& transform)
{
  mClAcc = &clAcc;
  mTransform = &transform;
  mVDrift = transform.getVDrift();
  mInvVDrift = mVDrift > 0.f ? 1.f / mVDrift : 0.f;
  mT0 = transform.getT0();
  mCorrOn = const_cast<o2::gpu::TPCFastTransformPOD&>(transform).isCorrectionApplied(); // getter is not declared const
  if (mVDrift <= 0.f) {
    LOGP(error, "TPCClusterSearch: non-positive VDrift {} in the TPC transform", mVDrift);
  }

  const size_t ntot = clAcc.nClustersTotal;
  mTime.resize(ntot);
  mPad.resize(ntot);
  mAbsIdx.resize(ntot);

  int nThreads = mSettings.nThreads;
#ifndef WITH_OPENMP
  if (nThreads > 1) {
    LOGP(warn, "TPCClusterSearch: no OpenMP, using 1 thread");
  }
  nThreads = 1;
#endif
  (void)nThreads;
  const ClusterNative* clLin = clAcc.clustersLinear;
#ifdef WITH_OPENMP
#pragma omp parallel num_threads(nThreads)
#endif
  {
    std::vector<uint32_t> idx; // per-thread scratch
#ifdef WITH_OPENMP
#pragma omp for schedule(dynamic)
#endif
    for (int isr = 0; isr < NSectors * NRows; isr++) {
      const int is = isr / NRows, ir = isr % NRows;
      const uint32_t off = clAcc.clusterOffset[is][ir], ncl = clAcc.nClusters[is][ir];
      if (!ncl) {
        continue;
      }
      idx.resize(ncl);
      std::iota(idx.begin(), idx.end(), off);
      std::sort(idx.begin(), idx.end(), [clLin](uint32_t a, uint32_t b) {
        const auto ta = clLin[a].getTimePacked(), tb = clLin[b].getTimePacked();
        return ta != tb ? ta < tb : clLin[a].padPacked < clLin[b].padPacked;
      });
      for (uint32_t i = 0; i < ncl; i++) {
        const auto& cl = clLin[idx[i]];
        mTime[off + i] = cl.getTime();
        mPad[off + i] = cl.getPad();
        mAbsIdx[off + i] = idx[i];
      }
    }
  }
}

size_t TPCClusterSearch::find(int sector, int row, float tCollMUS, float y, float z, float dy, float dz, std::vector<uint32_t>& out, bool append) const
{
  if (!append) {
    out.clear();
  }
  if (!mClAcc || sector < 0 || sector >= NSectors || row < 0 || row >= NRows) {
    return 0;
  }
  const uint32_t off = mClAcc->clusterOffset[sector][row], ncl = mClAcc->nClusters[sector][row];
  if (!ncl) {
    return 0;
  }
  using Geo = o2::gpu::TPCFastTransformGeoPOD;
  const float vtb = tCollMUS * float(1. / (8 * o2::constants::lhc::LHCBunchSpacingMUS)); // collision time in time bins

  // corrected -> nominal (uncorrected) query position
  float yN = y, zN = z;
  if (mCorrOn) {
    mTransform->InverseTransformYZtoNominalYZ(sector, row, y, z, yN, zN);
  }
  const float wy = std::abs(dy) + mSettings.marginY, wz = std::abs(dz) + mSettings.marginZ;
  const float invPadW = 1.f / Geo::getRowInfoPadWidth(row), padC = 0.5f * Geo::getRowInfoMaxPad(row), zL = Geo::getTPCzLength();

  float padMin, padMax, lMin, lMax;
  if (sector < Geo::getNumberOfSectorsA()) { // A-side: pad ~ y, drift length = L - z
    padMin = (yN - wy) * invPadW + padC;
    padMax = (yN + wy) * invPadW + padC;
    lMin = zL - (zN + wz);
    lMax = zL - (zN - wz);
  } else { // C-side: pads are mirrored, drift length = L + z
    padMin = -(yN + wy) * invPadW + padC;
    padMax = -(yN - wy) * invPadW + padC;
    lMin = zL + (zN - wz);
    lMax = zL + (zN + wz);
  }
  const float tShift = mT0 + vtb;
  const float tMin = tShift + lMin * mInvVDrift, tMax = tShift + lMax * mInvVDrift;

  const float* times = mTime.data() + off;
  const float* pads = mPad.data() + off;
  const uint32_t* ids = mAbsIdx.data() + off;
  const size_t nIni = out.size();
  for (uint32_t i = std::lower_bound(times, times + ncl, tMin) - times; i < ncl && times[i] <= tMax; i++) {
    const float pad = pads[i];
    if (pad < padMin || pad > padMax) {
      continue;
    }
    if (mSettings.verify) {
      float xc, yc, zc;
      mTransform->Transform(sector, row, pad, times[i], xc, yc, zc, vtb);
      if (std::abs(yc - y) > dy || std::abs(zc - z) > dz) {
        continue;
      }
    }
    out.push_back(ids[i]);
  }
  return out.size() - nIni;
}
