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

/// \file TPCACMatchParams.h
/// \brief Configurable parameters of the TPC A-side / C-side track matching (TPCACMatcher)

#ifndef O2_TPC_AC_MATCH_PARAMS_H
#define O2_TPC_AC_MATCH_PARAMS_H

#include "CommonUtils/ConfigurableParam.h"
#include "CommonUtils/ConfigurableParamHelper.h"

namespace o2::trackstudy
{
/// Parameters of the matching of the single-side TPC tracks across the central electrode (CE).
/// Unless stated otherwise, the times are in TPC time bins (TB, 8 BCs), distances in cm.
/// Can be modified with --configKeyValues "tpcacmatch.<name>=<value>;..."
struct TPCACMatchParams : o2::conf::ConfigurableParamHelper<TPCACMatchParams> {
  // ---------------- selection of the tracks to consider
  int minTrackClusters = 10; ///< min number of clusters of the single-side TPC track to be considered
  float maxSnp = 0.85f;      ///< max |snp| allowed in the propagations

  // ---------------- margins on the CE edge clusters (used both by the A-C matching and by the afterburner)
  int nRowsMissed = 3;          ///< max number of pad-rows between the CE edge cluster and the CE where the clusters may have been missed
  int nRowsFake = 3;            ///< max number of pad-rows of (fake) edge clusters which may lie beyond the CE for the new time0
  float timeMarginTB = 1.f;     ///< extra tolerance (TB) added to the allowed time windows of the tracks
  float fakeZTolerance = 0.3f;  ///< cluster is declared to be beyond the CE (fake) if side*Z < -fakeZTolerance at the new time0
  float minAbsDZDX = 1.e-3f;    ///< min |dZ/dX| of the track at the CE: tracks parallel to the CE do not constrain the time

  // ---------------- A-C track to track matching
  float maxDTgl = 0.05f;              ///< crude cut on |tgl_A - tgl_C|
  float maxDQ2Pt = 0.5f;              ///< crude cut on |q/pT_A - q/pT_C|
  float maxDY = 3.f;                  ///< crude cut on |Y_A - Y_C| at the common X
  float maxDSnp = 0.1f;               ///< crude cut on |snp_A - snp_C| at the common X
  float maxChi2ACProvisional = 100.f; ///< cut on the chi2 of the pair before the refit of the pieces with the pair time
  float maxChi2AC = 30.f;             ///< cut on the chi2 of the pair after the refit of the pieces with the pair time
  int maxCandPerTrack = 3;            ///< max number of provisional candidates kept per C-side track (only these are refitted)
  float minDTRefitTB = 0.3f;          ///< refits of the same track for times closer than this are shared
  float maxChi2NDFMerged = 10.f;      ///< max chi2/NDF of the global refit of the merged track (NDF = 2*Ncl - 5)

  // ---------------- afterburner: track to clusters of other side
  bool runAfterBurner = true;     ///< run the afterburner matching unmatched tracks to unused clusters of the other side
  int minNClAB = 5;               ///< min number of other-side clusters needed to validate the continuation
  int maxNGapsAB = 1;             ///< max number of single empty pad-rows within the run of the other-side clusters
  int minFilledAroundGap = 3;     ///< min number of filled pad-rows on each side of an empty pad-row
  int maxRowsScanAB = 40;         ///< max number of pad-rows to scan beyond the CE edge cluster
  int maxConsecMissAB = 2;        ///< stop the refined cluster collection after this number of consecutive empty pad-rows
  float nSigmaYAB = 5.f;          ///< Y window of the cluster search in units of the predicted track + cluster error
  float nSigmaZAB = 5.f;          ///< extra Z window of the cluster search in units of the predicted track + cluster error
  float minDYAB = 0.3f;           ///< min half-width of the Y window of the cluster search
  float minDZAB = 0.3f;           ///< min extra half-width of the Z window of the cluster search
  float maxDTGroupAB = 2.f;       ///< max spread (TB) of the times implied by the clusters to be grouped as one continuation
  float clErrY2AB = 0.015f;       ///< squared Y error assigned to the clusters in the afterburner Kalman update (cm^2)
  float clErrZ2AB = 0.025f;       ///< squared Z error assigned to the clusters in the afterburner Kalman update (cm^2)
  float maxChi2ClAB = 16.f;       ///< max chi2 of the cluster attachment in the afterburner Kalman update
  float maxChi2PerClAB = 6.f;     ///< max average chi2 per attached cluster of the afterburner candidate

  // ---------------- technical
  int nThreads = 1;   ///< number of OpenMP threads
  int verbosity = 0;  ///< verbosity level
  bool useGPUModelRefit = true; ///< use RefitTrackAsGPU (true) or RefitTrackAsTrackParCov (false) for the refits

  O2ParamDef(TPCACMatchParams, "tpcacmatch");
};
} // namespace o2::trackstudy

#endif
