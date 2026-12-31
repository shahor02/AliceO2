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

/// \file TPCACMatcher.h
/// \brief Matching of the TPC A-side and C-side tracks across the central electrode, and afterburner matching of the
/// remaining single-side tracks to the unused clusters of the other side

#ifndef O2_TPC_AC_MATCHER_H
#define O2_TPC_AC_MATCHER_H

#include <vector>
#include <array>
#include <memory>
#include <cstdint>
#include <gsl/span>
#include "ReconstructionDataFormats/Track.h"
#include "DataFormatsTPC/TrackTPC.h"
#include "DataFormatsTPC/ClusterNative.h"
#include "GlobalTrackingStudy/MergedTPCTrack.h"
#include "GlobalTrackingStudy/TPCClusterSearch.h"

namespace o2::gpu
{
class TPCFastTransformPOD;
class GPUO2InterfaceRefit;
} // namespace o2::gpu

namespace o2::trackstudy
{
struct TPCACMatchParams;

/// The TPC tracks having clusters on one side only (A or C) have an undefined time: they can be shifted (rigidly in Z) within
/// the [time0 - deltaTBwd, time0 + deltaTFwd] window. A particle crossing the central electrode (CE) may be reconstructed as
/// 2 such tracks, one on each side. For the true interaction time t0 both pieces must:
///  - touch the CE with their CE-side edge clusters (up to a few missed or fake edge pad-rows),
///  - have the same tgl and q/pT (propagation invariants in the solenoidal field w/o material),
///  - coincide in Y, snp (and Z, which however is used to define t0) at the CE.
/// For an assumed time t the A-side track moves by +vDrift*(t - time0A) in Z, the C-side one by -vDrift*(t - time0C), so the
/// relative Z shift changes at the rate 2*vDrift and the common time is defined analytically from the Z difference at a common X.
///
/// The processing (per TF) is:
///  0) preparation of the work tracks (single-side tracks only), defining for each one its CE-side edge, the CE-side parameter and
///     the time tTouch when the edge touches the CE; the tracks are bucketed per side and sector of the CE edge, sorted in tTouch;
///  1) A-C matching: for each C-side track the A-side tracks of the same and neighbouring sectors with compatible tTouch are tested:
///     crude cuts, common time t*, edge rows consistency, chi2 of the parameters at the common X (provisional, with the pieces fitted
///     for their own time0);
///  2) the provisional candidates (a few best per C track) are rescored with the pieces refitted for t*, the fake edge clusters
///     (beyond the CE at t*) are identified, the best (in chi2) mutually exclusive pairs are selected;
///  3) the selected pairs are refitted globally (all clusters of both pieces except the fakes) with the time t*;
///  4) afterburner: the remaining single-side tracks are prolonged beyond their CE edge to the other side; the unused clusters of the
///     other side in the same or neighbouring sector compatible with the track for some time t in the allowed range are collected,
///     each cluster defining its own t; a group of clusters with consistent times on (almost) consecutive pad-rows validates the
///     continuation; the time is refined and the clusters are re-collected with a Kalman filter; the mutually exclusive candidates
///     are refitted globally.
/// The output is a vector of MergedTPCTrack with a cluster-refs vector in the format of the standard TPC tracks.
class TPCACMatcher
{
 public:
  using TrackTPC = o2::tpc::TrackTPC;
  using TrackParCov = o2::track::TrackParCov;
  static constexpr int NSectorsSide = 18; ///< sectors per side
  static constexpr int NSectors = 36;
  static constexpr int NRows = 152;

  /// input data of the TF
  struct Input {
    const o2::tpc::ClusterNativeAccess* clusters = nullptr;   ///< TPC clusters
    const o2::gpu::TPCFastTransformPOD* corrMap = nullptr;    ///< TPC transformation with corrections
    gsl::span<const TrackTPC> tracks;                         ///< TPC tracks
    gsl::span<const o2::tpc::TPCClRefElem> clRefs;            ///< TPC tracks cluster references
    gsl::span<const unsigned char> shMap;                     ///< TPC clusters sharing map
    gsl::span<const unsigned int> occMap;                     ///< TPC clusters occupancy map
  };

  /// work copy of a single-side TPC track
  struct WorkTrack {
    TrackParCov parCE;          ///< parameters at the X of the CE-side edge pad-row, in the frame of the CE edge sector, Z for time0
    float time0 = 0.f;          ///< original time0 of the track (TB)
    float tTouch = 0.f;         ///< time (TB) at which the CE-side edge of the track touches the CE (Z = 0)
    float dzdx = 0.f;           ///< dZ/dX of the track at the CE-side edge (in the frame of parCE)
    float tMarginMiss = 0.f;    ///< time (TB) needed to move the track by nRowsMissed pad-rows away from the CE (along the track)
    float tMarginFake = 0.f;    ///< time (TB) needed to move the track by nRowsFake pad-rows beyond the CE (along the track)
    int srcID = -1;             ///< index of the source TPC track
    int matchID = -1;           ///< index of the final merged track using this track, -1 if unused
    int nCl = 0;                ///< number of clusters
    int8_t side = 0;            ///< +1 for A-side, -1 for C-side
    int8_t dirCE = 0;           ///< +1: the CE-side edge is the outer end of the track (CE is reached moving outward in X), -1: inner end
    uint8_t sectorCE = 0;       ///< sector (0-35) of the CE-side edge cluster
    uint8_t rowCE = 0;          ///< pad-row of the CE-side edge cluster
    float timeMargin() const { return tMarginMiss > tMarginFake ? tMarginMiss : tMarginFake; }
  };

  /// refit of the track piece with an imposed time
  struct PieceRefit {
    TrackParCov par;     ///< refitted parameters at the CE-side edge (same X and frame as WorkTrack::parCE), Z for the time tRef
    float tRef = 0.f;    ///< time (TB) imposed in the refit
    int wID = -1;        ///< work track
    int next = -1;       ///< next refit of the same work track (linked list), -1 for the last one
    bool valid = false;  ///< refit succeeded
  };

  /// A-C matching candidate
  struct ACCandidate {
    int aID = -1;             ///< A-side work track
    int cID = -1;             ///< C-side work track
    float tStarProv = 0.f;    ///< common time (TB) estimated with the original pieces
    float chi2Prov = -1.f;    ///< chi2 with the original pieces
    float tStar = 0.f;        ///< common time (TB) estimated with the refitted pieces
    float chi2 = -1.f;        ///< chi2 with the refitted pieces
    float dRowA = 0.f;        ///< distance in pad-rows from the CE crossing to the A-side edge (>0: missed rows, <0: fake rows)
    float dRowC = 0.f;        ///< same for the C-side
    float xCross = 0.f;       ///< X of the CE crossing in the frame of the comparison
    int refitA = -1;          ///< refit of the A-side piece used for the final chi2
    int refitC = -1;          ///< refit of the C-side piece used for the final chi2
    int16_t nFakeA = 0;       ///< number of fake (beyond the CE at tStar) edge clusters of the A-side piece
    int16_t nFakeC = 0;       ///< same for the C-side piece
    int8_t status = 0;        ///< see ACStatus
    int mergedID = -1;        ///< index of the merged track (if the candidate won and survived the global refit)
  };

  /// status of the A-C candidates
  enum ACStatus : int8_t { ACProvisional = 0, // passed the provisional cuts, not yet refitted
                           ACRejRefit,         // refit of one of the pieces failed
                           ACRejCuts,          // rejected by the cuts after the refit of the pieces
                           ACRejFake,          // too many fake edge clusters
                           ACRescored,         // passed all the cuts after the refit of the pieces
                           ACLost,             // lost in the selection of the mutually exclusive pairs
                           ACRejGlobalRefit,   // won the selection but failed in the global refit
                           ACSelected,         // won the selection, global refit pending
                           ACWinner };         // final winner (survived the global refit)

  /// cluster attached by the afterburner
  struct ABCluster {
    uint32_t absIdx = 0; ///< absolute index in ClusterNativeAccess::clustersLinear
    uint8_t sector = 0;
    uint8_t row = 0;
    float t = 0.f;       ///< time (TB) implied by this cluster (in the 1st, wide search)
    float chi2 = 0.f;    ///< chi2 of the attachment (refined search)
  };

  /// afterburner candidate: single-side track + unused clusters of the other side
  struct ABCandidate {
    int wID = -1;                   ///< work track
    float t0 = 0.f;                 ///< assigned time (TB)
    float t0Wide = 0.f;             ///< time (TB) estimated from the 1st, wide search
    float chi2 = 0.f;               ///< sum of the chi2 of the attached clusters
    int nGaps = 0;                  ///< number of empty pad-rows within the run of the attached clusters
    int nFakeOwn = 0;               ///< number of own edge clusters beyond the CE at t0 (removed)
    int mergedID = -1;              ///< index of the merged track, if the candidate won and survived the global refit
    int8_t status = 0;              ///< see ABStatus
    TrackParCov parLast;            ///< parameters after the update with the last (farthest from the CE) attached cluster, Z for t0
    std::vector<ABCluster> clusters; ///< attached clusters, ordered from the CE outwards along the track
  };
  enum ABStatus : int8_t { ABCandidateOK = 0, // passed all cuts
                           ABRejConflict,      // shares clusters with a better candidate
                           ABRejGlobalRefit,   // failed in the global refit
                           ABWinner };         // final winner

  TPCACMatcher();
  ~TPCACMatcher();

  /// must be called once before the processing, after the configurable params are updated
  void init();

  /// process the TF data, bz is the nominal field in kG
  void process(const Input& inp, float bz);

  /// output: merged tracks and their cluster references (same format as for the standard TPC tracks)
  const std::vector<MergedTPCTrack>& getMergedTracks() const { return mMerged; }
  const std::vector<o2::tpc::TPCClRefElem>& getMergedClusterRefs() const { return mMergedRefs; }

  /// debug access to the intermediate data of the last processed TF
  const std::vector<WorkTrack>& getWorkTracks() const { return mWork; }
  const std::vector<ACCandidate>& getACCandidates() const { return mACCands; }
  const std::vector<ABCandidate>& getABCandidates() const { return mABCands; }
  const std::vector<PieceRefit>& getPieceRefits() const { return mRefits; }
  const o2::tpc::TPCClusterSearch& getClusterSearch() const { return mClusSearch; }
  float getVDrift() const { return mVDrift; }

  /// number of the clusters (uint32_t words) needed in the cluster refs buffer for a track with ncl clusters
  static size_t clRefsSize(int ncl) { return ncl + (2 * ncl + 3) / 4; }

 private:
  //--------------------- stage 0
  void prepareWorkTracks();
  bool prepareWorkTrack(int srcID, WorkTrack& w) const;
  //--------------------- stages 1-3: A-C matching
  void findACCandidates();
  void findACCandidatesSector(int sectorC, std::vector<ACCandidate>& cands) const;
  bool compareACPair(const TrackParCov& parA, float tA, const TrackParCov& parC, float tC, const WorkTrack& wA, const WorkTrack& wC, ACCandidate& cand, bool provisional) const;
  void rescoreACCandidates();
  int findOrBookRefit(int wID, float t);
  bool refitPiece(const WorkTrack& w, float t, TrackParCov& par) const;
  int countFakeEdgeClusters(const WorkTrack& w, float t, int& nFakeRows) const;
  int selectACWinners();
  int refitACWinners();
  //--------------------- stage 4: afterburner
  void runAfterBurner();
  /// per-thread scratch containers of the afterburner, to avoid the allocations per track
  struct ABScratch {
    std::vector<uint32_t> found;         ///< output of the cluster search
    std::vector<ABCluster> hits, grp;    ///< compatible clusters of the wide search, group of the clusters with consistent times
    std::vector<TrackParCov> parAfter;   ///< track parameters after the update with each attached cluster
  };
  bool findABCandidate(int wID, ABCandidate& cand, ABScratch& scr) const;
  bool collectABClustersRefined(const WorkTrack& w, float t0, ABCandidate& cand, ABScratch& scr) const;
  bool validateRowPattern(const std::vector<ABCluster>& cls, int dir, int& first, int& last, int& nGaps) const;
  void selectABWinners();
  void refitABWinners();
  //--------------------- utilities
  using ClusterEntry = std::array<uint32_t, 3>; ///< {sector, row, index in row} of the cluster
  bool propagateToRowX(TrackParCov& trc, int row, int& sectorInSide) const;
  int doRefit(o2::gpu::GPUO2InterfaceRefit& refitter, TrackParCov& trc, const o2::dataformats::RangeReference<uint32_t, uint16_t>& ref, float t, float& chi2, bool outward) const;
  bool globalRefit(MergedTPCTrack& trk, const TrackParCov& seedOuter, float t, o2::gpu::GPUO2InterfaceRefit& refitter) const;
  static uint32_t storeClusterRefs(const std::vector<ClusterEntry>& cls, std::vector<o2::tpc::TPCClRefElem>& buff);
  void getClusterRef(int srcID, int i, uint8_t& sector, uint8_t& row, uint32_t& idxInRow) const;
  const o2::tpc::ClusterNative& getCluster(uint8_t sector, uint8_t row, uint32_t idxInRow) const { return mInp.clusters->clusters[sector][row][idxInRow]; }
  uint32_t absIndex(uint8_t sector, uint8_t row, uint32_t idxInRow) const { return mInp.clusters->clusterOffset[sector][row] + idxInRow; }
  float rowsToTime(int nRows, int row, float dzdx) const;
  int nThreads() const;
  void addPieceClusters(const WorkTrack& w, int nSkipCE, std::vector<ClusterEntry>& cls) const;
  void finalizeOutput();
  /// decrement the usage counter of the cluster (the saturated counter is never decremented)
  void releaseCluster(uint32_t absIdx)
  {
    auto& cnt = mClusterUsed[absIdx];
    cnt -= (cnt > 0 && cnt < 255);
  }
  bool xToRow(float x, float& row) const;

  /// merged track before the final compaction
  struct MergedWork {
    MergedTPCTrack trk;     ///< merged track, its cluster ref points to mRefsAC or mRefsAB
    TrackParCov seedOuter;  ///< seed for the global inward refit (at the outermost cluster)
    float tAssigned = 0.f;  ///< time (TB) assigned to the merged track
    int candID = -1;        ///< ID of the ACCandidate or ABCandidate (afterburner track if trk.isAfterBurner())
    bool ok = false;        ///< global refit succeeded
  };

  const TPCACMatchParams* mParams = nullptr;
  Input mInp;
  float mBz = 0.f;            ///< nominal field (kG)
  float mVDrift = 0.f;        ///< drift velocity in cm/TB (from the correction map, for consistency with the cluster transformation)
  float mMaxTimeMargin = 0.f; ///< max over the work tracks of WorkTrack::timeMargin()
  std::unique_ptr<o2::gpu::GPUO2InterfaceRefit> mRefitter;   ///< refitter on the original TPC tracks cluster refs
  std::unique_ptr<o2::gpu::GPUO2InterfaceRefit> mRefitterAC; ///< refitter on the A-C merged tracks cluster refs
  std::unique_ptr<o2::gpu::GPUO2InterfaceRefit> mRefitterAB; ///< refitter on the afterburner merged tracks cluster refs
  o2::tpc::TPCClusterSearch mClusSearch;                              ///< cluster search helper for the afterburner

  std::vector<WorkTrack> mWork;                                              ///< work tracks (single-side TPC tracks)
  std::array<std::array<std::vector<int>, NSectorsSide>, 2> mSectorBuckets;  ///< [A=0,C=1][sector in side]: work tracks sorted in tTouch
  std::vector<ACCandidate> mACCands;                                         ///< A-C candidates
  std::vector<PieceRefit> mRefits;                                           ///< refits of the pieces with imposed times
  std::vector<int> mRefitFirst;                                              ///< 1st refit of each work track, -1 if none
  std::vector<ABCandidate> mABCands;                                         ///< afterburner candidates
  std::vector<uint8_t> mClusterUsed;                                         ///< per absolute cluster index: number of tracks using it (saturated at 255)

  std::vector<MergedWork> mMergedWork;                 ///< merged tracks (A-C and afterburner) before the final compaction
  std::vector<o2::tpc::TPCClRefElem> mRefsAC, mRefsAB; ///< temporary cluster refs buffers of the A-C and afterburner merged tracks
  // final output
  std::vector<MergedTPCTrack> mMerged;
  std::vector<o2::tpc::TPCClRefElem> mMergedRefs;
};

} // namespace o2::trackstudy

#endif
