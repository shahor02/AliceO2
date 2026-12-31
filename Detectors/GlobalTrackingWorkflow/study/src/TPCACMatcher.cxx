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

/// \file TPCACMatcher.cxx
/// \brief Matching of the TPC A-side and C-side tracks across the central electrode + afterburner to the other-side clusters
///
/// Conventions used throughout this file (see also the /tpctracks skill and the class description in the header):
///  - times are in TPC time bins (TB = 8 BCs) counted from the TF start, as the TrackTPC::getTime0;
///    the TPCClusterSearch interface uses \mus, converted with TB2MUS;
///  - side = +1 for A (sectors 0-17, Z > 0), -1 for C (sectors 18-35, Z < 0);
///  - for an assumed interaction time t the track (or any cluster) of side s fitted (transformed) for time t' moves rigidly in Z by
///    s * vDrift * (t - t'): later interaction time = shorter drift = farther from the CE;
///  - the clusters of the TrackTPC are ordered from the outermost (index 0) to the innermost (index N-1) one; the inward refit
///    processes them in this order, therefore the clusters of the merged tracks are stored in the same order;
///  - the CE-side edge of a single-side track is the first or the last cluster, whichever has the larger time (longer drift);
///    dirCE = +1 if it is the outer end (i.e. the CE is reached moving outward in X from the edge), -1 if it is the inner end.
///    The two pieces of a track crossing the CE have opposite dirCE.

#include "GlobalTrackingStudy/TPCACMatcher.h"
#include "GlobalTrackingStudy/TPCACMatchParams.h"
#include "GPUO2InterfaceRefit.h"
#include "GPUTPCGeometry.h"
#include "TPCFastTransformPOD.h"
#include "DetectorsBase/Propagator.h"
#include "MathUtils/Utils.h"
#include "CommonConstants/LHCConstants.h"
#include "Framework/Logger.h"
#include <algorithm>
#include <numeric>
#include <cmath>
#ifdef WITH_OPENMP
#include <omp.h>
#endif

using namespace o2::trackstudy;

namespace
{
using GTPCGeom = o2::gpu::GPUTPCGeometry;
using MatCorrType = o2::base::Propagator::MatCorrType;
constexpr float TB2MUS = 8 * o2::constants::lhc::LHCBunchSpacingMUS; ///< TPC time bin in \mus
constexpr float TgHalfSector = 0.17632698f;                          ///< tan(10 deg)
constexpr float MaxStep = 2.f;                                       ///< max step for the propagations in the TPC
constexpr float MinDeltaTCE = 0.1f;                                  ///< min DeltaTFwd/Bwd of the merged track, as in GPUTPCGMO2Output
constexpr int MaxACSelectionIterations = 5; ///< max number of the iterations of the A-C pairs selection + global refit
constexpr float NoRefX = 1000.f; ///< refitter reference X > 500 means: leave the refit result at the last cluster (as in TrackTPC), see MatchTOF
inline float sectorAlpha(int sector) { return o2::math_utils::sector2Angle(sector % TPCACMatcher::NSectorsSide); }
inline int threadID()
{
#ifdef WITH_OPENMP
  return omp_get_thread_num();
#else
  return 0;
#endif
}
} // namespace

//______________________________________________
TPCACMatcher::TPCACMatcher() = default;

//______________________________________________
TPCACMatcher::~TPCACMatcher() = default;

//______________________________________________
void TPCACMatcher::init()
{
  mParams = &TPCACMatchParams::Instance();
  mParams->printKeyValues();
}

//______________________________________________
int TPCACMatcher::nThreads() const
{
#ifdef WITH_OPENMP
  return std::max(1, mParams->nThreads);
#else
  return 1;
#endif
}

//______________________________________________
void TPCACMatcher::process(const Input& inp, float bz)
{
  ///< process the data of single TF: A-C matching, then afterburner, then the output compaction
  if (!mParams) {
    LOGP(fatal, "TPCACMatcher::init() was not called");
  }
  mInp = inp;
  mBz = bz;
  mVDrift = inp.corrMap->getVDrift(); // cm/TB, the same as used by the cluster transformation
  mWork.clear();
  for (auto& sideB : mSectorBuckets) {
    for (auto& b : sideB) {
      b.clear();
    }
  }
  mACCands.clear();
  mRefits.clear();
  mRefitFirst.clear();
  mABCands.clear();
  mMergedWork.clear();
  mRefsAC.clear();
  mRefsAB.clear();
  mMerged.clear();
  mMergedRefs.clear();
  mRefitterAC.reset();
  mRefitterAB.reset();
  if (inp.tracks.empty()) {
    return;
  }
  // refitter on the cluster refs of the original TPC tracks, used for the refits of the pieces with imposed time
  mRefitter = std::make_unique<o2::gpu::GPUO2InterfaceRefit>(inp.clusters, inp.corrMap, bz, inp.clRefs.data(), 0, inp.shMap.data(), inp.occMap.data(),
                                                             inp.occMap.size(), nullptr, o2::base::Propagator::Instance());
  mRefitter->setTrackReferenceX(NoRefX);
  prepareWorkTracks();
  findACCandidates();
  rescoreACCandidates();
  // The selection is done before the (expensive) global refit. If some selected pairs fail in the global refit, their tracks are freed
  // and the selection is repeated among the remaining candidates (including those which lost against the failed pairs).
  for (int iter = 0; iter < MaxACSelectionIterations; iter++) {
    if (!selectACWinners() || !refitACWinners()) {
      break; // nothing new was selected or no selected pair failed in the global refit
    }
  }
  if (mParams->runAfterBurner) {
    runAfterBurner();
  }
  finalizeOutput();
}

//______________________________________________
void TPCACMatcher::getClusterRef(int srcID, int i, uint8_t& sector, uint8_t& row, uint32_t& idxInRow) const
{
  mInp.tracks[srcID].getClusterReference(mInp.clRefs, i, sector, row, idxInRow);
}

//______________________________________________
bool TPCACMatcher::xToRow(float x, float& row) const
{
  ///< convert X to the (fractional) pad-row; false if X is beyond half of the pad height from the 1st or last pad-row
  ///< (GPUTPCGeometry::X2Row clamps to the [0, NRows-1] range, which would hide such cases)
  if (x < GTPCGeom::Row2X(0) - 0.5f * GTPCGeom::PadHeight(0) || x > GTPCGeom::Row2X(NRows - 1) + 0.5f * GTPCGeom::PadHeight(NRows - 1)) {
    return false;
  }
  row = GTPCGeom::X2Row(x);
  return true;
}

//______________________________________________
float TPCACMatcher::rowsToTime(int nRows, int row, float dzdx) const
{
  ///< time (TB) needed to move the track along Z by the Z extent of nRows pad-rows (of the height of the given row)
  return nRows * GTPCGeom::PadHeight(row) * std::abs(dzdx) / mVDrift;
}

//______________________________________________
int TPCACMatcher::doRefit(o2::gpu::GPUO2InterfaceRefit& refitter, TrackParCov& trc, const o2::dataformats::RangeReference<uint32_t, uint16_t>& ref,
                          float t, float& chi2, bool outward) const
{
  ///< refit the clusters referred by ref (in the buffer of the refitter) with the time t (TB), resetting the covariance of the seed trc
  chi2 = 0.f;
  return mParams->useGPUModelRefit ? refitter.RefitTrackAsGPU(trc, ref, t, &chi2, outward, true) : refitter.RefitTrackAsTrackParCov(trc, ref, t, &chi2, outward, true);
}

//______________________________________________
bool TPCACMatcher::propagateToRowX(TrackParCov& trc, int row, int& sectorInSide) const
{
  ///< propagate the track to the X of the pad-row in the frame of the sector sectorInSide (0-17), switching to the neighbouring
  ///< sector if the track leaves the current one; sectorInSide is updated accordingly
  float x = GTPCGeom::Row2X(row);
  auto prop = o2::base::Propagator::Instance();
  for (int attempt = 0; attempt < 3; attempt++) {
    if (!prop->PropagateToXBxByBz(trc, x, mParams->maxSnp, MaxStep, MatCorrType::USEMatCorrNONE)) {
      return false;
    }
    if (std::abs(trc.getY()) <= x * TgHalfSector) {
      return true;
    }
    // the track left the sector: y > 0 corresponds to larger phi, i.e. the next sector
    int newSector = trc.getY() > 0 ? (sectorInSide + 1) % NSectorsSide : (sectorInSide + NSectorsSide - 1) % NSectorsSide;
    if (!trc.rotate(sectorAlpha(newSector))) {
      return false;
    }
    sectorInSide = newSector;
  }
  return false;
}

//______________________________________________
uint32_t TPCACMatcher::storeClusterRefs(const std::vector<ClusterEntry>& cls, std::vector<o2::tpc::TPCClRefElem>& buff)
{
  ///< store the clusters in the buff in the layout of the TPC tracks cluster refs (see TrackTPC::getClusterReference):
  ///< N uint32_t in-row indices, then N uint8_t sectors, then N uint8_t rows. Return the 1st entry.
  uint32_t first = buff.size();
  int n = cls.size();
  buff.resize(first + clRefsSize(n), 0);
  uint32_t* idxArr = buff.data() + first;
  uint8_t* secArr = reinterpret_cast<uint8_t*>(idxArr + n);
  uint8_t* rowArr = secArr + n;
  for (int i = 0; i < n; i++) {
    secArr[i] = cls[i][0];
    rowArr[i] = cls[i][1];
    idxArr[i] = cls[i][2];
  }
  return first;
}

//______________________________________________
void TPCACMatcher::addPieceClusters(const WorkTrack& w, int nSkipCE, std::vector<ClusterEntry>& cls) const
{
  ///< add to cls the clusters of the work track in their original (outer -> inner) order, skipping nSkipCE clusters at its CE-side end
  int ifirst = w.dirCE > 0 ? nSkipCE : 0, ilast = w.dirCE > 0 ? w.nCl : w.nCl - nSkipCE;
  for (int i = ifirst; i < ilast; i++) {
    uint8_t sector, row;
    uint32_t idx;
    getClusterRef(w.srcID, i, sector, row, idx);
    cls.push_back({sector, row, idx});
  }
}

//______________________________________________
int TPCACMatcher::countFakeEdgeClusters(const WorkTrack& w, float t, int& nFakeRows) const
{
  ///< count the edge clusters of the track which are beyond the CE (side*Z < -fakeZTolerance) for the interaction time t:
  ///< these clusters cannot belong to the track if its time is t. Return the number of such clusters, nFakeRows is set to
  ///< the number of distinct pad-rows they occupy. Only the contiguous sequence starting at the CE-side end is considered.
  int nFake = 0, lastRow = -1;
  nFakeRows = 0;
  for (int k = 0; k < w.nCl; k++) {
    int i = w.dirCE > 0 ? k : w.nCl - 1 - k; // start from the CE-side end
    uint8_t sector, row;
    uint32_t idx;
    getClusterRef(w.srcID, i, sector, row, idx);
    const auto& cl = getCluster(sector, row, idx);
    float x, y, z;
    mInp.corrMap->Transform(sector, row, cl.getPad(), cl.getTime(), x, y, z, t);
    if (w.side * z >= -mParams->fakeZTolerance) {
      break; // this cluster is on the proper side, stop
    }
    nFake++;
    if (row != lastRow) {
      nFakeRows++;
      lastRow = row;
    }
  }
  return nFake;
}

//>>==================================== stage 0: preparation ====================================>>

//______________________________________________
bool TPCACMatcher::prepareWorkTrack(int srcID, WorkTrack& w) const
{
  ///< create the work copy of the single-side TPC track: define its CE-side edge, the parameters at the edge pad-row,
  ///< the time when the edge touches the CE and the time margins corresponding to the allowed missed/fake pad-rows
  const auto& tr = mInp.tracks[srcID];
  if (tr.hasBothSidesClusters() || !(tr.hasASideClusters() || tr.hasCSideClusters()) || tr.getNClusters() < mParams->minTrackClusters) {
    return false;
  }
  w.srcID = srcID;
  w.nCl = tr.getNClusters();
  w.side = tr.hasASideClustersOnly() ? 1 : -1;
  w.time0 = tr.getTime0();
  // edge clusters: the one with the larger time (longer drift) is closer to the CE
  uint8_t sec0, row0, secL, rowL;
  uint32_t idx0, idxL;
  getClusterRef(srcID, 0, sec0, row0, idx0);
  getClusterRef(srcID, w.nCl - 1, secL, rowL, idxL);
  bool ceOuter = getCluster(sec0, row0, idx0).getTime() > getCluster(secL, rowL, idxL).getTime();
  w.dirCE = ceOuter ? 1 : -1;
  w.sectorCE = ceOuter ? sec0 : secL;
  w.rowCE = ceOuter ? row0 : rowL;
  if ((w.sectorCE < NSectorsSide) != (w.side > 0)) { // sanity check: the edge cluster must be on the track side
    return false;
  }
  // parameters at the CE-side edge: outer param if the CE-side edge is the outer end, inner (track) param otherwise
  w.parCE = ceOuter ? tr.getOuterParam() : static_cast<const TrackParCov&>(tr);
  if (!w.parCE.rotate(sectorAlpha(w.sectorCE)) ||
      !o2::base::Propagator::Instance()->PropagateToXBxByBz(w.parCE, GTPCGeom::Row2X(w.rowCE), mParams->maxSnp, MaxStep, MatCorrType::USEMatCorrNONE)) {
    return false;
  }
  float snp = w.parCE.getSnp();
  w.dzdx = w.parCE.getTgl() / std::sqrt((1.f - snp) * (1.f + snp));
  if (std::abs(w.dzdx) < mParams->minAbsDZDX) { // track parallel to the CE: Z gives no constraint on the time
    return false;
  }
  // consistency of the CE-side edge with the track direction: moving from the edge towards the CE (along dirCE in X) |Z| must decrease,
  // i.e. side*dzdx*dirCE < 0; violated e.g. by loopers, whose first/last cluster times do not define the CE-side end
  if (w.side * w.dzdx * w.dirCE >= 0.f) {
    return false;
  }
  // The Z of parCE corresponds to time0; for the time t it is Z + side*vDrift*(t - time0), which is 0 at tTouch
  w.tTouch = w.time0 - w.side * w.parCE.getZ() / mVDrift;
  // For the time tTouch + tMarginMiss the CE is reached after nRowsMissed+1 pad-rows beyond the edge, i.e. nRowsMissed rows of clusters
  // could have been missed. For tTouch - tMarginFake the CE is crossed nRowsFake+1 rows before the edge, i.e. nRowsFake rows of edge
  // clusters are beyond the CE (fakes).
  w.tMarginMiss = rowsToTime(mParams->nRowsMissed + 1, w.rowCE, w.dzdx) + mParams->timeMarginTB;
  w.tMarginFake = rowsToTime(mParams->nRowsFake + 1, w.rowCE, w.dzdx) + mParams->timeMarginTB;
  return true;
}

//______________________________________________
void TPCACMatcher::prepareWorkTracks()
{
  ///< create work tracks, bucket them per side and sector of the CE-side edge, sorted in tTouch; flag clusters used by the tracks
  int ntr = mInp.tracks.size();
  std::vector<WorkTrack> tmp(ntr);
  std::vector<uint8_t> ok(ntr, 0);
#ifdef WITH_OPENMP
#pragma omp parallel for schedule(dynamic, 64) num_threads(nThreads())
#endif
  for (int i = 0; i < ntr; i++) {
    ok[i] = prepareWorkTrack(i, tmp[i]);
  }
  mWork.reserve(ntr);
  mMaxTimeMargin = 0.f;
  for (int i = 0; i < ntr; i++) {
    if (ok[i]) {
      mWork.push_back(tmp[i]);
      mMaxTimeMargin = std::max(mMaxTimeMargin, tmp[i].timeMargin());
    }
  }
  mRefitFirst.assign(mWork.size(), -1);
  for (int iw = 0; iw < (int)mWork.size(); iw++) {
    const auto& w = mWork[iw];
    mSectorBuckets[w.side > 0 ? 0 : 1][w.sectorCE % NSectorsSide].push_back(iw);
  }
  for (auto& sideB : mSectorBuckets) {
    for (auto& bucket : sideB) {
      std::sort(bucket.begin(), bucket.end(), [this](int a, int b) { return mWork[a].tTouch != mWork[b].tTouch ? mWork[a].tTouch < mWork[b].tTouch : a < b; });
    }
  }
  // clusters used by any TPC track (including the CE-crossing ones) are not available for the afterburner; since the clusters may be
  // shared, the number of the tracks using each cluster is counted, the cluster becomes available only when the count drops to 0
  mClusterUsed.assign(mInp.clusters->nClustersTotal, 0);
  for (int i = 0; i < ntr; i++) {
    const auto& tr = mInp.tracks[i];
    for (int ic = 0; ic < tr.getNClusters(); ic++) {
      uint8_t sector, row;
      uint32_t idx;
      getClusterRef(i, ic, sector, row, idx);
      auto& cnt = mClusterUsed[absIndex(sector, row, idx)];
      cnt += cnt < 255;
    }
  }
  if (mParams->verbosity > 0) {
    LOGP(info, "TPCACMatcher: {} single-side work tracks out of {} TPC tracks, max time margin {:.2f} TB", mWork.size(), ntr, mMaxTimeMargin);
  }
}

//>>==================================== stages 1-3: A-C matching ====================================>>

//______________________________________________
void TPCACMatcher::findACCandidates()
{
  ///< collect provisional A-C candidates, the C-side sectors are processed in parallel
  std::array<std::vector<ACCandidate>, NSectorsSide> candsSec;
#ifdef WITH_OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(nThreads())
#endif
  for (int sc = 0; sc < NSectorsSide; sc++) {
    findACCandidatesSector(sc, candsSec[sc]);
  }
  for (auto& cs : candsSec) {
    mACCands.insert(mACCands.end(), cs.begin(), cs.end());
  }
  if (mParams->verbosity > 0) {
    LOGP(info, "TPCACMatcher: {} provisional A-C candidates", mACCands.size());
  }
}

//______________________________________________
void TPCACMatcher::findACCandidatesSector(int sectorC, std::vector<ACCandidate>& cands) const
{
  ///< for every C-side track with the CE edge in the sector sectorC (0-17) check the A-side tracks with the CE edge in the same
  ///< or neighbouring sector, whose tTouch is compatible. Keep at most maxCandPerTrack best (in chi2) candidates per C track.
  ///< For the true time t of the pair: t in [tTouchA - marginFakeA, tTouchA + marginMissA] and the same for C, hence
  ///< |tTouchA - tTouchC| <= timeMargin(A) + timeMargin(C) <= timeMargin(C) + mMaxTimeMargin.
  const auto& bucketC = mSectorBuckets[1][sectorC];
  const int maxCand = std::max(1, mParams->maxCandPerTrack);
  for (int iwC : bucketC) {
    const auto& wC = mWork[iwC];
    size_t firstCand = cands.size();
    for (int ds = -1; ds <= 1; ds++) {
      const auto& bucketA = mSectorBuckets[0][(sectorC + ds + NSectorsSide) % NSectorsSide];
      float tLow = wC.tTouch - wC.timeMargin() - mMaxTimeMargin, tHigh = wC.tTouch + wC.timeMargin() + mMaxTimeMargin;
      auto it = std::lower_bound(bucketA.begin(), bucketA.end(), tLow, [this](int iw, float t) { return mWork[iw].tTouch < t; });
      for (; it != bucketA.end(); ++it) {
        const auto& wA = mWork[*it];
        if (wA.tTouch > tHigh) {
          break; // the bucket is sorted in tTouch
        }
        if (std::abs(wA.tTouch - wC.tTouch) > wA.timeMargin() + wC.timeMargin()) {
          continue;
        }
        ACCandidate cand;
        cand.aID = *it;
        cand.cID = iwC;
        if (compareACPair(wA.parCE, wA.time0, wC.parCE, wC.time0, wA, wC, cand, true)) {
          cands.push_back(cand);
        }
      }
    }
    if (cands.size() - firstCand > size_t(maxCand)) { // keep only maxCand best candidates of this C track
      auto firstIt = cands.begin() + firstCand;
      std::nth_element(firstIt, firstIt + maxCand, cands.end(), [](const ACCandidate& a, const ACCandidate& b) { return a.chi2Prov < b.chi2Prov; });
      cands.resize(firstCand + maxCand);
    }
  }
}

//______________________________________________
bool TPCACMatcher::compareACPair(const TrackParCov& parA, float tA, const TrackParCov& parC, float tC, const WorkTrack& wA, const WorkTrack& wC,
                                 ACCandidate& cand, bool provisional) const
{
  ///< Compare the A-side piece parameters parA (at its CE edge, Z for the time tA) with the C-side ones parC (Z for the time tC).
  ///< Both are brought to a common frame and X, the time t* for which they have the same Z is computed, the CE crossing for t*
  ///< is checked to be compatible with the edges of both pieces (up to nRowsMissed missed / nRowsFake fake pad-rows), then the
  ///< crude cuts and finally the chi2 (expensive, so it is computed last) are checked. Note that the Z residual is 0 by construction
  ///< (Z defines the time), so effectively the chi2 tests Y, snp, tgl, q/pT.
  ///< In the provisional mode (pieces with their original time0) tStarProv/chi2Prov are filled, otherwise tStar/chi2.
  const auto& par = *mParams;
  // the pieces of the track crossing the CE must face the CE with opposite ends
  if (wA.dirCE == wC.dirCE) {
    return false;
  }
  // crude cuts on the propagation invariants
  if (std::abs(parA.getTgl() - parC.getTgl()) > par.maxDTgl || std::abs(parA.getQ2Pt() - parC.getQ2Pt()) > par.maxDQ2Pt) {
    return false;
  }
  // common frame: that of the edge sector if the same for both, otherwise the sector of the mean phi of the edges
  float alpha = sectorAlpha(wA.sectorCE);
  if (wA.sectorCE % NSectorsSide != wC.sectorCE % NSectorsSide) {
    auto pA = parA.getXYZGlo(), pC = parC.getXYZGlo();
    float phi = std::atan2(pA.Y() + pC.Y(), pA.X() + pC.X());
    o2::math_utils::bringTo02Pi(phi);
    alpha = sectorAlpha(o2::math_utils::angle2Sector(phi));
  }
  TrackParCov tA_(parA), tC_(parC);
  auto prop = o2::base::Propagator::Instance();
  if (!tA_.rotate(alpha) || !tC_.rotate(alpha)) {
    return false;
  }
  float xm = 0.5f * (tA_.getX() + tC_.getX()); // the CE crossing is expected between the 2 edges
  if (!prop->PropagateToXBxByBz(tA_, xm, par.maxSnp, MaxStep, MatCorrType::USEMatCorrNONE) ||
      !prop->PropagateToXBxByBz(tC_, xm, par.maxSnp, MaxStep, MatCorrType::USEMatCorrNONE)) {
    return false;
  }
  // common time: zA + vD*(t - tA) = zC - vD*(t - tC)
  float tStar = 0.5f * (tA + tC) + (tC_.getZ() - tA_.getZ()) / (2.f * mVDrift);
  tA_.setZ(tA_.getZ() + mVDrift * (tStar - tA));
  tC_.setZ(tC_.getZ() - mVDrift * (tStar - tC));
  // X of the CE crossing for the time t*, and its distance in pad-rows from the edges of the pieces, measured from the edge towards
  // the CE: > 0 means that the clusters between the edge and the CE were missed, < 0 that the edge clusters are beyond the CE (fakes)
  float snp = tA_.getSnp(), dzdx = tA_.getTgl() / std::sqrt((1.f - snp) * (1.f + snp));
  if (std::abs(dzdx) < par.minAbsDZDX) {
    return false;
  }
  float xCross = xm - tA_.getZ() / dzdx, rowCross = 0.f;
  if (!xToRow(xCross, rowCross)) { // the crossing is outside of the pad-rows range
    return false;
  }
  float dRowA = (rowCross - wA.rowCE) * wA.dirCE, dRowC = (rowCross - wC.rowCE) * wC.dirCE;
  if (dRowA > par.nRowsMissed + 1 || dRowA < -(par.nRowsFake + 1) || dRowC > par.nRowsMissed + 1 || dRowC < -(par.nRowsFake + 1)) {
    return false;
  }
  // crude cuts on the parameters at the common X
  if (std::abs(tA_.getY() - tC_.getY()) > par.maxDY || std::abs(tA_.getSnp() - tC_.getSnp()) > par.maxDSnp) {
    return false;
  }
  // Full chi2. Note: getPredictedChi2Fast gives the same chi2 as TrackParCov::getPredictedChi2 (w/o the inversion of the combined cov.matrix)
  float chi2 = tA_.getPredictedChi2Fast(tC_);
  if (chi2 < 0.f || chi2 > (provisional ? par.maxChi2ACProvisional : par.maxChi2AC)) {
    return false;
  }
  if (provisional) {
    cand.tStarProv = tStar;
    cand.chi2Prov = chi2;
  } else {
    cand.tStar = tStar;
    cand.chi2 = chi2;
  }
  cand.dRowA = dRowA;
  cand.dRowC = dRowC;
  cand.xCross = xCross;
  return true;
}

//______________________________________________
int TPCACMatcher::findOrBookRefit(int wID, float t)
{
  ///< find the refit of the work track for the time within minDTRefitTB from t, or book a new one
  for (int ir = mRefitFirst[wID]; ir >= 0; ir = mRefits[ir].next) {
    if (std::abs(mRefits[ir].tRef - t) < mParams->minDTRefitTB) {
      return ir;
    }
  }
  int ir = mRefits.size();
  auto& refit = mRefits.emplace_back();
  refit.tRef = t;
  refit.wID = wID;
  refit.next = mRefitFirst[wID];
  mRefitFirst[wID] = ir;
  return ir;
}

//______________________________________________
bool TPCACMatcher::refitPiece(const WorkTrack& w, float t, TrackParCov& par) const
{
  ///< Refit the clusters of the work track with the time t and bring the result to the CE edge pad-row (frame and X of WorkTrack::parCE).
  ///< If the CE-side edge is the outer end the outward refit (seeded by the inner param) gives directly the param at the CE edge,
  ///< otherwise the inward refit (seeded by the outer param) is used.
  const auto& tr = mInp.tracks[w.srcID];
  float chi2 = 0.f;
  bool outward = w.dirCE > 0;
  par = outward ? static_cast<const TrackParCov&>(tr) : tr.getOuterParam();
  par.setZ(par.getZ() + w.side * mVDrift * (t - w.time0)); // move the seed in Z to the imposed time
  if (doRefit(*mRefitter, par, tr.getClusterRef(), t, chi2, outward) < 0) {
    return false;
  }
  return par.rotate(sectorAlpha(w.sectorCE)) &&
         o2::base::Propagator::Instance()->PropagateToXBxByBz(par, GTPCGeom::Row2X(w.rowCE), mParams->maxSnp, MaxStep, MatCorrType::USEMatCorrNONE);
}

//______________________________________________
void TPCACMatcher::rescoreACCandidates()
{
  ///< The provisional chi2 was calculated with the pieces fitted for their original time0, while the distortion corrections of the
  ///< clusters depend on the time. Refit both pieces of every candidate with its t* (the refits of the same track for close times are
  ///< shared) and recalculate t* and chi2. Then check the fake edge clusters (beyond the CE for the new t*).
  int nCand = mACCands.size();
  // book the refits in (track, time) order to make their sharing deterministic
  struct Booking {
    int wID, candID;
    float t;
    bool isA;
  };
  std::vector<Booking> bookings;
  bookings.reserve(2 * nCand);
  for (int ic = 0; ic < nCand; ic++) {
    const auto& cand = mACCands[ic];
    bookings.push_back({cand.aID, ic, cand.tStarProv, true});
    bookings.push_back({cand.cID, ic, cand.tStarProv, false});
  }
  std::sort(bookings.begin(), bookings.end(), [](const Booking& a, const Booking& b) {
    return a.wID != b.wID ? a.wID < b.wID : (a.t != b.t ? a.t < b.t : (a.candID != b.candID ? a.candID < b.candID : (a.isA && !b.isA)));
  });
  for (const auto& bk : bookings) {
    int ir = findOrBookRefit(bk.wID, bk.t);
    (bk.isA ? mACCands[bk.candID].refitA : mACCands[bk.candID].refitC) = ir;
  }
  int nRefits = mRefits.size(), nFailed = 0;
#ifdef WITH_OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(nThreads()) reduction(+ : nFailed)
#endif
  for (int ir = 0; ir < nRefits; ir++) {
    auto& refit = mRefits[ir];
    refit.valid = refitPiece(mWork[refit.wID], refit.tRef, refit.par);
    if (!refit.valid) {
      nFailed++;
    }
  }
  int nOK = 0;
#ifdef WITH_OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(nThreads()) reduction(+ : nOK)
#endif
  for (int ic = 0; ic < nCand; ic++) {
    auto& cand = mACCands[ic];
    const auto &rA = mRefits[cand.refitA], &rC = mRefits[cand.refitC];
    const auto &wA = mWork[cand.aID], &wC = mWork[cand.cID];
    if (!rA.valid || !rC.valid) {
      cand.status = ACRejRefit;
      continue;
    }
    // the refitted params have Z for the time of the refit
    if (!compareACPair(rA.par, rA.tRef, rC.par, rC.tRef, wA, wC, cand, false)) {
      cand.status = ACRejCuts;
      continue;
    }
    int nFakeRowsA = 0, nFakeRowsC = 0;
    cand.nFakeA = countFakeEdgeClusters(wA, cand.tStar, nFakeRowsA);
    cand.nFakeC = countFakeEdgeClusters(wC, cand.tStar, nFakeRowsC);
    if (nFakeRowsA > mParams->nRowsFake || nFakeRowsC > mParams->nRowsFake) {
      cand.status = ACRejFake;
      continue;
    }
    cand.status = ACRescored;
    nOK++;
  }
  if (mParams->verbosity > 0) {
    LOGP(info, "TPCACMatcher: {} piece refits ({} failed), {} of {} A-C candidates passed after the refit", nRefits, nFailed, nOK, nCand);
  }
}

//______________________________________________
int TPCACMatcher::selectACWinners()
{
  ///< Greedy selection of the mutually exclusive pairs: scan the rescored (or previously lost) candidates in increasing chi2, accept the
  ///< candidate if none of its tracks was already accepted (in this pass or already merged in the previous iterations). Every track ends
  ///< up in at most one pair, which is the best available for it. Return the number of the newly selected pairs.
  std::vector<int> order;
  for (int ic = 0; ic < (int)mACCands.size(); ic++) {
    if (mACCands[ic].status == ACRescored || mACCands[ic].status == ACLost) {
      order.push_back(ic);
    }
  }
  std::sort(order.begin(), order.end(), [this](int a, int b) { return mACCands[a].chi2 != mACCands[b].chi2 ? mACCands[a].chi2 < mACCands[b].chi2 : a < b; });
  std::vector<uint8_t> used(mWork.size(), 0);
  for (size_t iw = 0; iw < mWork.size(); iw++) {
    used[iw] = mWork[iw].matchID >= 0; // already merged in the previous iterations
  }
  int nSel = 0;
  for (int ic : order) {
    auto& cand = mACCands[ic];
    if (used[cand.aID] || used[cand.cID]) {
      cand.status = ACLost;
      continue;
    }
    used[cand.aID] = used[cand.cID] = 1;
    cand.status = ACSelected; // tentative, until the global refit
    nSel++;
  }
  return nSel;
}

//______________________________________________
bool TPCACMatcher::globalRefit(MergedTPCTrack& trk, const TrackParCov& seedOuter, float t, o2::gpu::GPUO2InterfaceRefit& refitter) const
{
  ///< Global refit of the merged track (whose cluster ref must be already set and point to the buffer of the refitter) with the time t:
  ///< inward refit seeded by seedOuter gives the track parameters at the innermost cluster, the outward one seeded by the result of
  ///< the inward refit gives the outer parameters. The chi2 of the inward refit is checked.
  TrackParCov inner(seedOuter), outer;
  float chi2 = 0.f, chi2Out = 0.f;
  if (doRefit(refitter, inner, trk.getClusterRef(), t, chi2, false) < 0) {
    return false;
  }
  outer = inner;
  if (doRefit(refitter, outer, trk.getClusterRef(), t, chi2Out, true) < 0) {
    return false;
  }
  int ndf = 2 * trk.getNClusters() - 5;
  if (ndf <= 0 || chi2 / ndf > mParams->maxChi2NDFMerged) {
    return false;
  }
  static_cast<TrackParCov&>(trk) = inner;
  trk.setOuterParam(std::move(outer));
  trk.setChi2(chi2);
  trk.setTime0(t);
  trk.setHasASideClusters();
  trk.setHasCSideClusters();
  return true;
}

//______________________________________________
int TPCACMatcher::refitACWinners()
{
  ///< Build the merged cluster lists of the selected pairs (outer piece clusters, then inner piece ones, w/o the fakes beyond the CE),
  ///< store them in the temporary refs buffer, then refit them globally in parallel with the time t*.
  ///< The pairs failing the global refit are dropped, their tracks become available for the next selection iteration or the afterburner.
  ///< Return the number of the selected pairs which failed.
  int nFailed = 0;
  std::vector<ClusterEntry> cls;
  size_t firstMW = mMergedWork.size();
  for (int ic = 0; ic < (int)mACCands.size(); ic++) {
    const auto& cand = mACCands[ic];
    if (cand.status != ACSelected) {
      continue;
    }
    const auto &wA = mWork[cand.aID], &wC = mWork[cand.cID];
    // the outer piece has its CE-side edge at its inner end (dirCE < 0)
    bool aIsOuter = wA.dirCE < 0;
    const auto &wOut = aIsOuter ? wA : wC, &wIn = aIsOuter ? wC : wA;
    int nFakeOut = aIsOuter ? cand.nFakeA : cand.nFakeC, nFakeIn = aIsOuter ? cand.nFakeC : cand.nFakeA;
    cls.clear();
    addPieceClusters(wOut, nFakeOut, cls);
    size_t nOutKept = cls.size();
    addPieceClusters(wIn, nFakeIn, cls);
    if (nOutKept == 0 || nOutKept == cls.size()) { // should not happen since the pieces with too many fakes were rejected
      mACCands[ic].status = ACRejGlobalRefit;
      nFailed++;
      continue;
    }
    auto& mw = mMergedWork.emplace_back();
    mw.candID = ic;
    mw.tAssigned = cand.tStar;
    mw.trk.setClusterRef(storeClusterRefs(cls, mRefsAC), cls.size());
    mw.trk.trackAID = wA.srcID;
    mw.trk.trackCID = wC.srcID;
    // the time uncertainty of the CE-crossing track, as in GPUTPCGMO2Output: half of the time difference of the clusters adjacent to the CE
    const auto &clLastOut = getCluster(cls[nOutKept - 1][0], cls[nOutKept - 1][1], cls[nOutKept - 1][2]),
               &clFirstIn = getCluster(cls[nOutKept][0], cls[nOutKept][1], cls[nOutKept][2]);
    float dt = std::max(MinDeltaTCE, 0.5f * std::abs(clLastOut.getTime() - clFirstIn.getTime()));
    mw.trk.setDeltaTBwd(dt);
    mw.trk.setDeltaTFwd(dt);
    // dEdx and PID of the longer piece (the dEdx is not recalculated)
    const auto& trLong = mInp.tracks[wA.nCl >= wC.nCl ? wA.srcID : wC.srcID];
    mw.trk.setdEdx(trLong.getdEdx());
    mw.trk.setdEdxAlt(trLong.getdEdxAlt());
    // seed for the inward global refit: outer param of the outer piece, moved in Z to the time t*
    mw.seedOuter = mInp.tracks[wOut.srcID].getOuterParam();
    mw.seedOuter.setZ(mw.seedOuter.getZ() + wOut.side * mVDrift * (cand.tStar - wOut.time0));
    mw.seedOuter.setPID(trLong.getPID());
  }
  int nMW = mMergedWork.size() - firstMW, nOK = 0;
  if (!nMW) {
    return nFailed;
  }
  // the refitter must be created after the refs buffer is filled (it keeps the pointer to its data, which may be reallocated by the
  // next iteration, hence the refitter is recreated every time)
  mRefitterAC = std::make_unique<o2::gpu::GPUO2InterfaceRefit>(mInp.clusters, mInp.corrMap, mBz, mRefsAC.data(), 0, mInp.shMap.data(), mInp.occMap.data(),
                                                               mInp.occMap.size(), nullptr, o2::base::Propagator::Instance());
  mRefitterAC->setTrackReferenceX(NoRefX);
#ifdef WITH_OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(nThreads()) reduction(+ : nOK)
#endif
  for (int i = 0; i < nMW; i++) {
    auto& mw = mMergedWork[firstMW + i];
    mw.ok = globalRefit(mw.trk, mw.seedOuter, mw.tAssigned, *mRefitterAC);
    nOK += mw.ok;
  }
  // flag the used tracks, release the fake clusters of the accepted pairs for the afterburner
  for (int i = 0; i < nMW; i++) {
    auto& mw = mMergedWork[firstMW + i];
    auto& cand = mACCands[mw.candID];
    if (!mw.ok) {
      cand.status = ACRejGlobalRefit;
      nFailed++;
      continue;
    }
    cand.status = ACWinner;
    for (int iw : {cand.aID, cand.cID}) {
      auto& w = mWork[iw];
      w.matchID = firstMW + i; // provisional: index in mMergedWork, redefined in finalizeOutput
      int nFake = iw == cand.aID ? cand.nFakeA : cand.nFakeC;
      for (int k = 0; k < nFake; k++) {
        uint8_t sector, row;
        uint32_t idx;
        getClusterRef(w.srcID, w.dirCE > 0 ? k : w.nCl - 1 - k, sector, row, idx);
        releaseCluster(absIndex(sector, row, idx));
      }
    }
  }
  if (mParams->verbosity > 0) {
    LOGP(info, "TPCACMatcher: {} of {} selected A-C pairs survived the global refit", nOK, nMW);
  }
  return nFailed;
}

//>>==================================== stage 4: afterburner ====================================>>

//______________________________________________
void TPCACMatcher::runAfterBurner()
{
  ///< prolong the unmatched single-side tracks to the other side and look for their continuation in the unused clusters
  auto sett = mClusSearch.getSettings();
  sett.nThreads = nThreads();
  sett.verify = false; // the found clusters are transformed and checked here anyway, avoid the double transformation
  mClusSearch.setSettings(sett);
  mClusSearch.init(*mInp.clusters, *mInp.corrMap);
  std::vector<int> pool;
  for (int iw = 0; iw < (int)mWork.size(); iw++) {
    if (mWork[iw].matchID < 0) {
      pool.push_back(iw);
    }
  }
  int nPool = pool.size(), nth = nThreads();
  std::vector<std::vector<ABCandidate>> candsThr(nth);
#ifdef WITH_OPENMP
#pragma omp parallel num_threads(nth)
#endif
  {
    ABScratch scratch; // per-thread scratch
#ifdef WITH_OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
    for (int ip = 0; ip < nPool; ip++) {
      ABCandidate cand;
      if (findABCandidate(pool[ip], cand, scratch)) {
        candsThr[threadID()].push_back(std::move(cand));
      }
    }
  }
  for (auto& ct : candsThr) {
    for (auto& c : ct) {
      mABCands.push_back(std::move(c));
    }
  }
  // make the order independent of the threads scheduling
  std::sort(mABCands.begin(), mABCands.end(), [](const ABCandidate& a, const ABCandidate& b) { return a.wID < b.wID; });
  if (mParams->verbosity > 0) {
    LOGP(info, "TPCACMatcher: {} afterburner candidates for {} unmatched tracks", mABCands.size(), nPool);
  }
  selectABWinners();
  refitABWinners();
}

//______________________________________________
bool TPCACMatcher::validateRowPattern(const std::vector<ABCluster>& cls, int dir, int& first, int& last, int& nGaps) const
{
  ///< The clusters (at most 1 per row) are ordered in the scan direction dir. Find the longest run of the clusters on consecutive
  ///< pad-rows, where at most maxNGapsAB single empty pad-rows are allowed, each surrounded by at least minFilledAroundGap filled
  ///< pad-rows on both sides. first/last are set to the entries of the run, nGaps to the number of gaps. Return true if the run
  ///< has at least minNClAB clusters.
  const auto& par = *mParams;
  int n = cls.size();
  first = last = -1;
  nGaps = 0;
  if (n < par.minNClAB) {
    return false;
  }
  // segments of the clusters on consecutive rows: [segStart[i], segEnd[i]]; there is at most 1 cluster per row, hence at most NRows
  // segments (fixed-size arrays avoid the allocations in this frequently called method)
  std::array<int, NRows> segStart, segEnd;
  int nSeg = 0;
  segStart[0] = 0;
  for (int i = 1; i < n; i++) {
    if ((cls[i].row - cls[i - 1].row) * dir != 1) {
      segEnd[nSeg++] = i - 1;
      segStart[nSeg] = i;
    }
  }
  segEnd[nSeg++] = n - 1;
  int bestN = 0;
  for (int is = 0; is < nSeg; is++) {
    int runEnd = segEnd[is], gaps = 0;
    for (int js = is + 1; js < nSeg && gaps < par.maxNGapsAB; js++) {
      int gap = (cls[segStart[js]].row - cls[segEnd[js - 1]].row) * dir - 1; // number of empty rows between the segments
      int lenPrev = segEnd[js - 1] - segStart[js - 1] + 1, lenNext = segEnd[js] - segStart[js] + 1;
      if (gap != 1 || lenPrev < par.minFilledAroundGap || lenNext < par.minFilledAroundGap) {
        break;
      }
      runEnd = segEnd[js];
      gaps++;
    }
    int nRun = runEnd - segStart[is] + 1;
    if (nRun > bestN) {
      bestN = nRun;
      first = segStart[is];
      last = runEnd;
      nGaps = gaps;
    }
  }
  return bestN >= par.minNClAB;
}

//______________________________________________
bool TPCACMatcher::findABCandidate(int wID, ABCandidate& cand, ABScratch& scr) const
{
  ///< Wide search: for the allowed time range [tLo, tHi] (CE crossed between nRowsFake rows before and nRowsMissed rows beyond the edge)
  ///< the track is prolonged (for the reference time tRef = (tLo+tHi)/2) row by row beyond its CE edge, the unused clusters of the
  ///< other side compatible in Y and in Z (for some time in the range) are collected. The track at the time t moves in Z by
  ///< side*vD*(t-tRef), the other-side cluster by -side*vD*(t-tRef), so each cluster defines the time t_i of the coincidence:
  ///< t_i = tRef + (zCl - zTrack)/(2*side*vD). The clusters with consistent t_i on (almost) consecutive rows form the candidate,
  ///< whose time is then used for the refined search (Kalman filter with narrow windows).
  const auto& par = *mParams;
  const auto& w = mWork[wID];
  float tLo = w.tTouch - w.tMarginFake, tHi = w.tTouch + w.tMarginMiss, tRef = 0.5f * (tLo + tHi);
  TrackParCov trk(w.parCE);
  trk.setZ(trk.getZ() + w.side * mVDrift * (tRef - w.time0));
  int secInSide = w.sectorCE % NSectorsSide, otherSideOffset = w.side > 0 ? NSectorsSide : 0;
  int rowStart = std::clamp(w.rowCE - w.dirCE * par.nRowsFake, 0, NRows - 1), rowEnd = std::clamp(w.rowCE + w.dirCE * par.maxRowsScanAB, 0, NRows - 1);
  float zHalfWin = mVDrift * (tHi - tLo); // = 2*vD * (tHi - tLo)/2
  auto& found = scr.found;
  auto& hits = scr.hits;
  hits.clear();
  for (int row = rowStart;; row += w.dirCE) {
    if (!propagateToRowX(trk, row, secInSide)) {
      break;
    }
    float sy2 = trk.getSigmaY2() + par.clErrY2AB, sz2 = trk.getSigmaZ2() + par.clErrZ2AB;
    float dy = std::max(par.minDYAB, par.nSigmaYAB * std::sqrt(sy2)), dz = zHalfWin + std::max(par.minDZAB, par.nSigmaZAB * std::sqrt(sz2));
    int sectorO = secInSide + otherSideOffset;
    mClusSearch.find(sectorO, row, tRef * TB2MUS, trk.getY(), trk.getZ(), dy, dz, found);
    for (auto absIdx : found) {
      if (mClusterUsed[absIdx]) {
        continue;
      }
      const auto& cl = mClusSearch.getCluster(absIdx);
      float xc, yc, zc;
      mInp.corrMap->Transform(sectorO, row, cl.getPad(), cl.getTime(), xc, yc, zc, tRef);
      float t = tRef + (zc - trk.getZ()) / (2.f * w.side * mVDrift);
      if (t < tLo || t > tHi) {
        continue;
      }
      // for this time the cluster must be on its own side (i.e. the other side wrt the track) of the CE
      float zcT = zc - w.side * mVDrift * (t - tRef);
      if (w.side * zcT > par.fakeZTolerance) {
        continue;
      }
      float dyc = yc - trk.getY();
      if (std::abs(dyc) > dy) { // the search was done w/o verification of the corrected position
        continue;
      }
      hits.push_back({absIdx, uint8_t(sectorO), uint8_t(row), t, dyc * dyc / sy2});
    }
    if (row == rowEnd) {
      break;
    }
  }
  if ((int)hits.size() < par.minNClAB) {
    return false;
  }
  // group the hits with consistent times: for every hit taken as the earliest one of the group, take the hits within maxDTGroupAB,
  // at most 1 per row (the best in Y), and validate the row pattern. The best group has the max number of clusters in the valid run.
  std::sort(hits.begin(), hits.end(), [](const ABCluster& a, const ABCluster& b) { return a.t < b.t; });
  auto& grp = scr.grp;
  float bestT = 0.f;
  int bestN = 0;
  std::array<int, NRows> rowEntry;
  for (size_t i = 0; i < hits.size(); i++) {
    grp.clear();
    rowEntry.fill(-1);
    for (size_t j = i; j < hits.size() && hits[j].t - hits[i].t <= par.maxDTGroupAB; j++) {
      int& re = rowEntry[hits[j].row];
      if (re < 0) {
        re = grp.size();
        grp.push_back(hits[j]);
      } else if (hits[j].chi2 < grp[re].chi2) {
        grp[re] = hits[j];
      }
    }
    if ((int)grp.size() < std::max(par.minNClAB, bestN + 1)) {
      continue;
    }
    std::sort(grp.begin(), grp.end(), [&w](const ABCluster& a, const ABCluster& b) { return (a.row - b.row) * w.dirCE < 0; });
    int first, last, nGaps;
    if (!validateRowPattern(grp, w.dirCE, first, last, nGaps) || last - first + 1 <= bestN) {
      continue;
    }
    // the run must start close to the CE crossing for its time (at most nRowsMissed rows missed on the other side)
    float tMean = 0.f;
    for (int k = first; k <= last; k++) {
      tMean += grp[k].t;
    }
    tMean /= (last - first + 1);
    float zEdge = w.parCE.getZ() + w.side * mVDrift * (tMean - w.time0), xCross = w.parCE.getX() - zEdge / w.dzdx, rowCross = 0.f;
    if (!xToRow(xCross, rowCross) || (grp[first].row - rowCross) * w.dirCE > par.nRowsMissed + 1) {
      continue;
    }
    bestN = last - first + 1;
    bestT = tMean;
  }
  if (bestN < par.minNClAB) {
    return false;
  }
  cand.wID = wID;
  cand.t0Wide = bestT;
  // refined search with the time of the best group
  return collectABClustersRefined(w, bestT, cand, scr);
}

//______________________________________________
bool TPCACMatcher::collectABClustersRefined(const WorkTrack& w, float t0, ABCandidate& cand, ABScratch& scr) const
{
  ///< Refined search for the time t0: the track (moved in Z to t0) is prolonged row by row to the other side, the closest (in chi2)
  ///< unused cluster within the narrow window (corrected for the distortions with the time t0) is attached with the Kalman update.
  ///< The own edge clusters beyond the CE for t0 are counted as fakes (to be removed). The final cluster set must pass the row-pattern
  ///< validation and the chi2 cut.
  const auto& par = *mParams;
  cand.t0 = t0;
  cand.clusters.clear();
  cand.chi2 = 0.f;
  int nFakeRows = 0;
  cand.nFakeOwn = countFakeEdgeClusters(w, t0, nFakeRows);
  if (nFakeRows > par.nRowsFake) {
    return false;
  }
  TrackParCov trk(w.parCE);
  trk.setZ(trk.getZ() + w.side * mVDrift * (t0 - w.time0));
  int secInSide = w.sectorCE % NSectorsSide, otherSideOffset = w.side > 0 ? NSectorsSide : 0;
  int rowStart = std::clamp(w.rowCE - w.dirCE * par.nRowsFake, 0, NRows - 1), rowEnd = std::clamp(w.rowCE + w.dirCE * par.maxRowsScanAB, 0, NRows - 1);
  int nMiss = 0;
  auto& found = scr.found;
  auto& parAfter = scr.parAfter; // track parameters after the update with each attached cluster
  parAfter.clear();
  // the other-side clusters must start close to the CE crossing for the time t0: at most nRowsMissed rows may be missed
  float zEdge = w.parCE.getZ() + w.side * mVDrift * (t0 - w.time0), rowCross = 0.f;
  if (!xToRow(w.parCE.getX() - zEdge / w.dzdx, rowCross)) {
    return false;
  }
  const std::array<float, 3> clCov{par.clErrY2AB, 0.f, par.clErrZ2AB};
  for (int row = rowStart;; row += w.dirCE) {
    if (!propagateToRowX(trk, row, secInSide)) {
      break;
    }
    if (w.side * trk.getZ() > 0.f) { // the track is still on its own side for this row: nothing to look for on the other side
      if (row == rowEnd) {
        break;
      }
      continue;
    }
    float sy2 = trk.getSigmaY2() + par.clErrY2AB, sz2 = trk.getSigmaZ2() + par.clErrZ2AB;
    float dy = std::max(par.minDYAB, par.nSigmaYAB * std::sqrt(sy2)), dz = std::max(par.minDZAB, par.nSigmaZAB * std::sqrt(sz2));
    int sectorO = secInSide + otherSideOffset;
    mClusSearch.find(sectorO, row, t0 * TB2MUS, trk.getY(), trk.getZ(), dy, dz, found);
    float bestChi2 = par.maxChi2ClAB;
    std::array<float, 2> bestPos{};
    int bestID = -1;
    for (auto absIdx : found) {
      if (mClusterUsed[absIdx]) {
        continue;
      }
      const auto& cl = mClusSearch.getCluster(absIdx);
      float xc, yc, zc;
      mInp.corrMap->Transform(sectorO, row, cl.getPad(), cl.getTime(), xc, yc, zc, t0);
      std::array<float, 2> pos{yc, zc};
      float chi2 = trk.getPredictedChi2Quiet(pos, clCov);
      if (chi2 < bestChi2) {
        bestChi2 = chi2;
        bestPos = pos;
        bestID = absIdx;
      }
    }
    if (bestID < 0 && cand.clusters.empty() && (row - rowCross) * w.dirCE > par.nRowsMissed + 1) {
      break; // too far from the CE crossing w/o any attached cluster
    }
    if (bestID >= 0) {
      if (!trk.update(bestPos, clCov)) {
        break;
      }
      cand.clusters.push_back({uint32_t(bestID), uint8_t(sectorO), uint8_t(row), t0, bestChi2});
      cand.chi2 += bestChi2;
      parAfter.push_back(trk);
      nMiss = 0;
    } else if (!cand.clusters.empty() && ++nMiss > par.maxConsecMissAB) {
      break;
    }
    if (row == rowEnd) {
      break;
    }
  }
  int first, last;
  if (!validateRowPattern(cand.clusters, w.dirCE, first, last, cand.nGaps)) {
    return false;
  }
  // the valid run must also start close to the CE crossing
  if ((cand.clusters[first].row - rowCross) * w.dirCE > par.nRowsMissed + 1) {
    return false;
  }
  // keep only the valid run; the parameters after the update with the last kept cluster seed the global refit (if dirCE > 0).
  // Note: they include also the updates with the clusters preceding the run (if any were dropped), which is fine for the seed of the
  // refit with the reset covariance.
  cand.parLast = parAfter[last];
  if (first > 0 || last < (int)cand.clusters.size() - 1) {
    cand.clusters.erase(cand.clusters.begin() + last + 1, cand.clusters.end());
    cand.clusters.erase(cand.clusters.begin(), cand.clusters.begin() + first);
    cand.chi2 = 0.f;
    for (const auto& c : cand.clusters) {
      cand.chi2 += c.chi2;
    }
  }
  return cand.chi2 / cand.clusters.size() <= par.maxChi2PerClAB;
}

//______________________________________________
void TPCACMatcher::selectABWinners()
{
  ///< resolve the conflicts between the afterburner candidates sharing clusters: prefer more clusters, then smaller chi2 per cluster
  std::vector<int> order(mABCands.size());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [this](int a, int b) {
    const auto &ca = mABCands[a], &cb = mABCands[b];
    if (ca.clusters.size() != cb.clusters.size()) {
      return ca.clusters.size() > cb.clusters.size();
    }
    float qa = ca.chi2 / ca.clusters.size(), qb = cb.chi2 / cb.clusters.size();
    return qa != qb ? qa < qb : a < b;
  });
  for (int ic : order) {
    auto& cand = mABCands[ic];
    bool conflict = false;
    for (const auto& c : cand.clusters) {
      if (mClusterUsed[c.absIdx]) {
        conflict = true;
        break;
      }
    }
    if (conflict) {
      cand.status = ABRejConflict;
      continue;
    }
    for (const auto& c : cand.clusters) {
      mClusterUsed[c.absIdx]++; // claim the clusters (they were unused)
    }
    cand.status = ABWinner; // tentative, until the global refit
  }
}

//______________________________________________
void TPCACMatcher::refitABWinners()
{
  ///< Build the merged cluster lists of the afterburner winners and refit them globally with their time.
  ///< If the CE-side edge is the outer end of the track, the added clusters are at larger X and precede the own clusters (outermost
  ///< first), otherwise they follow them. The own fake edge clusters (beyond the CE for t0) are removed.
  std::vector<ClusterEntry> cls;
  size_t firstMW = mMergedWork.size();
  for (int ic = 0; ic < (int)mABCands.size(); ic++) {
    const auto& cand = mABCands[ic];
    if (cand.status != ABWinner) {
      continue;
    }
    const auto& w = mWork[cand.wID];
    const auto& tr = mInp.tracks[w.srcID];
    if (w.nCl - cand.nFakeOwn < 1) { // no own clusters left (possible only with very loose settings), the candidate is meaningless
      mABCands[ic].status = ABRejGlobalRefit;
      for (const auto& c : cand.clusters) { // release the claimed clusters
        releaseCluster(c.absIdx);
      }
      continue;
    }
    auto& mw = mMergedWork.emplace_back();
    mw.candID = ic;
    mw.tAssigned = cand.t0;
    cls.clear();
    int nAB = cand.clusters.size();
    auto addABCluster = [this, &cls](const ABCluster& c) { cls.push_back({c.sector, c.row, c.absIdx - mInp.clusters->clusterOffset[c.sector][c.row]}); };
    uint32_t absOwnCE = 0; // own cluster closest to the CE
    if (w.dirCE > 0) {
      // added clusters are ordered from the CE outwards, i.e. in increasing X: store them in reverse order (outermost first)
      for (int k = nAB; k--;) {
        addABCluster(cand.clusters[k]);
      }
      mw.trk.clIDABFirst = 0;
      mw.trk.clIDABLast = nAB - 1;
      addPieceClusters(w, cand.nFakeOwn, cls);
      absOwnCE = absIndex(cls[nAB][0], cls[nAB][1], cls[nAB][2]);
      mw.seedOuter = cand.parLast; // parameters at the outermost added cluster, Z for t0
    } else {
      addPieceClusters(w, cand.nFakeOwn, cls);
      absOwnCE = absIndex(cls.back()[0], cls.back()[1], cls.back()[2]);
      mw.trk.clIDABFirst = cls.size();
      // added clusters are ordered from the CE inwards, i.e. in decreasing X, as needed
      for (const auto& c : cand.clusters) {
        addABCluster(c);
      }
      mw.trk.clIDABLast = cls.size() - 1;
      mw.seedOuter = tr.getOuterParam(); // own outer param moved in Z to t0
      mw.seedOuter.setZ(mw.seedOuter.getZ() + w.side * mVDrift * (cand.t0 - w.time0));
    }
    mw.seedOuter.setPID(tr.getPID());
    mw.trk.setClusterRef(storeClusterRefs(cls, mRefsAB), cls.size());
    (w.side > 0 ? mw.trk.trackAID : mw.trk.trackCID) = w.srcID;
    // time uncertainty: half of the time difference of the clusters adjacent to the CE (the 1st added one is the closest to the CE)
    const auto* clLin = mInp.clusters->clustersLinear;
    float dt = std::max(MinDeltaTCE, 0.5f * std::abs(clLin[cand.clusters.front().absIdx].getTime() - clLin[absOwnCE].getTime()));
    mw.trk.setDeltaTBwd(dt);
    mw.trk.setDeltaTFwd(dt);
    mw.trk.setdEdx(tr.getdEdx()); // the dEdx is not recalculated
    mw.trk.setdEdxAlt(tr.getdEdxAlt());
  }
  int nMW = mMergedWork.size() - firstMW, nOK = 0;
  if (!nMW) {
    return;
  }
  // the refitter must be created after the refs buffer is filled (it keeps the pointer to its data)
  mRefitterAB = std::make_unique<o2::gpu::GPUO2InterfaceRefit>(mInp.clusters, mInp.corrMap, mBz, mRefsAB.data(), 0, mInp.shMap.data(), mInp.occMap.data(),
                                                               mInp.occMap.size(), nullptr, o2::base::Propagator::Instance());
  mRefitterAB->setTrackReferenceX(NoRefX);
#ifdef WITH_OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(nThreads()) reduction(+ : nOK)
#endif
  for (int i = 0; i < nMW; i++) {
    auto& mw = mMergedWork[firstMW + i];
    mw.ok = globalRefit(mw.trk, mw.seedOuter, mw.tAssigned, *mRefitterAB);
    nOK += mw.ok;
  }
  for (int i = 0; i < nMW; i++) {
    auto& mw = mMergedWork[firstMW + i];
    auto& cand = mABCands[mw.candID];
    if (!mw.ok) {
      cand.status = ABRejGlobalRefit;
      for (const auto& c : cand.clusters) { // release the claimed clusters
        releaseCluster(c.absIdx);
      }
      continue;
    }
    auto& w = mWork[cand.wID];
    w.matchID = firstMW + i; // provisional: index in mMergedWork, redefined in finalizeOutput
    for (int k = 0; k < cand.nFakeOwn; k++) { // release the own fake edge clusters removed from the merged track
      uint8_t sector, row;
      uint32_t idx;
      getClusterRef(w.srcID, w.dirCE > 0 ? k : w.nCl - 1 - k, sector, row, idx);
      releaseCluster(absIndex(sector, row, idx));
    }
  }
  if (mParams->verbosity > 0) {
    LOGP(info, "TPCACMatcher: {} of {} afterburner winners survived the global refit", nOK, nMW);
  }
}

//______________________________________________
void TPCACMatcher::finalizeOutput()
{
  ///< copy the successfully refitted merged tracks to the output, with their cluster refs moved to the single output buffer;
  ///< redefine the matchID of the work tracks and the mergedID of the candidates as indices in the output
  std::vector<int> mw2out(mMergedWork.size(), -1);
  for (size_t i = 0; i < mMergedWork.size(); i++) {
    auto& mw = mMergedWork[i];
    if (!mw.ok) {
      continue;
    }
    const auto& buff = mw.trk.isAfterBurner() ? mRefsAB : mRefsAC;
    int ncl = mw.trk.getNClusters();
    uint32_t first = mw.trk.getClusterRef().getFirstEntry(), newFirst = mMergedRefs.size();
    mMergedRefs.insert(mMergedRefs.end(), buff.begin() + first, buff.begin() + first + clRefsSize(ncl));
    mw.trk.setClusterRef(newFirst, ncl);
    mw2out[i] = mMerged.size();
    (mw.trk.isAfterBurner() ? mABCands[mw.candID].mergedID : mACCands[mw.candID].mergedID) = mMerged.size();
    mMerged.push_back(mw.trk);
  }
  for (auto& w : mWork) {
    if (w.matchID >= 0) {
      w.matchID = mw2out[w.matchID];
    }
  }
  int nAB = 0;
  for (const auto& m : mMerged) {
    nAB += m.isAfterBurner();
  }
  LOGP(info, "TPCACMatcher: {} merged tracks: {} from A-C pairs, {} from the afterburner", mMerged.size(), mMerged.size() - nAB, nAB);
}
