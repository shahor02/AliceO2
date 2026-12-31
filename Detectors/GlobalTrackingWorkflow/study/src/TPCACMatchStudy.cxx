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

/// \file TPCACMatchStudy.cxx
/// \brief DPL device running the TPC A-C side tracks matching (TPCACMatcher) and storing its output (and MC info) in ROOT trees
///
/// Outputs (written directly with TreeStreamRedirector, no DPL outputs):
///  - <output-file> (default tpc-merged-tracks.root), tree "mrg", 1 entry per TF:
///      tf, tracks (std::vector<MergedTPCTrack>), clRefs (std::vector<TPCClRefElem>, the cluster references of the tracks, same format
///      as for the standard TPC tracks); in the MC mode also: lbl (label of the merged track), lblA, lblC (labels of the source A/C
///      tracks, unset if absent), nABGood (number of the afterburner-added clusters having the track label), mcT0 (true interaction
///      time in TB, -1 if unknown), all std::vector with one entry per merged track
///  - <debug-file> (default tpc-acmatch-study.root), if debug-level > 0: trees "acCand" (A-C candidates, all for debug-level > 1,
///      winners only otherwise) and "abCand" (afterburner candidates), with MC info in the MC mode; in the MC mode also "truePair"
///      (all pairs of the A-side and C-side single-side tracks of the same MC particle, with their matching outcome)

#include <vector>
#include <unordered_map>
#include <TStopwatch.h>
#include "DataFormatsGlobalTracking/RecoContainer.h"
#include "DataFormatsTPC/WorkflowHelper.h"
#include "TPCFastTransformPOD.h"
#include "ReconstructionDataFormats/GlobalTrackID.h"
#include "DetectorsBase/Propagator.h"
#include "SimulationDataFormat/MCCompLabel.h"
#include "Framework/ConfigParamRegistry.h"
#include "Framework/CCDBParamSpec.h"
#include "Framework/ControlService.h"
#include "Framework/Task.h"
#include "DetectorsBase/GRPGeomHelper.h"
#include "CommonUtils/TreeStreamRedirector.h"
#include "Steer/MCKinematicsReader.h"
#include "GlobalTrackingStudy/TPCACMatchStudy.h"
#include "GlobalTrackingStudy/TPCACMatcher.h"
#include "GlobalTrackingStudy/MergedTPCTrack.h"

namespace o2::trackstudy
{

using namespace o2::framework;
using DataRequest = o2::globaltracking::DataRequest;
using GTrackID = o2::dataformats::GlobalTrackID;

class TPCACMatchStudySpec final : public Task
{
 public:
  TPCACMatchStudySpec(std::shared_ptr<DataRequest> dr, std::shared_ptr<o2::base::GRPGeomRequest> gr, bool useMC)
    : mDataRequest(dr), mGGCCDBRequest(gr), mUseMC(useMC) {}
  ~TPCACMatchStudySpec() final = default;
  void init(InitContext& ic) final;
  void run(ProcessingContext& pc) final;
  void endOfStream(EndOfStreamContext& ec) final;
  void finaliseCCDB(ConcreteDataMatcher& matcher, void* obj) final;

 private:
  void updateTimeDependentParams(ProcessingContext& pc);
  void process(o2::globaltracking::RecoContainer& recoData);
  void fillMCInfo(const o2::globaltracking::RecoContainer& recoData);
  void writeOutput();
  void writeDebug(const o2::globaltracking::RecoContainer& recoData);
  float getMCTime(const o2::MCCompLabel& lbl) const;
  o2::MCCompLabel getTrackLabel(int srcID) const { return (srcID >= 0 && srcID < (int)mTPCTrkLabels.size()) ? mTPCTrkLabels[srcID] : o2::MCCompLabel{}; }
  static bool sameParticle(const o2::MCCompLabel& a, const o2::MCCompLabel& b) { return a.isSet() && b.isSet() && a.getTrackEventSourceID() == b.getTrackEventSourceID(); }

  std::shared_ptr<DataRequest> mDataRequest;
  std::shared_ptr<o2::base::GRPGeomRequest> mGGCCDBRequest;
  const o2::gpu::TPCFastTransformPOD* mTPCCorrMaps{nullptr};
  bool mUseMC{false};     ///< MC flag
  bool mMCTimeOK{false};  ///< true MC interaction times are available
  int mDebugLevel = 1;    ///< 0: no debug trees, 1: A-C winners + afterburner candidates, 2: all A-C candidates
  int mTFStart = 0;
  int mTFEnd = 999999999;
  int mTFCount = -1;
  std::string mOutFileName{"tpc-merged-tracks.root"};
  std::string mDebugFileName{"tpc-acmatch-study.root"};
  std::unique_ptr<o2::utils::TreeStreamRedirector> mOut;
  std::unique_ptr<o2::utils::TreeStreamRedirector> mDBGOut;
  o2::steer::MCKinematicsReader mcReader;           ///< reader of the MC information
  std::vector<o2::InteractionTimeRecord> mIntRecs;  ///< MC interaction records (per collision)
  std::unordered_map<uint64_t, int> mMCEvent2Coll;  ///< (sourceID << 32 | eventID) -> collision index in mIntRecs
  o2::InteractionRecord mStartIR;                   ///< 1st IR of the TF
  gsl::span<const o2::MCCompLabel> mTPCTrkLabels;   ///< input TPC track MC labels
  TPCACMatcher mMatcher;
  // MC info of the merged tracks of the current TF
  std::vector<o2::MCCompLabel> mLbl, mLblA, mLblC;
  std::vector<int> mNABGood;
  std::vector<float> mMCT0;
};

//______________________________________________
void TPCACMatchStudySpec::init(InitContext& ic)
{
  o2::base::GRPGeomHelper::instance().setRequest(mGGCCDBRequest);
  mTFStart = ic.options().get<int>("tf-start");
  mTFEnd = ic.options().get<int>("tf-end");
  mDebugLevel = ic.options().get<int>("debug-level");
  mOutFileName = ic.options().get<std::string>("output-file");
  mDebugFileName = ic.options().get<std::string>("debug-file");
  mMatcher.init(); // the configurable params were already updated from the --configKeyValues in the workflow definition
  mOut = std::make_unique<o2::utils::TreeStreamRedirector>(mOutFileName.c_str(), "recreate");
  if (mDebugLevel > 0) {
    mDBGOut = std::make_unique<o2::utils::TreeStreamRedirector>(mDebugFileName.c_str(), "recreate");
  }
  if (mUseMC) { // the MC interaction times are needed to evaluate the true time of the tracks
    mMCTimeOK = mcReader.initFromDigitContext("collisioncontext.root");
    if (mMCTimeOK) {
      const auto* dc = mcReader.getDigitizationContext();
      mIntRecs = dc->getEventRecords();
      // the MC label refers to the (source, event) pair, the interaction record is per collision, which may combine several sources
      const auto& parts = dc->getEventParts();
      for (int icoll = 0; icoll < (int)parts.size(); icoll++) {
        for (const auto& part : parts[icoll]) {
          mMCEvent2Coll.emplace((uint64_t(part.sourceID) << 32) | uint32_t(part.entryID), icoll); // keeps the 1st collision of the event
        }
      }
    } else {
      LOGP(warn, "Failed to initialize MCKinematicsReader from collisioncontext.root, the true MC times will not be available");
    }
  }
}

//______________________________________________
void TPCACMatchStudySpec::run(ProcessingContext& pc)
{
  mTFCount++;
  if (mTFCount < mTFStart || mTFCount > mTFEnd) {
    LOGP(info, "Skipping TF {}", mTFCount);
    return;
  }
  o2::globaltracking::RecoContainer recoData;
  recoData.collectData(pc, *mDataRequest.get());
  updateTimeDependentParams(pc); // Make sure this is called after recoData.collectData, which may load some conditions
  process(recoData);
  if (mTFCount >= mTFEnd) {
    LOGP(info, "Stopping processing after TF {}", mTFCount);
    pc.services().get<o2::framework::ControlService>().endOfStream();
  }
}

//______________________________________________
void TPCACMatchStudySpec::updateTimeDependentParams(ProcessingContext& pc)
{
  o2::base::GRPGeomHelper::instance().checkUpdates(pc);
  auto const& raw = pc.inputs().get<const char*>("corrMap");
  mTPCCorrMaps = &o2::gpu::TPCFastTransformPOD::get(raw);
}

//______________________________________________
void TPCACMatchStudySpec::process(o2::globaltracking::RecoContainer& recoData)
{
  TStopwatch sw;
  if (!recoData.inputsTPCclusters) {
    LOGP(warn, "TF {}: no TPC clusters in the input (check --cluster-sources), skipping", mTFCount);
    return;
  }
  mStartIR = recoData.startIR;
  TPCACMatcher::Input inp;
  inp.clusters = &recoData.inputsTPCclusters->clusterIndex;
  inp.corrMap = mTPCCorrMaps;
  inp.tracks = recoData.getTPCTracks();
  inp.clRefs = recoData.getTPCTracksClusterRefs();
  inp.shMap = recoData.clusterShMapTPC;
  inp.occMap = recoData.occupancyMapTPC;
  if (mUseMC) {
    mTPCTrkLabels = recoData.getTPCTracksMCLabels();
  }
  mMatcher.process(inp, o2::base::Propagator::Instance()->getNominalBz());
  if (mUseMC) {
    fillMCInfo(recoData);
  }
  writeOutput();
  if (mDBGOut) {
    writeDebug(recoData);
  }
  sw.Stop();
  LOGP(info, "TF {}: TPC A-C matching of {} TPC tracks took {:.3f} s CPU, {:.3f} s real", mTFCount, inp.tracks.size(), sw.CpuTime(), sw.RealTime());
}

//______________________________________________
float TPCACMatchStudySpec::getMCTime(const o2::MCCompLabel& lbl) const
{
  ///< true interaction time (TB wrt the TF start) of the MC particle, -1 if unknown
  if (!mMCTimeOK || !lbl.isSet()) {
    return -1.f;
  }
  auto it = mMCEvent2Coll.find((uint64_t(lbl.getSourceID()) << 32) | uint32_t(lbl.getEventID()));
  if (it == mMCEvent2Coll.end() || it->second >= (int)mIntRecs.size()) {
    return -1.f;
  }
  return mIntRecs[it->second].differenceInBC(mStartIR) / 8.f;
}

//______________________________________________
void TPCACMatchStudySpec::fillMCInfo(const o2::globaltracking::RecoContainer& recoData)
{
  ///< MC labels of the merged tracks:
  ///<  - A-C pair: the common label if both pieces have the same particle label (fake flag if any of them is fake), otherwise the label of
  ///<    the longer piece with the fake flag set;
  ///<  - afterburner track: the label of the source track, with the fake flag set if less than half of the added clusters have this label.
  const auto& merged = mMatcher.getMergedTracks();
  const auto& refs = mMatcher.getMergedClusterRefs();
  const auto* clAcc = &recoData.inputsTPCclusters->clusterIndex;
  const auto* clLabels = clAcc->clustersMCTruth;
  mLbl.clear();
  mLblA.clear();
  mLblC.clear();
  mNABGood.clear();
  mMCT0.clear();
  for (const auto& m : merged) {
    auto lA = getTrackLabel(m.trackAID), lC = getTrackLabel(m.trackCID);
    o2::MCCompLabel lbl;
    int nGood = 0;
    if (m.isAfterBurner()) {
      lbl = m.trackAID >= 0 ? lA : lC;
      if (clLabels) {
        for (int i = m.clIDABFirst; i <= m.clIDABLast; i++) {
          uint8_t sector, row;
          uint32_t idx;
          m.getClusterReference(refs, i, sector, row, idx);
          for (const auto& cl : clLabels->getLabels(clAcc->clusterOffset[sector][row] + idx)) {
            if (sameParticle(cl, lbl)) {
              nGood++;
              break;
            }
          }
        }
        if (2 * nGood < m.clIDABLast - m.clIDABFirst + 1) {
          lbl.setFakeFlag();
        }
      }
    } else {
      const auto& tracks = recoData.getTPCTracks();
      bool aLonger = tracks[m.trackAID].getNClusters() >= tracks[m.trackCID].getNClusters();
      lbl = aLonger ? lA : lC;
      if (!sameParticle(lA, lC) || lA.isFake() || lC.isFake()) {
        lbl.setFakeFlag();
      }
    }
    mLbl.push_back(lbl);
    mLblA.push_back(lA);
    mLblC.push_back(lC);
    mNABGood.push_back(nGood);
    mMCT0.push_back(getMCTime(lbl));
  }
}

//______________________________________________
void TPCACMatchStudySpec::writeOutput()
{
  ///< store the merged tracks and their cluster refs (+MC info) as one entry per TF
  // copies are needed since the TreeStreamRedirector takes non-const references
  auto tracks = mMatcher.getMergedTracks();
  auto clRefs = mMatcher.getMergedClusterRefs();
  (*mOut) << "mrg"
          << "tf=" << mTFCount
          << "tracks=" << tracks
          << "clRefs=" << clRefs;
  if (mUseMC) {
    (*mOut) << "mrg"
            << "lbl=" << mLbl
            << "lblA=" << mLblA
            << "lblC=" << mLblC
            << "nABGood=" << mNABGood
            << "mcT0=" << mMCT0;
  }
  (*mOut) << "mrg"
          << "\n";
}

//______________________________________________
void TPCACMatchStudySpec::writeDebug(const o2::globaltracking::RecoContainer& recoData)
{
  ///< debug trees of the A-C and afterburner candidates
  const auto& work = mMatcher.getWorkTracks();
  const auto& tracks = recoData.getTPCTracks();
  for (const auto& cand : mMatcher.getACCandidates()) {
    if (mDebugLevel < 2 && cand.status != TPCACMatcher::ACWinner) {
      continue;
    }
    const auto &wA = work[cand.aID], &wC = work[cand.cID];
    auto trA = tracks[wA.srcID], trC = tracks[wC.srcID]; // copies for the streamer
    auto parA = wA.parCE, parC = wC.parCE;
    int status = cand.status, srcA = wA.srcID, srcC = wC.srcID, mergedID = cand.mergedID, nFakeA = cand.nFakeA, nFakeC = cand.nFakeC;
    float tStarProv = cand.tStarProv, chi2Prov = cand.chi2Prov, tStar = cand.tStar, chi2 = cand.chi2, dRowA = cand.dRowA, dRowC = cand.dRowC, xCross = cand.xCross;
    float tTouchA = wA.tTouch, tTouchC = wC.tTouch, time0A = wA.time0, time0C = wC.time0;
    int rowCEA = wA.rowCE, rowCEC = wC.rowCE, sectCEA = wA.sectorCE, sectCEC = wC.sectorCE;
    (*mDBGOut) << "acCand"
               << "tf=" << mTFCount << "status=" << status << "mergedID=" << mergedID
               << "srcA=" << srcA << "srcC=" << srcC << "trA=" << trA << "trC=" << trC << "parA=" << parA << "parC=" << parC
               << "time0A=" << time0A << "time0C=" << time0C << "tTouchA=" << tTouchA << "tTouchC=" << tTouchC
               << "rowCEA=" << rowCEA << "rowCEC=" << rowCEC << "sectCEA=" << sectCEA << "sectCEC=" << sectCEC
               << "tStarProv=" << tStarProv << "chi2Prov=" << chi2Prov << "tStar=" << tStar << "chi2=" << chi2
               << "dRowA=" << dRowA << "dRowC=" << dRowC << "xCross=" << xCross << "nFakeA=" << nFakeA << "nFakeC=" << nFakeC;
    if (mUseMC) {
      auto lA = getTrackLabel(srcA), lC = getTrackLabel(srcC);
      bool same = sameParticle(lA, lC);
      float mcT0 = getMCTime(lA);
      (*mDBGOut) << "acCand"
                 << "lblA=" << lA << "lblC=" << lC << "sameMC=" << same << "mcT0=" << mcT0;
    }
    (*mDBGOut) << "acCand"
               << "\n";
  }
  if (mUseMC) {
    // Denominator for the efficiency studies: all pairs of the A-side and C-side work tracks with the same MC particle label,
    // with the status of their A-C candidate (-1 if no candidate passed the provisional cuts) and the matching outcome
    std::unordered_map<uint64_t, std::vector<int>> lbl2work;
    for (int iw = 0; iw < (int)work.size(); iw++) {
      auto lbl = getTrackLabel(work[iw].srcID);
      if (lbl.isValid()) {
        lbl2work[lbl.getTrackEventSourceID()].push_back(iw);
      }
    }
    std::unordered_map<uint64_t, int> pairStatus; // (aID << 32 | cID) -> candidate status
    for (const auto& cand : mMatcher.getACCandidates()) {
      pairStatus[(uint64_t(cand.aID) << 32) | uint32_t(cand.cID)] = cand.status;
    }
    for (const auto& [key, wlist] : lbl2work) {
      for (int iwA : wlist) {
        for (int iwC : wlist) {
          const auto &wA = work[iwA], &wC = work[iwC];
          if (wA.side < 0 || wC.side > 0) {
            continue;
          }
          auto it = pairStatus.find((uint64_t(iwA) << 32) | uint32_t(iwC));
          int status = it == pairStatus.end() ? -1 : it->second, srcA = wA.srcID, srcC = wC.srcID;
          bool merged = wA.matchID >= 0 && wA.matchID == wC.matchID, usedA = wA.matchID >= 0, usedC = wC.matchID >= 0;
          int dirA = wA.dirCE, dirC = wC.dirCE, rowCEA = wA.rowCE, rowCEC = wC.rowCE, sectCEA = wA.sectorCE, sectCEC = wC.sectorCE;
          float tTouchA = wA.tTouch, tTouchC = wC.tTouch, marginA = wA.timeMargin(), marginC = wC.timeMargin();
          auto lbl = getTrackLabel(srcA);
          float mcT0 = getMCTime(lbl);
          auto trA = tracks[srcA], trC = tracks[srcC];
          auto parA = wA.parCE, parC = wC.parCE;
          (*mDBGOut) << "truePair"
                     << "tf=" << mTFCount << "status=" << status << "merged=" << merged << "usedA=" << usedA << "usedC=" << usedC
                     << "srcA=" << srcA << "srcC=" << srcC << "trA=" << trA << "trC=" << trC << "parA=" << parA << "parC=" << parC
                     << "dirA=" << dirA << "dirC=" << dirC << "rowCEA=" << rowCEA << "rowCEC=" << rowCEC << "sectCEA=" << sectCEA << "sectCEC=" << sectCEC
                     << "tTouchA=" << tTouchA << "tTouchC=" << tTouchC << "marginA=" << marginA << "marginC=" << marginC
                     << "lbl=" << lbl << "mcT0=" << mcT0 << "\n";
        }
      }
    }
  }
  const auto* clAcc = &recoData.inputsTPCclusters->clusterIndex;
  const auto* clLabels = mUseMC ? clAcc->clustersMCTruth : nullptr;
  for (const auto& cand : mMatcher.getABCandidates()) {
    const auto& w = work[cand.wID];
    auto tr = tracks[w.srcID];
    int status = cand.status, src = w.srcID, mergedID = cand.mergedID, nAB = cand.clusters.size(), nGaps = cand.nGaps, nFakeOwn = cand.nFakeOwn, side = w.side;
    float t0 = cand.t0, t0Wide = cand.t0Wide, chi2 = cand.chi2, tTouch = w.tTouch, time0 = w.time0;
    std::vector<int> rows;
    for (const auto& c : cand.clusters) {
      rows.push_back(c.row);
    }
    (*mDBGOut) << "abCand"
               << "tf=" << mTFCount << "status=" << status << "mergedID=" << mergedID << "src=" << src << "tr=" << tr << "side=" << side
               << "time0=" << time0 << "tTouch=" << tTouch << "t0=" << t0 << "t0Wide=" << t0Wide << "chi2=" << chi2
               << "nAB=" << nAB << "nGaps=" << nGaps << "nFakeOwn=" << nFakeOwn << "rows=" << rows;
    if (mUseMC) {
      auto lbl = getTrackLabel(src);
      int nGood = 0;
      if (clLabels) {
        for (const auto& c : cand.clusters) {
          for (const auto& cl : clLabels->getLabels(c.absIdx)) {
            if (sameParticle(cl, lbl)) {
              nGood++;
              break;
            }
          }
        }
      }
      float mcT0 = getMCTime(lbl);
      (*mDBGOut) << "abCand"
                 << "lbl=" << lbl << "nABGood=" << nGood << "mcT0=" << mcT0;
    }
    (*mDBGOut) << "abCand"
               << "\n";
  }
}

//______________________________________________
void TPCACMatchStudySpec::endOfStream(EndOfStreamContext& ec)
{
  mOut.reset();
  mDBGOut.reset();
}

//______________________________________________
void TPCACMatchStudySpec::finaliseCCDB(ConcreteDataMatcher& matcher, void* obj)
{
  if (o2::base::GRPGeomHelper::instance().finaliseCCDB(matcher, obj)) {
    return;
  }
}

//______________________________________________
DataProcessorSpec getTPCACMatchStudySpec(GTrackID::mask_t srcTracks, GTrackID::mask_t srcClusters, bool useMC)
{
  std::vector<OutputSpec> outputs;
  Options opts{
    {"tf-start", VariantType::Int, 0, {"1st TF to process"}},
    {"tf-end", VariantType::Int, 999999999, {"last TF to process"}},
    {"debug-level", VariantType::Int, 1, {"0: no debug trees, 1: A-C winners and afterburner candidates, 2: all A-C candidates"}},
    {"output-file", VariantType::String, "tpc-merged-tracks.root", {"output file for the merged tracks"}},
    {"debug-file", VariantType::String, "tpc-acmatch-study.root", {"output file for the debug trees"}}};
  auto dataRequest = std::make_shared<DataRequest>();
  dataRequest->requestTracks(srcTracks, useMC);
  dataRequest->requestClusters(srcClusters, useMC);
  auto ggRequest = std::make_shared<o2::base::GRPGeomRequest>(false,                             // orbitResetTime
                                                              true,                              // GRPECS=true
                                                              false,                             // GRPLHCIF
                                                              true,                              // GRPMagField
                                                              true,                              // askMatLUT
                                                              o2::base::GRPGeomRequest::Aligned, // geometry
                                                              dataRequest->inputs,
                                                              true);
  // note: the drift velocity is taken from the correction map (the same as used for the cluster transformation), no VDriftHelper is needed
  dataRequest->inputs.emplace_back("corrMap", o2::header::gDataOriginTPC, "TPCCORRMAP", 0, Lifetime::Timeframe);

  return DataProcessorSpec{
    "tpc-ac-match-study",
    dataRequest->inputs,
    outputs,
    AlgorithmSpec{adaptFromTask<TPCACMatchStudySpec>(dataRequest, ggRequest, useMC)},
    opts};
}

} // namespace o2::trackstudy
