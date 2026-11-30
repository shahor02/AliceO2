// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

#include <vector>
#include <TStopwatch.h>
#include "DataFormatsGlobalTracking/RecoContainer.h"
#include "DataFormatsGlobalTracking/RecoContainerCreateTracksVariadic.h"
#include "TPCCalibration/VDriftHelper.h"
#include "TPCFastTransformPOD.h"
#include "ReconstructionDataFormats/GlobalTrackID.h"
#include "DetectorsBase/Propagator.h"
#include "DetectorsBase/GeometryManager.h"
#include "SimulationDataFormat/MCEventLabel.h"
#include "SimulationDataFormat/MCUtils.h"
#include "CommonUtils/NameConf.h"
#include "Framework/ConfigParamRegistry.h"
#include "Framework/CCDBParamSpec.h"
#include "Framework/ControlService.h"
#include "DetectorsCommonDataFormats/DetID.h"
#include "DetectorsBase/GRPGeomHelper.h"
#include "GlobalTrackingStudy/TPCTrackStudy.h"
#include "GPUO2InterfaceRefit.h"
#include "TPCBase/ParameterElectronics.h"
#include "CommonUtils/TreeStreamRedirector.h"
#include "Steer/MCKinematicsReader.h"
#include "GlobalTrackingStudy/TPCClusterSearch.h"
#include <algorithm>
#ifdef WITH_OPENMP
#include <omp.h>
#endif

namespace o2::trackstudy
{

using namespace o2::framework;
using DetID = o2::detectors::DetID;
using DataRequest = o2::globaltracking::DataRequest;

using PVertex = o2::dataformats::PrimaryVertex;
using V2TRef = o2::dataformats::VtxTrackRef;
using VTIndex = o2::dataformats::VtxTrackIndex;
using GTrackID = o2::dataformats::GlobalTrackID;
using TBracket = o2::math_utils::Bracketf_t;

using timeEst = o2::dataformats::TimeStampWithError<float, float>;

class TPCTrackStudySpec final : public Task
{
 public:
  TPCTrackStudySpec(std::shared_ptr<DataRequest> dr, std::shared_ptr<o2::base::GRPGeomRequest> gr, GTrackID::mask_t src, bool useMC)
    : mDataRequest(dr), mGGCCDBRequest(gr), mTracksSrc(src), mUseMC(useMC) {}
  ~TPCTrackStudySpec() final = default;
  void init(InitContext& ic) final;
  void run(ProcessingContext& pc) final;
  void endOfStream(EndOfStreamContext& ec) final;
  void finaliseCCDB(ConcreteDataMatcher& matcher, void* obj) final;
  void process(o2::globaltracking::RecoContainer& recoData);

 private:
  void updateTimeDependentParams(ProcessingContext& pc);
  void checkClusterSearch();
  std::shared_ptr<DataRequest> mDataRequest;
  std::shared_ptr<o2::base::GRPGeomRequest> mGGCCDBRequest;
  o2::tpc::VDriftHelper mTPCVDriftHelper{};
  const o2::gpu::TPCFastTransformPOD* mTPCCorrMaps{nullptr};
  bool mUseMC{false}; ///< MC flag
  bool mUseGPUModel{false};
  float mXRef = 0.;
  int mNMoves = 6;
  int mTFStart = 0;
  int mTFEnd = 999999999;
  int mTFCount = -1;
  bool mUseR = false;
  bool mRepRef = false;
  bool mCheckClusSearch = false;
  int mClusSearchThreads = 1;
  o2::tpc::TPCClusterSearch mClusSearch;
  std::unique_ptr<o2::utils::TreeStreamRedirector> mDBGOut;
  std::unique_ptr<o2::utils::TreeStreamRedirector> mDBGOutCl;
  float mITSROFrameLengthMUS = 0.;
  GTrackID::mask_t mTracksSrc{};
  o2::steer::MCKinematicsReader mcReader; // reader of MC information
  //
  // TPC data
  gsl::span<const o2::tpc::TPCClRefElem> mTPCTrackClusIdx;            ///< input TPC track cluster indices span
  gsl::span<const o2::tpc::TrackTPC> mTPCTracksArray;                 ///< input TPC tracks span
  gsl::span<const unsigned char> mTPCRefitterShMap;                   ///< externally set TPC clusters sharing map
  gsl::span<const unsigned int> mTPCRefitterOccMap;                   ///< externally set TPC clusters occupancy map
  const o2::tpc::ClusterNativeAccess* mTPCClusterIdxStruct = nullptr; ///< struct holding the TPC cluster indices
  gsl::span<const o2::MCCompLabel> mTPCTrkLabels;                     ///< input TPC Track MC labels
  std::unique_ptr<o2::gpu::GPUO2InterfaceRefit> mTPCRefitter;         ///< TPC refitter used for TPC tracks refit during the reconstruction
};

void TPCTrackStudySpec::init(InitContext& ic)
{
  o2::base::GRPGeomHelper::instance().setRequest(mGGCCDBRequest);
  mXRef = ic.options().get<float>("target-x");
  mNMoves = std::max(2, ic.options().get<int>("n-moves"));
  mUseR = ic.options().get<bool>("use-r-as-x");
  mRepRef = ic.options().get<bool>("repeat-ini-ref");
  mUseGPUModel = ic.options().get<bool>("use-gpu-fitter");
  mTFStart = ic.options().get<int>("tf-start");
  mTFEnd = ic.options().get<int>("tf-end");
  mCheckClusSearch = ic.options().get<bool>("check-clus-search");
  mClusSearchThreads = std::max(1, ic.options().get<int>("clus-search-threads"));
  if (mXRef < 0.) {
    mXRef = 0.;
  }
  mDBGOut = std::make_unique<o2::utils::TreeStreamRedirector>("tpc-trackStudy.root", "recreate");
  if (ic.options().get<bool>("dump-clusters")) {
    mDBGOutCl = std::make_unique<o2::utils::TreeStreamRedirector>("tpc-trackStudy-cl.root", "recreate");
  }
}

void TPCTrackStudySpec::run(ProcessingContext& pc)
{
  mTFCount++;
  if (mTFCount < mTFStart || mTFCount > mTFEnd) {
    LOGP(info, "Skipping TF {}", mTFCount);
    return;
  }

  o2::globaltracking::RecoContainer recoData;
  recoData.collectData(pc, *mDataRequest.get()); // select tracks of needed type, with minimal cuts, the real selected will be done in the vertexer
  updateTimeDependentParams(pc);                 // Make sure this is called after recoData.collectData, which may load some conditions
  process(recoData);

  if (mTFCount > mTFEnd) {
    LOGP(info, "Stopping processing after TF {}", mTFCount);
    pc.services().get<o2::framework::ControlService>().endOfStream();
    return;
  }
}

void TPCTrackStudySpec::updateTimeDependentParams(ProcessingContext& pc)
{
  o2::base::GRPGeomHelper::instance().checkUpdates(pc);
  mTPCVDriftHelper.extractCCDBInputs(pc);
  auto const& raw = pc.inputs().get<const char*>("corrMap");
  mTPCCorrMaps = &o2::gpu::TPCFastTransformPOD::get(raw);
  static bool initOnceDone = false;
  if (!initOnceDone) { // this params need to be queried only once
    initOnceDone = true;
    // none at the moment
  }
}

void TPCTrackStudySpec::process(o2::globaltracking::RecoContainer& recoData)
{
  static long counter = -1;
  auto prop = o2::base::Propagator::Instance();

  mTPCTracksArray = recoData.getTPCTracks();
  mTPCTrackClusIdx = recoData.getTPCTracksClusterRefs();
  mTPCClusterIdxStruct = &recoData.inputsTPCclusters->clusterIndex;
  mTPCRefitterShMap = recoData.clusterShMapTPC;
  mTPCRefitterOccMap = recoData.occupancyMapTPC;
  if (mCheckClusSearch) {
    checkClusterSearch();
  }

  std::vector<o2::InteractionTimeRecord> intRecs;
  if (mUseMC) { // extract MC tracks
    const o2::steer::DigitizationContext* digCont = nullptr;
    if (!mcReader.initFromDigitContext("collisioncontext.root")) {
      throw std::invalid_argument("initialization of MCKinematicsReader failed");
    }
    digCont = mcReader.getDigitizationContext();
    intRecs = digCont->getEventRecords();
    mTPCTrkLabels = recoData.getTPCTracksMCLabels();
  }
  if (mTPCTracksArray.size()) {
    LOGP(info, "Found {} TPC tracks", mTPCTracksArray.size());
    mTPCRefitter = std::make_unique<o2::gpu::GPUO2InterfaceRefit>(mTPCClusterIdxStruct, mTPCCorrMaps, prop->getNominalBz(), mTPCTrackClusIdx.data(), 0, mTPCRefitterShMap.data(), mTPCRefitterOccMap.data(), mTPCRefitterOccMap.size(), nullptr, o2::base::Propagator::Instance());
  }
  float vdriftTB = mTPCVDriftHelper.getVDriftObject().getVDrift() * o2::tpc::ParameterElectronics::Instance().ZbinWidth; // VDrift expressed in cm/TimeBin
  float tpcTBBias = mTPCVDriftHelper.getVDriftObject().getTimeOffset() / (8 * o2::constants::lhc::LHCBunchSpacingMUS);
  std::vector<short> clSector, clRow;
  std::vector<float> clX, clY, clZ;

  auto dumpClusters = [this] {
    static int tf = 0;
    const auto* corrMap = this->mTPCCorrMaps;
    for (int sector = 0; sector < 36; sector++) {
      float alp = ((sector % 18) * 20 + 10) * TMath::DegToRad();
      float sn = TMath::Sin(alp), cs = TMath::Cos(alp);
      for (int row = 0; row < 152; row++) {
        for (int ic = 0; ic < this->mTPCClusterIdxStruct->nClusters[sector][row]; ic++) {
          const auto cl = this->mTPCClusterIdxStruct->clusters[sector][row][ic];
          float x, y, z, xG, yG;
          corrMap->TransformIdeal(sector, row, cl.getPad(), cl.getTime(), x, y, z, 0);
          o2::math_utils::detail::rotateZ(x, y, xG, yG, sn, cs);
          LOGP(debug, "tf:{} s:{} r:{} p:{} t:{} qm:{} qt:{} f:{} x:{} y:{} z:{}", tf, sector, row, cl.getPad(), cl.getTime(), cl.getQmax(), cl.getQtot(), cl.getFlags(), x, y, z);
          (*mDBGOutCl) << "tpccl"
                       << "tf=" << tf << "sect=" << sector << "row=" << row << "pad=" << cl.getPad() << "time=" << cl.getTime() << "qmax=" << cl.getQmax() << "qtot=" << cl.getQtot()
                       << "sigT=" << cl.getSigmaTime() << "sigP=" << cl.getSigmaPad()
                       << "flags=" << cl.getFlags()
                       << "x=" << x << "y=" << y << "z=" << z << "xg=" << xG << "yg=" << yG
                       << "\n";
        }
      }
    }
    tf++;
  };

  if (mDBGOutCl) {
    dumpClusters();
  }

  for (size_t itr = 0; itr < mTPCTracksArray.size(); itr++) {
    auto tr = mTPCTracksArray[itr]; // create track copy
    int side = 0;
    if (tr.hasBothSidesClusters()) {
      continue;
    }
    side = tr.hasASideClustersOnly() ? 1 : -1;
    //=========================================================================
    // create refitted copy
    auto trackRefit = [itr, this](o2::track::TrackParCov& trc, float t) -> bool {
      float chi2Out = 0;
      int retVal = mUseGPUModel ? this->mTPCRefitter->RefitTrackAsGPU(trc, this->mTPCTracksArray[itr].getClusterRef(), t, &chi2Out, false, true) : this->mTPCRefitter->RefitTrackAsTrackParCov(trc, this->mTPCTracksArray[itr].getClusterRef(), t, &chi2Out, false, true);
      if (retVal < 0) {
        LOGP(warn, "Refit failed ({}) with time={}: track#{}[{}]", retVal, t, counter, trc.asString());
        return false;
      }
      return true;
    };

    auto trackProp = [&tr, itr, prop, this](o2::track::TrackParCov& trc) -> bool {
      if (!trc.rotate(tr.getAlpha())) {
        LOGP(warn, "Rotation to original track alpha {} failed, track#{}[{}]", tr.getAlpha(), counter, trc.asString());
        return false;
      }
      float xtgt = this->mXRef;
      if (mUseR && !trc.getXatLabR(this->mXRef, xtgt, prop->getNominalBz(), o2::track::DirInward)) {
        xtgt = 0;
        return false;
      }
      if (!prop->PropagateToXBxByBz(trc, xtgt)) {
        LOGP(warn, "Propagation to X={} failed, track#{}[{}]", xtgt, counter, trc.asString());
        return false;
      }
      return true;
    };

    auto prepClus = [this, &tr, &clSector, &clRow, &clX, &clY, &clZ](float t) { // extract cluster info
      clSector.clear();
      clRow.clear();
      clX.clear();
      clY.clear();
      clZ.clear();
      int count = tr.getNClusters();
      const o2::tpc::ClusterNative* cl = nullptr;
      for (int ic = count; ic--;) {
        uint8_t sector, row;
        cl = &tr.getCluster(this->mTPCTrackClusIdx, ic, *this->mTPCClusterIdxStruct, sector, row);
        clSector.push_back(sector);
        clRow.push_back(row);
        float x, y, z;
        mTPCCorrMaps->Transform(sector, row, cl->getPad(), cl->getTime(), x, y, z, t); // nominal time of the track
        clX.push_back(x);
        clY.push_back(y);
        clZ.push_back(z);
      }
    };

    //=========================================================================

    auto trf = tr.getOuterParam(); // we refit inward original track
    if (!trackRefit(trf, tr.getTime0()) || !trackProp(trf)) {
      continue;
    }

    // propagate original track
    if (!trackProp(tr)) {
      continue;
    }

    prepClus(tr.getTime0()); // original clusters
    counter++;
    // store results
    (*mDBGOut) << "tpcIni"
               << "counter=" << counter
               << "iniTrack=" << tr
               << "iniTrackRef=" << trf
               << "side=" << side
               << "time=" << tr.getTime0()
               << "clSector=" << clSector
               << "clRow=" << clRow
               << "clX=" << clX
               << "clY=" << clY
               << "clZ=" << clZ
               << "\n";

    float dz = 0;

    while (mUseMC) { // impose MC time in TPC timebin and refit inward after resetted covariance
      // extract MC truth
      const o2::MCTrack* mcTrack = nullptr;
      auto lbl = mTPCTrkLabels[itr];
      if (!lbl.isValid() || !(mcTrack = mcReader.getTrack(lbl))) {
        break;
      }
      long bc = intRecs[lbl.getEventID()].toLong(); // bunch crossing of the interaction
      float bcTB = bc / 8. + tpcTBBias;             // the same in TPC timebins, accounting for the TPC time bias
      // create MC truth track in O2 format
      std::array<float, 3> xyz{(float)mcTrack->GetStartVertexCoordinatesX(), (float)mcTrack->GetStartVertexCoordinatesY(), (float)mcTrack->GetStartVertexCoordinatesZ()},
        pxyz{(float)mcTrack->GetStartVertexMomentumX(), (float)mcTrack->GetStartVertexMomentumY(), (float)mcTrack->GetStartVertexMomentumZ()};
      TParticlePDG* pPDG = TDatabasePDG::Instance()->GetParticle(mcTrack->GetPdgCode());
      if (!pPDG) {
        break;
      }
      o2::track::TrackPar mctrO2(xyz, pxyz, TMath::Nint(pPDG->Charge() / 3), false);
      //
      // propagate it to the alpha/X of the reconstructed track
      if (!mctrO2.rotate(tr.getAlpha()) || !prop->PropagateToXBxByBz(mctrO2, tr.getX())) {
        break;
      }
      // now create a properly refitted track with correct time and distortions correction
      {
        auto trfm = tr.getOuterParam(); // we refit inward
        // impose MC time in TPC timebin and refit inward after resetted covariance
        if (!trackRefit(trfm, bcTB) || !trfm.rotate(tr.getAlpha()) || !prop->PropagateToXBxByBz(trfm, tr.getX())) {
          LOGP(warn, "Failed to propagate MC-time refitted track#{} [{}] to X/alpha of original track [{}]", counter, trfm.asString(), tr.asString());
          break;
        }
        // estimate Z shift in case of no-distortions
        dz = (tr.getTime0() - bcTB) * vdriftTB;
        if (tr.hasCSideClustersOnly()) {
          dz = -dz;
        }
        //
        prepClus(bcTB); // clusters for MC time
        (*mDBGOut) << "tpcMC"
                   << "counter=" << counter
                   << "movTrackRef=" << trfm
                   << "mcTrack=" << mctrO2
                   << "side=" << side
                   << "imposedTB=" << bcTB
                   << "dz=" << dz
                   << "clX=" << clX
                   << "clY=" << clY
                   << "clZ=" << clZ
                   << "\n";
      }
      break;
    }
    // refit and store the same track for a few compatible times
    float tmin = tr.getTime0() - tr.getDeltaTBwd();
    float tmax = tr.getTime0() + tr.getDeltaTFwd();
    for (int it = 0; it < mNMoves; it++) {
      float tb = tmin + it * (tmax - tmin) / (mNMoves - 1);
      auto trfm = tr.getOuterParam(); // we refit inward
      // impose time in TPC timebin and refit inward after resetted covariance
      if (!trackRefit(trfm, tb) || !trfm.rotate(tr.getAlpha()) || !prop->PropagateToXBxByBz(trfm, tr.getX())) {
        LOGP(warn, "Failed to propagate time={} refitted track#{} [{}] to X/alpha of original track [{}]", tb, counter, trfm.asString(), tr.asString());
        continue;
      }
      // estimate Z shift in case of no-distortions
      dz = (tr.getTime0() - tb) * vdriftTB;
      if (tr.hasCSideClustersOnly()) {
        dz = -dz;
      }
      //
      int mnm = mNMoves - 1;
      prepClus(tb); // clusters for MC time
      (*mDBGOut) << "tpcMov"
                 << "counter=" << counter
                 << "copy=" << it
                 << "maxCopy=" << mnm
                 << "movTrackRef=" << trfm;
      if (mRepRef) {
        (*mDBGOut) << "tpcMov"
                   << "iniTrackRef=" << trf << "time=" << tr.getTime0();
      }
      (*mDBGOut) << "tpcMov"
                 << "side=" << side
                 << "imposedTB=" << tb
                 << "dz=" << dz
                 << "clX=" << clX
                 << "clY=" << clY
                 << "clZ=" << clZ
                 << "\n";
    }
  }
}

void TPCTrackStudySpec::endOfStream(EndOfStreamContext& ec)
{
  mDBGOut.reset();
  mDBGOutCl.reset();
}

void TPCTrackStudySpec::finaliseCCDB(ConcreteDataMatcher& matcher, void* obj)
{
  if (o2::base::GRPGeomHelper::instance().finaliseCCDB(matcher, obj)) {
    return;
  }
  if (mTPCVDriftHelper.accountCCDBInputs(matcher, obj)) {
    return;
  }
}

void TPCTrackStudySpec::checkClusterSearch()
{
  // validate TPCClusterSearch: for every cluster of every TPC track, query the corrected position of this cluster
  // (for the track time) and check that the cluster itself is found; compare to the brute-force search for a subsample
  // and check that the multi-threaded queries give identical results
  struct Query {
    int sector = 0, row = 0;
    float tMUS = 0.f, y = 0.f, z = 0.f;
    uint32_t id = 0;
  };
  const float tb2mus = 8 * o2::constants::lhc::LHCBunchSpacingMUS;
  std::vector<Query> queries;
  for (const auto& tr : mTPCTracksArray) {
    if (tr.hasBothSidesClusters()) {
      continue;
    }
    for (int ic = 0; ic < tr.getNClusters(); ic++) {
      uint8_t sector, row;
      const auto& cl = tr.getCluster(mTPCTrackClusIdx, ic, *mTPCClusterIdxStruct, sector, row);
      Query q{sector, row, tr.getTime0() * tb2mus, 0.f, 0.f, uint32_t(&cl - mTPCClusterIdxStruct->clustersLinear)};
      float x;
      mTPCCorrMaps->Transform(sector, row, cl.getPad(), cl.getTime(), x, q.y, q.z, tr.getTime0());
      queries.push_back(q);
    }
  }
  TStopwatch sw;
  auto sett = mClusSearch.getSettings();
  sett.nThreads = mClusSearchThreads;
  mClusSearch.setSettings(sett);
  sw.Start();
  mClusSearch.init(*mTPCClusterIdxStruct, *mTPCCorrMaps);
  sw.Stop();
  const double tInit = sw.CpuTime();

  // 1) self-finding efficiency with a small window, serial
  const float dSmall = 0.05f, dLarge = 1.5f;
  std::vector<uint32_t> found;
  size_t nFoundSelf = 0, nFoundTot = 0;
  sw.Start();
  for (const auto& q : queries) {
    nFoundTot += mClusSearch.find(q.sector, q.row, q.tMUS, q.y, q.z, dSmall, dSmall, found);
    nFoundSelf += std::find(found.begin(), found.end(), q.id) != found.end();
  }
  sw.Stop();
  const double tSmall = sw.CpuTime();

  // 2) large window: serial reference and multi-threaded results
  std::vector<std::vector<uint32_t>> resSerial(queries.size()), resMT(queries.size());
  sw.Start();
  for (size_t iq = 0; iq < queries.size(); iq++) {
    const auto& q = queries[iq];
    mClusSearch.find(q.sector, q.row, q.tMUS, q.y, q.z, dLarge, dLarge, resSerial[iq]);
  }
  sw.Stop();
  const double tLarge = sw.CpuTime();
  sw.Start();
#ifdef WITH_OPENMP
#pragma omp parallel for schedule(dynamic, 64) num_threads(mClusSearchThreads)
#endif
  for (size_t iq = 0; iq < queries.size(); iq++) {
    const auto& q = queries[iq];
    mClusSearch.find(q.sector, q.row, q.tMUS, q.y, q.z, dLarge, dLarge, resMT[iq]);
  }
  sw.Stop();
  const double tLargeMTReal = sw.RealTime();
  size_t nMTMismatch = 0;
  for (size_t iq = 0; iq < queries.size(); iq++) {
    nMTMismatch += resSerial[iq] != resMT[iq];
  }

  // 3) brute force on a subsample
  const size_t bfStep = std::max(size_t(1), queries.size() / 2000);
  size_t nBF = 0, nBFMismatch = 0, nBFMissed = 0, nBFExtra = 0;
  std::vector<uint32_t> bf;
  sw.Start();
  for (size_t iq = 0; iq < queries.size(); iq += bfStep) {
    const auto& q = queries[iq];
    bf.clear();
    const float vtb = q.tMUS / tb2mus;
    const uint32_t off = mTPCClusterIdxStruct->clusterOffset[q.sector][q.row];
    for (uint32_t ic = 0; ic < mTPCClusterIdxStruct->nClusters[q.sector][q.row]; ic++) {
      const auto& cl = mTPCClusterIdxStruct->clusters[q.sector][q.row][ic];
      float x, y, z;
      mTPCCorrMaps->Transform(q.sector, q.row, cl.getPad(), cl.getTime(), x, y, z, vtb);
      if (std::abs(y - q.y) <= dLarge && std::abs(z - q.z) <= dLarge) {
        bf.push_back(off + ic);
      }
    }
    auto srch = resSerial[iq];
    std::sort(srch.begin(), srch.end());
    std::sort(bf.begin(), bf.end());
    nBF++;
    if (srch != bf) {
      nBFMismatch++;
      std::vector<uint32_t> diff;
      std::set_difference(bf.begin(), bf.end(), srch.begin(), srch.end(), std::back_inserter(diff));
      nBFMissed += diff.size();
      diff.clear();
      std::set_difference(srch.begin(), srch.end(), bf.begin(), bf.end(), std::back_inserter(diff));
      nBFExtra += diff.size();
    }
  }
  sw.Stop();
  const double tBF = sw.CpuTime();
  const double nq = std::max(size_t(1), queries.size());
  LOGP(info, "TPCClusterSearch check: {} clusters, init {:.3f} s ({} threads), {} queries", mTPCClusterIdxStruct->nClustersTotal, tInit, mClusSearchThreads, queries.size());
  LOGP(info, "  window {} cm: self-found {} of {} ({:.6f}), <found>={:.2f}, {:.3f} us/query", dSmall, nFoundSelf, queries.size(), nFoundSelf / nq, nFoundTot / nq, tSmall / nq * 1e6);
  LOGP(info, "  window {} cm: {:.3f} us/query serial, {:.3f} s real time with {} threads, MT mismatches: {}", dLarge, tLarge / nq * 1e6, tLargeMTReal, mClusSearchThreads, nMTMismatch);
  LOGP(info, "  brute force on {} queries: {:.3f} us/query, mismatches: {} (missed {}, extra {}), speed-up {:.1f}", nBF, tBF / std::max(size_t(1), nBF) * 1e6, nBFMismatch, nBFMissed, nBFExtra,
       nBF ? (tBF / nBF) / (tLarge / nq) : 0.);
}

DataProcessorSpec getTPCTrackStudySpec(GTrackID::mask_t srcTracks, GTrackID::mask_t srcClusters, bool useMC)
{
  std::vector<OutputSpec> outputs;
  Options opts{
    {"target-x", VariantType::Float, 70.f, {"Try to propagate to this radius"}},
    {"n-moves", VariantType::Int, 6, {"Number of moves in allow range"}},
    {"dump-clusters", VariantType::Bool, false, {"dump clusters"}},
    {"tf-start", VariantType::Int, 0, {"1st TF to process"}},
    {"tf-end", VariantType::Int, 999999999, {"last TF to process"}},
    {"use-gpu-fitter", VariantType::Bool, false, {"use GPU track model for refit instead of TrackParCov"}},
    {"repeat-ini-ref", VariantType::Bool, false, {"store ini-refit param with every moved track"}},
    {"check-clus-search", VariantType::Bool, false, {"validate and benchmark TPCClusterSearch helper on the track clusters"}},
    {"clus-search-threads", VariantType::Int, 1, {"number of threads for the TPCClusterSearch check"}},
    {"use-r-as-x", VariantType::Bool, false, {"Use radius instead of target sector X"}}};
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
  o2::tpc::VDriftHelper::requestCCDBInputs(dataRequest->inputs);
  dataRequest->inputs.emplace_back("corrMap", o2::header::gDataOriginTPC, "TPCCORRMAP", 0, Lifetime::Timeframe);

  return DataProcessorSpec{
    "tpc-track-study",
    dataRequest->inputs,
    outputs,
    AlgorithmSpec{adaptFromTask<TPCTrackStudySpec>(dataRequest, ggRequest, srcTracks, useMC)},
    opts};
}

} // namespace o2::trackstudy
