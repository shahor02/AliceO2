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

/// \file MergedTPCTrack.h
/// \brief TPC track made of the A- and C-side pieces matched across the central electrode (or of one piece + other-side clusters)

#ifndef O2_MERGED_TPC_TRACK_H
#define O2_MERGED_TPC_TRACK_H

#include "DataFormatsTPC/TrackTPC.h"

namespace o2::trackstudy
{
/// Output of the TPCACMatcher: a regular TrackTPC (refitted with all its clusters for the new time0, both A and C side flags set)
/// whose cluster reference points to the cluster-refs vector produced together with the tracks (same layout as for standard TPC tracks).
/// For the A-C matched pairs both trackAID and trackCID are set. For the afterburner tracks (one TPC track + unused clusters of the
/// other side) only the ID of the original track side is set, while clIDABFirst/clIDABLast give the entries (in the sequence of the
/// clusters of this track, i.e. 0...getNClusters()-1) of the first and last added clusters.
struct MergedTPCTrack : o2::tpc::TrackTPC {
  int trackAID = -1;    ///< index of the A-side TPC track in the input TPC tracks, -1 if absent
  int trackCID = -1;    ///< index of the C-side TPC track in the input TPC tracks, -1 if absent
  int clIDABFirst = -1; ///< for the afterburner track: the 1st added cluster entry in the sequence of cluster IDs referred by the merged track
  int clIDABLast = -1;  ///< for the afterburner track: the last added cluster entry in the sequence of cluster IDs referred by the merged track

  bool isAfterBurner() const { return clIDABFirst >= 0; }

  ClassDefNV(MergedTPCTrack, 1);
};
} // namespace o2::trackstudy

#endif
