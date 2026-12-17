// fstQA.C -- FST cluster QA: compare the FstHits of two MuDsts made from the same DAQ
// input with two cluster algorithms (e.g. original StFstScanRadiusClusterAlgo vs
// StFstStripGroupClusterAlgo). Same quantities as fstQA.py.
//
// Reads the split MuDst branches directly (MakeClass style), so no STAR libraries are
// needed: runs in plain root or root4star, ROOT5 or ROOT6.
//
//   root -b -q 'fstQA.C("old.MuDst.root", "new.MuDst.root", "scan-radius", "strip-group", "fstQA")'
//   (wildcards allowed: "old/*.MuDst.root")
// ROOT5 / root4star (CINT) must compile it with ACLiC -- note the "+":
//   root4star -b -q 'fstQA.C+("old.MuDst.root", "new.MuDst.root", "scan-radius", "strip-group", "fstQA")'
// Run interpreted under CINT, it only prints this reminder. ROOT6 works either way.
//
// Output: <out>.pdf (overlays normalised per event; last page: raw hits vs phi strips and
//         charge vs raw hits per cluster), <out>.root (histograms),
//         <out>_summary.txt
// Events are matched by (run id, event id); hits of unmatched events are ignored.

#if defined(__CINT__) && !defined(__MAKECINT__) && !defined(__CLING__)
// ROOT5 interpreter: CINT cannot run this macro, ask for the compiled version
void fstQA(const char * = "", const char * = "", const char * = "old", const char * = "new", const char * = "fstQA")
{
   cout << "fstQA: with ROOT5 run it compiled (note the +):  root4star -b -q 'fstQA.C+(\"old.MuDst.root\", \"new.MuDst.root\", \"scan-radius\", \"strip-group\", \"fstQA\")'" << endl;
}
#else

// the only symbol the ACLiC dictionary needs; the implementation is hidden from rootcint (ROOT5)
void fstQA(const char *oldFiles, const char *newFiles,
           const char *oldLabel = "old", const char *newLabel = "new", const char *out = "fstQA");

#if !defined(__MAKECINT__) || defined(__CLING__)

#include "TChain.h"
#include "TBranch.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TFile.h"
#include "TMath.h"
#include "TString.h"
#include <map>
#include <vector>
#include <utility>
#include <fstream>
#include <iostream>
#include <algorithm>

namespace fstqa {

enum {
   kMaxHit = 40000,   // FstHit entries per event: at most one per strip, and the FST has 36 x 1024 strips
   kMaxEvt = 10,      // MuEvent entries per event (normally 1)
   kNCells = 36864,   // FST strips = geoId range (36 wedges x 1024)
   kMaxRaw = 36864,   // FstRawHit entries per event: at most one per strip
   kMaxTb  = 9        // time bins stored per raw hit
};

// MakeClass-style reader of the FST branches of one MuDst chain
struct Reader {
   TChain *ch;
   Int_t nEvt, nHit, nRaw;
   Int_t runId[kMaxEvt], evtId[kMaxEvt];
   UInt_t hp[kMaxHit];
   Float_t rStrip[kMaxHit], phiStrip[kMaxHit], q[kMaxHit], qErr[kMaxHit];
   UChar_t nRawHits[kMaxHit], nRawHitsR[kMaxHit], nRawHitsPhi[kMaxHit], maxTb[kMaxHit];
   Double_t x[kMaxHit], y[kMaxHit], z[kMaxHit];
   Int_t rawGeo[kMaxRaw], rawChan[kMaxRaw], rawSeed[kMaxRaw];
   UChar_t rawMaxTb[kMaxRaw];
   Float_t rawQ[kMaxRaw][kMaxTb];
   Int_t cell[kNCells];          // geoId -> raw-hit index in this event, -1 if no raw hit
   Int_t rawSensor[kMaxRaw];

   Reader(const char *files) {
      ch = new TChain("MuDst");
      ch->Add(files);
      ch->SetMakeClass(1);
      ch->SetBranchStatus("*", 0);
      nRaw = 0;
      for (int c = 0; c < kNCells; c++) cell[c] = -1;
      const char *on[] = {"MuEvent", "MuEvent.mEventInfo.mRunId", "MuEvent.mEventInfo.mId", "FstRawHit",
                          "FstRawHit.mGeoId", "FstRawHit.mChannelId", "FstRawHit.mSeedhitflag", "FstRawHit.mMaxTimeBin", "FstRawHit.mCharge[9]",
                          "FstHit", "FstHit.mHardwarePosition", "FstHit.mMeanRStrip", "FstHit.mMeanPhiStrip",
                          "FstHit.mCharge", "FstHit.mChargeErr", "FstHit.mNRawHits", "FstHit.mNRawHitsR",
                          "FstHit.mNRawHitsPhi", "FstHit.mMaxTimeBin", "FstHit.mXYZ.fX", "FstHit.mXYZ.fY", "FstHit.mXYZ.fZ"};
      for (size_t i = 0; i < sizeof(on) / sizeof(on[0]); i++) ch->SetBranchStatus(on[i], 1);
      ch->SetBranchAddress("MuEvent", &nEvt);
      ch->SetBranchAddress("MuEvent.mEventInfo.mRunId", runId);
      ch->SetBranchAddress("MuEvent.mEventInfo.mId", evtId);
      ch->SetBranchAddress("FstRawHit", &nRaw);
      ch->SetBranchAddress("FstRawHit.mGeoId", rawGeo);
      ch->SetBranchAddress("FstRawHit.mChannelId", rawChan);
      ch->SetBranchAddress("FstRawHit.mSeedhitflag", rawSeed);
      ch->SetBranchAddress("FstRawHit.mMaxTimeBin", rawMaxTb);
      ch->SetBranchAddress("FstRawHit.mCharge[9]", rawQ);
      ch->SetBranchAddress("FstHit", &nHit);
      ch->SetBranchAddress("FstHit.mHardwarePosition", hp);
      ch->SetBranchAddress("FstHit.mMeanRStrip", rStrip);
      ch->SetBranchAddress("FstHit.mMeanPhiStrip", phiStrip);
      ch->SetBranchAddress("FstHit.mCharge", q);
      ch->SetBranchAddress("FstHit.mChargeErr", qErr);
      ch->SetBranchAddress("FstHit.mNRawHits", nRawHits);
      ch->SetBranchAddress("FstHit.mNRawHitsR", nRawHitsR);
      ch->SetBranchAddress("FstHit.mNRawHitsPhi", nRawHitsPhi);
      ch->SetBranchAddress("FstHit.mMaxTimeBin", maxTb);
      ch->SetBranchAddress("FstHit.mXYZ.fX", x);
      ch->SetBranchAddress("FstHit.mXYZ.fY", y);
      ch->SetBranchAddress("FstHit.mXYZ.fZ", z);
   }

   bool load(Long64_t i) {
      for (int k = 0; k < nRaw && k < kMaxRaw; k++)            // clear the previous event's cells
         if (rawGeo[k] >= 0 && rawGeo[k] < kNCells) cell[rawGeo[k]] = -1;
      nRaw = 0;
      if (ch->GetEntry(i) <= 0) return false;
      if (nEvt > kMaxEvt || nHit > kMaxHit || nRaw > kMaxRaw) {   // cannot happen for FST data; sanity check
         std::cout << "fstQA: entry " << i << " has " << nEvt << " MuEvent / " << nHit << " FstHit / " << nRaw << " FstRawHit entries, above the array size; skipped" << std::endl;
         nRaw = 0;
         return false;
      }
      for (int k = 0; k < nRaw; k++) {
         const int strip = rawChan[k] % 1024;
         rawSensor[k] = strip < 512 ? 0 : strip / 256 - 1;        // as StFstRawHit::getSensor()
         if (rawGeo[k] >= 0 && rawGeo[k] < kNCells) cell[rawGeo[k]] = k;
      }
      return nEvt > 0;
   }

   // Seed raw hits in one cluster (FstHit). The MuDst does not link a hit to its raw
   // hits, so the cluster's strips are found from geometry: a window of nPhi phi strips
   // containing int(phi) and, along r, the hit's r strip (nR = 1) or all r strips of the
   // sensor up to it (original algorithm, nR > 1). A window fits if its raw hits (all, or
   // only the seeds) number exactly nRawHits; ties are broken by the charge-weighted phi,
   // then by the charge sum closest to the hit's charge. -1 = no window fits.
   // Checked against exact counts on 100 events: 99.98% exact (same as fstQA.py).
   int seedCount(int i) const {
      const int hpos = (int) hp[i];
      const int wedge = (hpos - 1) / 3 + 1, sensor = (hpos - 1) % 3;
      const int rmax = (int) rStrip[i], phint = (int) TMath::Floor(phiStrip[i]);
      const int n = nRawHits[i], nr = nRawHitsR[i], nphi = nRawHitsPhi[i];
      const int rlo = nr == 1 ? rmax : (sensor == 0 ? 0 : 4);
      bool found = false;
      int bestBad = 0, bestA = 0, bestNs = -1;
      double bestDq = 0;
      std::vector<int> mem, use;
      for (int a = phint - nphi + 1; a <= phint; a++) {
         mem.clear();
         for (int rr = rlo; rr <= rmax; rr++)
            for (int pp = a; pp < a + nphi; pp++) {
               if (rr < 0 || rr > 7 || pp < 0 || pp > 127) continue;
               const int k = cell[(wedge - 1) * 1024 + rr * 128 + pp];
               if (k >= 0 && rawSensor[k] == sensor) mem.push_back(k);
            }
         for (int kind = 0; kind < 2; kind++) {             // 0: all raw hits in the window, 1: only its seeds
            use.clear();
            for (size_t m = 0; m < mem.size(); m++) if (kind == 0 || rawSeed[mem[m]] == 1) use.push_back(mem[m]);
            if ((int) use.size() != n) continue;
            double sums[kMaxTb + 1];
            for (int t = 0; t <= kMaxTb; t++) sums[t] = 0;
            double sw = 0, swp = 0;
            int ns = 0;
            for (size_t m = 0; m < use.size(); m++) {
               const int k = use[m];
               for (int t = 0; t < kMaxTb; t++) sums[t] += rawQ[k][t];
               const double qp = rawQ[k][rawMaxTb[k] < kMaxTb ? rawMaxTb[k] : kMaxTb - 1];
               sums[kMaxTb] += qp;
               const double wq = qp > 0 ? qp : 0;
               sw += wq; swp += wq * (rawGeo[k] % 128);
               if (rawSeed[k] == 1) ++ns;
            }
            double dq = 1e30;
            for (int t = 0; t <= kMaxTb; t++) dq = TMath::Min(dq, TMath::Abs(sums[t] - q[i]));
            dq /= TMath::Max((double) TMath::Abs(q[i]), 1.);
            const double mean = sw > 0 ? swp / sw : a;
            const double dphi = TMath::Max(0., TMath::Max(phint - mean, mean - (phint + 1)));
            const int bad = dphi > 0.05 ? 1 : 0;
            if (!found || bad < bestBad || (bad == bestBad && (dq < bestDq || (dq == bestDq && a < bestA)))) {
               found = true; bestBad = bad; bestDq = dq; bestA = a; bestNs = ns;
            }
         }
      }
      return found ? bestNs : -1;
   }
};

// histograms of one input
struct Hists {
   TString tag;
   std::vector<TH1D *> h;
   TH1D *nHitEvt;
   TH2D *xy;
   TH2D *rawVsPhi;   // raw hits per cluster vs phi strips per cluster
   TH2D *qVsRaw;     // charge vs raw hits per cluster
   std::vector<double> charge, snr;
   double nHitsMultiR, nPhi1, nPhi2, nPhi3, sumNRaw, sumErr, nFrac, nRawTot, nSeed1, nSeed2, nSeed3, sumSeeds, nMatched, nUnmatched;
   Long64_t nHits, perDisk[4], perTb[10];

   Hists(const char *t, int maxHits) : tag(t), nHitsMultiR(0), nPhi1(0), nPhi2(0), nPhi3(0), sumNRaw(0), sumErr(0), nFrac(0), nRawTot(0), nSeed1(0), nSeed2(0), nSeed3(0), sumSeeds(0), nMatched(0), nUnmatched(0), nHits(0) {
      for (int i = 0; i < 4; i++) perDisk[i] = 0;
      for (int i = 0; i < 10; i++) perTb[i] = 0;
      // order and binning as in fstQA.py
      h.push_back(new TH1D("disk_" + tag,        ";disk;hits / event / bin", 3, 0.5, 3.5));
      h.push_back(new TH1D("wedge_" + tag,       ";wedge (1-36);hits / event / bin", 36, 0.5, 36.5));
      h.push_back(new TH1D("sensor_" + tag,      ";sensor (0 inner, 1-2 outer);hits / event / bin", 3, -0.5, 2.5));
      h.push_back(new TH1D("rStrip_" + tag,      ";mean r strip;hits / event / bin", 36, -0.5, 8.5));
      h.push_back(new TH1D("phiStrip_" + tag,    ";mean phi strip;hits / event / bin", 128, 0, 128));
      h.push_back(new TH1D("phiFrac_" + tag,     ";phi strip, fractional part (0 = int-truncated);hits / event / bin", 50, 0, 1));
      h.push_back(new TH1D("charge_" + tag,      ";charge [ADC];hits / event / bin", 100, 0, 4000));
      h.push_back(new TH1D("chargeErr_" + tag,   ";charge error [ADC];hits / event / bin", 80, 0, 80));
      h.push_back(new TH1D("nRawHits_" + tag,    ";raw hits per cluster;hits / event / bin", 30, 0.5, 30.5));
      h.push_back(new TH1D("nRawHitsR_" + tag,   ";r strips per cluster;hits / event / bin", 8, 0.5, 8.5));
      h.push_back(new TH1D("nRawHitsPhi_" + tag, ";phi strips per cluster;hits / event / bin", 30, 0.5, 30.5));
      h.push_back(new TH1D("nSeeds_" + tag,      ";seed raw hits per cluster;hits / event / bin", 30, 0.5, 30.5));
      h.push_back(new TH1D("snr_" + tag,         ";charge / charge error;hits / event / bin", 100, 0, 200));
      h.push_back(new TH1D("maxTb_" + tag,       ";max time bin;hits / event / bin", 10, -0.5, 9.5));
      h.push_back(new TH1D("globalR_" + tag,     ";global r = #sqrt{x^{2}+y^{2}} [cm];hits / event / bin", 120, 0, 30));
      h.push_back(new TH1D("globalPhi_" + tag,   ";global #phi [rad];hits / event / bin", 144, -TMath::Pi(), TMath::Pi()));
      h.push_back(new TH1D("globalZ_" + tag,     ";global z [cm];hits / event / bin", 160, 145, 185));
      nHitEvt = new TH1D("nHitEvt_" + tag, ";hits per event;events", 50, 0, maxHits + 2);
      xy = new TH2D("globalXY_" + tag, ";global x [cm];global y [cm]", 240, -30, 30, 240, -30, 30);
      rawVsPhi = new TH2D("nRawHitsVsPhi_" + tag, ";phi strips per cluster;raw hits per cluster", 64, 0.5, 64.5, 64, 0.5, 64.5);
      qVsRaw = new TH2D("chargeVsNRawHits_" + tag, ";raw hits per cluster;charge [ADC]", 64, 0.5, 64.5, 100, 0, 10000);
   }

   void fill(const Reader &r) {
      nHitEvt->Fill(r.nHit);
      nRawTot += r.nRaw;
      for (int i = 0; i < r.nHit; i++) {
         const int hpos = (int) r.hp[i];                 // = 1 + (wedge-1)*3 + sensor
         const int wedge = (hpos - 1) / 3 + 1, sensor = (hpos - 1) % 3, disk = (wedge - 1) / 12 + 1;
         const double s = r.qErr[i] > 0 ? r.q[i] / r.qErr[i] : 0;
         const double frac = r.phiStrip[i] - TMath::Floor(r.phiStrip[i]);
         const int nseed = r.seedCount(i);
         const double v[17] = {(double) disk, (double) wedge, (double) sensor, r.rStrip[i], r.phiStrip[i], frac,
                               r.q[i], r.qErr[i], (double) r.nRawHits[i], (double) r.nRawHitsR[i], (double) r.nRawHitsPhi[i],
                               (double) nseed, s,
                               (double) r.maxTb[i], TMath::Sqrt(r.x[i] * r.x[i] + r.y[i] * r.y[i]), TMath::ATan2(r.y[i], r.x[i]), r.z[i]};
         for (int k = 0; k < 17; k++) h[k]->Fill(v[k]);
         if (nseed < 0) ++nUnmatched; else { ++nMatched; sumSeeds += nseed; }
         if (nseed == 1) ++nSeed1; else if (nseed == 2) ++nSeed2; else if (nseed >= 3) ++nSeed3;
         xy->Fill(r.x[i], r.y[i]);
         rawVsPhi->Fill(r.nRawHitsPhi[i], r.nRawHits[i]);
         qVsRaw->Fill(r.nRawHits[i], r.q[i]);
         ++nHits;
         if (disk >= 1 && disk <= 3) ++perDisk[disk];
         if (r.maxTb[i] < 10) ++perTb[r.maxTb[i]];
         if (r.nRawHitsR[i] > 1) ++nHitsMultiR;
         if (r.nRawHitsPhi[i] == 1) ++nPhi1; else if (r.nRawHitsPhi[i] == 2) ++nPhi2; else if (r.nRawHitsPhi[i] >= 3) ++nPhi3;
         sumNRaw += r.nRawHits[i];
         sumErr += r.qErr[i];
         if (frac > 1e-4) ++nFrac;
         charge.push_back(r.q[i]);
         snr.push_back(s);
      }
   }

   std::vector<std::pair<TString, TString> > summary(Long64_t nev) {
      std::vector<std::pair<TString, TString> > s;
      const double n = nHits > 0 ? nHits : 1;
      s.push_back(std::make_pair(TString("events"), TString::Format("%lld", nev)));
      s.push_back(std::make_pair(TString("hits"), TString::Format("%lld", nHits)));
      s.push_back(std::make_pair(TString("hits / event"), TString::Format("%.2f", nHits / (double) nev)));
      s.push_back(std::make_pair(TString("raw hits / event (input)"), TString::Format("%.2f", nRawTot / nev)));
      s.push_back(std::make_pair(TString("hits per disk 1/2/3"), TString::Format("%lld/%lld/%lld", perDisk[1], perDisk[2], perDisk[3])));
      s.push_back(std::make_pair(TString("frac. clusters with >1 r strip"), TString::Format("%.3f", nHitsMultiR / n)));
      s.push_back(std::make_pair(TString("frac. clusters with 1/2/>=3 phi strips"), TString::Format("%.3f/%.3f/%.3f", nPhi1 / n, nPhi2 / n, nPhi3 / n)));
      s.push_back(std::make_pair(TString("mean raw hits / cluster"), TString::Format("%.2f", sumNRaw / n)));
      s.push_back(std::make_pair(TString("mean seed raw hits / cluster"), TString::Format("%.2f", nMatched > 0 ? sumSeeds / nMatched : 0.)));
      s.push_back(std::make_pair(TString("frac. clusters with 1/2/>=3 seed raw hits"), TString::Format("%.3f/%.3f/%.3f", nSeed1 / n, nSeed2 / n, nSeed3 / n)));
      s.push_back(std::make_pair(TString("clusters not matched to raw hits"), TString::Format("%.0f", nUnmatched)));
      s.push_back(std::make_pair(TString("median charge"), TString::Format("%.1f", charge.empty() ? 0. : TMath::Median((Long64_t) charge.size(), &charge[0]))));
      s.push_back(std::make_pair(TString("mean charge error"), TString::Format("%.2f", sumErr / n)));
      s.push_back(std::make_pair(TString("median S/N"), TString::Format("%.1f", snr.empty() ? 0. : TMath::Median((Long64_t) snr.size(), &snr[0]))));
      s.push_back(std::make_pair(TString("frac. phi with non-zero fractional part"), TString::Format("%.3f", nFrac / n)));
      int last = 2;
      for (int i = 3; i < 10; i++) if (perTb[i] > 0) last = i;
      TString tb;
      for (int i = 0; i <= last; i++) tb += TString::Format(i ? "/%lld" : "%lld", perTb[i]);
      s.push_back(std::make_pair(TString("max time bin 0/1/2/..."), tb));
      return s;
   }
};

} // namespace fstqa


void fstQA(const char *oldFiles, const char *newFiles, const char *oldLabel, const char *newLabel, const char *out)
{
   using namespace fstqa;
   Reader &A = *new Reader(oldFiles), &B = *new Reader(newFiles);   // on the heap: several MB of arrays each
   const Long64_t nA = A.ch->GetEntries(), nB = B.ch->GetEntries();
   if (nA == 0 || nB == 0) { std::cout << "fstQA: no entries in " << (nA ? newFiles : oldFiles) << std::endl; return; }

   // index the old file by (run, event id)
   std::map<std::pair<int, int>, Long64_t> idxA;
   for (Long64_t i = 0; i < nA; i++) {
      Long64_t local = A.ch->LoadTree(i);
      if (local < 0) break;
      A.ch->GetTree()->GetBranch("MuEvent")->GetEntry(local);   // reads the enabled run/event id sub-branches too
      if (A.nEvt > 0 && A.nEvt <= kMaxEvt) idxA[std::make_pair(A.runId[0], A.evtId[0])] = i;
   }

   // first pass over the new file: matched entries and the largest hit count (for binning)
   std::vector<std::pair<Long64_t, Long64_t> > pairs;   // (entry in A, entry in B)
   int maxHits = 1;
   for (Long64_t j = 0; j < nB; j++) {
      if (!B.load(j)) continue;
      std::map<std::pair<int, int>, Long64_t>::iterator it = idxA.find(std::make_pair(B.runId[0], B.evtId[0]));
      if (it == idxA.end()) continue;
      pairs.push_back(std::make_pair(it->second, j));
      maxHits = std::max(maxHits, B.nHit);
   }
   const Long64_t nev = pairs.size();
   if (nev == 0) { std::cout << "fstQA: no common (run, event id): are these the same input?" << std::endl; return; }

   TFile *fout = new TFile(TString(out) + ".root", "RECREATE");
   // hits/event range: the larger of the two inputs
   std::vector<int> nrA, nrB;
   for (Long64_t k = 0; k < nev; k++) {
      if (A.load(pairs[k].first)) maxHits = std::max(maxHits, A.nHit);
   }
   Hists HA("old", maxHits), HB("new", maxHits);
   TH2D *scat = new TH2D("nHitEvt_newVsOld", TString::Format(";hits per event, %s;hits per event, %s", oldLabel, newLabel),
                         60, 0, maxHits + 2, 60, 0, maxHits + 2);
   std::vector<int> dn;
   for (Long64_t k = 0; k < nev; k++) {
      if (!A.load(pairs[k].first) || !B.load(pairs[k].second)) continue;
      HA.fill(A); HB.fill(B);
      scat->Fill(A.nHit, B.nHit);
      dn.push_back(B.nHit - A.nHit);
      nrA.push_back(A.nRaw); nrB.push_back(B.nRaw);
   }
   int dmin = 0, dmax = 0, rawDiff = 0;
   double dsum = 0, dsum2 = 0;
   for (size_t k = 0; k < dn.size(); k++) {
      dmin = std::min(dmin, dn[k]); dmax = std::max(dmax, dn[k]); dsum += dn[k]; dsum2 += dn[k] * (double) dn[k];
      if (nrA[k] != nrB[k]) ++rawDiff;
   }
   const double nd = dn.empty() ? 1 : dn.size();
   TH1D *hdn = new TH1D("nHitEvt_newMinusOld", TString::Format(";hits per event: %s - %s;events", newLabel, oldLabel),
                        dmax - dmin + 1, dmin - 0.5, dmax + 0.5);
   for (size_t k = 0; k < dn.size(); k++) hdn->Fill(dn[k]);

   // summary
   std::vector<std::pair<TString, TString> > sa = HA.summary(nev), sb = HB.summary(nev);
   TString txt;
   txt += "FST cluster QA\n";
   txt += TString::Format("  %s: %s\n  %s: %s\n", oldLabel, oldFiles, newLabel, newFiles);
   txt += TString::Format("events: %s %lld, %s %lld, matched by (run, event id) %lld\n", oldLabel, nA, newLabel, nB, nev);
   txt += TString::Format("input check: events whose raw-hit count differs: %d  (should be 0 for the same DAQ input and raw-hit settings)\n", rawDiff);
   txt += TString::Format("per event hits (%s - %s): mean %.2f, rms %.2f, min %d, max %d\n\n", newLabel, oldLabel,
                          dsum / nd, TMath::Sqrt(TMath::Max(0., dsum2 / nd - (dsum / nd) * (dsum / nd))), dmin, dmax);
   txt += TString::Format("%-40s  %22s  %22s\n", "quantity", oldLabel, newLabel);
   for (size_t i = 0; i < sa.size(); i++)
      txt += TString::Format("%-40s  %22s  %22s\n", sa[i].first.Data(), sa[i].second.Data(), sb[i].second.Data());
   std::cout << txt.Data();
   std::ofstream fsum((TString(out) + "_summary.txt").Data());
   fsum << txt.Data();
   fsum.close();

   // plots
   gStyle->SetOptStat(0);
   const TString pdf = TString(out) + ".pdf";
   TCanvas *c = new TCanvas("fstQA", "FST cluster QA", 1500, 500);
   c->Divide(3, 1);
   c->cd(1);
   HA.nHitEvt->SetLineColor(kBlue + 1); HB.nHitEvt->SetLineColor(kRed + 1);
   HA.nHitEvt->SetLineWidth(2); HB.nHitEvt->SetLineWidth(2);
   HA.nHitEvt->SetMaximum(1.15 * TMath::Max(HA.nHitEvt->GetMaximum(), HB.nHitEvt->GetMaximum()));
   HA.nHitEvt->Draw("hist"); HB.nHitEvt->Draw("hist same");
   TLegend *l0 = new TLegend(0.6, 0.75, 0.88, 0.88);
   l0->AddEntry(HA.nHitEvt, oldLabel, "l"); l0->AddEntry(HB.nHitEvt, newLabel, "l"); l0->Draw();
   c->cd(2); scat->Draw("colz");
   c->cd(3); hdn->SetFillColor(kGreen + 2); hdn->Draw("hist");
   std::vector<TCanvas *> pages;
   pages.push_back(c);

   const bool logy[17] = {false, false, false, false, false, true, true, true, true, true, true, true, true, false, false, false, false};
   for (size_t p0 = 0; p0 < HA.h.size(); p0 += 4) {
      TCanvas *cp = new TCanvas(TString::Format("fstQA_%d", (int) p0), "", 1200, 850);
      cp->Divide(2, 2);
      for (size_t k = p0; k < p0 + 4 && k < HA.h.size(); k++) {
         cp->cd(k - p0 + 1);
         gPad->SetLogy(logy[k]);
         TH1D *a = HA.h[k], *b = HB.h[k];
         const double na = a->GetEntries(), nb = b->GetEntries();
         a->Scale(1. / nev); b->Scale(1. / nev);
         a->SetLineColor(kBlue + 1); b->SetLineColor(kRed + 1); a->SetLineWidth(2); b->SetLineWidth(2);
         const double mx = TMath::Max(a->GetMaximum(), b->GetMaximum());
         a->SetMaximum(logy[k] ? 3 * mx : 1.15 * mx);
         if (logy[k]) a->SetMinimum(0.5 / nev);
         a->Draw("hist"); b->Draw("hist same");
         TLegend *lg = new TLegend(0.55, 0.75, 0.88, 0.88);
         lg->AddEntry(a, TString::Format("%s (%.0f)", oldLabel, na), "l");
         lg->AddEntry(b, TString::Format("%s (%.0f)", newLabel, nb), "l");
         lg->Draw();
      }
      pages.push_back(cp);
   }
   TCanvas *cxy = new TCanvas("fstQA_xy", "", 1200, 600);
   cxy->Divide(2, 1);
   cxy->cd(1); HA.xy->SetTitle(TString::Format("%s: global x-y, all disks", oldLabel)); HA.xy->Draw("colz");
   cxy->cd(2); HB.xy->SetTitle(TString::Format("%s: global x-y, all disks", newLabel)); HB.xy->Draw("colz");
   pages.push_back(cxy);
   // cluster size and charge correlations (hit counts, log z; entries beyond the axes are in the overflow)
   TCanvas *c2d = new TCanvas("fstQA_2d", "", 1200, 1000);
   c2d->Divide(2, 2);
   TH2D *h2[4] = {HA.rawVsPhi, HB.rawVsPhi, HA.qVsRaw, HB.qVsRaw};
   const char *lab2[4] = {oldLabel, newLabel, oldLabel, newLabel};
   const char *what2[4] = {"raw hits vs phi strips per cluster", "raw hits vs phi strips per cluster",
                           "charge vs raw hits per cluster", "charge vs raw hits per cluster"};
   for (int k = 0; k < 4; k++) {
      c2d->cd(k + 1);
      gPad->SetLogz(1);
      gPad->SetRightMargin(0.13);
      h2[k]->SetTitle(TString::Format("%s: %s", lab2[k], what2[k]));
      h2[k]->Draw("colz");
   }
   pages.push_back(c2d);
   for (size_t k = 0; k < pages.size(); k++)   // multi-page pdf: "(" opens, ")" closes
      pages[k]->Print(k == 0 ? pdf + "(" : (k + 1 == pages.size() ? pdf + ")" : pdf));

   fout->Write();
   std::cout << "\nwrote " << out << ".pdf, " << out << ".root and " << out << "_summary.txt" << std::endl;
}

#endif // implementation
#endif // not interpreted CINT
