# Export FST raw hits and FST hits from a MuDst to text, for run_data.cxx and compare.py.
# Needs: pip install uproot awkward numpy      Usage: python3 export_mudst.py file.MuDst.root
import sys, uproot, numpy as np, awkward as ak
t = uproot.open(sys.argv[1])["MuDst"]
P = "FstRawHit/FstRawHit."
r = t.arrays([P + x for x in ["mChannelId", "mGeoId", "mSeedhitflag", "mMaxTimeBin", "mIdTruth", "mCharge[9]", "mChargeErr[9]"]], library="ak")
with open("rawhits.txt", "w") as o:
    for ev in range(t.num_entries):
        q = np.asarray(r[P + "mCharge[9]"][ev]); e = np.asarray(r[P + "mChargeErr[9]"][ev])
        for i in range(len(r[P + "mGeoId"][ev])):
            o.write("%d %d %d %d %d %d %s %s\n" % (ev, r[P + "mChannelId"][ev][i], r[P + "mGeoId"][ev][i], r[P + "mSeedhitflag"][ev][i],
                    r[P + "mMaxTimeBin"][ev][i], r[P + "mIdTruth"][ev][i], " ".join("%.4f" % x for x in q[i]), " ".join("%.4f" % x for x in e[i])))
H = "FstHit/FstHit."
f = ["mId", "mApv", "mMaxTimeBin", "mMeanRStrip", "mMeanPhiStrip", "mCharge", "mChargeErr", "mNRawHits", "mNRawHitsR", "mNRawHitsPhi", "mHardwarePosition"]
h = t.arrays([H + x for x in f], library="ak")
with open("fsthits.txt", "w") as o:   # ev id apv maxTb r phi q err n nR nPhi hardwarePosition(=1+(wedge-1)*3+sensor)
    for ev in range(t.num_entries):
        for i in range(len(h[H + "mId"][ev])):
            v = [h[H + x][ev][i] for x in f]
            o.write("%d %d %d %d %.4f %.4f %.4f %.4f %d %d %d %d\n" % tuple([ev] + v))
print("events", t.num_entries)
