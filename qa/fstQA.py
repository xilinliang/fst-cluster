#!/usr/bin/env python3
"""
FST cluster QA: compare the FstHits in two MuDsts made from the same DAQ input with
two cluster algorithms (e.g. the original StFstScanRadiusClusterAlgo and StFstStripGroupClusterAlgo).

Needs: python3 with uproot, awkward, numpy, matplotlib   (pip install --user uproot awkward matplotlib)
No STAR libraries needed.

Usage:
  python3 fstQA.py OLD.MuDst.root NEW.MuDst.root [--labels "scan-radius" "strip-group"] [--out fstQA]
  (several files per side: quote a glob, e.g. "old/*.MuDst.root")

Output: <out>.pdf (overlays, normalised per event) and <out>_summary.txt
"""
import argparse, glob, sys
import numpy as np
import awkward as ak
import uproot
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

HIT = ["mHardwarePosition", "mMeanRStrip", "mMeanPhiStrip", "mCharge", "mChargeErr",
       "mNRawHits", "mNRawHitsR", "mNRawHitsPhi", "mMaxTimeBin", "mXYZ.fX", "mXYZ.fY", "mXYZ.fZ"]


def load(pattern):
    files = sorted(glob.glob(pattern)) or [pattern]
    br = ["MuEvent.mEventInfo.mRunId", "MuEvent.mEventInfo.mId", "FstRawHit.mGeoId"] + ["FstHit." + h for h in HIT]
    parts = [uproot.open(f)["MuDst"].arrays(br, library="ak") for f in files]
    a = ak.concatenate(parts) if len(parts) > 1 else parts[0]
    d = {"files": files}
    d["run"] = np.asarray(ak.firsts(a["MuEvent.mEventInfo.mRunId"]), dtype=np.int64)
    d["evt"] = np.asarray(ak.firsts(a["MuEvent.mEventInfo.mId"]), dtype=np.int64)
    d["nraw"] = np.asarray(ak.num(a["FstRawHit.mGeoId"]))
    d["nhit"] = np.asarray(ak.num(a["FstHit.mCharge"]))
    for h in HIT:
        d[h] = np.asarray(ak.flatten(a["FstHit." + h]), dtype=np.float64)
    # event index of every hit (to select hits of matched events)
    d["hitev"] = np.repeat(np.arange(len(d["nhit"])), d["nhit"])
    hp = d["mHardwarePosition"].astype(int)              # = 1 + (wedge-1)*3 + sensor
    d["wedge"] = (hp - 1) // 3 + 1
    d["sensor"] = (hp - 1) % 3
    d["disk"] = (d["wedge"] - 1) // 12 + 1
    d["R"] = np.hypot(d["mXYZ.fX"], d["mXYZ.fY"])
    d["Phi"] = np.arctan2(d["mXYZ.fY"], d["mXYZ.fX"])
    d["snr"] = np.divide(d["mCharge"], d["mChargeErr"], out=np.zeros_like(d["mCharge"]), where=d["mChargeErr"] > 0)
    d["phifrac"] = d["mMeanPhiStrip"] - np.floor(d["mMeanPhiStrip"])
    return d


def match(A, B):
    """Events present in both (by run, event id). Returns index arrays into A and B."""
    ka = {(r, e): i for i, (r, e) in enumerate(zip(A["run"], A["evt"]))}
    ia, ib = [], []
    for j, k in enumerate(zip(B["run"], B["evt"])):
        if k in ka: ia.append(ka[k]); ib.append(j)
    return np.array(ia, dtype=int), np.array(ib, dtype=int)


def restrict(d, idx):
    """Keep only the events idx (and their hits)."""
    keep = np.zeros(len(d["nhit"]), bool); keep[idx] = True
    hk = keep[d["hitev"]]
    out = dict(d)
    for k, v in d.items():
        if isinstance(v, np.ndarray) and len(v) == len(d["hitev"]) and k != "hitev": out[k] = v[hk]
    out["hitev"] = d["hitev"][hk]
    for k in ("run", "evt", "nraw", "nhit"): out[k] = d[k][idx]
    return out


# (key, title, bins, log-y)
PLOTS = [
    ("disk",          "disk",                                   np.arange(0.5, 4.5, 1), False),
    ("wedge",         "wedge (1-36)",                           np.arange(0.5, 37.5, 1), False),
    ("sensor",        "sensor (0 inner, 1-2 outer)",            np.arange(-0.5, 3.5, 1), False),
    ("mMeanRStrip",   "mean r strip",                           np.arange(-0.5, 8.5, 0.25), False),
    ("mMeanPhiStrip", "mean phi strip",                         np.arange(0, 129, 1), False),
    ("phifrac",       "phi strip, fractional part (0 = int-truncated)", np.linspace(0, 1, 51), True),
    ("mCharge",       "charge [ADC]",                           np.linspace(0, 4000, 101), True),
    ("mChargeErr",    "charge error [ADC]",                     np.linspace(0, 80, 81), True),
    ("snr",           "charge / charge error",                  np.linspace(0, 200, 101), True),
    ("mNRawHits",     "raw hits per cluster",                   np.arange(0.5, 30.5, 1), True),
    ("mNRawHitsR",    "r strips per cluster",                   np.arange(0.5, 8.5, 1), True),
    ("mNRawHitsPhi",  "phi strips per cluster",                 np.arange(0.5, 30.5, 1), True),
    ("mMaxTimeBin",   "max time bin",                           np.arange(-0.5, 9.5, 1), False),
    ("R",             "global r = sqrt(x^2+y^2) [cm]",          np.linspace(0, 30, 121), False),
    ("Phi",           "global phi [rad]",                       np.linspace(-np.pi, np.pi, 145), False),
    ("mXYZ.fZ",       "global z [cm]",                          np.linspace(145, 185, 161), False),
]


def summary(d, nev):
    def m(k): return np.mean(d[k]) if len(d[k]) else float("nan")
    n = len(d["mCharge"])
    return [
        ("events", "%d" % nev),
        ("hits", "%d" % n),
        ("hits / event", "%.2f" % (n / max(nev, 1))),
        ("raw hits / event (input)", "%.2f" % (d["nraw"].sum() / max(nev, 1))),
        ("hits per disk 1/2/3", "/".join(str((d["disk"] == k).sum()) for k in (1, 2, 3))),
        ("frac. clusters with >1 r strip", "%.3f" % (np.mean(d["mNRawHitsR"] > 1) if n else 0)),
        ("frac. clusters with 1/2/>=3 phi strips", "/".join("%.3f" % x for x in (np.mean(d["mNRawHitsPhi"] == 1), np.mean(d["mNRawHitsPhi"] == 2), np.mean(d["mNRawHitsPhi"] >= 3))) if n else "-"),
        ("mean raw hits / cluster", "%.2f" % m("mNRawHits")),
        ("median charge", "%.1f" % (np.median(d["mCharge"]) if n else 0)),
        ("mean charge error", "%.2f" % m("mChargeErr")),
        ("median S/N", "%.1f" % (np.median(d["snr"]) if n else 0)),
        ("frac. phi with non-zero fractional part", "%.3f" % (np.mean(d["phifrac"] > 1e-4) if n else 0)),
        ("max time bin 0/1/2/...", "/".join(str(x) for x in np.bincount(d["mMaxTimeBin"].astype(int), minlength=3))),
    ]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("old"); ap.add_argument("new")
    ap.add_argument("--labels", nargs=2, default=["old", "new"])
    ap.add_argument("--out", default="fstQA")
    o = ap.parse_args()

    A, B = load(o.old), load(o.new)
    ia, ib = match(A, B)
    lines = ["FST cluster QA", "  %s: %s" % (o.labels[0], ", ".join(A["files"])), "  %s: %s" % (o.labels[1], ", ".join(B["files"])),
             "events: %s %d, %s %d, matched by (run, event id) %d" % (o.labels[0], len(A["nhit"]), o.labels[1], len(B["nhit"]), len(ia))]
    if len(ia) == 0:
        print("\n".join(lines + ["no common events: are these the same input?"])); sys.exit(1)
    A, B = restrict(A, ia), restrict(B, ib)
    nev = len(ia)

    # input consistency: same events must have the same raw hits
    rawdiff = int(np.sum(A["nraw"] != B["nraw"]))
    lines.append("input check: events whose raw-hit count differs: %d  (should be 0 for the same DAQ input and raw-hit settings)" % rawdiff)
    dn = B["nhit"].astype(int) - A["nhit"].astype(int)
    lines.append("per event hits (%s - %s): mean %.2f, rms %.2f, min %d, max %d" % (o.labels[1], o.labels[0], dn.mean(), dn.std(), dn.min(), dn.max()))
    lines.append("")
    sa, sb = summary(A, nev), summary(B, nev)
    w = max(len(k) for k, _ in sa)
    lines.append("%-*s  %22s  %22s" % (w, "quantity", o.labels[0], o.labels[1]))
    for (k, va), (_, vb) in zip(sa, sb):
        lines.append("%-*s  %22s  %22s" % (w, k, va, vb))
    txt = "\n".join(lines)
    print(txt)
    open(o.out + "_summary.txt", "w").write(txt + "\n")

    with PdfPages(o.out + ".pdf") as pdf:
        # page 1: per-event quantities
        fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))
        top = max(A["nhit"].max(), B["nhit"].max()) + 2
        b = np.linspace(0, top, 51)
        for d, lab, c in ((A, o.labels[0], "C0"), (B, o.labels[1], "C3")):
            ax[0].hist(d["nhit"], bins=b, histtype="step", color=c, label=lab, lw=1.5)
        ax[0].set_xlabel("hits per event"); ax[0].set_ylabel("events"); ax[0].legend()
        ax[1].scatter(A["nhit"], B["nhit"], s=6)
        ax[1].plot([0, top], [0, top], "k--", lw=0.8)
        ax[1].set_xlabel("hits per event, " + o.labels[0]); ax[1].set_ylabel("hits per event, " + o.labels[1])
        ax[2].hist(dn, bins=np.arange(dn.min() - 0.5, dn.max() + 1.5, max(1, (dn.max() - dn.min()) // 50 + 1)), color="C2")
        ax[2].set_xlabel("hits per event: %s - %s" % (o.labels[1], o.labels[0])); ax[2].set_ylabel("events")
        fig.suptitle("FST cluster QA: %d matched events" % nev); fig.tight_layout(); pdf.savefig(fig); plt.close(fig)

        # overlay pages, normalised per event, 4 per page
        for p0 in range(0, len(PLOTS), 4):
            fig, axs = plt.subplots(2, 2, figsize=(12, 8.5))
            for ax, (k, title, bins, logy) in zip(axs.flat, PLOTS[p0:p0 + 4]):
                for d, lab, c in ((A, o.labels[0], "C0"), (B, o.labels[1], "C3")):
                    h, _ = np.histogram(d[k], bins=bins)
                    ax.stairs(h / nev, bins, color=c, lw=1.5, label="%s (%d)" % (lab, len(d[k])))
                ax.set_xlabel(title); ax.set_ylabel("hits / event / bin")
                if logy: ax.set_yscale("log")
                ax.legend(fontsize=8)
            for ax in list(axs.flat)[len(PLOTS[p0:p0 + 4]):]: ax.axis("off")
            fig.tight_layout(); pdf.savefig(fig); plt.close(fig)

        # global x-y hit maps
        fig, axs = plt.subplots(1, 2, figsize=(12, 6))
        for ax, d, lab in zip(axs, (A, B), o.labels):
            ax.hist2d(d["mXYZ.fX"], d["mXYZ.fY"], bins=[np.linspace(-30, 30, 241)] * 2, cmin=1, cmap="viridis")
            ax.set_aspect("equal"); ax.set_title("%s: global x-y, all disks" % lab); ax.set_xlabel("x [cm]"); ax.set_ylabel("y [cm]")
        fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
    print("\nwrote %s.pdf and %s_summary.txt" % (o.out, o.out))


if __name__ == "__main__":
    main()
