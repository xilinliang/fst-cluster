#!/usr/bin/env python3
"""
FST cluster QA: compare the FstHits in two MuDsts made from the same DAQ input with
two cluster algorithms (e.g. the original StFstScanRadiusClusterAlgo and StFstStripGroupClusterAlgo).

Needs: python3 with uproot, awkward, numpy, matplotlib   (pip install --user uproot awkward matplotlib)
No STAR libraries needed.

Usage:
  python3 fstQA.py OLD.MuDst.root NEW.MuDst.root [--labels "scan-radius" "strip-group"] [--out fstQA]
  (several files per side: quote a glob, e.g. "old/*.MuDst.root")

Output: <out>.pdf (overlays, normalised per event; last page: raw hits vs phi strips and
charge vs raw hits per cluster) and <out>_summary.txt
"""
import argparse, glob, sys
import numpy as np
import awkward as ak
import uproot
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LogNorm

HIT = ["mHardwarePosition", "mMeanRStrip", "mMeanPhiStrip", "mCharge", "mChargeErr",
       "mNRawHits", "mNRawHitsR", "mNRawHitsPhi", "mMaxTimeBin", "mXYZ.fX", "mXYZ.fY", "mXYZ.fZ"]


RAW = ["mGeoId", "mChannelId", "mSeedhitflag", "mMaxTimeBin", "mCharge[9]"]


def seed_count(cells, wedge, sensor, rmax, phint, n, nr, nphi, qcl):
    """Seed raw hits in one cluster (FstHit), found from the raw hits of its wedge.
    The MuDst does not link a hit to its raw hits, so the cluster's strips are found
    from geometry: a window of nphi phi strips containing int(phi) and, along r, the hit's
    r strip (nR = 1) or all r strips of the sensor up to it (original algorithm, nR > 1).
    A window fits if its raw hits (all, or only the seeds) number exactly nRawHits; ties are
    broken by the charge-weighted phi, then by the charge sum closest to the hit's charge.
    Returns -1 if no window fits. Checked against exact counts on 100 events: 99.98%."""
    rlo = rmax if nr == 1 else (0 if sensor == 0 else 4)
    best = None
    for a in range(phint - nphi + 1, phint + 1):
        mem = [cells[k] for k in ((wedge, rr, pp) for rr in range(rlo, rmax + 1) for pp in range(a, a + nphi))
               if k in cells and cells[k][0] == sensor]
        for members in (mem, [m for m in mem if m[1] == 1]):
            if len(members) != n:
                continue
            sums = list(np.sum([m[2] for m in members], axis=0)) + [sum(m[3] for m in members)]
            dq = min(abs(x - qcl) for x in sums) / max(abs(qcl), 1.)
            wq = [(max(m[3], 0.), m[4]) for m in members]
            sw = sum(x for x, _ in wq)
            mean = sum(x * y for x, y in wq) / sw if sw > 0 else a
            dphi = max(0., phint - mean, mean - (phint + 1))
            cand = (dphi > 0.05, dq, a, sum(1 for m in members if m[1] == 1))
            if best is None or cand < best:
                best = cand
    return -1 if best is None else best[3]


def load(pattern):
    files = sorted(glob.glob(pattern)) or [pattern]
    br = ["MuEvent.mEventInfo.mRunId", "MuEvent.mEventInfo.mId"] + ["FstRawHit." + h for h in RAW] + ["FstHit." + h for h in HIT]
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

    # seed raw hits per cluster, event by event
    nseed = []
    for ev in range(len(d["nhit"])):
        geo = np.asarray(a["FstRawHit.mGeoId"][ev]); chn = np.asarray(a["FstRawHit.mChannelId"][ev])
        sd = np.asarray(a["FstRawHit.mSeedhitflag"][ev]); mtb = np.asarray(a["FstRawHit.mMaxTimeBin"][ev]).astype(int)
        q = np.asarray(a["FstRawHit.mCharge[9]"][ev])
        strip = chn % 1024
        sens = np.where(strip < 512, 0, strip // 256 - 1)            # as StFstRawHit::getSensor()
        cells = {}
        for i in range(len(geo)):
            w, rr, pp = 1 + geo[i] // 1024, (geo[i] % 1024) // 128, (geo[i] % 1024) % 128
            cells[(w, rr, pp)] = (sens[i], sd[i], q[i], q[i][min(mtb[i], 8)], pp)
        h = d["hitev"] == ev
        for wd, sn, r, ph, n, nr, nph, qc in zip(d["wedge"][h], d["sensor"][h], d["mMeanRStrip"][h], d["mMeanPhiStrip"][h],
                                                d["mNRawHits"][h], d["mNRawHitsR"][h], d["mNRawHitsPhi"][h], d["mCharge"][h]):
            nseed.append(seed_count(cells, int(wd), int(sn), int(r), int(np.floor(ph)), int(n), int(nr), int(nph), qc))
    d["nseed"] = np.array(nseed, dtype=np.float64)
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
    ("mNRawHits",     "raw hits per cluster",                   np.arange(0.5, 30.5, 1), True),
    ("mNRawHitsR",    "r strips per cluster",                   np.arange(0.5, 8.5, 1), True),
    ("mNRawHitsPhi",  "phi strips per cluster",                 np.arange(0.5, 30.5, 1), True),
    ("nseed",         "seed raw hits per cluster",              np.arange(0.5, 30.5, 1), True),
    ("snr",           "charge / charge error",                  np.linspace(0, 200, 101), True),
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
        ("mean seed raw hits / cluster", "%.2f" % (np.mean(d["nseed"][d["nseed"] >= 0]) if np.any(d["nseed"] >= 0) else 0)),
        ("frac. clusters with 1/2/>=3 seed raw hits", "/".join("%.3f" % x for x in (np.mean(d["nseed"] == 1), np.mean(d["nseed"] == 2), np.mean(d["nseed"] >= 3))) if n else "-"),
        ("clusters not matched to raw hits", "%d" % int(np.sum(d["nseed"] < 0))),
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

        # cluster size and charge correlations (hit counts, log colour scale)
        fig, axs = plt.subplots(2, 2, figsize=(12, 10))
        nb = np.arange(0.5, 65.5, 1)
        for col, (d, lab) in enumerate(zip((A, B), o.labels)):
            for row, (xk, yk, bins, xt, yt) in enumerate((
                    ("mNRawHitsPhi", "mNRawHits", [nb, nb], "phi strips per cluster", "raw hits per cluster"),
                    ("mNRawHits", "mCharge", [nb, np.linspace(0, 10000, 101)], "raw hits per cluster", "charge [ADC]"))):
                ax = axs[row, col]
                _, _, _, im = ax.hist2d(d[xk], d[yk], bins=bins, cmin=1, cmap="viridis", norm=LogNorm())
                fig.colorbar(im, ax=ax, label="hits")
                ax.set_xlabel(xt); ax.set_ylabel(yt); ax.set_title("%s: %s vs %s" % (lab, yt.split(" [")[0], xt))
        fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
    print("\nwrote %s.pdf and %s_summary.txt" % (o.out, o.out))


if __name__ == "__main__":
    main()
