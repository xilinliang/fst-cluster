# Compare clusters_A/B/C.txt (from run_data) with each other and with the MuDst FstHits.
import numpy as np
from collections import Counter
R = np.loadtxt("rawhits.txt"); H = np.loadtxt("fsthits.txt")
C = {k: np.loadtxt("clusters_%s.txt" % k) for k in "ABC"}
nev = int(R[:, 0].max()) + 1

# 1) original algorithm (A) vs production FstHit: wedge, sensor, r, int(phi), charge, error, sizes
w = (H[:, 11] - 1) // 3 + 1; s = (H[:, 11] - 1) % 3
key = lambda ev, w, s, r, p, q, e, n, nr, np_: Counter(zip(ev.astype(int), w.astype(int), s.astype(int), r.astype(int), np.trunc(p).astype(int),
                                                            np.round(q, 1), np.round(e, 2), n.astype(int), nr.astype(int), np_.astype(int)))
kh = key(H[:, 0], w, s, H[:, 4], H[:, 5], H[:, 6], H[:, 7], H[:, 8], H[:, 9], H[:, 10])
A = C["A"]; ka = key(A[:, 0], A[:, 1], A[:, 2], A[:, 3], A[:, 4], A[:, 5], A[:, 6], A[:, 7], A[:, 8], A[:, 9])
print("A vs MuDst FstHit: %d FstHits, %d A clusters, %d identical" % (sum(kh.values()), sum(ka.values()), sum((kh & ka).values())))

# 2) summary per algorithm
names = {"A": "original scan-radius", "B": "scan-radius, no r merge", "C": "StFstStripGroupClusterAlgo"}
g = R[:, 2].astype(int); ch = R[:, 1].astype(int); rr = (g % 1024) // 128; pp = (g % 1024) % 128; ww = 1 + g // 1024
strip = ch % 1024; ss = np.where(strip < 512, 0, strip // 256 - 1)
occ = Counter(zip(R[:, 0].astype(int), ww, ss, pp // 16))
hot = {k for k, v in occ.items() if v >= 32}      # 16 phi x 4 r block with >= half its strips hit
print("raw hits %d (seeds %d); noisy 64-strip blocks (>=32 hits): %d in %d events" % (len(R), int(R[:, 3].sum()), len(hot), len({k[0] for k in hot})))
for k, X in C.items():
    inhot = np.array([(int(x[0]), int(x[1]), int(x[2]), int(x[4]) // 16) in hot for x in X])
    print("%s %-24s clusters %6d (%.1f/ev)  nR>1 %4.1f%%  nPhi 1/2/>=3: %4.1f/%4.1f/%4.1f%%  max nRaw %2d  raw hits used %5d  q median %4.0f  in noisy blocks %4.1f%%  maxTb 0/1/2: %s" % (
        k, names[k], len(X), len(X) / nev, 100 * np.mean(X[:, 8] > 1), 100 * np.mean(X[:, 9] == 1), 100 * np.mean(X[:, 9] == 2), 100 * np.mean(X[:, 9] >= 3),
        X[:, 7].max(), X[:, 7].sum(), np.median(X[:, 5]), 100 * inhot.mean(), "/".join(str(x) for x in np.bincount(X[:, 10].astype(int), minlength=3))))
