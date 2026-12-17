FST cluster QA: compare the FstHits of two MuDsts made from the same DAQ input with two
cluster algorithms (e.g. original scan-radius vs StFstStripGroupClusterAlgo). Two equivalent versions:

  fstQA.C   ROOT macro, no STAR libraries needed (plain root or root4star, ROOT5/ROOT6)
  fstQA.py  Python (uproot), no ROOT needed

Usage (csh, e.g. on the outputs of runFstCompare.sh):
  root4star -b -q 'fstQA.C+("fstclu_scanorig/*.MuDst.root", "fstclu_group/*.MuDst.root", "scan-radius", "strip-group", "fstQA")'
     ROOT5 / root4star: the "+" is required (ACLiC compiles it; run without "+" it only prints a reminder).
     ROOT6: with or without "+".
  python3 fstQA.py "fstclu_scanorig/*.MuDst.root" "fstclu_group/*.MuDst.root" --labels scan-radius strip-group --out fstQA
     first time: pip3 install --user uproot awkward matplotlib

Output: fstQA.pdf (8 pages), fstQA_summary.txt, and for the macro fstQA.root (all histograms)
  page 1   hits per event (overlay), new vs old per event, new - old per event
  pages 2-6  per-hit overlays normalised per event: disk, wedge, sensor, r strip, phi strip,
             fractional part of phi (all 0 = phi truncated to int by StFstHitMaker), charge,
             charge error; raw hits / r strips / phi strips / seed raw hits per cluster (page 4);
             S/N, max time bin, global r, phi, z
  page 7   global x-y hit maps
  page 8   2D, per algorithm (hit counts, log z): raw hits vs phi strips per cluster (both axes
           1-64) and charge [ADC, 0-10000] vs raw hits per cluster (1-64); beyond the axes = overflow

Seed raw hits per cluster: the MuDst does not link a hit (cluster) to its raw hits, so the QA
finds each cluster's strips from geometry. It takes the hit's wedge, sensor and r strip, and
tries every window of nRawHitsPhi phi strips that contains int(phi); along r it uses the hit's
r strip, or all r strips of the sensor up to it when nRawHitsR > 1 (original algorithm). A
window fits if its raw hits (all of them, or only the seeds) number exactly nRawHits; ties are
broken by the charge-weighted phi, then by the charge sum closest to the hit's charge.
Checked against exact seed counts from instrumented copies of the three algorithms on
st_fwd_23072034_raw_5500027 (100 events): 30037 of 30040 clusters exact, none unmatched.
"clusters not matched to raw hits" in the summary counts hits where no window fits.
Python speed: about 6 s per 100 events (both files); the ROOT macro runs the same logic as compiled C++.
Events are matched by (run id, event id). "input check" must report 0 events with a
different raw-hit count; otherwise the two files did not see the same raw hits.

Checks done (2026-12-16): fstQA.py run on st_fwd_23072034_raw_5500027 (100 events) against itself
and against a modified copy; fstQA.C run through stand-in ROOT classes on the same data gives a
summary identical to fstQA.py. First real run (ROOT 5.34, interpreted) failed in CINT; since
2026-12-16 the macro compiles itself under ROOT5 with "+" and hides its internals from rootcint.
