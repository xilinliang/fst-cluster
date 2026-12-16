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

Output: fstQA.pdf (6 pages), fstQA_summary.txt, and for the macro fstQA.root (all histograms)
  page 1   hits per event (overlay), new vs old per event, new - old per event
  pages 2-5  per-hit overlays normalised per event: disk, wedge, sensor, r strip, phi strip,
             fractional part of phi (all 0 = phi truncated to int by StFstHitMaker), charge,
             charge error, S/N, raw hits / r strips / phi strips per cluster, max time bin,
             global r, phi, z
  page 6   global x-y hit maps
Events are matched by (run id, event id). "input check" must report 0 events with a
different raw-hit count; otherwise the two files did not see the same raw hits.

Checks done (2026-12-16): fstQA.py run on st_fwd_23072034_raw_5500027 (100 events) against itself
and against a modified copy; fstQA.C run through stand-in ROOT classes on the same data gives a
summary identical to fstQA.py. First real run (ROOT 5.34, interpreted) failed in CINT; since
2026-12-16 the macro compiles itself under ROOT5 with "+" and hides its internals from rootcint.
