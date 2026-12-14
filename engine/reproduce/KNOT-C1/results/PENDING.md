# Results: pending

The computation over all 12,965 KnotInfo knots (job `knots_c1c2` / its resumable fallback `knots_inc.py`) was still
running on the cluster when this folder was written (2026-12-14). No per-knot data and no analysis output are
included yet.

When the run finishes, this folder will hold:
- `analysis.txt`: output of `python src/analyze_knots.py knots_c1c2.jsonl` (constant C fitted on the hyperbolic knots
  with at most 12 crossings, checked on the 13-crossing knots; KNOT-C2 inside/outside counts for hyperbolic L-space
  knots);
- a small per-crossing-number summary table (not the raw multi-MB JSON lines, which stay on the cluster).

The page entries for KNOT-C1 and KNOT-C2 say "computation running" until then.
