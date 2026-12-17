# Hybrid campaign utilities

## Package a remote campaign

From `hybrid_search/`, run:

```bash
useful/package_campaign_summary.sh runs/n500_surface_campaign
```

The script writes a compact sibling directory and `.tar.gz` archive. It reads
each saved JLD2 slice on the HPC and extracts per-slice gap counts, transition
brackets, and bounded trivial intervals, then omits the raw per-mu JLD2 files.
It also keeps campaign metadata, summary/onset CSVs, spectral guide tables,
and Slurm logs.

Because extraction scans all slice files (about 96 GB in the current campaign),
run it from an allocated compute node if BluePebble restricts heavy login-node
filesystem work. The extractor runs with the boundary-search Julia project and
reads each source file in place; it neither copies nor deletes the JLD2 files.
The bundle includes the discovered slice summaries, transitions, bounded
intervals, read errors, and matching Slurm logs. Slice files without a matching
scan-complete log are retained as unverified partial progress, not treated as
confirmed completed scans.

## Analyze a downloaded campaign

After extracting/copying the campaign under
`runs/n500_surface_campaign_analysis_bundle/n500_surface_campaign`, run:

```bash
useful/analyze_campaign_bundle.py
```

Or pass a campaign path and output directory explicitly:

```bash
useful/analyze_campaign_bundle.py /path/to/campaign \
  --output-dir runs/my_campaign_analysis
```

Outputs include a sampled rho-Delta gap-count map, Delta count profiles,
resolved-onset brackets, per-task coverage, consolidated CSVs, and an
`analysis_summary.md`. The map plots recorded points only; it does not
interpolate counts into unsampled regions. If the bundle includes a
`slurm_logs/` directory, completed scan records are also extracted from stdout
to recover partial progress for tasks without finalized summary CSVs.
The rho-Delta plot marks saved slices without a completion-log match with an
`x`; inspect `slice_summaries.csv` for count/log mismatches and read errors
before treating reconstructed partial-scan counts as final.
