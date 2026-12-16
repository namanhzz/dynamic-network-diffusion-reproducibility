# Reproducing the tracer calculations

The scripts run with Node.js 18 or later and use no additional packages. Run them from this directory. They print JSON to standard output.

```powershell
node CNSNS_DYN_PERCOLATION_DIFFUSIVITY_REPLAY_20261216.js
node snapshot_panel_replay.js
node CNSNS_RW_FINITE_CYCLE_REPLAY_20261216.js
```

The first script uses rational arithmetic and the full residual of a finite trial function to enclose the infinite-volume diffusivities under global, mixed and independent renewal. The snapshot replay uses those intervals from snapshot_panel_exact_baseline.json. Its stored output snapshot_panel_replay_data.json gives each replicate, seed, projected solver residual and both confidence intervals. The [simulation notes](SNAPSHOT_PANEL_REPLAY.md) explain the controls and which outputs appear in the table. The cycle replay computes the finite-volume winding variance by rational elimination.

The numerical comparisons use synthetic bond observations from the stated model. The finite-sample coverage statement is the exact-arithmetic guarantee. The reported snapshot confidence intervals evaluate that formula in double precision.
