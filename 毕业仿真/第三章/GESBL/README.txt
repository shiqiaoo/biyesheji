GEDOA MATLAB reproduction
=========================

Files
-----
1. gedoa_doa.m
   Main GEDOA solver reconstructed from the paper.
2. generate_snapshots.m
   Synthetic ULA data generator.
3. plot_grid_evolution.m
   Helper for plotting the grid evolution process.
4. demo_gedoa_fig5.m
   Example close to Section IV-A / Fig. 5 of the paper.
5. demo_gedoa_fig7_resolution.m
   Example close to Section IV-B / Fig. 7 of the paper.

How to run
----------
Open MATLAB, add this folder to the path, and run one of:

   demo_gedoa_fig5
   demo_gedoa_fig7_resolution

Important note
--------------
The paper has a small internal inconsistency in the maximum number of grid
points used during fission. Section III-C4 states N(M) = 2*M - 2, while the
simulation narrative for M = 10 describes a final grid of about 20 points.
This code uses Nmax = 2*M by default so the grid evolution behavior is close
to the paper's plots. If you want the stricter Section III-C4 setting, change
opts.Nmax to 2*M - 2.
