# Data for "Low-Scaling G0W0 with Real-Space Resolution of the Identity for Thousands of Atoms"

R. Tyagi, M. Graml, J. Wilhelm
Institute of Theoretical Physics and Regensburg Center for Ultrafast Nanoscopy (RUN),
University of Regensburg, Germany

This archive contains the atomic geometries, the input and output files of all
calculations in the paper and its Supporting Information (SI), the numbers
extracted from them (CSV files), and the scripts that produce every figure and
SI table.

## Contents

```
README.md
data/
  gw100/                 GW100 benchmark, G0W0@PBE0/def2-TZVP
  acc24/                 ACC24 benchmark, G0W0@PBE0/def2-TZVP
  nanographene/          nanographenes C14L H4L+8
  csv/                   numbers extracted from the outputs by script/make_tables.py
script/                  make_tables.py, si_tables.py, plot_param.py, one script per figure
fig/                     all figures of the paper and the SI (PDF, and PNG for the plots)
```

## Data layout

### GW100 (`data/gw100/`)

93 of the 100 GW100 molecules (all molecules with elements up to Kr; the seven
molecules with fifth-row elements are excluded because the real-space grids of
Duchemin and Blase are available only up to Kr). One folder per molecule,
named by its GW100 index.

```
gw100/
  cp2k_rirs/<id>/        CP2K RI-RS
  cp2k_tensor/<id>/      CP2K tensor-based low-scaling GW (reference for RI-RS)
  fhi_aims/<id>/         FHI-aims, contour deformation (CD) (reference)
  cp2k_rirs/BASIS_def2_tzvp_all, cp2k_tensor/BASIS_def2_tzvp_all   basis set file used by all runs
  cp2k_rirs/submit.slurm, cp2k_tensor/submit.slurm                job scripts
```

### ACC24 (`data/acc24/`)

24 organic acceptor molecules, same structure as GW100 (`cp2k_rirs/<id>`,
`cp2k_tensor/<id>`, `fhi_aims/<id>`), plus the scan of the Tikhonov parameter
lambda (Figure S1):

```
acc24/
  cp2k_rirs_tikhonov/<id>/<k>/   RI-RS with lambda = 10^-k, k = 2, 4, 6, 10;
                                 k = 0 means no regularization (lambda = 0).
                                 lambda = 10^-8 is the default run in cp2k_rirs/<id>.
```

### Nanographenes (`data/nanographene/`)

Nanographenes C14L H4L+8 with L strips (N = 18 L + 8 atoms). The central carbon
atom of each zigzag edge carries two hydrogen atoms.

```
nanographene/
  <L>/                     L = 1, 2, 4, ..., 512: size scaling, G0W0+H@PBE (Figures 3, 4, 5)
    rirs_opt_mini/           RI-RS-Opt (r_AO = 6 A, r_W = 30 A, optimized grid), aug-SZV-MOLOPT-ae-mini, all L
    rirs_opt_mini_new_grid_optimizer/
                             L = 32, 64, 128 only: same input as rirs_opt_mini, run with the current
                             CP2K development version, which contains the improved grid
                             optimization (Table S3; see "Runs with the current CP2K version")
    rirs_mini/               RI-RS, aug-SZV-MOLOPT-ae-mini, all L
    tensor_mini/             tensor-based GW, aug-SZV-MOLOPT-ae-mini, L = 1 ... 32
    rirs_avdz/               RI-RS, aug-cc-pVDZ, L = 1 ... 16
    tensor_avdz/             tensor-based GW, aug-cc-pVDZ, L = 1 ... 4
  fhi_aims_cp2k_rirs/      L = 1, 2, 4, 8: comparison with FHI-aims (Figure 2c, Tables S1, S2)
    cp2k_rirs/<L>/<basis>/   CP2K RI-RS
    fhi_aims/<L>/<basis>/    FHI-aims, analytic continuation (AC)
    fhi_aims/1/<basis>/ac/, fhi_aims/1/<basis>/cd/
                             L = 1 only: FHI-aims with AC and with CD (Table S1)
      <basis> = tzvp               G0W0@PBE, def2-TZVP
                avdz               G0W0@PBE, aug-cc-pVDZ
                avdz_hedin_shift   G0W0+H@PBE, aug-cc-pVDZ (Table S2)
  parameter_convergence_opt_mini/<scan>/<value>/
                           L = 16 (296 atoms), RI-RS-Opt, aug-SZV-MOLOPT-ae-mini (Figure S2).
                           One parameter is varied at a time; all others are kept at
                           r_c = 14 A, r_AO = 6 A, r_W = 30 A, EPS_FILTER = 1e-10,
                           RS_AO_RATIO = 6, CUTOFF_ATOMIC_CLUSTER = 3 A.
      <scan> (CP2K keyword)                         <value>
      cutoff_radius_ri      (CUTOFF_RADIUS_RI, r_c)       8, 10, 12, 14, 16 (A)
      cutoff_radius_rl_ao   (CUTOFF_RADIUS_RL_AO, r_AO)   4, 5, 6, 7 (A)
      cutoff_radius_rl_w    (CUTOFF_RADIUS_RL_W, r_W)     20, 25, 30, 35 (A)
      eps_filter            (EPS_FILTER)                  k for 10^-k: 6, 8, 10, 12
      rs_ao_ratio           (RS_AO_RATIO)                 4 ... 8 grid points per AO
      cutoff_atomic_cluster (CUTOFF_ATOMIC_CLUSTER)       1, 2, 3, 4 (A), cluster radius R_RS
```

### Files in a run folder

| File | Content |
|---|---|
| `input.inp` | CP2K input |
| `output.out` | CP2K output (contains the git revision, the RI-RS statistics and the timers) |
| `bandstructure_SCF_and_G0W0` | CP2K: per-level DFT and G0W0 energies (columns n, occ/vir, k, e_DFT, Sigma_c, Sigma_x, v_xc, e_G0W0, in eV) |
| `bandstructure_DFT` | CP2K, only in `rirs_opt_mini_new_grid_optimizer`: per-level DFT energies (columns n, occ/vir, k, e_DFT, in eV) |
| `struc.xyz` | geometry (Angstrom) |
| `BASIS_*_all` | Gaussian basis sets (orbital and RI auxiliary) used by the run |
| `submit.slurm` | job script (nodes, MPI processes, OpenMP threads) |
| `control.in`, `geometry.in` | FHI-aims input |
| `submit.aims` | FHI-aims job script (GW100, ACC24) |

## Calculation details

### CP2K

- CP2K development version 2026.2, git revision **0e87843579** for all CP2K
  calculations (printed in the header of every `output.out`), except the runs
  in `nanographene/<L>/rirs_opt_mini_new_grid_optimizer` (see "Runs with the
  current CP2K version" below).
- All-electron, non-periodic (`PERIODIC NONE`, multipole Poisson solver),
  GAPW scheme, plane-wave cutoff 600 Ry, relative cutoff 60 Ry.
- G0W0: 30 minimax time and frequency points, filter threshold
  EPS_FILTER = 1e-10 (atomic units), truncated Coulomb metric with
  r_c = CUTOFF_RADIUS_RI = 14 A, Pade analytic continuation with at most 16
  parameters fitted to all imaginary frequencies below 10 eV, quasiparticle
  equation solved with Newton's method.
- He and H2 of GW100: REGULARIZATION_MINIMAX 0.0, because their minimax grids
  span a very small energy range.
- RI-RS: atom-centered grids of Duchemin and Blase (optimized for def2-TZVP),
  Tikhonov parameter lambda = 1e-8. For GW100, ACC24 and the comparison with
  FHI-aims, no fixed r_AO, no r_W and no grid optimization are used.
- RI-RS-Opt (size scaling): r_AO = CUTOFF_RADIUS_RL_AO = 6 A,
  r_W = CUTOFF_RADIUS_RL_W = 30 A, RS_AO_RATIO = 6 grid points per AO for every
  atom (54 for C, 36 for H with aug-SZV-MOLOPT-ae-mini), grid positions
  optimized with L-BFGS-B on atomic clusters of radius CUTOFF_ATOMIC_CLUSTER = 3 A.
- Tensor-based GW: same DFT, basis sets, RI metric, time/frequency grids and
  filter threshold as RI-RS.
- Benchmarks: G0W0@PBE0 (25 % exact exchange), def2-TZVP with def2-TZVP-RIFIT.
- Nanographenes: G0W0@PBE (comparison with FHI-aims) and G0W0+H@PBE with
  Hedin's shift (`HEDIN_SHIFT`, size scaling); aug-cc-pVDZ with
  aug-cc-pVDZ-RIFIT, aug-SZV-MOLOPT-ae-mini with RI_aug-SZV-MOLOPT-ae-mini_tier1.
- PBE ground state of the nanographenes: dense diagonalization (ELPA) with
  Fermi-Dirac smearing, Broyden mixing, 100 added MOs, EPS_SCF = 1e-7,
  started from scratch (the requested restart file does not exist, so CP2K
  starts from its default guess).

### Runs with the current CP2K version (Table S3)

The folders `nanographene/<L>/rirs_opt_mini_new_grid_optimizer` (L = 32, 64,
128) repeat the RI-RS-Opt runs of `nanographene/<L>/rirs_opt_mini` with the
current CP2K development version, git revision **b9813aeb56**, in which the
grid optimization has been improved. `input.inp`, the geometry, the basis sets
and the number of MPI processes and OpenMP threads are identical to those of
`rirs_opt_mini`. These runs are used only for Table S3, which compares the cost
of the G0W0 steps of the two revisions. They differ from the runs of the paper
in the following points:

- Grid optimization: at most 200 evaluations of the fit error (default of this
  revision) instead of at most 300 L-BFGS-B iterations. The number of grid
  points is the same as in `rirs_opt_mini`, and the normalized fit error of the
  three-center integrals after the optimization ("Normalized 3C error" in
  `output.out`) is 4.9e-7, 4.0e-7 and 5.9e-7 for L = 32, 64, 128, compared to
  4.8e-7, 4.8e-7 and 5.3e-7 in `rirs_opt_mini`.
- Other parts of the G0W0 code have also changed between the two revisions, so
  the polarizability, the screened Coulomb interaction and the self-energy are
  faster as well (Table S3).
- The PBE ground state is restarted from converged orbitals (2 to 3 SCF steps).
  The SCF time and the time of the whole run are therefore not comparable with
  those of `rirs_opt_mini`; Table S3 contains only the G0W0 part.
- The default analytic continuation of this revision is a Nevanlinna
  continuation with Pade fallback ("Input: Analytic continuation" in
  `output.out`) instead of the Pade model. `bandstructure_SCF_and_G0W0` has one
  additional header line and marks levels with `*` (not reliable) and `m`
  (multi-solution level). The G0W0 HOMO-LUMO gaps of these runs are 60 to
  70 meV larger than those of `rirs_opt_mini` (HOMO 23 to 27 meV lower, LUMO 37
  to 43 meV higher), whereas the exchange self-energies of the HOMO and the
  LUMO agree within 5 meV. The quasiparticle energies of these runs are not
  used in the paper.

### FHI-aims

- FHI-aims version 260530, the same Gaussian basis sets as CP2K (given in
  `control.in`), RI-V auxiliary basis generated by FHI-aims
  (`prodbas_threshold 1e-5`), non-relativistic all-electron Hamiltonian.
- GW100 and ACC24: contour deformation with 600 frequency points for the
  frontier levels (window `contour_def_gw`).
- Nanographenes: analytic continuation with a Pade model with 16 parameters
  from 100 imaginary frequencies. For L = 1, additionally contour deformation
  with 600 frequency points (`fhi_aims/1/<basis>/cd/`); CD and AC agree within
  0.2 meV (Table S1).

### Hardware

Noctua 2 (Paderborn Center for Parallel Computing), two AMD EPYC 7763
processors (128 cores) per node. The size-scaling runs use 8 MPI processes with
16 OpenMP threads per node on 1 to 18 nodes, with more nodes for larger L
(columns `mpi`, `threads`, `cores`, `nodes` of `ribbon_scaling.csv`). Costs are
given in core hours = wall time x number of cores.

## CSV files (`data/csv/`)

All energies are in eV, all times are wall times in s.

HOMO and LUMO. CP2K levels are read from `bandstructure_SCF_and_G0W0`,
FHI-aims levels from the last "GW quasi-particle energy levels" table of
`output.out`. Two LUMO definitions are used, identically for both codes
(details at the top of `script/make_tables.py`):
- *orbital*: the QP energy of the KS LUMO (benchmarks, comparison with FHI-aims);
- *window*: the lowest QP energy of the virtual states whose KS energy lies at
  most 2 eV above the KS LUMO (size scaling and G0W0+H). This handles diffuse
  states that G0W0 moves below the KS LUMO for L = 1, 2 and drops spurious
  analytic-continuation failures of near-continuum states.

| File | Rows | Columns |
|---|---|---|
| `gw100.csv` | 93 molecules | `id` (GW100 index), `formula`, `homo_/lumo_` + `aims` (FHI-aims CD), `tensor`, `rirs` |
| `acc24.csv` | 24 molecules | as `gw100.csv`, plus `homo_/lumo_tikh<k>` for lambda = 10^-k (`tikh0` = no regularization, `tikh8` = default run) |
| `ribbon_validation.csv` | L = 1, 2, 4, 8 x basis (`tzvp`, `avdz`, `avdz_hedin_shift`) | `homo_/lumo_/gap_` + `aims_ac`, `aims_cd` (L = 1 only), `rirs` (orbital LUMO), `aims_win`, `rirs_win` (window LUMO) |
| `ribbon_scaling.csv` | L x setup (`flavour` = folder name) | see below |
| `convergence.csv` | one row per scan point | `scan` (folder), `keyword` (CP2K keyword), `value`, then as `ribbon_scaling.csv` |

The runs in `nanographene/<L>/rirs_opt_mini_new_grid_optimizer` are not part of
the CSV files; `script/si_tables.py` reads their timers directly from
`output.out` (Table S3).

Columns of `ribbon_scaling.csv` and `convergence.csv`:

| Column | Meaning |
|---|---|
| `n_atoms`, `n_ao`, `n_ri`, `n_grid` | number of atoms, AOs, auxiliary functions, RI-RS grid points |
| `mpi`, `threads`, `cores`, `nodes` | MPI processes, OpenMP threads per process, cores, nodes |
| `occ_phi`, `occ_Z`, `occ_Gll`, `occ_chiPQ`, `occ_Sigma` | % of non-zero elements (stored DBCSR blocks) of phi_mu(r_l), Z_lP, G_ll' (same pattern as chi_ll', W_ll'), chi_PQ, Sigma^c_munu (first time point), as printed by CP2K (Figure 3) |
| `revision` | CP2K git revision |
| `homo`, `lumo`, `gap` | G0W0 HOMO, window LUMO, HOMO-LUMO gap |
| `homo_orb`, `lumo_orb` | HOMO and orbital LUMO |
| `t_total` | whole G0W0 part (CP2K timer `run_gw`) |
| `t_grid` | grid setup including the grid optimization (`initialize_ri_rs_grid` + `optimize_ri_rs_grid`) |
| `t_Z_lP`, `t_chi`, `t_W`, `t_Sigma_x`, `t_Sigma_c`, `t_QP` | timers `compute_Z_lP` (minus `t_io_Z`), `get_mat_chi_Gamma_tau`, `compute_W`, `compute_Sigma_x`, `compute_Sigma_c`, `compute_QP_energies` |
| `t_io_Z` | one write of a sparse matrix to disk inside `compute_Z_lP` (`dbcsr_binary_write`); depends on the file system and is excluded from `t_Z_lP` |
| `t_scf` | PBE ground state (`qs_energies` - `qs_energies_properties`) |
| `t_cp2k` | whole CP2K run |
| `t_scf_ref`, `cores_scf_ref`, `scf_ref_source` | SCF time and cores used for Figure 5, and the output file they come from (`<L>/rirs_opt_mini/output.out`, or `rirs_avdz` for aug-cc-pVDZ) |

## Figures and tables

| Paper | Script | Input |
|---|---|---|
| Figure 1 (workflow) | `fig1_workflow.tex` (TikZ) | -- |
| Figure 2 (GW100, ACC24, nanographenes vs FHI-aims) | `fig2_validation.py` | `gw100.csv`, `acc24.csv`, `ribbon_validation.csv` |
| Figure 3 (sparsity, grid size) | `fig3_sparsity_grid.py` | `ribbon_scaling.csv` |
| Figure 4 (structure, gap, cost, cost of the steps) | `fig4_size_scaling.py` | `ribbon_scaling.csv`, `nanographene/4/rirs_opt_mini/struc.xyz` |
| Figure 5 (SCF vs G0W0 cost) | `fig5_scf_vs_gw.py` | `ribbon_scaling.csv` |
| Figure S1 (Tikhonov parameter) | `figS2_tikhonov.py` | `acc24.csv` |
| Figure S2 (convergence of the parameters) | `figS1_convergence.py` | `convergence.csv` |
| Tables S1, S2 | `si_tables.py` (prints the LaTeX rows) | `ribbon_validation.csv` |
| Table S3 (cost of the G0W0 steps, CP2K revision of the paper vs current revision) | `si_tables.py` (prints the LaTeX rows) | `nanographene/<L>/rirs_opt_mini/output.out`, `nanographene/<L>/rirs_opt_mini_new_grid_optimizer/output.out`, L = 32, 64, 128 |

The scaling exponents in Figures 3 and 4 are least-squares fits of
log(cost) vs log(L) to the three largest systems of every curve; the scripts
print them.

Table S3 uses the same step definitions as the `t_*` columns of
`ribbon_scaling.csv` (`t_grid`, `t_Z_lP`, `t_chi`, `t_W`,
`t_Sigma_x` + `t_Sigma_c`, `t_QP`, `t_total`), converted to core hours
(wall time x cores / 3600).

## Reproducing the CSV files and figures

Requirements: Python 3 with numpy, pandas and matplotlib; pdflatex with TikZ
for Figure 1.

```
cd script
python make_tables.py              # data/ -> data/csv/*.csv
python fig2_validation.py          # data/csv -> fig/fig2_validation.{pdf,png}
python fig3_sparsity_grid.py
python fig4_size_scaling.py
python fig5_scf_vs_gw.py
python figS1_convergence.py
python figS2_tikhonov.py
python si_tables.py                # rows of Tables S1, S2 and S3
pdflatex -output-directory=../fig fig1_workflow.tex
```

`plot_param.py` holds the shared plot settings and the paths
(`data/`, `data/csv/`, `fig/`) and is imported by every figure script.
