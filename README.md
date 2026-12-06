# Data for "Low-Scaling G0W0 with Real-Space Resolution of the Identity for Thousands of Atoms"

R. Tyagi, M. Graml, J. Wilhelm
Institute of Theoretical Physics and Regensburg Center for Ultrafast Nanoscopy (RUN),
University of Regensburg, Germany

This archive contains the atomic geometries, the input and output files of all
calculations in the paper and its Supporting Information (SI), the numbers
extracted from them (CSV files), and the scripts that produce every figure and
SI table. The computational details are given in Sec. S1 of the SI.

## Folder structure

```
data/
  gw100/                           GW100, G0W0@PBE0/def2-TZVP: the 93 molecules with elements up to Kr,
                                   one folder per molecule, named by its GW100 index
    cp2k_rirs/<id>/                CP2K RI-RS
    cp2k_tensor/<id>/              CP2K tensor-based low-scaling GW
    fhi_aims/<id>/                 FHI-aims, contour deformation
  acc24/                           ACC24, G0W0@PBE0/def2-TZVP: 24 molecules, same folders as gw100/, and
    cp2k_rirs_tikhonov/<id>/<k>/   RI-RS with the Tikhonov parameter lambda = 10^-k, k = 2, 4, 6, 10
                                   (k = 0: no regularization; lambda = 10^-8 is the run in cp2k_rirs/<id>)
  nanographene/                    nanographenes C14L H4L+8 with L strips
    <L>/                           L = 1, 2, 4, ..., 512: size scaling, G0W0+H@PBE
      rirs_opt_mini/               RI-RS-Opt, aug-SZV-MOLOPT-ae-mini
      rirs_opt_mini_cp2k_0e87843579/
                                   the same runs with CP2K revision 0e87843579 (not used in the figures)
      rirs_mini/                   RI-RS, aug-SZV-MOLOPT-ae-mini
      tensor_mini/                 tensor-based GW, aug-SZV-MOLOPT-ae-mini, L = 1 ... 32
      rirs_avdz/                   RI-RS, aug-cc-pVDZ, L = 1 ... 16
      tensor_avdz/                 tensor-based GW, aug-cc-pVDZ, L = 1 ... 4
    fhi_aims_cp2k_rirs/            L = 1, 2, 4, 8: comparison with FHI-aims
      cp2k_rirs/<L>/<basis>/       CP2K RI-RS
      fhi_aims/<L>/<basis>/        FHI-aims, analytic continuation
      fhi_aims/1/tzvp/, 1/avdz/    L = 1: subfolders ac/ (analytic continuation) and cd/ (contour deformation)
                                   <basis> = tzvp               G0W0@PBE, def2-TZVP
                                             avdz               G0W0@PBE, aug-cc-pVDZ
                                             avdz_hedin_shift   G0W0+H@PBE, aug-cc-pVDZ
    parameter_convergence_opt_mini/<scan>/<value>/
                                   L = 16, RI-RS-Opt, aug-SZV-MOLOPT-ae-mini: one parameter varied at a
                                   time; <scan> is the CP2K keyword in lower case and <value> its value
                                   (eps_filter: k for 10^-k)
  csv/                             numbers extracted from the outputs by script/make_tables.py
script/                            make_tables.py, si_tables.py, plot_param.py, one script per figure
fig/                               figures of the paper and the SI (PDF, and PNG for the plots)
```

Files of a CP2K run: `input.inp`, `output.out`, `bandstructure_SCF_and_G0W0`
(KS and G0W0 energies of every level) and `struc.xyz`. The basis set file
`BASIS_*` and the job script `submit.slurm` are stored in the run folder or,
if several runs share them, in a folder above it. Files of an FHI-aims run:
`control.in`, `geometry.in`, `output.out` and the job script.

## CP2K revisions

All CP2K calculations use the development version 2026.2. The git revision is
printed in the header of every `output.out`:

| Revision | Calculations |
|---|---|
| `0e87843579` | GW100, ACC24, comparison with FHI-aims, and the tensor-based and RI-RS runs of the size scaling (`tensor_*`, `rirs_mini`, `rirs_avdz`) |
| `b9813aeb56` | all RI-RS-Opt runs used in the paper (`nanographene/<L>/rirs_opt_mini`, `nanographene/parameter_convergence_opt_mini`) |

The folders `nanographene/<L>/rirs_opt_mini_cp2k_0e87843579` contain the
RI-RS-Opt size-scaling runs with revision 0e87843579. They are not used in any
figure; `si_tables.py` prints their gaps and the cost of their G0W0 steps next
to those of revision b9813aeb56 (see Sec. S1 of the SI).

The inputs of the two revisions differ in one line: the runs with revision
b9813aeb56 set `ANALYTIC_CONTINUATION PADE`, because the default of that
revision is a Nevanlinna continuation. The keyword does not exist in revision
0e87843579, which uses a Pade model. To rerun the inputs of revision
0e87843579 with a later CP2K version, add this line to the `&GW` section.

Differences between the two revisions for the RI-RS-Opt size-scaling runs
(same geometry, basis sets, number of MPI processes and OpenMP threads):

- Grid optimization: in revision b9813aeb56 only the auxiliary functions of the
  central atom of a cluster enter the fit error of that cluster (all atoms of
  the cluster in revision 0e87843579), and the optimization stops after at
  most 200 evaluations of the fit error and its gradient (300 in revision
  0e87843579). The number of grid points is the same. The grid optimization is
  18 to 24 times cheaper.
- Two dense steps: the construction of the AO Green's function from the MO
  coefficients (timer `G_occ_vir`, called inside the polarizability and
  self-energy steps) is about 2 times cheaper (4.4 times for L = 128), and the
  screened Coulomb interaction (`compute_W`) 1.4 to 2.0 times, because
  revision b9813aeb56 does not form the inverse of the dielectric matrix
  explicitly. As a consequence the timers of the polarizability and of the
  correlation self-energy are up to 1.9 and 1.5 times smaller.
- The sparse contractions over the grid for the polarizability and the
  self-energy are unchanged: same number of grid points, same sparsity, and the
  same time (L = 512: 1258 s and 1243 s; timers `contract_grid_panels` and
  `contract_grid_panels_sigma_c`). The quasiparticle step is unchanged as well.
- `G_occ_vir` and `compute_W` together are less than 5 % of the G0W0 time of
  RI-RS without cutoffs (`rirs_mini`), which was computed with revision
  0e87843579.
- The G0W0+H HOMO-LUMO gaps of the two revisions differ by at most 7 meV
  (L = 256; at most 2 meV for L <= 64).
- The whole G0W0 part is 1.6 (L = 512) to 13.7 (L = 2) times cheaper.

`G_occ_vir` and `contract_grid_panels*` are not in the CSV files; they are read
from the timing report at the end of `output.out`.

The FHI-aims calculations use version 260530.

## Hardware

The size-scaling runs and the parameter scans, i.e., all runs whose timings
are used in the paper, were computed on Noctua 2 (Paderborn Center for
Parallel Computing), two AMD EPYC 7763 processors (128 cores) per node. The
size-scaling runs use 8 MPI processes with 16 OpenMP threads per node on 1 to
18 nodes, with more nodes for larger L (columns `mpi`, `threads`, `cores`,
`nodes` of `ribbon_scaling.csv`). Costs are given in core hours = wall time x
number of cores. Table S4 of the SI lists the G0W0 cost and the number of
cores of every size-scaling run. The CP2K runs for GW100, ACC24 and the
comparison with FHI-aims were computed on AMD EPYC 9655 processors with 16 MPI
processes and 24 OpenMP threads.

## Reproducing the CSV files and figures

Requirements: Python 3 with numpy, pandas and matplotlib; pdflatex with TikZ
for Figure 1.

```
cd script
python make_tables.py          # data/ -> data/csv/*.csv
python fig2_validation.py      # Figure 2
python fig3_sparsity_grid.py   # Figure 3
python fig4_size_scaling.py    # Figure 4
python fig5_scf_vs_gw.py       # Figure 5
python figS2_tikhonov.py       # Figure S1
python figS1_convergence.py    # Figure S2
python si_tables.py            # rows of Tables S1 to S4, comparison of the two CP2K revisions
pdflatex -output-directory=../fig fig1_workflow.tex   # Figure 1
```

The figures are written to `fig/`. The comment at the top of every script
describes what it reads and plots; the columns of the CSV files and the
definition of the HOMO and LUMO energies are described at the top of
`make_tables.py`.
