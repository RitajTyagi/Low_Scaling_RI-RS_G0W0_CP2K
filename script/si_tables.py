"""
SI tables S1, S2 and S3 -- print the LaTeX table rows.

Tables S1 and S2 are read from data/csv/ribbon_validation.csv, Table S3 from the
timers of the CP2K outputs.

Table S1: L = 1 nanographene, G0W0@PBE, FHI-aims CD and AC vs CP2K RI-RS,
          def2-TZVP and aug-cc-pVDZ.  LUMO = QP energy of the KS LUMO orbital.
Table S2: L = 1, 2, 4, 8, G0W0+H@PBE, aug-cc-pVDZ, FHI-aims AC vs CP2K RI-RS.
          LUMO = "window" LUMO in both codes (lowest QP level of the virtual
          states within 2 eV of the KS LUMO, see make_tables.py), because for
          L = 1, 2 a diffuse state drops below the KS LUMO in both codes.
Table S3: L = 32, 64, 128, RI-RS-Opt, aug-SZV-MOLOPT-ae-mini: cost of the G0W0
          steps in core hours with the CP2K revision of the paper
          (<L>/rirs_opt_mini) and with the current development version
          (<L>/rirs_opt_mini_new_grid_optimizer, improved grid optimization).
          Same step definitions as the t_* columns of ribbon_scaling.csv.

Copy the printed rows into si.tex.
"""

from plot_param import *

d = pd.read_csv(f"{csv_dir}/ribbon_validation.csv")


def f(x):
    """Energy in eV with three decimals, minus sign in math mode, '--' if missing."""
    if np.isnan(x):
        return "--"
    s = f"{x:.3f}"
    return f"${s}$" if x < 0 else s


print("% Table S1")
for basis, name in (("tzvp", "def2-TZVP"), ("avdz", "aug-cc-pVDZ")):
    r = d[(d.L == 1) & (d.basis == basis)].iloc[0]
    for tag, lab in (("aims_cd", "FHI-aims CD"), ("aims_ac", "FHI-aims AC"), ("rirs", "CP2K RI-RS")):
        h, l = r[f"homo_{tag}"], r[f"lumo_{tag}"]
        print(f"{name} & {lab} & {f(h)} & {f(l)} & {f(l - h)} \\\\")

print("% Table S2")
for L in (1, 2, 4, 8):
    r = d[(d.L == L) & (d.basis == "avdz_hedin_shift")].iloc[0]
    ha, la, hr, lr = r.homo_aims_win, r.lumo_aims_win, r.homo_rirs_win, r.lumo_rirs_win
    print(f"{L} & {f(ha)} & {f(la)} & {f(la - ha)} & {f(hr)} & {f(lr)} & {f(lr - hr)} \\\\")


########## Table S3: cost of the G0W0 steps, CP2K revision of the paper vs current revision ##########

def read_timers(out_file):
    """Return {timer name: TOTAL TIME (maximum over ranks) in s} of a CP2K run."""
    t = {}
    inside = False
    for l in open(out_file, errors="replace"):
        if "T I M I N G" in l:
            inside = True
            continue
        if inside:
            if "PROGRAM ENDED" in l:
                break
            p = l.split()
            # SUBROUTINE  CALLS  ASD  SELF(avg)  SELF(max)  TOTAL(avg)  TOTAL(max)
            if len(p) == 7:
                try:
                    t[p[0]] = float(p[6])
                except ValueError:
                    pass
    return t


def last_int(out_file, key):
    """Last integer on the last line of out_file that contains `key`."""
    return [int(l.split()[-1]) for l in open(out_file, errors="replace") if key in l][-1]


def step_costs(out_file):
    """Cost of the G0W0 steps in core hours (wall time x cores / 3600)."""
    t = read_timers(out_file)
    cores = (last_int(out_file, "Total number of message passing processes")
             * last_int(out_file, "Number of threads for this process"))
    wall = {
        "grid":  t["initialize_ri_rs_grid"] + t["optimize_ri_rs_grid"],
        # one disk write of a sparse matrix is not counted as Z_lP time
        "Z_lP":  t["compute_Z_lP"] - t["dbcsr_binary_write"],
        "chi":   t["get_mat_chi_Gamma_tau"],
        "W":     t["compute_W"],
        "Sigma": t["compute_Sigma_x"] + t["compute_Sigma_c"],
        "QP":    t["compute_QP_energies"],
        "total": t["run_gw"],              # whole G0W0 part, including the disk write
    }
    return {k: v * cores / 3600 for k, v in wall.items()}


S3_L = (32, 64, 128)
S3_RUNS = ("rirs_opt_mini", "rirs_opt_mini_new_grid_optimizer")   # paper revision, current revision
S3_STEPS = [
    ("grid",  "Grid optimization"),
    ("Z_lP",  r"$Z_{lP}$"),
    ("chi",   r"$\chi(i\tau)$"),
    ("W",     r"$W(i\tau)$"),
    ("Sigma", r"$\Sigma^\text{x}+\Sigma^\text{c}(i\tau)$"),
    ("QP",    "Quasiparticle energies"),
    ("total", "Total $G_0W_0$"),
]

s3_out = {(L, run): f"{data_dir}/nanographene/{L}/{run}/output.out" for L in S3_L for run in S3_RUNS}
if all(os.path.isfile(o) for o in s3_out.values()):
    cost = {key: step_costs(o) for key, o in s3_out.items()}
    print("% Table S3 (core hours; columns: L = 32, 64, 128, each paper revision | current revision)")
    for key, lab in S3_STEPS:
        print(f"{lab} & " + " & ".join(f"{cost[(L, run)][key]:.1f}" for L in S3_L for run in S3_RUNS) + r" \\")
    print("Share of the grid optimization & " + " & ".join(
        f"{100 * cost[(L, run)]['grid'] / cost[(L, run)]['total']:.0f}\\%" for L in S3_L for run in S3_RUNS) + r" \\")
    print("% speed-up of the grid optimization and of the whole G0W0 part (paper revision / current revision)")
    for L in S3_L:
        a, b = cost[(L, S3_RUNS[0])], cost[(L, S3_RUNS[1])]
        print(f"%   L = {L:3d}: grid {a['grid'] / b['grid']:.1f}, total {a['total'] / b['total']:.1f}")
else:
    print("% Table S3 skipped: data/nanographene/<L>/rirs_opt_mini_new_grid_optimizer not found")
