"""
SI tables S1 to S4 -- print the LaTeX table rows, and the comparison of the
two CP2K revisions quoted in Sec. S1 of the SI.

Tables S1 to S3 are read from data/csv/ribbon_validation.csv, Table S4 and the
comparison of the revisions from data/csv/ribbon_scaling.csv.

Table S1: L = 1 nanographene, G0W0@PBE, FHI-aims CD and AC vs CP2K RI-RS,
          def2-TZVP and aug-cc-pVDZ.  LUMO = QP energy of the KS LUMO orbital.
Table S2: L = 1, 2, 4, 8, G0W0@PBE, def2-TZVP and aug-cc-pVDZ, FHI-aims AC vs
          CP2K RI-RS (the numbers of Figure 2c).  LUMO = QP energy of the KS
          LUMO orbital.
Table S3: L = 1, 2, 4, 8, G0W0+H@PBE, aug-cc-pVDZ, FHI-aims AC vs CP2K RI-RS.
          LUMO = "window" LUMO in both codes (lowest QP level of the virtual
          states within 2 eV of the KS LUMO, see make_tables.py), because for
          L = 1, 2 a diffuse state drops below the KS LUMO in both codes.
Table S4: G0W0 cost in core hours (timer run_gw times the number of cores) and,
          in parentheses, number of cores of every size-scaling run of Figure 4.
Revisions: RI-RS-Opt, aug-SZV-MOLOPT-ae-mini, L = 1 ... 512, computed with CP2K
          revision b9813aeb56 (<L>/rirs_opt_mini, used in the paper) and with
          revision 0e87843579 (<L>/rirs_opt_mini_cp2k_0e87843579): G0W0+H gap
          and cost of the G0W0 steps in core hours.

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
for basis, name in (("tzvp", "def2-TZVP"), ("avdz", "aug-cc-pVDZ")):
    for L in (1, 2, 4, 8):
        r = d[(d.L == L) & (d.basis == basis)].iloc[0]
        ha, la, hr, lr = r.homo_aims_ac, r.lumo_aims_ac, r.homo_rirs, r.lumo_rirs
        print(f"{name} & {L} & {f(ha)} & {f(la)} & {f(la - ha)} & {f(hr)} & {f(lr)} & {f(lr - hr)} \\\\")

print("% Table S3")
for L in (1, 2, 4, 8):
    r = d[(d.L == L) & (d.basis == "avdz_hedin_shift")].iloc[0]
    ha, la, hr, lr = r.homo_aims_win, r.lumo_aims_win, r.homo_rirs_win, r.lumo_rirs_win
    print(f"{L} & {f(ha)} & {f(la)} & {f(la - ha)} & {f(hr)} & {f(lr)} & {f(lr - hr)} \\\\")


########## Sec. S1: RI-RS-Opt with CP2K revision 0e87843579 and with revision b9813aeb56 ##########

NEW, OLD = "rirs_opt_mini", "rirs_opt_mini_cp2k_0e87843579"
s = pd.read_csv(f"{csv_dir}/ribbon_scaling.csv", dtype={"revision": str})

print("% Table S4: G0W0 cost in core hours (the cost plotted in Figure 4c), number of cores in parentheses")


def ch(x):
    """Core hours: one decimal below 100, otherwise an integer (thin space from 10 000 on)."""
    if x < 100:
        return f"{x:.1f}"
    n = str(int(round(x)))
    return n if len(n) < 5 else n[:-3] + "\\," + n[-3:]


cols = ("tensor_avdz", "rirs_avdz", "tensor_mini", "rirs_mini", NEW)
for L in sorted(s.L.unique()):
    row = []
    for c in cols:
        r = s[(s.L == L) & (s.flavour == c)]
        if len(r):
            r = r.iloc[0]
            row.append(f"{ch(r.t_total * r.cores / 3600.0)} ({int(r.cores)})")
        else:
            row.append("--")
    print(f"{L} & " + " & ".join(row) + " \\\\")
if (s.flavour == OLD).any():
    same = (s[s.flavour == NEW].set_index("L").cores == s[s.flavour == OLD].set_index("L").cores).all()
    print(f"% RI-RS-Opt with revision 0e87843579: same number of cores as with b9813aeb56: {same}")

if (s.flavour == OLD).any():
    for c in ("grid", "Z_lP", "chi", "W", "Sigma_x", "Sigma_c", "QP", "total"):
        s["ch_" + c] = s["t_" + c] * s.cores / 3600.0          # core hours
    s["ch_Sigma"] = s.ch_Sigma_x + s.ch_Sigma_c
    new = s[s.flavour == NEW].set_index("L")
    old = s[s.flavour == OLD].set_index("L")
    print("% RI-RS-Opt with revision 0e87843579 (old) and b9813aeb56 (new)")
    print("%   L   gap old   gap new   diff (meV)   G0W0 old   G0W0 new (core h)   ratio")
    for L in new.index:
        print(f"% {L:3d}   {old.gap[L]:7.3f}   {new.gap[L]:7.3f}   {1000 * (new.gap[L] - old.gap[L]):+8.0f}   "
              f"{old.ch_total[L]:10.1f} {new.ch_total[L]:10.1f}   {old.ch_total[L] / new.ch_total[L]:13.1f}")
    print(f"% largest gap difference: {1000 * (new.gap - old.gap).abs().max():.0f} meV")
    print("% cost ratio old / new of every step (smallest ... largest over L):")
    for c, lab in (("grid", "grid optimization"), ("Z_lP", "Z_lP"), ("chi", "chi"), ("W", "W"),
                   ("Sigma", "Sigma"), ("QP", "QP"), ("total", "total G0W0")):
        r = old["ch_" + c] / new["ch_" + c]
        print(f"%   {lab:18s} {r.min():5.2f} ... {r.max():5.2f}")
    print("% (Z_lP contains one disk write, column t_io_Z; its time depends on the file system and is")
    print(f"%  up to {(old.t_io_Z / (old.t_Z_lP - old.t_io_Z)).max():.1f} times the rest of Z_lP with revision 0e87843579, "
          f"at most {100 * (new.t_io_Z / new.t_Z_lP).max():.0f}% of Z_lP with b9813aeb56)")
else:
    print("% comparison of the CP2K revisions skipped: flavour rirs_opt_mini_cp2k_0e87843579 not in ribbon_scaling.csv")
