import os
import subprocess
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from ase.data import atomic_masses, atomic_numbers
from ase.io import read, write
from adapt_data import adapt_data
from parse_energy_barriers import parse_barrier

# Interstitial migration path 0NN -> 1NN -> 2NN -> 3NN -> 4NN, one climbing-image NEB per step.
# NEB results are cached in {X}_{a}_{b}.txt (energies) and {X}_{a}_{b}.xyz (initial, saddle, final; delete to recompute).
# X = Si uses bare NEP (see potential.mod).
# Minima + saddles of all paths (all X) -> interstitial_paths.xyz (positions only, input for DFT) and
# interstitial_paths_pred.xyz (same frames + predicted energy and per-atom force from in.single; delete to recompute).
# Frames are identified by config_type = {X}_{state}, e.g. Sb_0NN, Sb_saddle_0NN-1NN; reaction_coord in [0, 4].
# DFT energies in the barrier plot: dft_data/{X}/db.xyz (VASP on {X}_barrier.xyz, see dft_path).
# Force parity: interstitial_paths_dft.xyz (same frames as interstitial_paths.xyz, extxyz with energy and force/forces).
# Figures -> interstitial_barriers.svg/.pdf (+ DFT points if available), interstitial_forces.svg/.pdf (DFT only).
STATES = ["0NN", "1NN", "2NN", "3NN", "4NN"]
IMPURITIES = ["P", "Sb", "Bi", "Si"]
COLORS = {"P": "C0", "Sb": "C1", "Bi": "C2", "Si": "C7"}
N_IMAGES = 17


def relax(impurity, file_in, file_out):
    mass = atomic_masses[atomic_numbers[impurity]]
    for f in [file_in, file_out]:
        subprocess.run(f"mpirun -np 6 lmp -in in.relax2 -v input {f} -v X {impurity} -v mass {mass} -v output {f}.out",
                       shell=True, stdout=subprocess.DEVNULL)
    subprocess.run(f"cp {file_in}.out initial.data", shell=True)
    adapt_data(f"{file_out}.out", refference=f"{file_in}.out")


def neb(impurity, initial, npart):
    mass = atomic_masses[atomic_numbers[impurity]]
    print(f"mpirun -np {npart} --oversubscribe lmp -partition {npart}x1 -v dump_file kkk -v num_replicas {npart} "
                   f"-in in.neb -v X {impurity} -v mass {mass} -v initial {initial} -v final final.data > log.neb")
    subprocess.run(f"mpirun -np {npart} --oversubscribe lmp -partition {npart}x1 -v dump_file kkk -v num_replicas {npart} "
                   f"-in in.neb -v X {impurity} -v mass {mass} -v initial {initial} -v final final.data > log.neb",
                   shell=True, stdout=subprocess.DEVNULL)
    return parse_barrier(plot=False)


def save_images(impurity, a, b, y):
    """Initial, saddle (highest-energy image) and final NEB image -> {X}_{a}_{b}.xyz."""
    frames = []
    for i, label in [(0, a), (int(np.argmax(y)), f"saddle {a}-{b}"), (len(y) - 1, b)]:
        atoms = read(f"kkk.{i + 1}", index=-1, format="lammps-dump-text")  # last dump = converged image
        atoms.set_chemical_symbols(np.where(atoms.arrays["type"] == 1, "Si", impurity))
        atoms.info.update(state=label.replace(" ", "_"), energy=y[i])
        frames.append(atoms)
    write(f"{impurity}_{a}_{b}.xyz", frames)


def get_path(impurity):
    """Energy along the full path, x in [0, 4] (one unit per NEB step), and the minima + saddle frames."""
    xs, ys, frames = [], [], []
    for j in range(1, len(STATES)):
        a, b = STATES[j - 1], STATES[j]
        fname = f"{impurity}_{a}_{b}"
        if not (os.path.exists(fname + ".txt") and os.path.exists(fname + ".xyz")):
            relax(impurity, f"{a}.data", f"{b}.data")
            x, y = neb(impurity, f"{a}.data.out", N_IMAGES)
            np.savetxt(fname + ".txt", np.c_[x, y], delimiter=", ")
            save_images(impurity, a, b, y)
        x, y = np.loadtxt(fname + ".txt", delimiter=",").T
        xs.append(np.linspace(j - 1, j, len(y)))
        ys.append(y)
        step = read(fname + ".xyz", index=":")
        for atoms, xr in zip(step, [0, x[np.argmax(y)], 1]):
            state = atoms.info["state"].replace(" ", "_")
            atoms.info.update(state=state, species=impurity, config_type=f"{impurity}_{state}", reaction_coord=j - 1 + xr)
        frames += step if j == len(STATES) - 1 else step[:2]  # each minimum once: 0NN, saddle, 1NN, ..., 4NN
    return xs, ys, frames


def write_data(atoms, fname):
    """LAMMPS data file (atomic, triclinic), types from the NEB dump (1 = Si, 2 = X; Si run: 2 = interstitial)."""
    c = atoms.cell[:]  # lower triangular, as read from the dump
    with open(fname, "w") as f:
        f.write(f"\n{len(atoms)} atoms\n2 atom types\n0 {c[0, 0]} xlo xhi\n0 {c[1, 1]} ylo yhi\n0 {c[2, 2]} zlo zhi\n"
                f"{c[1, 0]} {c[2, 0]} {c[2, 1]} xy xz yz\n\nAtoms # atomic\n\n")
        for i, (t, p) in enumerate(zip(atoms.arrays["type"], atoms.positions)):
            f.write(f"{i + 1} {t} {p[0]} {p[1]} {p[2]}\n")


def single_point(frames):
    """Predicted energy and per-atom forces of each frame (LAMMPS run 0)."""
    for atoms in frames:
        write_data(atoms, "sp.data")
        subprocess.run(f"lmp -in in.single -var X {atoms.info['species']} -var data sp.data", shell=True,
                       stdout=subprocess.DEVNULL, check=True)
        atoms.info["energy"] = float(np.loadtxt("sp.energy"))
        atoms.arrays["force"] = np.loadtxt("sp.forces", skiprows=9)[:, 1:]  # id fx fy fz, sorted by id


def energy_forces(atoms):
    """Energy and forces from an extxyz frame (energy in info or calculator; force array or forces in calculator)."""
    e = atoms.info["energy"] if "energy" in atoms.info else atoms.get_potential_energy()
    f = atoms.arrays["force"] if "force" in atoms.arrays else atoms.get_forces()
    return e, f


def read_by_config(fname):
    return {a.info["config_type"]: a for a in read(fname, index=":")}


def dft_path(impurity):
    """DFT energies along the path from dft_data/{X}/db.xyz: VASP single points on {X}_barrier.xyz, i.e. the
    (initial, saddle, final) frames of each NEB step in order; runs may be incomplete (only first frames done).
    Each frame is checked against the LAMMPS frame by coordinates and placed at the same x as in the plot."""
    fname = f"dft_data/{impurity}/db.xyz"
    if not os.path.exists(fname) or os.path.getsize(fname) == 0:
        return np.array([]), np.array([])
    xs, es = [], []
    for i, d in enumerate(read(fname, index=":")):
        j, k = divmod(i, 3)
        step = f"{impurity}_{STATES[j]}_{STATES[j + 1]}"
        ref = read(step + ".xyz", index=k)
        if not ((d.numbers == ref.numbers).all() and np.abs(d.positions - ref.positions).max() < 1e-4):
            print(f"WARNING: DFT frame {i} of {impurity} does not match {step}.xyz frame {k}; DFT points of {impurity} skipped")
            return np.array([]), np.array([])
        y = np.loadtxt(step + ".txt", delimiter=",")[:, 1]
        xs.append(j + [0, np.argmax(y) / (len(y) - 1), 1][k])
        es.append(d.get_potential_energy())
    return np.array(xs), np.array(es)


# our hard-pseudopotential DFT (no data for pure Si)
X_DFT = np.array([0.0, 0.75, 1.0, 1.25, 2.0, 3.0, 4.0])
E_DFT = {"P": [-1173.87133525, -1173.88941904, -1173.94525876, -1173.88941904, -1173.87133525, -1173.87133525, -1173.87133525],
         "Sb": [-1171.20017128, -1169.35530386, -1169.97592997, -1169.27117777, -1171.25066641, -1170.69875198, -1171.27993963],
         "Bi": [-1170.2776458, -1168.58565725, -1168.64329067, -1168.65746428, -1170.31712972, -1169.94805559, -1170.31943924]}

if __name__ == "__main__":
    # PRL style (see ../../CLAUDE.md): final print size, fonts in pt as printed
    plt.style.use("/home/fernbouv/Desktop/mystyle.lorenzo.mplstyle")
    FL, FT = 10, 9
    plt.rcParams.update({"svg.fonttype": "none", "font.size": FL, "axes.labelsize": FL, "legend.fontsize": FL,
                         "xtick.labelsize": FT, "ytick.labelsize": FT, "xtick.major.size": 3, "ytick.major.size": 3,
                         "xtick.major.width": 0.6, "ytick.major.width": 0.6, "axes.linewidth": 0.6})
    plt.figure(figsize=(3.4, 2.5))

    frames = []
    for X in IMPURITIES:
        xs, ys, fr = get_path(X)
        frames += fr
        e0 = min(y.min() for y in ys)  # reference: lowest energy along the path, as for the DFT
        for x, y in zip(xs, ys):
            plt.plot(x, y - e0, "o-", color=COLORS[X], linewidth=1.2)

    if not os.path.exists("interstitial_paths_pred.xyz"):
        for atoms in frames:
            atoms.wrap()
            atoms.calc = None
            atoms.info.pop("energy", None)
            atoms.info.pop("timestep", None)
        write("interstitial_paths.xyz", frames)  # for DFT
        single_point(frames)
        write("interstitial_paths_pred.xyz", frames)
    pred = read_by_config("interstitial_paths_pred.xyz")

    dft = read_by_config("interstitial_paths_dft.xyz") if os.path.exists("interstitial_paths_dft.xyz") else {}
    for X in IMPURITIES:
        x, e = dft_path(X)
        if len(e):  # reference: lowest computed DFT energy
            plt.plot(x, e - e.min(), "o", color=COLORS[X], markersize=7, markeredgecolor="k", markeredgewidth=0.6,
                     linestyle="None")
            # path is symmetric about C (x = 2): mirror computed points onto the steps not computed (open markers)
            xm, sel = 4 - x, 4 - x > x.max() + 1e-6
            plt.plot(xm[sel], e[sel] - e.min(), "o", color=COLORS[X], markersize=10, markerfacecolor="none",
                     markeredgewidth=1.2, linestyle="None")
    plt.xticks(range(len(STATES)), ["A", "B", "C", "D", "E"])
    plt.xlabel("Reaction coordinate")
    plt.ylabel("ΔE (eV)")
    handles = [Line2D([], [], color=COLORS[X], linewidth=1.2, label=X) for X in IMPURITIES]
    handles += [Line2D([], [], marker="o", color="k", markersize=5, linestyle="None", label="DFT hard"),
                Line2D([], [], marker="o", color="k", markersize=5, markerfacecolor="none", linestyle="None",
                       label="DFT mirrored"),
                Line2D([], [], color="k", linewidth=1.2, label="Prediction")]
    plt.legend(handles=handles, frameon=False, ncol=2, handlelength=1.3, handletextpad=0.4, labelspacing=0.3,
               columnspacing=1.0)
    plt.tight_layout()
    for ext in ["svg", "pdf"]:
        plt.savefig(f"interstitial_barriers.{ext}", dpi=600)

    plt.show()
    if dft:  # force parity: predicted vs DFT force components, all atoms of all frames
        plt.figure(figsize=(3.4, 3.0))
        for X in IMPURITIES:
            keys = [k for k in pred if pred[k].info["species"] == X and k in dft]
            if not keys:
                continue
            for k in keys:
                assert (dft[k].numbers == pred[k].numbers).all(), f"atom order differs in {k}"
            fd = np.concatenate([energy_forces(dft[k])[1] for k in keys]).ravel()
            fp = np.concatenate([energy_forces(pred[k])[1] for k in keys]).ravel()
            rmse = np.sqrt(np.mean((fp - fd) ** 2))
            plt.plot(fd, fp, ".", color=COLORS[X], markersize=2, label=f"{X} (RMSE {rmse:.2f} eV/Å)")
        lim = plt.xlim()
        plt.plot(lim, lim, "k-", linewidth=0.6)
        plt.xlabel("DFT force (eV/Å)")
        plt.ylabel("Predicted force (eV/Å)")
        plt.legend(frameon=False, handletextpad=0.2, markerscale=3)
        plt.tight_layout()
        for ext in ["svg", "pdf"]:
            plt.savefig(f"interstitial_forces.{ext}", dpi=600)
        plt.show()
