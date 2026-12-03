import os
import subprocess
from ase.data import atomic_masses, atomic_numbers
from adapt_data import adapt_data
from parse_energy_barriers import parse_barrier
import matplotlib as mpl


def relax(impurity, file_in, file_out):

    mass = atomic_masses[atomic_numbers[impurity]]
    subprocess.run(f"mpirun -np 6 lmp -in in.relax2 -v input {file_in} -v X {impurity} -v mass {mass} -v output {file_in}.out",
                   shell=True,  stdout=subprocess.DEVNULL)
    
    subprocess.run(f"mpirun -np 6 lmp -in in.relax2 -v input {file_out} -v X {impurity} -v mass {mass} -v output {file_out}.out",
                   shell=True,  stdout=subprocess.DEVNULL)
        
    adapt_data(f"{file_out}.out", file_in)    

    return


def neb(impurity, initial, final, npart=5):
    
    mass = atomic_masses[atomic_numbers[impurity]]
    print(f"mpirun -np {npart} --oversubscribe lmp -partition {npart}x1 -v dump_file kkk -v num_replicas {npart} -in in.neb -v X {impurity} -v mass {mass} -v initial {initial} -v final {final} > log.neb")
    subprocess.run(f"mpirun -np {npart} --oversubscribe lmp -partition {npart}x1 -v dump_file kkk -v num_replicas {npart} -in in.neb -v X {impurity} -v mass {mass} -v initial {initial} -v final {final} > log.neb",
                   shell=True,  stdout=subprocess.DEVNULL)
        
    x,y = parse_barrier(plot = False)
    
    return x, y




import os
import numpy as np
import matplotlib.pyplot as plt


plt.style.use("/home/fernbouv/Desktop/mystyle.lorenzo.mplstyle")
"""
if __name__=="__main__":
    initial = "0NN.data"
    final = "1NN.data"
    relax("Bi", initial, final)
    x, y = neb("Bi", f"{initial}.out", "final.data", 7)
"""
if __name__ == "__main__":

    # x position of each site in the plot
    site = {"0NN": 0, "1NN": 1, "2NN": 2, "3NN": 3, "4NN": 4}
    # with our potential 2NN is unstable for P, Sb and Bi -> jump 1NN->3NN directly
    paths = {"P":  ["0NN", "1NN", "3NN", "4NN"],
             "Sb": ["0NN", "1NN", "3NN", "4NN"],
             "Bi": ["0NN", "1NN", "3NN", "4NN"],
             "Si": ["0NN", "1NN", "2NN", "3NN", "4NN"]}
    markers = {"P": "s-", "Sb": "D-", "Bi": "^-", "Si": "o-"}
    colors = {"P": "C0", "Sb": "C1", "Bi": "C2", "Si": "C3"}

    plt.figure(figsize = (6,4))
    plt.xticks(list(site.values()), ["A", "A'", "B", "C", "D"])

    for impurity, states in paths.items():
        segments = []
        for initial, final in zip(states[:-1], states[1:]):
            # Si: no impurity, all jumps are equivalent -> compute 0NN->1NN once and reuse it
            ini, fin = ("0NN", "1NN") if impurity == "Si" else (initial, final)
            fname = f"{impurity}_{ini}_{fin}.txt"

            # ---- Skip calculation if file exists ----
            if not os.path.exists(fname):
                # impurity-specific start structure if present (Sb_0NN.data: Sb pre-displaced
                # towards the vacancy, otherwise 0NN relaxes into a metastable on-site state)
                ini_f, fin_f = [f"{impurity}_{st}.data" if os.path.exists(f"{impurity}_{st}.data")
                                else f"{st}.data" for st in (ini, fin)]
                relax(impurity, ini_f, fin_f)
                x, y = neb(impurity, f"{ini_f}.out", "final.data", npart = 17)
                with open(fname, "w") as f:
                    for xi, yi in zip(x, y):
                        f.write(f"{xi}, {yi}\n")

            rc, E = np.loadtxt(fname, delimiter=",", unpack=True)
            # map the NEB reaction coordinate [0,1] onto the sites of this jump
            x = site[initial] + rc * (site[final] - site[initial])
            segments.append((x, E))

        # same energy reference (lowest point of the whole path) for all segments
        Emin = min(E.min() for _, E in segments)
        for x, E in segments:
            plt.plot(x, E - Emin, markers[impurity], label=impurity, color=colors[impurity], linewidth=4, markersize=7, zorder=3)

    plt.xlabel("Reaction coordinate")
    plt.ylabel("Energy (eV)")
    
    #"""

    ##############THEORETICAL VALUES###############
    x = np.array([0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0])
    P = np.array([0.0, 0.70833, 1.345898, 0.700, 0.0 , 0.8355222340301367, 0.7053983328316675, 0.8473717834524023, 0.8])
    print(x)
    #x = np.linspace(all_x.min(), all_x.max(), len(P))
    # Herrero-Saboya et al., J. Appl. Phys. 127, 085703 (2020), Fig. 4(b): 0NN->1NN exchange, then 1NN->2NN->3NN
    x = np.array([0., 0.25, 0.5,  0.75, 1.0,   1.5, 2.,  2.5, 3.   ])
    plt.plot(x,P, "s-",c="black", markersize = 7)
    
    Sb = np.array([0.0, 0.154, 0.249, 0.150, 0.0, 1.01, 1.00, 1.26, 1.10])

    plt.plot(x,Sb, "D-",c="black", markersize = 4, label = "DFT")
    
    # Si: all jumps equivalent -> repeat the 0NN->1NN profile up to 4NN
    Si = np.concatenate([[0.0], np.tile([0.2, 0.3, 0.2, 0.0], 4)])
    plt.plot(np.linspace(0, 4, len(Si)), Si, "o-", c="black", markersize = 7)
    #plt.plot(x,Si, "--",c="black", label = "DFT")
    ##############END OF THEORETICAL VALUES ##############################
    #"""
    

    ### OUR DFT DATA###
    

    x = np.array([0.0, 0.5, 1.0, 2.5, 3.0, 3.5, 4.0])

    Bi = np.array([-1161.19, -1161.34, -1161.18, -1159.76, -1159.61, -1159.50, -1159.53])
    Bi-=Bi[0]
    Sb = np.array([-1161.64, -1161.67, -1161.64, -1160.71, -1160.57964122, -1160.37, -1160.51])
    Sb-=Sb[0]
    P = np.array([-1163.33264132, -1162.19756723,-1163.33392446, -1162.86021026, -1162.61115714, -1162.48749253,-1162.55255395 ])
    P -= P[0]

    ### END OUR DFT DATA###

    plt.plot(x, P, "s--", mfc='none', markersize = 7,  color="black", label="OUR")
    plt.plot(x, Sb, "D--", mfc='none', markersize = 7,  color="black", label="OUR")
    plt.plot(x, Bi, "^--", mfc= 'none', markersize = 7, color = "black", label="OUR")
    plt.ylim(0, 2.6)
    plt.legend(ncols=2, labelspacing=0.1, columnspacing=0.5, handletextpad=0.1)
    
    handles, labels = plt.gca().get_legend_handles_labels()
    by_label = dict(zip(labels, handles))  # later duplicates overwrite earlier ones
    plt.legend(by_label.values(), by_label.keys(),ncols=2, labelspacing=0.1, columnspacing=0.5, handletextpad=0.1 )
    plt.grid(False)
    plt.savefig("energy_barriers.pdf")
    plt.show()


"""
if __name__=="__main__":
    

    states = ["0NN", "1NN", "3NN"]
    
    for i in range(1,2):
        
        initial = states[i-1]
        final = states[i]
        impurity = "P"    
        relax(impurity, initial, final)

        x, y = neb(impurity, f"{initial}.out", "final.data")
        
        initial = initial.removesuffix(".data").removesuffix(".out")
        final = final.removesuffix(".data").removesuffix(".out")
        with open(f"{impurity}_{initial}_{final}.txt", "w") as f:
            for xi, yi in zip(x, y):
                f.write(f"{xi}, {yi}\n")

            f.close()
    
    plt.figure()
""" 


    #for impurity in ["P", "Sb", "Bi"]:
    #    print(impurity, calculate_formation_energies(impurity))













