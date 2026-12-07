# potential + MD settings, included after read_data / read_restart
if "${pot} == sw" then "pair_style sw" "pair_coeff * * Si.sw Si" &
   else "pair_style nep" "pair_coeff * * ${nepfile} Si"
neighbor        1.0 bin
neigh_modify    every 1 delay 0 check yes
timestep        0.001
thermo          10000
thermo_style    custom step temp press density pe
thermo_modify   flush yes
variable        pea equal pe/atoms
variable        rho equal density
# 1 ps averages (sample every 10 steps): T, P, density, pe/atom
fix             avg all ave/time 10 100 1000 c_thermo_temp c_thermo_press v_rho v_pea file ${out}.dat
