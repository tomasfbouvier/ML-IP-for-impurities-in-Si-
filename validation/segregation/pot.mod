# type 1 = Si, type 2 = X.  Si-Si from ${pot}: nep (production) or sw (cheap test); Si-X and X-X from the patch
# eam/fs + tabgap, exactly as in all validation tests (validation/CLAUDE.md). Si-Si in the patch is zero, X is NULL for the Si potential.
# pot toy: toy SW impurity SiX.sw instead of the patch. Potential files via ${potdir} (default ../..).
variable potdir index ../..
mass 1 28.0855
if "${pot} == toy" then &
  "pair_style sw" &
  "pair_coeff * * SiX.sw Si X" &
elif "${pot} == sw" &
  "pair_style hybrid/overlay eam/fs tabgap sw" &
  "pair_coeff * * eam/fs ${potdir}/${X}/${X}-Si.eam.fs Si ${X}" &
  "pair_coeff * * tabgap ${potdir}/${X}/${X}-Si.tabgap Si ${X} no yes" &
  "pair_coeff * * sw Si.sw Si NULL" &
else &
  "pair_style hybrid/overlay eam/fs tabgap nep" &
  "pair_coeff * * eam/fs ${potdir}/${X}/${X}-Si.eam.fs Si ${X}" &
  "pair_coeff * * tabgap ${potdir}/${X}/${X}-Si.tabgap Si ${X} no yes" &
  "pair_coeff * * nep ${potdir}/Si/nep.txt Si NULL"
if "${X} == P"  then "mass 2 30.974"
if "${X} == Sb" then "mass 2 121.76"
if "${X} == Bi" then "mass 2 208.98"
if "${X} == X"  then "mass 2 208.98"
