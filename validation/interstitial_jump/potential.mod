# Pure Si (X = Si): bare NEP on both types (nep sets no masses, so set them here). Si + X: hybrid of eam/fs + tabgap (Si-X, X-X) and NEP (Si only); masses come from the eam/fs file.
if "${X} == Si" then &
  "pair_style nep" &
  "pair_coeff * * ../../Si/nep.txt Si Si" &
  "mass * 28.0855" &
else &
  "pair_style hybrid/overlay eam/fs tabgap nep" &
  "pair_coeff * * eam/fs ../../${X}/${X}-Si.eam.fs Si ${X}" &
  "pair_coeff * * tabgap ../../${X}/${X}-Si.tabgap Si ${X} no yes" &
  "pair_coeff * * nep ../../Si/nep.txt Si NULL"
