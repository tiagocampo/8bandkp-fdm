program bdg_schur_state_covariance
use definitions,only:simulation_config,validate_semantic
use input_parser,only:read_config
use full_bdg_schur_export,only:export_full_bdg_schur
implicit none
type(simulation_config)::cfg
call read_config(cfg)
call validate_semantic(cfg,'topologicalAnalysis')
call export_full_bdg_schur(cfg,'')
end program
