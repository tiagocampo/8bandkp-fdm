#!/bin/bash
# COVERAGE: observable=validation geometry=any material=any
# Integration test: verify validate() and validate_semantic() reject bad configs
#
# Each test case writes a minimal TOML config with one invalid field,
# runs bandStructure, and verifies non-zero exit + expected error pattern.
#
# This covers error-stop branches that pFUnit 4.x cannot test
# (no expectErrorStop support — see ADR 0002).
set -uo pipefail

EXE="$1"
WORKDIR=$(mktemp -d)
trap "rm -rf $WORKDIR" EXIT
PASS=0
FAIL=0

run_test() {
  local name="$1"
  local expected_pattern="$2"

  "$EXE" > "$WORKDIR/test_output.log" 2>&1 && RC=0 || RC=$?

  if [ "$RC" -ne 0 ] && grep -qi "$expected_pattern" "$WORKDIR/test_output.log"; then
    PASS=$((PASS + 1))
  else
    FAIL=$((FAIL + 1))
    echo "FAIL: $name — exit=$RC, pattern='$expected_pattern'"
    if [ -f "$WORKDIR/test_output.log" ]; then
      grep -i 'error\|STOP' "$WORKDIR/test_output.log" | head -3 | sed 's/^/  /'
    fi
  fi
}

run_optics_test() {
  local name="$1"
  local expected_pattern="$2"

  "$OPT_EXE" > "$WORKDIR/test_output.log" 2>&1 && RC=0 || RC=$?

  if [ "$RC" -ne 0 ] && grep -qi "$expected_pattern" "$WORKDIR/test_output.log"; then
    PASS=$((PASS + 1))
  else
    FAIL=$((FAIL + 1))
    echo "FAIL: $name — exit=$RC, pattern='$expected_pattern'"
    if [ -f "$WORKDIR/test_output.log" ]; then
      grep -i 'error\|STOP' "$WORKDIR/test_output.log" | head -3 | sed 's/^/  /'
    fi
  fi
}

# All tests run in WORKDIR — bandStructure reads input.toml from cwd
cd "$WORKDIR"

# V1: invalid confinement string (caught by parser)
cat > input.toml << 'EOF'
confinement = "invalid"
FDorder = 2
[[material]]
name = "GaAs"
EOF
run_test "V1_bad_confinement" "confinement"

# V2: num_cb = 0 (validate rejects)
cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[bands]
num_cb = 0
num_vb = 6
[[material]]
name = "GaAs"
EOF
run_test "V2_num_cb_zero" "num_cb must be >= 1"

# V3: num_vb = 0 (validate rejects)
cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[bands]
num_cb = 2
num_vb = 0
[[material]]
name = "GaAs"
EOF
run_test "V3_num_vb_zero" "num_vb must be >= 1"

# V4: FDorder = 3 (not in {2,4,6,8,10})
cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 3
[bands]
num_cb = 2
num_vb = 6
[[material]]
name = "GaAs"
EOF
run_test "V4_bad_FDorder" "FDorder must be"

# V5: QW with fd_step = 2 (below minimum 3)
cat > input.toml << 'EOF'
confinement = "qw"
FDorder = 2
fd_step = 2
[bands]
num_cb = 2
num_vb = 6
[[material]]
name = "GaAs"
z_min = 0.0
z_max = 100.0
EOF
run_test "V5_qw_fd_step_2" "fd_step"

# V6: which_band out of range (semantic check)
cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
which_band = 5
[bands]
num_cb = 2
num_vb = 6
[[material]]
name = "GaAs"
EOF
run_test "V6_bad_which_band" "which_band"

# V7: no [[material]] entries
cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[bands]
num_cb = 2
num_vb = 6
EOF
run_test "V7_no_material" "material"

# V8: wave_vector mode invalid
cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[bands]
num_cb = 2
num_vb = 6
[wave_vector]
mode = "bad_mode"
max = 0.1
nsteps = 10
[[material]]
name = "GaAs"
EOF
run_test "V8_bad_wv_mode" "wave_vector mode"

GF_EXE="$(dirname "$EXE")/gfactorCalculation"
OPT_EXE="$(dirname "$EXE")/opticalProperties"

# V9: bulk gfactor with band_idx out of range
cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
which_band = 0
band_idx = 2
[bands]
num_cb = 2
num_vb = 6
[[material]]
name = "GaAs"
EOF
"$GF_EXE" > "$WORKDIR/test_output.log" 2>&1 && RC=0 || RC=$?
if [ "$RC" -ne 0 ] && grep -qi "bandIdx" "$WORKDIR/test_output.log"; then
  PASS=$((PASS + 1))
else
  FAIL=$((FAIL + 1))
  echo "FAIL: V9_bulk_band_idx_out_of_range — exit=$RC, pattern='bandIdx'"
  grep -i 'error\|STOP' "$WORKDIR/test_output.log" | head -3 | sed 's/^/  /'
fi

# V10: unknown fermi_mode silently falls back — now errors
cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[bands]
num_cb = 2
num_vb = 6
[sc]
fermi_mode = "typo"
max_iterations = 100
tolerance = 1e-6
[[material]]
name = "GaAs"
EOF
run_test "V10_bad_fermi_mode" "fermi_mode"

# V11: [solver] with invalid method
cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[bands]
num_cb = 2
num_vb = 6
[solver]
method = "INVALID"
[[material]]
name = "GaAs"
EOF
run_test "V11_bad_solver_method" "solver%method"

# V12: [solver] with invalid mode
cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[bands]
num_cb = 2
num_vb = 6
[solver]
mode = "INVALID"
[[material]]
name = "GaAs"
EOF
run_test "V12_bad_solver_mode" "solver%mode"

# V13: FEAST solver + INDEX mode (wire — eigensolver_config_validate rejects)
cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
fd_step = 1
[wave_vector]
mode = "kz"
max = 0.1
nsteps = 21
[bands]
num_cb = 8
num_vb = 16
[wire]
nx = 21
ny = 21
dx = 3.0
dy = 3.0
[wire.geometry]
shape = "rectangle"
width = 63.0
height = 63.0
[[region]]
material = "GaAs"
inner = 0.0
outer = 100.0
[solver]
method = "FEAST"
mode = "INDEX"
EOF
run_test "V13_feast_index_mode" "FEAST.*INDEX"

# V14: legacy [feast] section must be rejected with a migration message
cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[[material]]
name = "GaAs"
[feast]
emin = -1.5
emax = 2.0
EOF
run_test "V14_legacy_feast_section" "feast.*removed"

# V15: FEAST + INDEX combination rejected at input validation (defs), not eigensolver
cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wire]
nx = 5
ny = 5
dx = 3.0
dy = 3.0
[wire.geometry]
shape = "rectangle"
width = 12.0
height = 12.0
[[region]]
material = "GaAs"
inner = 0.0
outer = 100.0
[solver]
method = "FEAST"
mode = "INDEX"
EOF
run_test "V15_feast_index_rejected" "FEAST.*INDEX"

# V16: a non-k0 one-point wire sweep must be rejected before wave-vector
# construction; otherwise the (nsteps-1) denominator creates NaN.
cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wave_vector]
mode = "kz"
max = 0.1
nsteps = 1
[bands]
num_cb = 2
num_vb = 6
[wire]
nx = 5
ny = 5
dx = 3.0
dy = 3.0
[wire.geometry]
shape = "rectangle"
width = 12.0
height = 12.0
[[region]]
material = "GaAs"
inner = 0.0
outer = 100.0
EOF
run_test "V16_non_k0_one_point" "one-point"

# V17: bulk band count must equal 8 (bulk is fully diagonalized; window < 8
# would write out of bounds). A bulk evnum of 7 (num_cb=2 + num_vb=5) is rejected.
cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[bands]
num_cb = 2
num_vb = 5
[[material]]
name = "GaAs"
EOF
run_test "V17_bulk_band_count_ne8" "bulk band count"

# Vnew1: partial energy window — emin set, emax left at 0 (auto sentinel).
# validate() must reject: a partial window is ambiguous (0 means auto).
cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[bands]
num_cb = 2
num_vb = 6
[solver]
method = "DENSE"
emin = -2.0
[[material]]
name = "GaAs"
EOF
run_test "Vnew1_partial_window_emin_only" "both solver emin and emax"

# Vnew2: bulk + FEAST. Bulk is always 8x8 dense by nature; FEAST is
# permanently unsupported for bulk (PRD invariant 1). AUTO->DENSE is fine,
# but an explicit method=FEAST must be rejected.
cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[bands]
num_cb = 2
num_vb = 6
[solver]
method = "FEAST"
[[material]]
name = "GaAs"
EOF
run_test "Vnew2_bulk_feast" "bulk is always"

# Vnew3: non-numeric [b_field] components must error (PR27 I2 — silent fallback fix)
cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[[material]]
name = "GaAs"
[b_field]
components = ["0.0", "0.0", "z"]
EOF
run_test "Vnew3_b_field_components_non_numeric" "b_field\|components"

# P1--P2: Landau dimensions must be valid before the parser computes dx.
cat > input.toml << 'EOF'
confinement = "landau"
FDorder = 2
[landau]
nx = 1
width = 100.0
[[material]]
name = "GaAs"
EOF
run_test "P1_landau_nx_1" "landau nx"

cat > input.toml << 'EOF'
confinement = "landau"
FDorder = 2
[landau]
nx = 2
width = 100.0
[[material]]
name = "GaAs"
EOF
run_test "P2_landau_nx_2" "landau nx"

# P3--P4: QW layer bounds are checked before grid and interval construction.
cat > input.toml << 'EOF'
confinement = "qw"
FDorder = 2
fd_step = 5
[[material]]
name = "GaAs"
z_min = 10.0
z_max = 10.0
EOF
run_test "P3_qw_first_layer_empty" "material layer 1.*z_min"

cat > input.toml << 'EOF'
confinement = "qw"
FDorder = 2
fd_step = 5
[[material]]
name = "GaAs"
z_min = 0.0
z_max = 10.0
[[material]]
name = "InAs"
z_min = -1.0
z_max = 5.0
EOF
run_test "P4_qw_layer_outside_first" "outside first layer"

# P5--P7: Wire dimensions are checked before any two-dimensional allocation.
cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wire]
nx = 0
ny = 5
dx = 1.0
dy = 1.0
[wire.geometry]
shape = "rectangle"
width = 5.0
height = 5.0
[[region]]
material = "GaAs"
inner = 0.0
outer = 3.0
EOF
run_test "P5_wire_nx_nonpositive" "wire nx"

# Both dimensions fit individually, but their product overflows a 32-bit index.
sed -i 's/^nx = 0$/nx = 65536/; s/^ny = 5$/ny = 65536/' input.toml
run_test "P5b_wire_grid_overflow" "wire grid point count exceeds integer range"

cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wire]
nx = 5
ny = 5
dx = 0.0
dy = 1.0
[wire.geometry]
shape = "rectangle"
width = 5.0
height = 5.0
[[region]]
material = "GaAs"
inner = 0.0
outer = 3.0
EOF
run_test "P6_wire_dx_nonpositive" "wire dx"

cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wire]
nx = 5
ny = 5
dx = 1.0
dy = 0.0
[wire.geometry]
shape = "rectangle"
width = 5.0
height = 5.0
[[region]]
material = "GaAs"
inner = 0.0
outer = 3.0
EOF
run_test "P7_wire_dy_nonpositive" "wire dy"

# P8--P11: Shape dimensions and polygon area are semantic input domains.
cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wire]
nx = 5
ny = 5
dx = 1.0
dy = 1.0
[wire.geometry]
shape = "rectangle"
width = 0.0
height = 5.0
[[region]]
material = "GaAs"
inner = 0.0
outer = 3.0
EOF
run_test "P8_rectangle_width_nonpositive" "rectangle width"

cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wire]
nx = 5
ny = 5
dx = 1.0
dy = 1.0
[wire.geometry]
shape = "rectangle"
width = 5.0
height = 0.0
[[region]]
material = "GaAs"
inner = 0.0
outer = 3.0
EOF
run_test "P9_rectangle_height_nonpositive" "rectangle height"

cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wire]
nx = 5
ny = 5
dx = 1.0
dy = 1.0
[wire.geometry]
shape = "circle"
radius = 0.0
[[region]]
material = "GaAs"
inner = 0.0
outer = 3.0
EOF
run_test "P10_circle_radius_nonpositive" "circle radius"

cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wire]
nx = 5
ny = 5
dx = 1.0
dy = 1.0
[wire.geometry]
shape = "hexagon"
radius = 0.0
[[region]]
material = "GaAs"
inner = 0.0
outer = 3.0
EOF
run_test "P11_hexagon_radius_nonpositive" "hexagon radius"

cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
fd_step = 1
which_band = 0
band_idx = 1

[wave_vector]
mode = "kz"
max = 0.01
nsteps = 3

[bands]
num_cb = 4
num_vb = 8

[wire]
nx = 17
ny = 13
dx = 7.0
dy = 9.0

[wire.geometry]
shape = "hexagon"
radius = 50.0

[[region]]
material = "GaAs"
inner = 0.0
outer = 50.0

[solver]
method = "DENSE"
mode = "FULL"
EOF
run_test "hexagon_cut_cells" "hexagonal wire cut cells lack validated Dirichlet confinement"

cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wire]
nx = 5
ny = 5
dx = 1.0
dy = 1.0
[wire.geometry]
shape = "polygon"
vertices = [[0.0, 0.0], [1.0, 0.0]]
[[region]]
material = "GaAs"
inner = 0.0
outer = 3.0
EOF
run_test "P12_polygon_too_few_vertices" "polygon nverts"

cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wire]
nx = 5
ny = 5
dx = 1.0
dy = 1.0
[wire.geometry]
shape = "polygon"
vertices = [[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]]
[[region]]
material = "GaAs"
inner = 0.0
outer = 3.0
EOF
run_test "P13_polygon_zero_area" "polygon signed area"

# P14--P16: Regions must be non-negative, nonempty, and non-overlapping.
cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wire]
nx = 5
ny = 5
dx = 1.0
dy = 1.0
[wire.geometry]
shape = "rectangle"
width = 5.0
height = 5.0
[[region]]
material = "GaAs"
inner = -1.0
outer = 3.0
EOF
run_test "P14_region_negative_inner" "region 1.*inner"

cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wire]
nx = 5
ny = 5
dx = 1.0
dy = 1.0
[wire.geometry]
shape = "rectangle"
width = 5.0
height = 5.0
[[region]]
material = "GaAs"
inner = 3.0
outer = 3.0
EOF
run_test "P15_region_empty" "region 1.*inner"

cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wire]
nx = 5
ny = 5
dx = 1.0
dy = 1.0
[wire.geometry]
shape = "rectangle"
width = 5.0
height = 5.0
[[region]]
material = "GaAs"
inner = 0.0
outer = 3.0
[[region]]
material = "InAs"
inner = 2.0
outer = 4.0
EOF
run_test "P16_overlapping_regions" "wire regions 1 and 2 overlap"

# P17--P24: SC numeric domains are checked before an SC loop can allocate.
cat > input.toml << 'EOF'
confinement = "qw"
FDorder = 2
fd_step = 5
[[material]]
name = "GaAs"
z_min = 0.0
z_max = 10.0
[sc]
max_iterations = 0
EOF
run_test "P17_sc_max_iterations" "sc max_iterations"

cat > input.toml << 'EOF'
confinement = "qw"
FDorder = 2
fd_step = 5
[[material]]
name = "GaAs"
z_min = 0.0
z_max = 10.0
[sc]
num_kpar = 2
EOF
run_test "P18_sc_num_kpar" "sc num_kpar"

cat > input.toml << 'EOF'
confinement = "qw"
FDorder = 2
fd_step = 5
[[material]]
name = "GaAs"
z_min = 0.0
z_max = 10.0
[sc]
diis_history = -1
EOF
run_test "P19_sc_diis_history" "sc diis_history"

cat > input.toml << 'EOF'
confinement = "qw"
FDorder = 2
fd_step = 5
[[material]]
name = "GaAs"
z_min = 0.0
z_max = 10.0
[sc]
tolerance = 0.0
EOF
run_test "P20_sc_tolerance" "sc tolerance"

cat > input.toml << 'EOF'
confinement = "qw"
FDorder = 2
fd_step = 5
[[material]]
name = "GaAs"
z_min = 0.0
z_max = 10.0
[sc]
temperature = -1.0
EOF
run_test "P21_sc_temperature" "sc temperature"

cat > input.toml << 'EOF'
confinement = "qw"
FDorder = 2
fd_step = 5
[[material]]
name = "GaAs"
z_min = 0.0
z_max = 10.0
[sc]
kpar_max = -0.1
EOF
run_test "P22_sc_kpar_max" "sc kpar_max"

cat > input.toml << 'EOF'
confinement = "qw"
FDorder = 2
fd_step = 5
[[material]]
name = "GaAs"
z_min = 0.0
z_max = 10.0
[sc]
bc_type = "BAD"
EOF
run_test "P23_sc_bc_type" "sc bc_type"

cat > input.toml << 'EOF'
confinement = "qw"
FDorder = 2
fd_step = 5
[[material]]
name = "GaAs"
z_min = 0.0
z_max = 10.0
[sc]
mixing_alpha = 1.1
EOF
run_test "P24_sc_mixing_alpha" "sc mixing_alpha"

# P25--P33: Optical Properties semantic validation uses its own executable.
cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[[material]]
name = "GaAs"
[optics]
num_energy_points = 1
EOF
run_optics_test "P25_optics_num_energy_points" "optics num_energy_points"

cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[[material]]
name = "GaAs"
[optics]
E_min = 2.0
E_max = 1.0
EOF
run_optics_test "P26_optics_energy_range" "optics E_min"

cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[[material]]
name = "GaAs"
[optics]
refractive_index = 0.0
EOF
run_optics_test "P27_optics_refractive_index" "optics refractive_index"

cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[[material]]
name = "GaAs"
[optics]
temperature = -1.0
EOF
run_optics_test "P28_optics_temperature" "optics temperature"

cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[[material]]
name = "GaAs"
[optics]
linewidth_lorentzian = -0.01
EOF
run_optics_test "P29_optics_lorentzian_linewidth" "optics linewidth_lorentzian"

cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[[material]]
name = "GaAs"
[optics]
linewidth_gaussian = -0.01
EOF
run_optics_test "P30_optics_gaussian_linewidth" "optics linewidth_gaussian"

cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[[material]]
name = "GaAs"
[optics]
carrier_density = -1.0
EOF
run_optics_test "P31_optics_carrier_density" "optics carrier_density"

cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[[material]]
name = "GaAs"
[optics]
gain_carrier_density = -1.0
EOF
run_optics_test "P32_optics_gain_carrier_density" "optics gain_carrier_density"

cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[wave_vector]
mode = "kx"
max = 0.1
nsteps = 2
[[material]]
name = "GaAs"
[optics]
EOF
run_optics_test "P33_optical_wave_vector_nsteps" "opticalProperties wave_vector nsteps"

cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[[material]]
name = "GaAs"
[optics]
temperature = 0.0
gain_enabled = true
EOF
run_optics_test "P34_zero_temperature_gain" "gain.*temperature"

cat > input.toml << 'EOF'
confinement = "qw"
FDorder = 2
fd_step = 5
[[material]]
name = "GaAs"
z_min = 0.0
z_max = 10.0
[sc]
mixing_alpha = 0.0
EOF
run_test "P35_sc_zero_mixing_alpha" "sc mixing_alpha"

cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[[material]]
name = "GaAs"
[optics]
gain_enabled = true
gain_carrier_density = 0.0
EOF
run_optics_test "P36_enabled_zero_gain_density" "gain.*gain_carrier_density"

# P37--P45: non-finite geometry inputs must be rejected before grid/geometry
# construction. TOML accepts the special float tokens nan and inf.
cat > input.toml << 'EOF'
confinement = "qw"
FDorder = 2
fd_step = 5
[[material]]
name = "GaAs"
z_min = nan
z_max = 10.0
EOF
run_test "P37_qw_nonfinite_bounds" "QW.*bounds.*finite"

cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wire]
nx = 5
ny = 5
dx = nan
dy = 3.0
[wire.geometry]
shape = "rectangle"
width = 12.0
height = 12.0
[[region]]
material = "GaAs"
inner = 0.0
outer = 100.0
EOF
run_test "P38_wire_nonfinite_dx" "wire dx.*finite"

cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wire]
nx = 5
ny = 5
dx = 3.0
dy = inf
[wire.geometry]
shape = "rectangle"
width = 12.0
height = 12.0
[[region]]
material = "GaAs"
inner = 0.0
outer = 100.0
EOF
run_test "P39_wire_nonfinite_dy" "wire dy.*finite"

cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wire]
nx = 5
ny = 5
dx = 3.0
dy = 3.0
[wire.geometry]
shape = "rectangle"
width = nan
height = inf
[[region]]
material = "GaAs"
inner = 0.0
outer = 100.0
EOF
run_test "P40_rectangle_nonfinite_dimensions" "rectangle.*finite"

cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wire]
nx = 5
ny = 5
dx = 3.0
dy = 3.0
[wire.geometry]
shape = "circle"
radius = nan
[[region]]
material = "GaAs"
inner = 0.0
outer = 100.0
EOF
run_test "P41_radius_nonfinite" "radius.*finite"

cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wire]
nx = 5
ny = 5
dx = 3.0
dy = 3.0
[wire.geometry]
shape = "polygon"
vertices = [[0.0, 0.0], [inf, 0.0], [0.0, 1.0]]
[[region]]
material = "GaAs"
inner = 0.0
outer = 100.0
EOF
run_test "P42_polygon_nonfinite_vertex" "polygon vertices.*finite"

cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wire]
nx = 5
ny = 5
dx = 3.0
dy = 3.0
[wire.geometry]
shape = "rectangle"
width = 12.0
height = 12.0
[[region]]
material = "GaAs"
inner = nan
outer = 100.0
EOF
run_test "P43_region_nonfinite_inner" "region 1.*bounds.*finite"

cat > input.toml << 'EOF'
confinement = "wire"
FDorder = 2
[wire]
nx = 5
ny = 5
dx = 3.0
dy = 3.0
[wire.geometry]
shape = "rectangle"
width = 12.0
height = 12.0
[[region]]
material = "GaAs"
inner = 0.0
outer = inf
EOF
run_test "P44_region_nonfinite_outer" "region 1.*bounds.*finite"

cat > input.toml << 'EOF'
confinement = "landau"
FDorder = 2
[landau]
nx = 5
width = inf
[[material]]
name = "GaAs"
EOF
run_test "P45_landau_nonfinite_width" "landau width.*finite"

cat > input.toml << 'EOF'
confinement = "qw"
FDorder = 2
fd_step = 5
[[material]]
name = "GaAs"
z_min = 0.0
z_max = 10.0
[sc]
tolerance = nan
EOF
run_test "P46_sc_nonfinite_numeric_control" "sc numeric controls.*finite"

cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[[material]]
name = "GaAs"
[optics]
refractive_index = nan
EOF
run_optics_test "P47_optics_nonfinite_numeric_control" "optics numeric controls.*finite"

cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[wave_vector]
mode = "kx"
max = nan
nsteps = 5
[[material]]
name = "GaAs"
EOF
run_test "P48_wave_vector_nonfinite_max" "wave_vector max.*finite"

cat > input.toml << 'EOF'
confinement = "bulk"
FDorder = 2
[wave_vector]
mode = "kx"
max = -0.1
nsteps = 5
[[material]]
name = "GaAs"
EOF
run_test "P49_wave_vector_negative_max" "wave_vector max.*finite.*>= 0"

echo ""
echo "========================================"
echo " Validation rejection: $PASS passed, $FAIL failed"
echo "========================================"

if [ "$FAIL" -gt 0 ]; then
  exit 1
fi
