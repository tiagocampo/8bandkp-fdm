# Core Infrastructure

This directory owns shared kinds, material/configuration types, validation,
utilities, and simulation orchestration. It is not an isolated leaf: notably,
`simulation_setup.f90` consumes math and physics modules and is consumed by the
application entrypoints. Confirm the actual module graph in the CMake source lists
and `use` statements before changing a dependency.

## Source map

- `defs.f90`: kinds, constants, grid/configuration derived types, and validation
  procedures.
- `parameters.f90`: material parameter database and related constants; changes
  require the published-reference guardrail in the repository guide.
- `utils.f90`: shared numerical and file utilities.
- `simulation_setup.f90`: shared construction/eigensolve orchestration.
- TOML parsing is implemented in `src/io/input_parser.f90`, not in this directory;
  read it with `defs.f90` for schema or parser changes.

## Configuration lifecycle

Keep the existing order: `input_parser` reads TOML and calls
`validate_preconstruction`, constructs material/grid state, calls
`cfg%validate()`, and returns the configuration; each application then calls
`validate_semantic(cfg, app_name)` before entering its physics path. Structural
and semantic validation are defined in `defs.f90`, but their orchestration spans
`src/io` and `src/apps`. Legacy `[feast]` input is rejected by the parser in favor
of `[solver]`.

Invalid configuration should produce a contextual `error stop`; this is the policy
for new configuration checks, not a claim that every legacy fatal exit elsewhere
in the repository has already been converted. Do not add silent corrections or a
second set of defaults: update the parser, config type, reference schema, and
focused acceptance/rejection tests together.

## Completion checks

For a core change, read the relevant definitions and callers, build the affected
application target, and run the focused acceptance/rejection or regression tests.
For schema changes, verify both a valid config and the intended invalid-config
message. Before changing `defs.f90` derived types or validation-sensitive
orchestration, obtain the approval required by the repository guide and inspect
the final diff for unrelated changes.
