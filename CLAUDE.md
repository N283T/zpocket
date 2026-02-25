# zpocket

Pure Zig port of fpocket protein pocket detection.

## Build Commands

```bash
zig build          # Build the project
zig build test     # Run all tests
zig build run      # Run the executable
```

## Zig Version

0.15.2

## Reference Projects

- fpocket: `$(ghq root)/github.com/Discngine/fpocket/`
- zsasa: `../freesasa-zig/`

## Code Style

- **SoA data layout**: Use Structure-of-Arrays for atom and geometry data
- **Comptime generics**: Prefer comptime type parameters for zero-cost abstractions
- **FixedString types**: Use `FixedString4` and `FixedString5` for atom/residue names (no per-atom allocations)
- **Immutable patterns**: Create new values, do not mutate in place
- **Explicit allocators**: Pass allocators explicitly; no hidden allocations
- **defer/errdefer**: Always use defer for cleanup, errdefer for error-path cleanup
- **English**: All code, comments, and commit messages in English

## Parity Status

All pocket counts and non-volume descriptors match fpocket exactly.
Known remaining gaps are documented in `plans/notes/2026-02-25-remaining-parity-gaps.md`:
- Pre-normalization pocket count differs by 1-2 (fpocket stdio buffer flush bug loses ~126 Delaunay facets; zpocket matches standalone qhull exactly) -> rank swaps at rank ~16+
- MC Volume ~1-5% noise (different RNG, no impact on ranking)
