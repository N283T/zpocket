# Add Batch Processing Mode

## Context

zpocket currently processes a single PDB/mmCIF/JSON file per invocation. To support
multi-structure workflows (virtual screening, ensemble analysis) and lay the foundation
for MD trajectory analysis (mdpocket), we need a **batch mode** that processes multiple
files sequentially and outputs results as JSON Lines.

This is the first step toward mdpocket: batch mode processes independent PDB files using
the same `pipeline.detectPockets()` function, and the MD mode (future) will process
trajectory frames the same way — parse topology once, update coordinates per frame, detect
pockets, accumulate results.

**User decisions**:
- Output format: JSON Lines (one JSON object per line, streamable, jq-friendly)
- Processing: Sequential only (no parallelism needed)
- Scope: Batch mode only; MD trajectory mode is a separate follow-up

---

## Design

### CLI Interface

Add subcommand dispatch. Current behavior becomes the default (no subcommand):

```
zpocket [options] <input.pdb>                    # single file (existing)
zpocket batch [options] <file1.pdb> [file2.pdb ...]  # multiple files
zpocket batch [options] --list <filelist.txt>         # files from list
zpocket batch [options] --dir <directory>              # all PDB/mmCIF in dir
```

Batch-specific options:
- `--list <path>` — read file paths from a text file (one per line, # comments)
- `--dir <path>` — glob all .pdb/.cif/.mmcif/.ent files in directory
- `-o <path>` — output file (default: stdout), JSON Lines format
- All existing pipeline params (`-m`, `-M`, `-d`, `-n`) apply per-file

### Output Format (JSON Lines)

Each line is a self-contained JSON object:

```jsonl
{"file":"a.pdb","n_pockets":4,"pockets":[...]}
{"file":"b.pdb","n_pockets":15,"pockets":[...]}
{"file":"c.pdb","error":"failed to parse PDB"}
```

- Success: `{"file": "<path>", "n_pockets": N, "pockets": [<same as current>]}`
- Error: `{"file": "<path>", "error": "<message>"}` — batch continues on failure
- Progress to stderr: `[2/100] processing a.pdb... 4 pockets (0.3s)`

### Error Handling

Batch mode is **fault-tolerant**: if one file fails (parse error, pipeline error), it
emits an error JSON line and continues to the next file. The exit code is 0 if at least
one file succeeded, 1 if all files failed.

---

## Implementation Steps

### Step 1: Refactor main.zig for subcommand dispatch

Extract the current single-file logic into a helper function `runSingle()`. Add
subcommand detection: if `args[1] == "batch"`, dispatch to `runBatch()`.

**File**: `src/main.zig`

Changes:
- Extract lines 88-146 (file read → parse → pipeline → write) into `runSingle(allocator, path, output_path, params)`
- Add subcommand check at top of arg parsing: if first non-option arg is "batch", call `batch.runBatch()`
- Keep existing single-file behavior as default (no subcommand required)

### Step 2: Create batch.zig module

New file `src/batch.zig` implementing the batch processing loop.

**File**: `src/batch.zig` (new)

Public API:
```zig
pub const BatchParams = struct {
    pipeline_params: types.PipelineParams = .{},
    output_path: ?[]const u8 = null,  // null = stdout
};

pub fn runBatch(
    allocator: std.mem.Allocator,
    file_paths: []const []const u8,
    params: BatchParams,
) !void;
```

Core loop:
1. Open output writer (file or stdout)
2. For each file path:
   a. Print progress to stderr: `[i/n] processing <path>...`
   b. Read file contents
   c. Detect format from extension (reuse `detectFormat` from main.zig — extract to shared location)
   d. Parse atom data
   e. Call `pipeline.detectPockets()`
   f. Write one JSON Lines record (file + pockets)
   g. On error: write error JSON line, continue
   h. Print summary to stderr: `N pockets (T.Ts)`
3. Print final summary to stderr: `Processed M/N files successfully`

### Step 3: Add JSON Lines writer

Add `writeJsonLine()` function to write a single batch result as one JSON line.

**File**: `src/json_writer.zig`

New function:
```zig
pub fn writeBatchLine(
    writer: *std.io.Writer,
    file_path: []const u8,
    pockets: []const types.Pocket,
    spheres: []const types.AlphaSphere,
) !void;

pub fn writeBatchError(
    writer: *std.io.Writer,
    file_path: []const u8,
    error_msg: []const u8,
) !void;
```

Reuses `writeDescriptors()` and the pocket-writing logic from `writePockets()`, but
wraps in `{"file": ..., "n_pockets": ..., "pockets": [...]}` instead of `{"pockets": [...]}`.

### Step 4: File list and directory expansion

In `batch.zig`, implement input expansion:

- `--list <path>`: Read lines from file, skip empty lines and `#` comments, trim whitespace
- `--dir <path>`: Use `std.fs.Dir.iterate()` to find files with known extensions (.pdb, .cif, .mmcif, .ent, .PDB, .CIF)
- Positional args: Use directly as file paths

### Step 5: Extract shared utilities from main.zig

Move `detectFormat()`, `parseF64()`, `parseU32()`, `fatal()`, `stderrPrint()` into a
shared location so both single-file and batch modes can use them.

Options:
- **Preferred**: Move to a new `src/cli.zig` module with shared CLI utilities
- Keep `main.zig` thin: just arg parsing and dispatch

**Files**: `src/cli.zig` (new), `src/main.zig` (refactor)

### Step 6: Register batch module in root.zig and build.zig

- `src/root.zig`: Add `pub const batch = @import("batch.zig");`
- `build.zig`: No changes needed (batch.zig is reached via root.zig → module)

### Step 7: Tests

- `batch.zig` tests:
  - Empty file list → no output, no crash
  - Single file → one JSON line with correct structure
  - Multiple files → multiple JSON lines
  - Invalid file → error JSON line, others still succeed
  - `--list` parsing (comments, blank lines, whitespace)
  - `--dir` expansion (filters by extension)
- `json_writer.zig` tests:
  - `writeBatchLine` produces valid JSON with "file" and "pockets" keys
  - `writeBatchError` produces valid JSON with "file" and "error" keys
  - Round-trip: parse JSON line back and verify structure

---

## Files to Create/Modify

| File | Action | Description |
|------|--------|-------------|
| `src/main.zig` | Modify | Add subcommand dispatch, extract single-file logic |
| `src/cli.zig` | Create | Shared CLI utilities (detectFormat, parseF64, etc.) |
| `src/batch.zig` | Create | Batch processing loop |
| `src/json_writer.zig` | Modify | Add writeBatchLine, writeBatchError |
| `src/root.zig` | Modify | Add batch and cli module exports |

---

## Verification

```bash
# Build
zig build
zig build test

# Single file (existing behavior unchanged)
zig build run -- test_data/mini_bench/small.pdb | jq .pockets[0].rank

# Batch with positional args
zig build run -- batch test_data/mini_bench/tiny.pdb test_data/mini_bench/small.pdb | head -2

# Batch with --dir
zig build run -- batch --dir test_data/mini_bench/ | wc -l  # should be 5

# Batch with --list
echo "test_data/mini_bench/tiny.pdb" > /tmp/files.txt
echo "test_data/mini_bench/small.pdb" >> /tmp/files.txt
zig build run -- batch --list /tmp/files.txt | jq -s 'length'  # should be 2

# Error handling (nonexistent file continues)
zig build run -- batch test_data/mini_bench/tiny.pdb /tmp/nonexistent.pdb | jq -c '.error // .n_pockets'

# Pipeline with jq (demonstrate streamability)
zig build run -- batch --dir test_data/mini_bench/ | jq -c '{file: .file, top_pocket_score: .pockets[0].score}'
```

---

- [x] **DONE** - Batch mode complete
