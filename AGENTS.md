# DEGAS 2 – Agent Instructions

Monte Carlo neutral transport code. Source is FWEB (`src/*.web` programs, `src/*.hweb` class/module headers), tangled to fixed-form Fortran with F90 features (pointer arrays, `_DOUBLE` kinds), plus some C (`definegeometry2d` only). Python tooling is in `scripts/` (see `scripts/AGENTS.md`). Target: Linux/HPC (Slurm, MPI + OpenMP).

## Hard rules
- NEVER edit generated files in `build*/`: `*.f`, `*_mod.f`, `*.mweb`, `definegeometry2dc.c`. Edit `src/*.web` / `src/*.hweb`.
- Do NOT run DEGAS 2 executables or submit Slurm jobs unless explicitly asked.
- Build only in your own directory: `cmake -S . -B build-agent -DGIT_SUBMODULE=OFF` (add `-DCMAKE_BUILD_TYPE=Debug` to enable asserts). Existing `build*/` directories are human-owned, each with hard-coded features (`build`, `build-debug` are the standard ones). Never build in, modify or delete them unless told to. Reading them is fine.
- `fweave` is rarely used but must keep working: keep TeX in prose/comments valid (balanced `|..|` and `$..$`).
- `@?omp` directives are experimental: leave existing ones alone, don't add new ones.
- Leave the `$Id: ...$` lines at the top of source files alone.
- `src/usr2ddetector.web` and `src/usr2dplasma.web` are user-owned customizations that may exist locally (specific versions are not tracked in the repo). When present they replace `def2ddetector.web` / `def2dplasma.web` in the build (checked at configure time). Don't create, edit or delete them unless asked.

## Program pipeline
DEGAS 2 is a set of independent executables that communicate through NetCDF (`.nc`) files. Never hand-edit them. They can be large: inspect with limited, read-only queries (`ncdump -h file.nc`, `ncdump -v name file.nc | head`), never a full dump. `degas2.in` (generated from `data/templates/`) only points at the text inputs and the `.nc` files. Conventional order and file names:
1. `datasetup`: shared atomic-process and wall-interaction data (run once per user or after a major code change).
2. `problemsetup` → `problem.nc`: species, reactions, wall materials and interactions.
3. `definegeometry2d` → `geometry.nc`: its input file is a command-line argument, not listed in `degas2.in`.
4. `defineback` → `background.nc`: plasma and source data.
5. `tallysetup` → `tally.nc`: defines what the Monte Carlo scores.
6. `flighttest` → `output.nc`: the parallel Monte Carlo run. `outputbrowser` and Python scripts read the output.
- `degas2_xgc` is a shared library for coupling to other codes. Its class and routine dependencies are identical to `flighttest` plus `dx`: it *is* `flighttest` in library form, so changes to one affect the other.
- Each program's `.web` TeX prose documents its input format.
- `.nc` files are the only interface between programs (there is no `bind(c)`/`iso_c_binding` anywhere in `src/`). Index-valued variables stored in them (cells, species, reactions, …) are 1-based.

## Build
- From your build dir: `make -j4 <target>` or `cmake --build . -j 4 --target <target>`. Targets are program names (e.g. `randomtest`, `definegeometry2d`).
- Configure has side effects: it rewrites `data/{pmi.input,reactions.input,degas2.in,tally.in}` from `data/templates/`. Edit the templates, not the outputs.
- `src/*.web` are globbed at configure time; re-run `cmake` after adding a file. Copy `src/template.web` for new sources.
- `.hweb` headers must be listed in `MODULES` in `CMakeLists.txt`; they go through `src/makemodule.sh` to `X.mweb`, then ftangle to `X_mod.f`.
- The block between `# >>>>` and `# <<<<` in `CMakeLists.txt` was generated once by `make depend`. Don't hand-edit it; adding a program or module needs it updated, so ask the user. It is also the authoritative class/dependency map, so read it instead of re-deriving: `set(xx_MOD ...)` gives prefix → header (`ps` also maps to `problem`), `list(APPEND prog_mods ...)` the classes a program uses, `list(APPEND prog_deps ...)` the `.web` routine files it links.
- The build emits many warnings inherent to the code. Don't fix them or add casts/interfaces. The common ones are `Rank mismatch` / `Type mismatch between actual argument` on calls to external routines with implicit interfaces (`ncvgt`, `MPI_bcast`, other NetCDF/MPI calls). These are tolerated by `-fallow-argument-mismatch` in `CMakeLists.txt`; never remove that flag. Warning line numbers refer to the generated `.f`, not the `.web`.
- Flags that change source semantics (full list in `CMakeLists.txt`):
  - `-n')'`: chained array indices are **reversed** (all files).
  - `-W[`: `[ ]` become `( )` in Fortran output. Use brackets only for array indices. For `fweave`, keep index expressions simple; complicated ones may fail to typeset.
  - `-n/`: `//` starts a comment; use `\/` for string concatenation.
  - `-mX`: defines macro `X`. `-mMPI`, `-mFORTRAN90`, `-mLINUX64`, `-mSILO`, `-mDEBUG` select code via `@#if`. `sysdep.hweb` normalizes these to 0/1.
  - `-mDEBUG` (Debug build type): makes `assert` abort.
  - `-#`: no `.web` line comments in the `.f`. To map a gfortran error to the `.web`, rebuild without it (keep the absolute path short, or FWEB breaks comment lines), or grep the `.web`.
  - `-yn` (max identifiers/module names), `-yb` (bytes for identifiers, index entries, module names), `-ybs` (change buffer bytes): FWEB capacity limits. If ftangle reports a capacity overflow, raise these in `TANGLEFLAGS`.
- `definegeometry2d.web` also emits C (`@<C Functions@>`) into `definegeometry2dc.c`, linked with `deps/triangle`.
- CMake does not track `.hweb` changes. After editing a header (or pulling), run `make clean` in `build-agent` before rebuilding.

## FWEB gotchas

### Fixed-form input driver
FWEB pre-scans every code/definition line as fixed-form F77 before tokenizing (`rd_Fortran` in `deps/fweb/Web/common.web`). Editor highlighting does not show this, so code can look valid and still tangle wrong.
- **Column 1 `C`, `c` or `*` makes the whole line a comment**, with no warning. This also applies to labels (`cell_loop: continue` at column 1 is dropped) and to continuation lines of multi-line `@m` bodies. Indent code. Labels go at column 1 only if they don't start with `c`/`C`.
- **Continuation**: any non-blank, non-`0` character in column 6 with columns 1–5 blank continues the previous line. The project convention is `     $` (five spaces + `$`). Code accidentally starting in column 6 silently joins the line above. A bare newline ends the statement (an auto `;` is inserted).
- Tabs become 6 spaces. Use spaces.
- Comments: only `/* ... */` and `// ...` (enabled by `-n/`). `!` is logical NOT (`!=`, `!flag`), not a comment. `!!` anywhere on a line, **even inside a string**, starts a comment. Don't write Fortran-style `C`/`!` comments.
- `format(//)` breaks under `-n/`. Write `format(/ /)`.
- `@` commands (`@m`, `@<...@>=`, `@ `, `@*`) should start in column 1. A module name broken across lines must start in column 1 or it gets a spurious `;`.

### Tokens and literals
- **Integer literals with a leading zero are octal**: `010` tangles to `8`. `0x..` (hex) and `0b..` (binary) are also converted to decimal. Never zero-pad integers.
- `x += y` expands to `x = x + (y)`; likewise `-= *= /= ++ --`. **`/=` is divide-assign, not F90 "not equal"**. Use `!=`. `^` is `**`.
- `const(x)` needs a decimal point: `const(1)` → `1_DOUBLE`, an *integer* of kind 8 (so `const(1)/const(3)` is `0`). Write `const(1.0)`.
- FWEB macros are **case-sensitive**, Fortran isn't. Upper/lower case can therefore escape or trigger a macro (see below).
- **Array indices**: chained brackets are reversed, so `a[n][i][j]` becomes Fortran `a(j,i,n)` (slowest-to-fastest). Example: `real mesh_xz[nzd][nxd][0:4][g2_x:g2_z]`. Rows passed as `polygon[0][g2_x]` depend on this. Comma-form inside one bracket is Fortran order, not reversed: `x[3,0:4]` declares `x(3,0:4)` and `zone_index[i,x]` is `zone_index(i,x)`. Class variables are declared in Fortran order (`define_varp(nodes,FLOAT,g2_xz_ind,node_ind)`). Don't convert between the two forms without checking. Chained-bracket order is the same as C and `ncdump` order; comma-form is the reverse.
- Labels must be macros: `@m dg_loop #:0` (auto-numbered), used as `dg_loop: continue` / `go to dg_loop`. Predefined: `loop loop1-3 eof break* skip*`. Any other label needs an `@m` near the top of the file.
- Per file: `@m FILE 'name.web'`.
- Precision: `real` is a macro for `REAL(kind=DOUBLE)`. Use `real`, `areal(x)` to coerce, and `const(1.0)` / `const(1.0,-3)` for literals (`dconst` in data statements), plus `zero one half two PI`. Never use `double precision`, `real*8` or bare real literals.
- C-style operators (`== != && || ! ++ += ^`) and `[ ]` indexing are valid. Preprocessor is `@#if/@#else/@#endif`.
- `assert(cond)` expands to `if (cond) continue` in non-debug builds. The condition is **still evaluated**, and the code relies on side effects (`assert(next_token(...))`, `assert(read_string(...))`). Never remove an assert wrapping a call, and never treat it as error handling.
- Sentinels (don't mix): `*_undef` = failed/not found (returned by `read_*_soft_fail`), `*_unused` = intentionally N/A, `*_uninit` = never set.
- Writing macros: separate statements in a multi-statement body with `;` and end with `@;` (see `increment_*` in `definegeometry2d.web`, `vc_set`). Such macros can't be the body of a one-line `if`. `$DO`, `$IFCASE`, `$ASSERT` etc. are FWEB built-ins; look them up in `fweb.info`. Give new declaration-like macros an `@f name integer` line so `fweave` formats them.
- Dynamic arrays (`array.hweb`): declare with `define_dimen` / `define_varp` / `declare_varp`; allocate with `var_alloc`. When growing, call `var_realloca(x)` immediately after incrementing the count; `var_reallocb(x)` trims to the final size; `var_reallocc(x,old,new)` is for bulk. Only the last dimension grows (`mem_inc` chunks). Routines that use any `var_*` macro need `@<Memory allocation interface@>` in their declarations.
- **Design intent**: the FWEB macro layer (`macros.hweb`, `array.hweb`, `*.hweb` class headers) emulates object-oriented structure on top of F77/F90 without native classes. Treat it as the project's object model, not as incidental shorthand.
  - A "class" is a `.hweb` header with a short prefix (e.g. `zn`, `gi`). Its attributes are stored as arrays, and an "object" is an index into them.
  - Attribute access ("methods") goes through the accessor macros (`zn_type(z)`), never the raw arrays. This keeps layout, allocation and I/O in one place.
  - When extending the code, follow this model: persistent or shared data (anything written to `.nc` or broadcast over MPI) belongs in a class header with accessors, not in ad hoc COMMON blocks or loose arrays. Don't bypass the macros with hand-written Fortran that duplicates what they generate.
  - The model is a convention enforced only by macros. Nothing checks it at compile time, so deviations fail silently (wrong `.nc` layout, missed MPI broadcast).
- Classes (e.g. `zone.hweb`, prefix `zn`): the `.hweb` holds accessor macros (`zn_type(z)`, `zn_index(z,i)`) and the variable definitions between `package_init(zn)` and `package_end(zn)`; its `@*` prose documents each attribute. Use the accessor macros, not the raw arrays. `package_init` generates `zn_common`, `zn_ncdef/ncwrite/ncread/ncdecl` and `zn_mpi*` routines from those definitions. Adding, removing or reordering class variables therefore changes the `.nc` layout and MPI broadcasts. Existing `.nc` files may then need regenerating, so ask the user first.
  - Variables are registered with `define_dimen_pk / define_var_pk / define_varp_pk / define_varlocal_pk` (categories in `array.hweb`, `package_init` near line 525). The `.nc` layout is implicit: dimension names are the `define_dimen_pk` names, variable names are the class variable names, in registration order. `ncread` inquires dimensions, then inquires/reads each variable, allocating `varp` ones; `mpibcast` allocates on non-root ranks. `varlocal` variables are in neither the file nor the broadcast (e.g. `element_version`, written by hand as the global attribute `data_version`).
  - The reader/writer routines live outside the headers: `elementread.web` (`el sp rc`), `pmimatread.web` (`ma pm pr bk`, cramd), `geometry.web` (`read_geometry`: `gi sc zn de`), `doflights.web` (`nc_read_output`), `writeback.web` (`bk` writer). `degas_init` in `degasinit.web` calls all the readers. Pattern: `if (mpi_master)` open, read `data_version` attribute, `xx_ncread`, close; then `xx_mpibcast`.
- Module access pattern: `implicit_none_f77; xx_common; implicit_none_f90` (e.g. `gi_common`, `zn_common`). The F90 `use` statements must sit between the two. `st_decls` declares the string utilities.
- This list is incomplete. Look up any other macro with `grep -n -A8 '^@m name' src/*.hweb`.
- Generated `.f` is only for inspecting expansions. Identifiers and strings are split across `&` continuation lines and labels become numbers, so grep it carefully.

## Docs (grep, don't load whole files)
- `deps/fweb/Manual/fweb.info` / `fweb.texi`: FWEB manual. `fweb.1`: option summary.
- `src/definegeometry2d.web`: typical program style reference. `src/zone.hweb`: typical class header. `src/sysdep.hweb` / `src/macros.hweb` / `src/array.hweb`: the core macro layer.
- `Doc/`: PDFs (`degas2_developer.tex` for developers, `classes.pdf` for the class headers).

## Testing
Ad hoc: the cases in `examples/`, compared by hand. No automated suite yet; propose a design before adding infrastructure.
- `.nc` outputs: compare against a reference build's output with `nccmp` or `ncdump | diff` (pipe to a file, not into the context).
- Per-subsystem programs with deterministic text output already exist: `dataexam` (`rc`, `xsection` data files), `pmitest` (`plate.web`, PMI), `reactiontest` (`collide.web`), `sourcetest` (`sources`, `score`), `geomtest`/`geomtesta` (`geometry.web` tracking), `randomtest` (`random.web`).
- `outputbrowser`, `geomtesta` and `postdetector` run `degas_init` + `nc_read_output`, i.e. `flighttest`'s full initialization path, with no Monte Carlo.
- Monte Carlo runs are seeded from `so_seed_decimal` through `random.web` (`decimal_to_seed`, `next_seed`); same-seed single-rank runs should compare exactly, multi-rank runs only to tolerance (reduction order).
