# Implicit invariants — `biopipen`

Scope: `biopipen` core filters (`dict_to_cli_args`, `r`), VCF/header utilities, and misc command/table helpers. `biopipen` has 146 Python files; the process/`ns/` modules were not exhaustively audited (marked unverified).

Status legend: **proven** = step-by-step argument from cited lines (plus tests where noted); **argued-only** = argued from cited lines and/or a bounded hypothesis search, not a proof; **counterexample found** = minimized failing case saved as an `xfail` test in `tests/test_invariants.py`; **unverified** = not established.

| ID | Invariant | Location | Status | Opt-relevant | Evidence |
|----|-----------|----------|--------|--------------|----------|
| INV-1 | `HeaderGeneral.from_str(line)` / `str(obj)` round-trips VCF meta lines `##key=value` including values containing `=` | `biopipen/utils/vcf.py:98-112` | proven | No | Argument: parser splits `line[2:]` on the first '=' (108); serializer emits `f'##{key}={value}'` (112). Passing hypothesis test `test_header_general_roundtrip` (splits lines with values from a safe alphabet including '='). |
| INV-2 | VCF header item `str(from_str(line))` preserves all attributes of the original line (no silent data loss) | `biopipen/utils/vcf.py:11-24, 33-96` | counterexample found | No — data loss in VCF header rewriting; could affect pipeline outputs | Argument: `HeaderContig.__str__` only emits `ID` and `length` (90-91) although `from_str` parses up to 4 comma-separated fields (12-23), dropping `assembly`/`md5`/etc. `##contig=<ID=chr1,length=100,assembly=hg19>` -> `##contig=<ID=chr1,length=100>`. Also `HeaderInfo.__str__` emits fields in fixed order ID/Number/Type/Description (38-44), so an input with a different attribute order is silently canonicalized (semantically equivalent, not data loss). Minimized `xfail` test `test_header_contig_roundtrip_preserves_extra_attrs`. |
| INV-3 | `dict_to_cli_args` rejects `sep in (None, '=')` combined with `dup_key=False`, omits `None`/`False` values, introduces `start_key`/`end_key` values around the rest, and `join=True` shell-quotes without changing tokens | `biopipen/core/filters.py:19-117` | proven | No | Argument: explicit check 56-57; skip falsy 75-76; `starts`/`ends` containers chosen 66-71 and concatenated 116; `shlex.join(out)` 117. Passing hypothesis test `test_dict_to_cli_args_join_roundtrip` (100 examples) plus deterministic rejects/flag tests. |
| INV-4 | `run_command` overlays `kwargs['env']` on top of `os.environ` (caller-provided env wins) and writes stdout to a file only after converting the path to `Path` | `biopipen/utils/misc.py:145-258` | proven | No | Argument: `kwargs['env'] = {**os.environ, **kwargs['env']}` (222-223); `stdout` string/Path converted and opened 'w' (197-202). Argued from code; existing tests cover run_command basics. |
| INV-5 | `write_table` prefixes `# factor-levels:` header lines exactly when categorical columns exist, and returns the string when `path_or_buf is None` | `biopipen/utils/misc.py:261-320` | proven | No | Argument: factor-levels built for `select_dtypes(include=['category'])` (295-299); StringIO path returns header + CSV (301-306); file/buffer paths write header then `df.to_csv` (308-319). Existing tests in `tests/utils/` cover table roundtrip. |
| INV-6 | The rest of `biopipen/ns/**`, `biopipen/scripts/**` and process annotations were not exhaustively searched for invariants | `biopipen/ns/**, biopipen/scripts/**` | unverified | No | Not covered in this pass. Listed honestly as unverified; `dict_to_cli_args`/`r` and VCF/utils were the audited core. |
| INV-7 | `r()` R-literal rendering: dict key order matters for cache stability when `sortkeys=True` (default False?), and keys with non-syntactic names are backticked | `biopipen/core/filters.py:121-150+` | argued-only | YES — biopipen docstring itself notes key order 'could affect whether a job is cached' | Argument: `sortkeys` doc at 146-150 explicitly says key order may affect job caching; conversion recurses into dict/list/str with `todot` key rewriting (143-145). Argued-only; depending on call sites, callers must pass `sortkeys=True` for deterministic job scripts when key order is not semantically significant. Flagged for cache-key review. |

## Details
### INV-1
- Invariant: `HeaderGeneral.from_str(line)` / `str(obj)` round-trips VCF meta lines `##key=value` including values containing `=`
- Location: `biopipen/utils/vcf.py:98-112`
- Status: **proven**
- Optimization relevance: No
- Evidence: Argument: parser splits `line[2:]` on the first '=' (108); serializer emits `f'##{key}={value}'` (112). Passing hypothesis test `test_header_general_roundtrip` (splits lines with values from a safe alphabet including '=').

### INV-2
- Invariant: VCF header item `str(from_str(line))` preserves all attributes of the original line (no silent data loss)
- Location: `biopipen/utils/vcf.py:11-24, 33-96`
- Status: **counterexample found**
- Optimization relevance: No — data loss in VCF header rewriting; could affect pipeline outputs
- Evidence: Argument: `HeaderContig.__str__` only emits `ID` and `length` (90-91) although `from_str` parses up to 4 comma-separated fields (12-23), dropping `assembly`/`md5`/etc. `##contig=<ID=chr1,length=100,assembly=hg19>` -> `##contig=<ID=chr1,length=100>`. Also `HeaderInfo.__str__` emits fields in fixed order ID/Number/Type/Description (38-44), so an input with a different attribute order is silently canonicalized (semantically equivalent, not data loss). Minimized `xfail` test `test_header_contig_roundtrip_preserves_extra_attrs`.

### INV-3
- Invariant: `dict_to_cli_args` rejects `sep in (None, '=')` combined with `dup_key=False`, omits `None`/`False` values, introduces `start_key`/`end_key` values around the rest, and `join=True` shell-quotes without changing tokens
- Location: `biopipen/core/filters.py:19-117`
- Status: **proven**
- Optimization relevance: No
- Evidence: Argument: explicit check 56-57; skip falsy 75-76; `starts`/`ends` containers chosen 66-71 and concatenated 116; `shlex.join(out)` 117. Passing hypothesis test `test_dict_to_cli_args_join_roundtrip` (100 examples) plus deterministic rejects/flag tests.

### INV-4
- Invariant: `run_command` overlays `kwargs['env']` on top of `os.environ` (caller-provided env wins) and writes stdout to a file only after converting the path to `Path`
- Location: `biopipen/utils/misc.py:145-258`
- Status: **proven**
- Optimization relevance: No
- Evidence: Argument: `kwargs['env'] = {**os.environ, **kwargs['env']}` (222-223); `stdout` string/Path converted and opened 'w' (197-202). Argued from code; existing tests cover run_command basics.

### INV-5
- Invariant: `write_table` prefixes `# factor-levels:` header lines exactly when categorical columns exist, and returns the string when `path_or_buf is None`
- Location: `biopipen/utils/misc.py:261-320`
- Status: **proven**
- Optimization relevance: No
- Evidence: Argument: factor-levels built for `select_dtypes(include=['category'])` (295-299); StringIO path returns header + CSV (301-306); file/buffer paths write header then `df.to_csv` (308-319). Existing tests in `tests/utils/` cover table roundtrip.

### INV-6
- Invariant: The rest of `biopipen/ns/**`, `biopipen/scripts/**` and process annotations were not exhaustively searched for invariants
- Location: `biopipen/ns/**, biopipen/scripts/**`
- Status: **unverified**
- Optimization relevance: No
- Evidence: Not covered in this pass. Listed honestly as unverified; `dict_to_cli_args`/`r` and VCF/utils were the audited core.

### INV-7
- Invariant: `r()` R-literal rendering: dict key order matters for cache stability when `sortkeys=True` (default False?), and keys with non-syntactic names are backticked
- Location: `biopipen/core/filters.py:121-150+`
- Status: **argued-only**
- Optimization relevance: YES — biopipen docstring itself notes key order 'could affect whether a job is cached'
- Evidence: Argument: `sortkeys` doc at 146-150 explicitly says key order may affect job caching; conversion recurses into dict/list/str with `todot` key rewriting (143-145). Argued-only; depending on call sites, callers must pass `sortkeys=True` for deterministic job scripts when key order is not semantically significant. Flagged for cache-key review.
