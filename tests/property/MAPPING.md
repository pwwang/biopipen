# Property-test mapping for biopipen

- **Repo:** biopipen
- **Branch:** property-tests
- **Base:** origin/master
- **Run command:** `/home/pwwang/github/biopipen/.venv/bin/python -m pytest tests/property -p no:cacheprovider -o addopts="" -q`
- **Test count:** 13 tests; commits mapped to tests: 13, unmapped commits with reasons: 221 (total 234 commits)

> Pre-fix behavior notes describe what each test should expose; pre-fix demonstration is marked `pending` in `mapping.json` and is not claimed verified here.

## Per-test invariants

### `tests/property/test_filters.py::test_dict_to_cli_args_exclude_and_invariants`

- **Invariant:** Excluding keys from dict_to_cli_args omits them without mutating the input mapping, preserves order/value/flag rendering, and join=True is shlex-equivalent to the token list.
- **Primary fix:** `aa0666aa498acd16fd09f90d92b132ff5eb64b5e` (pre-fix commit `3346f98446a6ce67d71cdbbb168d6a4a89d7d01d`)
- **Pre-fix buggy behaviour the test should expose:** exclude argument absent before fix; passing exclude raised TypeError and keys could not be filtered out.
- **Related commits:** none

### `tests/property/test_filters.py::test_r_sortkeys_default_false_preserves_insertion_order`

- **Invariant:** r() defaults to insertion-order dict rendering (sortkeys=False) while sortkeys=True renders keys sorted without changing values.
- **Primary fix:** `31c058c68f8cdf8382452f77284cf07d6f75ba56` (pre-fix commit `ecdf87446ffc8e1f5e5d5dddf4d81e6332fc3409`)
- **Pre-fix buggy behaviour the test should expose:** r() sorted dict keys by default before the fix, breaking insertion-order preservation.
- **Related commits:** none

### `tests/property/test_filters.py::test_r_todot_replaces_dashes_in_all_keys`

- **Invariant:** r(todot=...) rewrites the separator token in every dict key at all nesting depths without dropping any keys.
- **Primary fix:** `03ae441d0de24d19e6d3b11c656fb09798c1d378` (pre-fix commit `3275d6b75b59d8e85246f1e53cbf9622d99a4d67`)
- **Pre-fix buggy behaviour the test should expose:** r() had no todot parameter, so dash-containing nested keys could not be transformed to dots.
- **Related commits:** none

### `tests/property/test_filters.py::test_r_skip_preserves_outer_key_levels`

- **Invariant:** r(todot=..., skip=k) leaves keys at nesting levels below k unchanged and transforms only levels >= k.
- **Primary fix:** `e8a3dc58c46aca497eef8f21ee7094dbf6e82b39` (pre-fix commit `6a06a12991905668f781f3f44a23c12d0505246b`)
- **Pre-fix buggy behaviour the test should expose:** r() had no skip parameter before the fix, so todot could not be limited to inner key levels.
- **Related commits:** none

### `tests/property/test_vcf.py::test_vcf_info_flags_roundtrip`

- **Invariant:** VCF INFO flags (entries without '=') parse to boolean True, serialize back as bare flags, survive Variant round-trips, and False values are omitted.
- **Primary fix:** `2eeaa19abb8eff2a6f0ad984c2976f3ae987d814` (pre-fix commit `1b69655d9ce0f6da550a5bc6fdd8906f01d4a0e5`)
- **Pre-fix buggy behaviour the test should expose:** flag-only INFO entries were mishandled before the fix (not preserved as bare boolean flags).
- **Related commits:** none

### `tests/property/test_vcf.py::test_vcf_sample_format_keys_alignment`

- **Invariant:** Sample and Samples key values by the declared FORMAT keys, preserve the format object, and round-trip colon/tab serialized values.
- **Primary fix:** `486f040fa9f599c9cdea23a9797435f3f5d82356` (pre-fix commit `f7d62c26acf9360b06f1f4a237831dec81e52cd4`)
- **Pre-fix buggy behaviour the test should expose:** sample values were not keyed/aligned by FORMAT keys before the fix.
- **Related commits:** none

### `tests/property/test_vcf.py::test_vcf_fix_vcffile_gzip_equivalence_and_idempotence`

- **Invariant:** fix_vcffile produces identical output for plain and gzip-compressed VCF inputs, leaves input intact, and reapplying the same fix is idempotent.
- **Primary fix:** `bee8ba9e60922774e19ff17765ba7a579688225a` (pre-fix commit `4c80e4619807164f458147a25b4f9c8abe7348c9`)
- **Pre-fix buggy behaviour the test should expose:** gzip-compressed VCF input could not be opened/processed before the fix.
- **Related commits:** none

### `tests/property/test_vcf.py::test_vcf_fix_header_appends_all_contigs_and_roundtrips`

- **Invariant:** All header-append fixes are emitted (not only the last one), appear before the #CHROM fields line, and canonical VCF lines classify and serialize round-trip.
- **Primary fix:** `dc7ba3127467a84677515b2ad7d389fb3cc13ca6` (pre-fix commit `f34cf81a937d931e726b262efb6d58a09456a042`)
- **Pre-fix buggy behaviour the test should expose:** only the last appended contig/header fix was emitted and header handling was wrong for some data before the fix.
- **Related commits:** none

### `tests/property/test_config_and_process.py::test_config_items_missing_keys_return_none`

- **Invariant:** ConfigItems returns None for missing keys through both item and attribute access without inserting them or changing existing values.
- **Primary fix:** `3ce8be331837b99b446f3b87d08559aba3080f27` (pre-fix commit `4055a62eed8ef4fba0a5f1be430af72a9e22143d`)
- **Pre-fix buggy behaviour the test should expose:** missing config keys raised KeyError/AttributeError instead of returning None before the fix.
- **Related commits:** none

### `tests/property/test_config_and_process.py::test_require_package_resolves_distribution_names`

- **Invariant:** require_package resolves installed packages by distribution metadata name (including names that are not importable module names) and validates version specifiers.
- **Primary fix:** `5feb144c6c7e199d14c188448048e2a00c670a5c` (pre-fix commit `f4ff501f79e56e7b619b24b2f882d5f4532ca662`)
- **Pre-fix buggy behaviour the test should expose:** require_package imported the argument as a Python module, failing for distribution names differing from import names (e.g. PyYAML).
- **Related commits:** none

### `tests/property/test_config_and_process.py::test_require_package_python_interpreter`

- **Invariant:** require_package accepts an explicit python interpreter, resolves distributions there, and raises ImportError for absent packages or missing interpreters.
- **Primary fix:** `c4f48668243ce57a63baaa7947a55afb04b4a920` (pre-fix commit `efbd7db2f9f77c5c9349731cdb6face26d81d4d6`)
- **Pre-fix buggy behaviour the test should expose:** require_package had no python interpreter parameter before the fix (TypeError).
- **Related commits:** none

### `tests/property/test_config_and_process.py::test_run_command_inherits_environment`

- **Invariant:** run_command merges a supplied env mapping on top of os.environ, so inherited variables remain visible while overrides apply and the mapping is not mutated.
- **Primary fix:** `a68abd5248646be1541865428760d944b1fd0ffe` (pre-fix commit `1c86982b70e6d063acd577e7b70b84e2b578cd61`)
- **Pre-fix buggy behaviour the test should expose:** passing env to run_command replaced the entire child environment instead of inheriting os.environ.
- **Related commits:** none

### `tests/property/test_config_and_process.py::test_run_command_bufsize_one_uses_text_streams`

- **Invariant:** run_command with bufsize=1 opens stdout/stderr pipes in text mode, so pipe reads return str rather than bytes.
- **Primary fix:** `ed8fae46e2ad421771399258a1446e49eaf4e292` (pre-fix commit `c28e91f9820dd03ef37991d6fc9c43b6cfe90692`)
- **Pre-fix buggy behaviour the test should expose:** bufsize=1 did not imply text mode, so piped stdout was returned as bytes before the fix.
- **Related commits:** none

## Per-commit mapping

| sha | date | module | subject | test nodeid or reason |
| --- | --- | --- | --- | --- |
| `c1e69cea126699addbc772b558d07662c6f9ffb6` | 2026-12-10 | `biopipen/scripts/scrna/ScFGSEA.R` | 1.7.2 (#264) | R/conda runtime unavailable |
| `3674456cc0aa36b52991ba0eeb8e8254b6a83ea6` | 2026-12-05 | `biopipen/ns/scrna.py` | 1.7.1 (#263) | process definition/defaults and R/conda runtime unavailable |
| `4e950b2477c299f629d3582ed6836a188cb1c4b5` | 2026-12-05 | `biopipen/scripts/splitpipe/SplitPipeCombine.py` | 1.7.0 (#262) | external split-pipe binary and R/conda runtime unavailable |
| `771b0224fe5bf30e42ee649c22fd49e2e8bff184` | 2026-11-24 | `biopipen/ns/scrna.py` | 1.6.1 (#258) | external split-pipe binary and R/conda runtime unavailable |
| `4340bac073998f3986f681a7f7af5f50e99d8b1a` | 2026-11-14 | `biopipen/ns/scrna.py` | 1.6.0 - Requirement for R4.5 (#256) | optional scientific dependencies unavailable (scanpy/scBERT/maca and R/conda runtime) |
| `aead942e7816415ec1f501b46678bdd795ebca0d` | 2026-11-06 | `-` | 1.5.10 (#255) | non-code release commit with no file changes |
| `d7d7e44c9d435e33495da7daa1671e28c1729b6f` | 2026-11-06 | `-` | 1.5.10 (#254) | report template/presentation only (Svelte report component) |
| `52dd81013642f5bce6d86c251ec5c61558fe40b4` | 2026-11-05 | `biopipen/scripts/scrna/MarkersFinder.R` | 1.5.9 (#253) | R/conda runtime unavailable |
| `73820874e88b83c2f927a2d68906b66155f79267` | 2026-11-04 | `biopipen/ns/scrna.py` | 1.5.8 (#252) | R/conda runtime unavailable |
| `9c9552c72e057345505c0e35228106399797b1c4` | 2026-11-04 | `biopipen/ns/scrna.py` | 1.5.7 (#251) | R/conda runtime unavailable |
| `4d3fc99122257ee9f2220f242c382f1eb464b606` | 2026-11-02 | `biopipen/scripts/scrna/CellTypeAnnotation.R` | 1.5.6 (#250) | R/conda runtime unavailable |
| `03347d0eaa0407f57de6b550406727db578b6048` | 2026-10-31 | `biopipen/ns/scrna.py` | 1.5.5 (#249) | optional scientific dependencies unavailable (scanpy/liana/anndata) |
| `906117eff8f743a6d72d43c3e5a13d4e0ae68c0c` | 2026-10-31 | `biopipen/ns/scrna.py` | 1.5.4 (#248) | R/conda runtime unavailable |
| `17c953d2004afde48e57edb453954c8ed1618e81` | 2026-10-28 | `biopipen/scripts/scrna/SeuratClusterStats-stats.R` | 1.5.3 (#247) | R/conda runtime unavailable |
| `5a64311910bb18ff083936bbf9ca20e5ad93d5f4` | 2026-10-17 | `biopipen/core/testing.py` | 1.5.2 (#246) | R/conda runtime unavailable (test harness and R script changes) |
| `67de71b4b8f917794335690bf89209d53307129e` | 2026-09-18 | `biopipen/ns/scrna.py` | 1.5.1 (#245) | R/conda runtime unavailable |
| `5dc9d1495f607f63984f6da4e05af64843f63e4e` | 2026-09-18 | `biopipen/ns/scrna.py` | 1.5.0 (#244) | R/conda runtime unavailable and optional scientific dependencies unavailable (scanpy/liana/mquad/vireoSNP/scipy/etc.) |
| `47a8fe5eb5daa3bd6451f12c9b022ae6d628392d` | 2026-09-09 | `biopipen/ns/scrna.py` | 1.4.1 (#241) | R/conda runtime unavailable |
| `7545839edb903de4a2bcff5487e2cf044b8a8c95` | 2026-09-04 | `biopipen/ns/bam.py` | 1.4.0 (#240) | R/conda runtime unavailable and optional scientific dependencies unavailable (scanpy/liana/mquad/vireoSNP/scipy/etc.) |
| `aca7805910a66a955380dd3a7bacc57c036c4918` | 2026-07-21 | `biopipen/ns/misc.py` | 1.3.14 (#239) | R/conda runtime unavailable and optional scientific dependencies unavailable (scanpy/liana/mquad/vireoSNP/scipy/etc.) |
| `83fb2a8b13d3fa29963b477b6c2a83bc4e1aefaa` | 2026-07-09 | `biopipen/scripts/scrna/CellCellCommunication.py` | 1.3.13 (#238) | optional scientific dependencies unavailable (scanpy/liana/anndata) |
| `73e148ec6790883ad89f85cfeec101a2e0e0aced` | 2026-07-09 | `biopipen/ns/scrna.py` | 1.3.12 (#237) | R/conda runtime unavailable and optional scientific dependencies unavailable (scanpy/liana/mquad/vireoSNP/scipy/etc.) |
| `8ffe670353e318ecb6c37bc30301a45dc15630c2` | 2026-07-05 | `biopipen/ns/scrna.py` | 1.3.11 (#236) | R/conda runtime unavailable |
| `9e963de3ce1fea79b0a733a4688fad402a12393c` | 2026-07-04 | `biopipen/ns/scrna.py` | 1.3.10 (#235) | R/conda runtime unavailable and optional scientific dependencies unavailable (scanpy/liana/mquad/vireoSNP/scipy/etc.) |
| `941d9eef2b9657e2775d43c5f355c584a3a88098` | 2026-06-30 | `biopipen/core/testing.py` | 1.3.9 (#234) | R/conda runtime unavailable and optional scientific dependencies unavailable (scanpy/liana/mquad/vireoSNP/scipy/etc.) |
| `fa2401d53a4911156d6ba364c6d9c6fefbb193c0` | 2026-05-12 | `biopipen/ns/scrna.py` | 1.3.8 (#233) | R/conda runtime unavailable |
| `6f8dad49bad832a8e0a65a94aa9a27261ca51528` | 2026-04-28 | `biopipen/scripts/scrna/MarkersFinder.R` | 1.3.7 (#232) | R/conda runtime unavailable |
| `4ba2d776c1d57fb1565d3ce9d23ec2eab04c598c` | 2026-04-28 | `biopipen/ns/scrna.py` | 1.3.6 (#231) | R/conda runtime unavailable |
| `67089af0aabdf36cb22273d204f36eb99e6fa343` | 2026-04-27 | `biopipen/scripts/scrna/MarkersFinder.R` | 1.3.5 (#230) | R/conda runtime unavailable |
| `43f628a34baa0fc175e73e85150c7cb2cd92b825` | 2026-04-27 | `biopipen/scripts/scrna/MarkersFinder.R` | 1.3.4 (#229) | R/conda runtime unavailable |
| `e9ca23e323dd6edc2a5e306a121e48f5d8287ee8` | 2026-04-24 | `biopipen/scripts/scrna/ScFGSEA.R` | 1.3.3 (#228) | R/conda runtime unavailable |
| `fa590839999028bde3708cd54f2070e2a6651774` | 2026-04-22 | `biopipen/scripts/tcr/ClonalStats.R` | 1.3.2 (#227) | R/conda runtime unavailable |
| `2c96eb4f024fe7f90f8b8a782fd7bf27c38ae270` | 2026-04-21 | `biopipen/ns/cellranger.py` | 1.3.1 (#226) | external cellranger binary and R/conda runtime unavailable |
| `6d83c3f752a54b27877d430779163f658331ffa5` | 2026-04-20 | `biopipen/ns/cellranger.py` | 1.3.0 (#225) | external cellranger binary and R/conda runtime unavailable |
| `3588a1f9170c1d641ef006dc84a40239cc2a277f` | 2026-04-09 | `biopipen/ns/scrna.py` | 1.2.11 (#224) | R/conda runtime unavailable |
| `d062c159bed514f6173bc73b5bae31eff767b49f` | 2026-04-08 | `biopipen/ns/scrna.py` | 1.2.10 (#223) | R/conda runtime unavailable |
| `3695cbd91a73bbd03a304570a2989bd4845c6da2` | 2026-04-08 | `biopipen/ns/scrna.py` | 1.2.9 (#222) | process definition/defaults and R/conda runtime unavailable |
| `c271eebc7c292712bb9e05f7fe664257fcb03c5b` | 2026-04-08 | `biopipen/ns/scrna.py` | 1.2.8 (#221) | R/conda runtime unavailable |
| `602502c459c338f2edb9e9a46bb55bd3e785640c` | 2026-04-04 | `biopipen/ns/scrna.py` | 1.2.7 (#220) | R/conda runtime unavailable |
| `f929c9a8472ddff093be41b9e520023fd6795580` | 2026-03-30 | `biopipen/ns/tcr.py` | 1.2.6 (#219) | process definition/defaults and R/conda runtime unavailable |
| `34450aa22fab63725554e0cd37aa106bdab936ea` | 2026-03-26 | `biopipen/ns/scrna.py` | 1.2.5 (#218) | R/conda runtime unavailable |
| `e8b200212c74f5d01fec0cd71e8d013e98b283c5` | 2026-03-19 | `biopipen/ns/scrna.py` | 1.2.4 (#217) | process definition/defaults and R/conda runtime unavailable |
| `427d0d00c91bc9fa4d5ab69a187415165f6524f9` | 2026-03-18 | `biopipen/ns/scrna.py` | 1.2.3 (#216) | R/conda runtime unavailable |
| `df2e8ea43d5c2c8059d6991cba5a0c16a5b82a57` | 2026-03-10 | `biopipen/ns/scrna.py` | 1.2.2 (#215) | R/conda runtime unavailable |
| `ca69021308b53e254fa49ee9c3bf3dde968e4885` | 2026-03-09 | `biopipen/ns/cellranger.py` | 1.2.1 (#214) | process definition/defaults and R/conda runtime unavailable |
| `10895e08f9f7f23e0b565b27847695b1ee552a66` | 2026-03-06 | `biopipen/core/config.py` | 1.2.0 (#213) | R/conda runtime unavailable (Seurat/R scripts and R-backed conversion) |
| `f8a795786c1264cf8872c99294e8ba62f1d28e25` | 2026-02-24 | `biopipen/ns/scrna.py` | 1.1.14 (#212) | R/conda runtime unavailable |
| `622c92259e7f2dc5869167ebe7dcca1ca816922e` | 2026-02-16 | `biopipen/ns/scrna.py` | 1.1.13 (#211) | R/conda runtime unavailable |
| `fae5e988f100f494d5a068df372177e4b9a29d33` | 2026-02-15 | `biopipen/scripts/scrna/SeuratClusterStats-features.R` | 1.1.12 (#210) | R/conda runtime unavailable |
| `1bf7092cf00d6f4b9ca36972be224a06276d4e11` | 2026-02-12 | `biopipen/ns/scrna.py` | 1.1.11 (#209) | R/conda runtime unavailable |
| `08d27e1676523ae78497631f002e774dd8e9639e` | 2026-01-31 | `biopipen/ns/plot.py` | 1.1.10 (#208) | R/conda runtime unavailable |
| `7050b693c1aa1e560e18f13f17e080e4713c3c55` | 2026-01-26 | `biopipen/scripts/scrna/SeuratClusterStats-features.R` | 1.1.9 (#207) | R/conda runtime unavailable |
| `e5bc6fca2675ecb13fe3015da3ff3b0ffb3bb7b5` | 2026-01-26 | `biopipen/scripts/scrna/SeuratClusterStats-dimplots.R` | 1.1.8 (#206) | R/conda runtime unavailable |
| `b8bb0f45a56fbff94c7aa6c4edc521f882305f8f` | 2026-01-20 | `biopipen/ns/scrna_metabolic_landscape.py` | 1.1.7 (#205) | R/conda runtime unavailable |
| `6fb6fff0f997c8fa6b58067f164dc6e550f9605f` | 2026-01-18 | `biopipen/scripts/scrna/MarkersFinder.R` | 1.1.6 (#204) | R/conda runtime unavailable |
| `99f1bdd335b3f3f0d9af21aac2949195e83d37cc` | 2026-01-17 | `biopipen/ns/scrna.py` | 1.1.5 (#203) | R/conda runtime unavailable |
| `2d169f1a1cfec392bd41ea11eee56226db3e3fb1` | 2026-01-12 | `biopipen/scripts/scrna/MarkersFinder.R` | 1.1.4 (#202) | R/conda runtime unavailable |
| `20a985b72b791acbf9570cb6749d6892a0d9da51` | 2026-01-09 | `biopipen/scripts/scrna/MarkersFinder.R` | 1.1.3 (#201) | R/conda runtime unavailable |
| `1c9ffe2d358b0f6bb8393820f4d9deeded5e9189` | 2026-01-09 | `biopipen/scripts/scrna/MarkersFinder.R` | 1.1.2 (#200) | R/conda runtime unavailable |
| `17c1825dee407ac59ea68e0a9efcd3eef6e32029` | 2026-01-07 | `biopipen/ns/tcr.py` | 1.1.1 (#199) | process definition metadata/defaults only (runtime requires R/conda) |
| `7ead7dc5e97a431f58567c4d9c2ac859b43f4992` | 2026-01-05 | `biopipen/core/filters.py` | 1.1.0 (#198) | external tool/R/conda runtime unavailable (1.1.0 release script and process changes) |
| `07e50ad18f328cdf276b13e069418b58117be6f9` | 2025-12-17 | `biopipen/ns/scrna.py` | 1.0.1 (#197) | R/conda runtime unavailable and optional scientific dependencies unavailable (scanpy/liana/mquad/vireoSNP/scipy/etc.) |
| `935af372a4ea7e45a7f9e2664cb35793793eabda` | 2025-12-16 | `biopipen/ns/scrna.py` | 1.0.0 (#196) | R/conda and MQuad/vireoSNP runtime unavailable; Python change only adds a redundant stream flush handler |
| `a7d18626d3330122132c813cfeaf14a91a86855e` | 2025-12-10 | `biopipen/scripts/scrna/CellSNPLite.py` | 0.34.32 (#195) | R/conda runtime unavailable and optional scientific dependencies unavailable (scanpy/liana/mquad/vireoSNP/scipy/etc.) |
| `0afcf25de56de95f45178d4755c211f51fdf2ae2` | 2025-12-05 | `biopipen/scripts/scrna/CellTypeAnnotation-celltypist.R` | 0.34.31 (#194) | R/conda runtime unavailable |
| `cc58f136c0f0c3f5c26c9a7888fd30a69ccbbea8` | 2025-12-03 | `biopipen/ns/scrna.py` | 0.34.30 (#193) | process definition metadata/defaults only (runtime requires R/conda) |
| `3480ba4f66905a6da09100d01b53b980a59c2746` | 2025-12-03 | `biopipen/ns/scrna.py` | 0.34.29 (#192) | process definition metadata/defaults only (runtime requires R/conda) |
| `5feb144c6c7e199d14c188448048e2a00c670a5c` | 2025-12-03 | `biopipen/utils/misc.py` | 0.34.28 (#191) | `tests/property/test_config_and_process.py::test_require_package_resolves_distribution_names` |
| `f4ff501f79e56e7b619b24b2f882d5f4532ca662` | 2025-11-25 | `biopipen/scripts/tcr/GIANA/GIANA.py` | 0.34.27 (#190) | R/conda and optional GIANA/TESSA runtime dependencies unavailable |
| `ed8fae46e2ad421771399258a1446e49eaf4e292` | 2025-11-24 | `biopipen/utils/misc.py` | 0.34.26 (#189) | `tests/property/test_config_and_process.py::test_run_command_bufsize_one_uses_text_streams` |
| `c28e91f9820dd03ef37991d6fc9c43b6cfe90692` | 2025-11-18 | `biopipen/ns/scrna.py` | 0.34.25 (#188) | R/conda runtime unavailable |
| `7a979942f0f1439a92e6a059f5b5a181691eadf9` | 2025-11-17 | `biopipen/ns/scrna.py` | 0.34.24 (#187) | R/conda runtime unavailable |
| `7d9f15325b27829a1608f6250e660619d09740d3` | 2025-11-16 | `biopipen/ns/scrna.py` | 0.34.23 (#186) | process definition metadata/defaults only (runtime requires R/conda) |
| `f88d8c534e2536c04a0b916225a88ad10d35e509` | 2025-11-16 | `biopipen/ns/tcr.py` | 0.34.22 (#185) | R/conda runtime unavailable |
| `8fed58dc30de6e94ec7c94d4bacc357ec9bf9e0d` | 2025-11-15 | `biopipen/core/filters.py` | 0.34.21 (#184) | external cellranger binary and R/conda runtime unavailable (reference path check) |
| `c4f48668243ce57a63baaa7947a55afb04b4a920` | 2025-11-09 | `biopipen/utils/misc.py` | 0.34.20 (#183) | `tests/property/test_config_and_process.py::test_require_package_python_interpreter` |
| `efbd7db2f9f77c5c9349731cdb6face26d81d4d6` | 2025-11-09 | `biopipen/core/testing.py` | 0.34.19 (#182) | R/conda runtime unavailable and optional scientific dependencies unavailable (scanpy/liana/mquad/vireoSNP/scipy/etc.) |
| `a02145a3d0474a464b144c6587760fed787e3596` | 2025-11-06 | `biopipen/scripts/scrna/MarkersFinder.R` | 0.34.18 (#181) | R/conda runtime unavailable |
| `560539af474d4157ae3bdb4ecbe5d798727a67ba` | 2025-11-05 | `biopipen/ns/scrna.py` | docs: improve documentation for SeuratPreparing to make sure new line… (#180) | docs/docstrings only |
| `eb870281159bb943745219bbf1dc5ba339d170ba` | 2025-10-19 | `biopipen/ns/scrna.py` | 0.34.16 (#179) | docs/docstrings only |
| `f2e33f7e346c608f72ca253c1ab03ca2885cbdac` | 2025-10-15 | `biopipen/scripts/scrna/MarkersFinder.R` | 0.34.15 (#178) | R/conda runtime unavailable |
| `45da7495ec504462f2a7d6d4d271ef5ebca1a061` | 2025-10-13 | `biopipen/scripts/scrna/CellTypeAnnotation-celltypist.R` | 0.34.14 (#177) | R/conda runtime unavailable |
| `2306383fec775706c34970cc69d058442df2c783` | 2025-10-13 | `biopipen/ns/scrna.py` | 0.34.13 (#176) | R/conda runtime unavailable |
| `d3131be5f2aaa94136cfa738967f96a3361754f7` | 2025-10-08 | `-` | 0.34.12 (#175) | docs/metadata only |
| `f8ec168e7b5fe23508cc63da39db00e348bcf418` | 2025-10-08 | `biopipen/ns/scrna.py` | 0.34.11 (#174) | process definition metadata/defaults only (runtime requires R/conda) |
| `310ef9b3eb1b72a03bd8e7803b744615f0ce6079` | 2025-09-30 | `biopipen/ns/scrna.py` | 0.34.10 (#172) | process definition metadata/defaults only (runtime requires R/conda) |
| `75d730cfa07a38b8147540e8c2027c951ec8263c` | 2025-09-23 | `biopipen/ns/regulatory.py` | 0.34.9 (#171) | R/conda runtime unavailable and optional scientific dependencies unavailable (scanpy/liana/mquad/vireoSNP/scipy/etc.) |
| `b32cbf74d4baf51b22c813d800b1bdaff1ec2818` | 2025-08-24 | `biopipen/ns/scrna.py` | 0.34.8 (#170) | R/conda runtime unavailable |
| `3427cff999bd13f3810c881a858973e19756f98b` | 2025-08-20 | `biopipen/scripts/scrna/MarkersFinder.R` | 0.34.7 (#169) | R/conda runtime unavailable |
| `982f3af1163dc5077cf45259a04952e252242f44` | 2025-08-14 | `biopipen/ns/tcr.py` | 0.34.6 (#168) | R/conda runtime unavailable |
| `3a77e63768e11c91ec560181984092de92dcfa7e` | 2025-08-13 | `biopipen/scripts/scrna/SeuratClusterStats-features.R` | 0.34.5 (#167) | R/conda runtime unavailable |
| `ea9dc0d0aa75f44820ed156835f3e10023032b9b` | 2025-08-11 | `biopipen/ns/scrna.py` | 0.34.4 (#166) | process definition metadata/defaults only (runtime requires R/conda) |
| `905c39ec98dac1ac594ca120c154ad7506d4f911` | 2025-08-07 | `biopipen/ns/scrna.py` | 0.34.3 (#165) | R/conda runtime unavailable and optional scientific dependencies unavailable (scanpy/liana/mquad/vireoSNP/scipy/etc.) |
| `c482278030f97ed4fd5d83335de079968e6e7139` | 2025-07-30 | `biopipen/ns/scrna.py` | 0.34.2 (#164) | R/conda runtime unavailable |
| `8d5b89701c1d6bcf148f3b0c9c27ed659d3bc430` | 2025-07-28 | `biopipen/ns/scrna.py` | 0.34.1 (#163) | R/conda runtime unavailable |
| `bf7d371966f47e9cf734c18514906cfe3da82076` | 2025-07-23 | `biopipen/core/filters.py` | 0.34.0 (#162) | R/conda runtime unavailable (0.34.0 release; R/report integration refactor) |
| `dbb1cecf870167308f501c25a94439c7e1aaf87b` | 2025-03-20 | `biopipen/ns/scrna.py` | 0.33.1 (#161) | R/conda runtime unavailable |
| `e75a26efd34a34b976a09daf4792cfd6ec271f5b` | 2025-03-19 | `biopipen/core/filters.py` | 0.33.0 (#160) | R/conda runtime unavailable (0.33.0 release; R plot/report scripts and test helper wiring) |
| `6251bb06069de40162757b71178752afd28f6714` | 2025-02-12 | `biopipen/core/filters.py` | chore: add descriptive summaries for fgsea and enrichr results (#158) | report presentation text only (descriptive summaries for fgsea/enrichr components) |
| `75a6ff64303b597e005c800e277af73d643c57d1` | 2025-02-10 | `biopipen/core/filters.py` | 0.32.2 (#157) | R/conda runtime unavailable (PDF output options and type hints for R plot/report scripts) |
| `7af6ece86920d3908b5f67054ed157db661167f2` | 2024-12-10 | `biopipen/scripts/scrna/ScFGSEA.R` | 0.32.1 (#155) | R/conda runtime unavailable |
| `66aeee976b7db27c698e6bdb936cb4b246d61764` | 2024-08-14 | `biopipen/ns/scrna.py` | 0.32.0 (#154) | R/conda runtime unavailable and optional scientific dependencies unavailable (scanpy/liana/mquad/vireoSNP/scipy/etc.) |
| `4d773c28edf81c137c1b30a80ef4445719f486b8` | 2024-08-12 | `biopipen/ns/bam.py` | 0.31.7 (#153) | external bioinformatics tool runtime unavailable (bedtools/samtools) |
| `3a410b9905eecb1f2c7b475d1b4bab3459362ad4` | 2024-08-07 | `biopipen/ns/regulatory.py` | 0.31.6 (#152) | external tool/shell runtime and R/conda runtime unavailable |
| `4dfea0e1248e757cf92af576210d2f7dd11b18cb` | 2024-08-05 | `biopipen/ns/bam.py` | 0.31.5 (#151) | external bioinformatics tool runtime and R/conda runtime unavailable |
| `43183ce3aee4749ed5e4412e35b22905a47e48c8` | 2024-08-02 | `biopipen/ns/plot.py` | 0.31.4 (#150) | R/conda runtime unavailable |
| `f84c528d6dc5dd289941dadbdb63790de5e372f3` | 2024-07-26 | `biopipen/scripts/tcr/CDR3AAPhyschem.R` | 0.31.3 (#149) | R/conda runtime unavailable |
| `101acaf71090db43efd1f419da124e0f40fbd458` | 2024-07-26 | `biopipen/scripts/tcr/CDR3AAPhyschem.R` | 0.31.2 (#148) | R/conda runtime unavailable |
| `3515c43cb7e8c9f2e65c1cf3f83c5c87ce929b8b` | 2024-07-25 | `biopipen/scripts/scrna/SeuratMap2Ref.R` | 0.31.1 (#147) | R/conda runtime unavailable |
| `9d0af5b6ba9c15419462384ea62b92f7b1beea88` | 2024-07-24 | `biopipen/ns/scrna.py` | 0.31.0 (#146) | R/conda runtime unavailable |
| `60d97192963bc7303174e2b2ada0ad18758ab95e` | 2024-07-15 | `biopipen/core/filters.py` | 0.30.0 (#145) | R/conda runtime unavailable (0.30.0 release; R scripts and process wiring) |
| `1052e25f89fa751428568f1fc819ec7990ce0997` | 2024-07-03 | `biopipen/scripts/scrna/MarkersFinder.R` | 0.29.2 (#144) | R/conda runtime unavailable |
| `c642ef2ea5c1380996c52e393bc0bee872633c85` | 2024-07-01 | `biopipen/ns/plot.py` | Dev (#143) | R/conda runtime unavailable |
| `ac8c3fb2edc729707a4a4bc4718e36a1bdaaf3ea` | 2024-06-25 | `biopipen/ns/bam.py` | 0.29.0 (#142) | network-dependent MyGeneInfo gene conversion and R/conda runtime unavailable |
| `962a96f5dbbd6f7870313b2883b41a6381828c6b` | 2024-05-29 | `biopipen/scripts/scrna/CellsDistribution.R` | 0.28.1 (#141) | R/conda runtime unavailable |
| `d2893aa2a24158b7d7cefa5e38323d5a1cff743b` | 2024-05-20 | `biopipen/ns/cellranger.py` | 0.28.0 (#140) | external cellranger binary and R/conda runtime unavailable |
| `14c7f5809257c9d831b2cc3d9bc4ac79d3ed6686` | 2024-05-16 | `biopipen/ns/tcr.py` | 0.27.9 (#139) | R/conda runtime unavailable |
| `69a8492d1bd05ad2d4bf40c0ba2efde7664bc2aa` | 2024-05-13 | `biopipen/ns/scrna.py` | 0.27.8 (#138) | R/conda runtime unavailable |
| `3caa2b022e96f19139099fd874cd7b93d7e6833b` | 2024-05-10 | `biopipen/core/filters.py` | 0.27.7 (#137) | R/conda runtime unavailable (report path slugification and R script fixes) |
| `e2d6c5881d1357c7cf52b0b1fa7ad6cabffc840d` | 2024-05-09 | `biopipen/core/testing.py` | 0.27.6 (#136) | R/conda runtime unavailable |
| `8168002e350482876050126363f646f5bf97cb07` | 2024-05-08 | `biopipen/core/testing.py` | 0.27.5 (#135) | R/conda runtime unavailable |
| `73b71c9f2b92b75ff2b55a3a8976350640f6577e` | 2024-04-08 | `biopipen/ns/delim.py` | 0.27.4 (#134) | R/conda runtime unavailable |
| `c562bfa3dac9e377c467b0354ea8ca077636b2a0` | 2024-04-03 | `biopipen/ns/scrna.py` | 0.27.3 (#133) | R/conda runtime unavailable |
| `a68abd5248646be1541865428760d944b1fd0ffe` | 2024-03-31 | `biopipen/utils/misc.py` | 0.27.2 (#132) | `tests/property/test_config_and_process.py::test_run_command_inherits_environment` |
| `1c86982b70e6d063acd577e7b70b84e2b578cd61` | 2024-03-19 | `biopipen/ns/scrna.py` | 0.27.1 (#131) | R/conda runtime unavailable |
| `21f6dbda497256c58e22e0f9d897b78a3d0799ef` | 2024-03-18 | `biopipen/core/testing.py` | 0.27.0 (#130) | R/conda runtime unavailable |
| `584dc27dfcefa12c027ae4ed88a2d7b694f4318f` | 2024-03-04 | `-` | 0.26.2 (#129) | docs/metadata only |
| `bd0a937b490879a910f15d6f159b4d858048e96e` | 2024-03-04 | `biopipen/ns/scrna.py` | 0.26.1 (#128) | R/conda runtime unavailable |
| `1dee27cfe318a02452fa8e6da24a9bd93af014da` | 2024-02-20 | `biopipen/ns/rnaseq.py` | 0.26.0 (#127) | R/conda runtime unavailable (R scripts and process wiring) |
| `376b6b1ed6fa21a5579d86ce6c1bf4e73ca2a0b9` | 2024-01-28 | `biopipen/scripts/scrna/CellsDistribution.R` | 0.25.4 (#126) | R/conda runtime unavailable |
| `ac40915e9d38e9aa4ee28c12ae2a1b47c2414f58` | 2024-01-17 | `biopipen/scripts/scrna/CellTypeAnnotation-celltypist.R` | 0.25.3 (#125) | R/conda runtime unavailable |
| `fa1d2660465371e12c4c7cc356d70508d103c66d` | 2024-01-17 | `biopipen/scripts/scrna_metabolic_landscape/MetabolicPathwayHeterogeneity.R` | 0.25.2 (#124) | R/conda runtime unavailable |
| `5e5f4412aad789f8d68c7ceffbb64765fd805530` | 2024-01-17 | `biopipen/scripts/scrna/celltypist-wrapper.py` | 0.25.1 (#123) | optional runtime dependencies unavailable (celltypist/anndata/R) |
| `94c3e33c072aa1db279c07093d0fe608c33627c7` | 2024-01-17 | `biopipen/ns/scrna.py` | 0.25.0 (#122) | R/conda runtime unavailable and optional scientific dependencies unavailable (scanpy/liana/mquad/vireoSNP/scipy/etc.) |
| `f958ed399548e108296666dc647ae02477de8e1d` | 2024-01-15 | `biopipen/ns/cellranger.py` | 0.24.2 (#121) | R/conda runtime unavailable (internal slugify/R script logging changes) |
| `9e04af5451cc0fe60977e21299e315c8f4c5e706` | 2024-01-15 | `biopipen/scripts/tcr/Immunarch-spectratyping.R` | 0.24.1 (#120) | R/conda runtime unavailable |
| `1fbaebb45b467137ac4ad252939aa7a57324d018` | 2024-01-14 | `biopipen/core/proc.py` | 0.24.0 (#119) | external cellranger binary and R/conda runtime unavailable |
| `4d9a174f7b49abbeb219777d265fb276cc0304a4` | 2024-01-07 | `biopipen/ns/scrna.py` | 0.23.8 (#118) | R/conda runtime unavailable |
| `46ce7a4c34b5ed650224f545064225df9d02313b` | 2024-01-06 | `biopipen/scripts/scrna/SeuratPreparing.R` | 0.23.7 (#117) | R/conda runtime unavailable |
| `62f4650af7cd0ec4fbe5719e1693cc61dec18550` | 2024-01-05 | `biopipen/ns/scrna.py` | 0.23.6 (#116) | R/conda runtime unavailable |
| `ac63eedb7521c5acaa6b5fb33c2cba7d1cd3a538` | 2024-01-04 | `biopipen/core/filters.py` | 0.23.5 (#115) | R/conda runtime unavailable (report component empty-results guard and R scripts) |
| `6af9d351b556328b6a243c9c5c9ff1c0a561d63e` | 2024-01-03 | `biopipen/ns/scrna.py` | 0.23.4 (#114) | R/conda runtime unavailable |
| `81006e5174da5075d940e6e85de2b3e8a92f6626` | 2023-12-30 | `biopipen/ns/tcr.py` | 0.23.3 (#109) | process definition metadata/defaults only (runtime requires R/conda) |
| `53de19a9506d97083f8e7e327b4acca1cfc8dc97` | 2023-12-29 | `biopipen/scripts/scrna/RadarPlots.R` | 0.23.2 (#108) | R/conda runtime unavailable |
| `08a6912a11d379d3940846449e7dee7b035f436e` | 2023-12-29 | `biopipen/scripts/scrna/RadarPlots.R` | 0.23.1 (#107) | R/conda runtime unavailable |
| `b180c5b059fabbfd0aca0083fa09bb445cbf5a81` | 2023-12-29 | `biopipen/ns/scrna.py` | 0.23.0 (#106) | R/conda runtime unavailable |
| `582ca84bb7ac351c079e780489aaa1079c40435b` | 2023-12-16 | `biopipen/scripts/scrna_metabolic_landscape/MetabolicFeaturesIntraSubset.R` | 0.22.8 (#105) | R/conda runtime unavailable |
| `3a76de958b853d9e522be63be3f46e5b8bd2deb1` | 2023-12-15 | `biopipen/scripts/scrna_metabolic_landscape/MetabolicPathwayActivity.R` | 0.22.7 (#104) | R/conda runtime unavailable |
| `a8faadb4d6df33f44ecfb7107967e2ff7c4d860f` | 2023-12-15 | `-` | 0.22.6 (#103) | docs/metadata only |
| `0082e0c695147da3b08368eb087b61656be26bc5` | 2023-12-15 | `-` | 0.22.5 (#102) | report template/presentation only (Svelte report component and iframe height) |
| `9b09fd26a3dd3c5449308798524fd650beb6dd8b` | 2023-12-15 | `biopipen/utils/common_docstrs.py` | 0.22.4 (#101) | docs/docstrings only |
| `f7f6132d6281d3b5063222a97700bdeb6a2de53e` | 2023-12-15 | `biopipen/utils/mutate_helpers.R` | 0.22.3 (#100) | R/conda runtime unavailable |
| `aa0666aa498acd16fd09f90d92b132ff5eb64b5e` | 2023-12-14 | `biopipen/core/filters.py` | 0.22.2 (#99) | `tests/property/test_filters.py::test_dict_to_cli_args_exclude_and_invariants` |
| `3346f98446a6ce67d71cdbbb168d6a4a89d7d01d` | 2023-12-08 | `biopipen/ns/tcr.py` | 0.22.1 (#98) | R/conda runtime unavailable |
| `c9964d7f087aa6e29ae66f33dbf4bc1c240e33b5` | 2023-12-06 | `biopipen/core/filters.py` | 0.22.0 (#97) | R/conda runtime unavailable (report filter/render-job wiring and R scripts) |
| `33fdfc1733914e6674f09b7b6a6a78e60691489e` | 2023-11-27 | `biopipen/ns/tcr.py` | 0.21.2 (#96) | R/conda runtime unavailable |
| `4d434064c107a2ad0d44ac60566f2133be676199` | 2023-11-20 | `biopipen/ns/delim.py` | 0.21.1 (#95) | docs/docstrings only |
| `6ec4d06e25f4b39b7c875efe25c463127600244d` | 2023-11-18 | `biopipen/ns/scrna.py` | 0.21.0 (#94) | R/conda runtime unavailable |
| `47c1084ff9a73ee16f245d95a2fe074b98515308` | 2023-10-27 | `biopipen/ns/delim.py` | 🔖 0.20.7 (#93) | R/conda runtime unavailable |
| `369fa0dc94dc692bfe9a1a4af6034708845b2aa3` | 2023-10-27 | `biopipen/ns/scrna.py` | 🔖 0.20.6 (#92) | R/conda runtime unavailable |
| `62cf64cfff892e4887e45c545346f24c4b78bb00` | 2023-10-25 | `biopipen/ns/scrna.py` | 🔖 0.20.5 (#91) | R/conda runtime unavailable |
| `815190ad61d0713e5901e7888feb013e4cc324b0` | 2023-10-22 | `biopipen/scripts/scrna/SeuratClusterStats-features.R` | 🔖 0.20.4 (#89) | R/conda runtime unavailable |
| `734f21c5847cfa51f5492c44c81070c9f41dc305` | 2023-10-21 | `biopipen/ns/scrna.py` | 🔖 0.20.3 (#88) | R/conda runtime unavailable |
| `d3c6c65776f759a333a198148fb0c86da9969a03` | 2023-10-21 | `biopipen/ns/scrna.py` | 🔖 0.20.2 (#87) | docstring/process metadata only (% handling in process docstring; R/conda runtime unavailable) |
| `1c207f0d2fcfb5ddbba0ebf3d9dad2d3925f98f0` | 2023-10-21 | `biopipen/ns/cnvkit_pipeline.py` | 🔖 0.20.1 (#86) | R/conda runtime unavailable |
| `d35e1ae2bb2d1a5f8adcd63a774b2f4ab840a019` | 2023-10-20 | `-` | 🔖 0.20.0 (#85) | docs/metadata only |
| `829aedd0bffbb59af119e379485c0b5fcd2cf2f8` | 2023-10-19 | `biopipen/ns/bed.py` | 🔖 0.19.0 (#84) | R/conda runtime unavailable |
| `db62023b9a21cf41978534ea3e21522e0c7aef33` | 2023-10-11 | `biopipen/scripts/scrna/MarkersFinder.R` | 🔖 0.18.3 (#83) | R/conda runtime unavailable |
| `cab911d4e523aeec5a3a4c48aba1a129da605d45` | 2023-10-11 | `biopipen/scripts/tcr/CDR3AAPhyschem.R` | 🔖 0.18.2 (#82) | R/conda runtime unavailable |
| `a1b41783dd120140bb7a767f90adf85f83a88d67` | 2023-10-10 | `biopipen/ns/tcr.py` | 🔖 0.18.1 (#81) | R/conda runtime unavailable |
| `e8a3dc58c46aca497eef8f21ee7094dbf6e82b39` | 2023-10-10 | `biopipen/core/filters.py` | 🔖 0.18.0 (#80) | `tests/property/test_filters.py::test_r_skip_preserves_outer_key_levels` |
| `6a06a12991905668f781f3f44a23c12d0505246b` | 2023-09-29 | `biopipen/ns/tcr.py` | 🔖 0.17.7 (#79) | external tool/shell runtime and R/conda runtime unavailable |
| `2071ee4193ab39fe68bf8661e8eea07adce013da` | 2023-09-27 | `biopipen/scripts/scrna/CellTypeAnnotation-hitype.R` | 🔖 0.17.6 (#78) | R/conda runtime unavailable |
| `b5a505799716009aaf8d710bca7d72578eed1ea5` | 2023-09-27 | `biopipen/ns/tcr.py` | 🔖 0.17.5 (#77) | R/conda runtime unavailable |
| `7e68987f1fd29724e31f26124ed1dc667e1b0df9` | 2023-09-27 | `biopipen/ns/scrna.py` | 🔖 0.17.4 (#76) | R/conda runtime unavailable |
| `fe774ffa8ab50051474b3a110524b5757250eb43` | 2023-09-26 | `-` | 🔖 0.17.3 (#75) | report template and test/dependency metadata only (non-code commit) |
| `ebcbd3655d1bdcac261792689caac81b5fa79182` | 2023-09-22 | `biopipen/ns/delim.py` | 🔖 0.17.2 (#74) | process metadata/test fixture only (delim.SampleInfo process definition; R/conda runtime unavailable) |
| `9ffd973524f00009fcdbb41c768bdddb389020fb` | 2023-09-22 | `biopipen/ns/csv.py` | 🔖 0.17.1 (#73) | R/conda runtime unavailable |
| `31c058c68f8cdf8382452f77284cf07d6f75ba56` | 2023-09-19 | `biopipen/core/filters.py` | 🔖 0.17.0 (#72) | `tests/property/test_filters.py::test_r_sortkeys_default_false_preserves_insertion_order` |
| `ecdf87446ffc8e1f5e5d5dddf4d81e6332fc3409` | 2023-09-14 | `biopipen/ns/scrna.py` | 0.16.7 (#71) | docstring/process metadata only (argparse help docstring hotfix; R/conda runtime unavailable) |
| `89681898e9ab9e3384bb528bf12bb5be9467bfa3` | 2023-09-12 | `biopipen/ns/scrna.py` | 0.16.6 (#70) | docstring/process metadata only (argparse help docstring hotfix; R/conda runtime unavailable) |
| `ff4f19b08212c258961a04274ef36a8bfb9c2262` | 2023-09-12 | `biopipen/ns/scrna.py` | 🔖 0.16.5 (#69) | R/conda runtime unavailable |
| `be06f5903470abb1731515a3e0337b52a97aed90` | 2023-09-11 | `biopipen/scripts/scrna/CellTypeAnnotation-direct.R` | 0.16.4 (#68) | R/conda runtime unavailable |
| `256d17b1dd44bc6397e795b7ccedfe99f333b04d` | 2023-09-11 | `biopipen/ns/scrna.py` | 0.16.3 (#67) | R/conda runtime unavailable |
| `af2ba9bf65e6ccffc51d98d71cdd74ee9c9a57ca` | 2023-09-09 | `biopipen/ns/scrna.py` | 0.16.2 (#66) | external tool/shell runtime and R/conda runtime unavailable |
| `7e0e529ea0e3d8bd081ae716cc33702d7425cf22` | 2023-09-06 | `biopipen/ns/scrna.py` | 🔖 0.16.1 (#65) | R/conda and optional GIANA runtime dependencies unavailable |
| `fc9abb8a4c13859144f2e632d8145fcca168ef6d` | 2023-08-30 | `biopipen/core/testing.py` | 🔖 0.16.0 (#64) | R/conda runtime unavailable |
| `bbf85ef9bd2ae80e5a18f9a01b116661bb0af54e` | 2023-07-31 | `biopipen/ns/scrna.py` | 0.15.2 (#63) | R/conda runtime unavailable |
| `e8835eea6127b96ec1de5459d813434782e8ec2e` | 2023-07-25 | `biopipen/ns/misc.py` | 🔖 0.15.1 (#62) | R/conda runtime unavailable |
| `78a21c4578a31d2583a18b4a763213156b2a1767` | 2023-06-29 | `biopipen/core/filters.py` | 🔖 0.15.0 (#61) | script migration from cmdy to run_command plus test additions; no standalone pure-Python invariant |
| `ee37c0337c59dc2e9b4aec985a67f988c914b07e` | 2023-06-27 | `biopipen/ns/scrna_metabolic_landscape.py` | 🔖 0.14.3 (#60) | R/conda runtime unavailable |
| `750b2a36d3af5b344a32e33d5c1e35a03c99b1ab` | 2023-06-26 | `biopipen/ns/cnv.py` | 🔖 0.14.2 (#59) | R/conda runtime unavailable |
| `a0be8914f892b9d3c8255bb14356a18b65e4d04d` | 2023-06-24 | `biopipen/core/proc.py` | 🔖 0.14.1 (#58) | R/conda runtime unavailable |
| `a52a2ef0dc7c5e8e0fd7f0a11af97836c5d5984a` | 2023-06-20 | `biopipen/ns/cnv.py` | 0.14.0 (#57) | R/conda runtime unavailable |
| `0844aedef43e78100673733017dd930166fa0e55` | 2023-06-15 | `biopipen/ns/cnvkit_pipeline.py` | 0.13.0 (#56) | external bioinformatics tool runtime and R/conda runtime unavailable |
| `e230b80615b79a980a571f2f440a01c2ee9898aa` | 2023-06-14 | `biopipen/ns/cnv.py` | 0.12.0 (#55) | external bioinformatics tool runtime and R/conda runtime unavailable |
| `03ae441d0de24d19e6d3b11c656fb09798c1d378` | 2023-05-25 | `biopipen/core/filters.py` | 0.11.0 (#52) | `tests/property/test_filters.py::test_r_todot_replaces_dashes_in_all_keys` |
| `3275d6b75b59d8e85246f1e53cbf9622d99a4d67` | 2023-03-10 | `-` | 0.9.0 (#51) | docs/metadata only |
| `bee8ba9e60922774e19ff17765ba7a579688225a` | 2023-03-08 | `biopipen/scripts/vcf/VcfFix_utils.py` | 0.8.0 (#50) | `tests/property/test_vcf.py::test_vcf_fix_vcffile_gzip_equivalence_and_idempotence` |
| `4c80e4619807164f458147a25b4f9c8abe7348c9` | 2023-02-09 | `biopipen/ns/bcftools.py` | 0.7.1 (#49) | external bioinformatics tool runtime and R/conda runtime unavailable |
| `d4712c1606a0e0100ccca94b9e95a002c1a87f74` | 2023-02-01 | `biopipen/ns/cnv.py` | 0.7.0 (#48) | external bioinformatics tool runtime and R/conda runtime unavailable |
| `486f040fa9f599c9cdea23a9797435f3f5d82356` | 2023-01-13 | `biopipen/utils/vcf.py` | 0.6.2 (#47) | `tests/property/test_vcf.py::test_vcf_sample_format_keys_alignment` |
| `f7d62c26acf9360b06f1f4a237831dec81e52cd4` | 2023-01-09 | `biopipen/ns/cnvkit.py` | 🔖 0.6.1 (#46) | external bioinformatics tool runtime and R/conda runtime unavailable |
| `b5ec8383b81e19fe0937f2e0c05d125aaaf3c415` | 2022-12-10 | `biopipen/core/proc.py` | 0.6.0 (#45) | external bioinformatics tool runtime and R/conda runtime unavailable |
| `15d5cfa2591d9ae4d9338a84375ffe3edbbe6785` | 2022-09-27 | `biopipen/ns/scrna.py` | 0.5.3 (#44) | R/conda runtime unavailable |
| `e7d96872d379c147c36a82a43bb49e4c8b0a6150` | 2022-09-26 | `biopipen/scripts/scrna/CellsDistribution.R` | 0.5.2 (#42) | R/conda runtime unavailable |
| `55fb2ece86b7811cc54ad061f3a0f62d636ed755` | 2022-09-22 | `biopipen/core/config.py` | 0.5.1 (#41) | typing/lint/style only - no runtime change (linting pass and CI) |
| `dc7ba3127467a84677515b2ad7d389fb3cc13ca6` | 2022-09-22 | `biopipen/utils/vcf.py` | 0.5.0 (#40) | `tests/property/test_vcf.py::test_vcf_fix_header_appends_all_contigs_and_roundtrips` |
| `f34cf81a937d931e726b262efb6d58a09456a042` | 2022-08-23 | `biopipen/core/config.py` | 0.4.9 (#39) | external bioinformatics tool runtime and R/conda runtime unavailable |
| `97bac39e4cfc706d24d55be8a7fdb33badf38948` | 2022-08-12 | `biopipen/scripts/bam/ControlFREEC.py` | 0.4.8 (#38) | external bioinformatics tool runtime and R/conda runtime unavailable |
| `f08a01ee6c6ec4262cdaa0e1da57c70d85d2fb7d` | 2022-08-10 | `biopipen/scripts/scrna/SeuratPreparing.R` | 0.4.7 (#37) | R/conda runtime unavailable |
| `a453d4bb1442577b619ff442f811dd6c70dea848` | 2022-08-09 | `biopipen/ns/vcf.py` | 🔖 0.4.6 (#36) | external tool/shell runtime and R/conda runtime unavailable |
| `eac0cd92e0b8ef24b6188f59087ec89705add5b1` | 2022-07-19 | `biopipen/ns/bam.py` | 0.4.5 (#35) | external bioinformatics tool and R/conda runtime unavailable |
| `b185ead3de6056fb726bed963745dc6232aaa67c` | 2022-07-06 | `biopipen/core/defaults.py` | 0.4.4 (#34) | R/conda runtime unavailable |
| `37868ec3f993f0cad546b27ea0906d14d05f95a5` | 2022-07-05 | `biopipen/ns/scrna.py` | 0.4.3 (#33) | R/conda runtime unavailable |
| `6ebc98ccd7ae5edfd5a4378098900a5601f99334` | 2022-06-23 | `biopipen/ns/scrna.py` | 0.4.2 (#32) | R/conda runtime unavailable |
| `e27cf4337848ac62efb943295b460ae895f8d6ec` | 2022-06-21 | `biopipen/ns/bed.py` | 0.4.1 (#31) | external bioinformatics tool runtime and R/conda runtime unavailable |
| `2fde484bc8e1432254ebbf40dd4c9ced94225933` | 2022-06-14 | `biopipen/namespaces/__init__.py` | 0.4.0 (#30) | external bioinformatics tool runtime and R/conda runtime unavailable |
| `42b3c49d20739673e6ac1c4895828a7021c8c6af` | 2022-06-13 | `biopipen/core/testing.py` | 0.3.2 (#29) | R/conda runtime unavailable |
| `2eeaa19abb8eff2a6f0ad984c2976f3ae987d814` | 2022-06-02 | `biopipen/utils/vcf.py` | 0.3.1 (#28) | `tests/property/test_vcf.py::test_vcf_info_flags_roundtrip` |
| `1b69655d9ce0f6da550a5bc6fdd8906f01d4a0e5` | 2022-06-01 | `biopipen/namespaces/scrna.py` | 0.3.0 (#27) | R/conda runtime unavailable |
| `78c5a1f61a79bef7d2340d0ce1f5f0fee9989238` | 2022-05-15 | `biopipen/namespaces/misc.py` | 0.2.1 (#24) | process/script template wiring (rtoml migration); external/R runtime unavailable |
| `3ce8be331837b99b446f3b87d08559aba3080f27` | 2022-05-15 | `biopipen/core/config.py` | 0.2.0 (#23) | `tests/property/test_config_and_process.py::test_config_items_missing_keys_return_none` |
| `4055a62eed8ef4fba0a5f1be430af72a9e22143d` | 2022-04-01 | `biopipen/namespaces/bam.py` | 0.1.9 (#22) | external bioinformatics tool runtime and R/conda runtime unavailable |
| `5a5369d29f4f5b202b8be538b453dc5b1747097d` | 2022-02-08 | `biopipen/namespaces/tcr.py` | 0.1.8 (#21) | R/conda runtime unavailable |
| `9c5d4b4c389a9bb76bcc25a3f7ef4bed37fba480` | 2022-01-27 | `biopipen/namespaces/scrna.py` | 🔖 0.1.7 (#20) | R/conda runtime unavailable |
| `aca7cfe645e8a5d8b54cbbbe47c5d4aa38bc57f4` | 2022-01-13 | `biopipen/namespaces/bcftools.py` | 0.1.6+ (#19) | external bioinformatics tool runtime and R/conda runtime unavailable |
| `5919a1d88e44db817e5799bb497d76c3af51dce3` | 2022-01-12 | `biopipen/namespaces/scrna_metabolic.py` | 0.1.6 (#18) | external bioinformatics tool runtime and R/conda runtime unavailable |
| `ea76d1ff5931e14199cf6066469bc73a41c2a438` | 2022-01-05 | `biopipen/namespaces/bcftools.py` | 0.1.5 (#17) | external bioinformatics tool runtime and R/conda runtime unavailable |
| `47f56722c626dab050a9a4170a142f2347e7894d` | 2021-12-19 | `biopipen/namespaces/scrna.py` | 🔖 0.1.4 (#16) | external bioinformatics tool runtime and R/conda runtime unavailable |
| `9a5289ead8a285bafc6008bbf8b5dd7bd9fd5c66` | 2021-12-01 | `biopipen/namespaces/__init__.py` | 0.1.3 (#14) | external tool/shell runtime and R/conda runtime unavailable |
| `040502e011f947033adaa50b9d37fd5854fddc15` | 2021-11-15 | `biopipen/namespaces/scrna.py` | 0.1.2 (#13) | R/conda runtime unavailable |
| `648d4766e411aa3ce8ad151212113bffe0337ac9` | 2021-11-15 | `biopipen/namespaces/csv.py` | 0.1.1 (#12) | R/conda runtime unavailable |
| `c24d25ebe02cc92cd241d27f80640c1ff48640fa` | 2021-11-08 | `biopipen/namespaces/bam.py` | 0.1.0 (#11) | external bioinformatics tool runtime and R/conda runtime unavailable |

## New bugs discovered

While writing these tests a bug in the current code was found and is documented with a minimal reproducer in `tests/property/NEW_BUGS.md`; library code was not patched here:

- `run_command(..., bufsize=1, stdout="RETURN")` raises AttributeError

## Pre-fix verification (parent run)

Each test's `pre_fix_commit` was checked out in a temporary git worktree, `tests/property/` was copied there, and the test was run with the repository venv (`PYTHONPATH=<worktree>`). "failed" = an assertion failed on pre-fix code; "errored" = collection/import error because a symbol or API used by the test did not exist yet at the pre-fix commit. Raw results: `tests/property/verification.json`.

| test nodeid | pre-fix commit | result at pre-fix | observed |
|---|---|---|---|
| `tests/property/test_filters.py::test_dict_to_cli_args_exclude_and_invariants` | `3346f98446a6ce67d71cdbbb168d6a4a89d7d01d` | failed (assertion) at pre-fix | 1 failed in 1.92s |
| `tests/property/test_filters.py::test_r_sortkeys_default_false_preserves_insertion_order` | `ecdf87446ffc8e1f5e5d5dddf4d81e6332fc3409` | failed (assertion) at pre-fix | E     ?       - |
| `tests/property/test_filters.py::test_r_todot_replaces_dashes_in_all_keys` | `3275d6b75b59d8e85246f1e53cbf9622d99a4d67` | errored at pre-fix | E   ModuleNotFoundError: No module named 'cmdy' |
| `tests/property/test_filters.py::test_r_skip_preserves_outer_key_levels` | `6a06a12991905668f781f3f44a23c12d0505246b` | failed (assertion) at pre-fix | E       # The test always failed when commented parts were varied together. |
| `tests/property/test_vcf.py::test_vcf_info_flags_roundtrip` | `1b69655d9ce0f6da550a5bc6fdd8906f01d4a0e5` | errored at pre-fix | E   ModuleNotFoundError: No module named 'biopipen.utils.vcf' |
| `tests/property/test_vcf.py::test_vcf_sample_format_keys_alignment` | `f7d62c26acf9360b06f1f4a237831dec81e52cd4` | failed (assertion) at pre-fix | E   TypeError: Samples.from_strs() takes 2 positional arguments but 3 were given |
| `tests/property/test_vcf.py::test_vcf_fix_vcffile_gzip_equivalence_and_idempotence` | `4c80e4619807164f458147a25b4f9c8abe7348c9` | failed (assertion) at pre-fix | E       # The test always failed when commented parts were varied together. |
| `tests/property/test_vcf.py::test_vcf_fix_header_appends_all_contigs_and_roundtrips` | `f34cf81a937d931e726b262efb6d58a09456a042` | PASSED at pre-fix (not demonstrated) | passed at the parent of dc7ba312 in 4 attempts: dc7ba312 is a squashed release commit (0.5.0) whose parent already contains the header-append behaviour checked  |
| `tests/property/test_config_and_process.py::test_config_items_missing_keys_return_none` | `4055a62eed8ef4fba0a5f1be430af72a9e22143d` | errored at pre-fix | E   TypeError: Config() takes no arguments |
| `tests/property/test_config_and_process.py::test_require_package_resolves_distribution_names` | `f4ff501f79e56e7b619b24b2f882d5f4532ca662` | errored at pre-fix | E   ModuleNotFoundError: No module named 'yunpath' |
| `tests/property/test_config_and_process.py::test_require_package_python_interpreter` | `efbd7db2f9f77c5c9349731cdb6face26d81d4d6` | errored at pre-fix | E   ModuleNotFoundError: No module named 'yunpath' |
| `tests/property/test_config_and_process.py::test_run_command_inherits_environment` | `1c86982b70e6d063acd577e7b70b84e2b578cd61` | errored at pre-fix | E   ImportError: cannot import name 'require_package' from 'biopipen.utils.misc' (/home/pwwang/github/.opt-run/property/prefix/biopipen-1c86982b70/biopipen/util |
| `tests/property/test_config_and_process.py::test_run_command_bufsize_one_uses_text_streams` | `c28e91f9820dd03ef37991d6fc9c43b6cfe90692` | errored at pre-fix | E   ModuleNotFoundError: No module named 'yunpath' |

Summary: 13 mapped tests; PASSED: 1, errored: 7, failed (assertion): 5.
