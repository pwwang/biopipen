# Property tests for biopipen

Property tests encode general invariants restored by historical biopipen fixes:
CLI argument rendering, R ordering/todot/skip conversion, VCF INFO/sample round-trips
and gzip equivalence, header appends, config missing keys, package distribution
resolution, interpreter validation, and command environment/text streams.
Run from the repository root:

    /home/pwwang/github/biopipen/.venv/bin/python -m pytest tests/property -p no:cacheprovider -o addopts="" -q

Offline and deterministic via pytest + hypothesis; settings are max_examples
50 (20/15/10/3 for subprocess/tmp-file tests), deadline=None, database=None.
Temporary files are created only under pytest's tmp_path.
