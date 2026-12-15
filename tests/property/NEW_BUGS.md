# New bug found in current code

## `run_command(..., bufsize=1, stdout="RETURN")` raises AttributeError

Minimal reproducer:

```python
from biopipen.utils.misc import run_command

out = run_command(
    ["printf", "hello\n"],
    bufsize=1,
    stdout="RETURN",
    print_command=False,
)
print(repr(out))
```

Expected: `'hello\n'` (the captured stdout decoded as text, matching
`stdout="RETURN"` behavior without `bufsize=1`).

Actual: `AttributeError: 'str' object has no attribute 'decode'` at
`biopipen/utils/misc.py:249`.

Cause: since `bufsize=1` now sets `universal_newlines=True`
(`biopipen/utils/misc.py:210-211`), `Popen` opens the stdout pipe in text mode,
so `p.stdout.read()` already returns `str`; the `return_stdout` branch then
unconditionally calls `.decode()` on it.
