"""Property tests for config provenance and package helpers."""
import importlib.metadata as md
import importlib.util
import json
import os
import sys

import pytest
from hypothesis import (
    HealthCheck,
    assume,
    given,
    settings,
    strategies as st,
)

from biopipen.core.config import ConfigItems
from biopipen.utils.misc import require_package, run_command


def _installed_distribution_names():
    names = []
    for dist in md.distributions():
        name = dist.metadata.get("Name") if dist.metadata else None
        if name and name not in names:
            names.append(name)
    return sorted(names)


_DIST_NAMES = _installed_distribution_names()


def _module_importable(dist_name):
    modname = dist_name.replace("-", "_")
    try:
        return importlib.util.find_spec(modname) is not None
    except (ImportError, ModuleNotFoundError, ValueError):
        return False


_NON_IMPORTABLE = [n for n in _DIST_NAMES if not _module_importable(n)]


@settings(max_examples=50, deadline=None, database=None)
@given(
    pairs=st.lists(
        st.tuples(
            st.from_regex(r"[a-zA-Z][a-zA-Z0-9]{0,4}", fullmatch=True),
            st.one_of(
                st.none(),
                st.integers(-5, 5),
                st.text(alphabet="ab-_é", max_size=5),
            ),
        ),
        max_size=6,
        unique_by=lambda kv: kv[0],
    ),
    missing=st.lists(
        st.text(alphabet="abcXYZ01_-é", min_size=1, max_size=5),
        min_size=1,
        max_size=4,
    ),
)
def test_config_items_missing_keys_return_none(pairs, missing):
    mapping = dict(pairs)
    cfg = ConfigItems(mapping)
    for key, val in mapping.items():
        assert cfg[key] == val
        assert cfg.get(key) == val
        if key.isidentifier() and not hasattr(type(cfg), key):
            assert getattr(cfg, key) == val

    for key in missing:
        assume(key not in mapping)
        assume(key.isidentifier() is False or not hasattr(type(cfg), key))
        assert cfg[key] is None
        if key.isidentifier():
            assert getattr(cfg, key) is None

    # Reading missing keys must not insert them into the mapping.
    assert dict(cfg) == mapping


def test_require_package_resolves_distribution_names():
    assert _NON_IMPORTABLE, "expected at least one distribution name without module"
    for name in _NON_IMPORTABLE:
        require_package(name)
        require_package(name, f"=={md.version(name)}")


@settings(
    max_examples=3,
    deadline=None,
    database=None,
    suppress_health_check=[HealthCheck.function_scoped_fixture],
)
@given(
    bad_pkg=st.text(alphabet="abcxyz012_-", min_size=8, max_size=16).filter(
        lambda s: s not in _DIST_NAMES
    )
)
def test_require_package_python_interpreter(bad_pkg, tmp_path):
    # Works with an explicit interpreter and uses distribution metadata rather
    # than an importable module name.
    require_package("PyYAML", python=sys.executable)
    require_package(
        "PyYAML", f"=={md.version('PyYAML')}", python=sys.executable
    )

    with pytest.raises(ImportError):
        require_package(bad_pkg, python=sys.executable)

    missing_python = str(tmp_path / "no-such-python-interpreter")
    with pytest.raises(ImportError):
        require_package("PyYAML", python=missing_python)


_ENV_KEY = st.from_regex(r"[A-Za-z_][A-Za-z0-9_]{1,8}", fullmatch=True)


@settings(max_examples=15, deadline=None, database=None)
@given(
    key=_ENV_KEY,
    val=st.text(alphabet="abcXYZ 012_-é", max_size=20),
)
def test_run_command_inherits_environment(key, val):
    inherited_key = next(
        k for k in ("HOME", "USER", "LOGNAME", "PATH") if k in os.environ
    )
    assume(key != inherited_key)

    env = {key: val}
    snapshot = dict(env)
    code = (
        "import json, os; "
        f"print(json.dumps([os.environ.get({key!r}), "
        f"os.environ.get({inherited_key!r})]))"
    )
    out = run_command(
        [sys.executable, "-c", code],
        env=env,
        stdout="RETURN",
        print_command=False,
    )
    import json

    custom, inherited = json.loads(out)
    assert custom == val
    assert inherited == os.environ[inherited_key]
    assert env == snapshot


@settings(max_examples=10, deadline=None, database=None)
@given(text=st.text(alphabet="abcXYZ 012_-", max_size=30))
def test_run_command_bufsize_one_uses_text_streams(text):
    code = f"import sys; sys.stdout.write({text!r})"
    proc = run_command(
        [sys.executable, "-c", code],
        bufsize=1,
        stdout=True,
        wait=True,
        print_command=False,
    )
    try:
        output = proc.stdout.read()
    finally:
        proc.stdout.close()
    assert isinstance(output, str)
    assert output == text
