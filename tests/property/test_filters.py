"""Property tests for biopipen.core.filters."""
import re
import shlex

import pytest
from hypothesis import assume, given, settings, strategies as st

from biopipen.core.filters import dict_to_cli_args, r

SETTINGS = settings(max_examples=50, deadline=None, database=None)


@SETTINGS
@given(
    items=st.lists(
        st.tuples(
            st.text(alphabet="ab_-é", min_size=0, max_size=5),
            st.one_of(
                st.none(),
                st.booleans(),
                st.integers(-5, 5),
                st.text(alphabet="abZ09 -_é", max_size=4),
                st.lists(st.integers(-3, 3), max_size=3),
            ),
        ),
        max_size=6,
        unique_by=lambda kv: kv[0],
    ),
    exclude=st.lists(st.text(alphabet="ab_-é", min_size=0, max_size=5), max_size=4),
    dashify=st.booleans(),
    prefix=st.sampled_from([None, "--", "-", ""]),
    dup_key=st.booleans(),
    sep=st.sampled_from([None, "=", " "]),
)
def test_dict_to_cli_args_exclude_and_invariants(
    items, exclude, dashify, prefix, dup_key, sep
):
    dic = dict(items)
    snapshot = {
        k: (list(v) if isinstance(v, list) else v) for k, v in dic.items()
    }
    kws = dict(
        exclude=exclude,
        dashify=dashify,
        prefix=prefix,
        sep=sep,
        dup_key=dup_key,
        start_key="@@START@@",
        end_key="@@END@@",
    )
    if sep in (None, "=") and not dup_key:
        with pytest.raises(ValueError):
            dict_to_cli_args(dic, **kws)
        return

    out = dict_to_cli_args(dic, **kws)
    assert isinstance(out, list)
    assert dic == snapshot  # input mapping is never mutated
    assert all(isinstance(tok, str) for tok in out)

    def pref(key):
        nk = key.replace("_", "-") if dashify else key
        p = prefix if prefix is not None else ("--" if len(key) > 1 else "-")
        return f"{p}{nk}"

    for key, val in dic.items():
        if key in exclude or val is None or val is False:
            continue
        effective_sep = (
            ("=" if len(key) > 1 else " ") if sep is None else sep
        )
        if val is True:
            assert pref(key) in out
        elif isinstance(val, list):
            for item in val:
                if effective_sep == " ":
                    assert str(item) in out
                else:
                    assert f"{pref(key)}{effective_sep}{item}" in out
        elif effective_sep == " ":
            idx = out.index(pref(key))
            assert out[idx + 1] == str(val)
        else:
            assert f"{pref(key)}{effective_sep}{val}" in out

    # Excluded keys do not leak into the output unless another kept key maps to
    # the same rendered prefix (possible when dashify collapses '_' and '-').
    kept_prefs = {
        pref(k)
        for k, v in dic.items()
        if k not in exclude and v is not None and v is not False
    }
    for key in set(exclude) & set(dic):
        if dic[key] is not None and dic[key] is not False:
            if pref(key) not in kept_prefs:
                assert pref(key) not in out

    joined = dict_to_cli_args(dic, join=True, **kws)
    assert isinstance(joined, str)
    assert shlex.split(joined) == out


@st.composite
def _dict_tree(draw, depth=0):
    n = draw(st.integers(1, 2))
    key_st = st.text(alphabet="abc-", min_size=1, max_size=4).filter(
        lambda s: "-" in s
    )
    keys = draw(st.lists(key_st, min_size=n, max_size=n, unique=True))
    out = {}
    for key in keys:
        if depth < 2 and draw(st.booleans()):
            out[key] = draw(_dict_tree(depth + 1))
        else:
            out[key] = draw(st.integers(0, 9))
    return out


def _count_dict_keys(d):
    if not isinstance(d, dict):
        return 0
    return len(d) + sum(_count_dict_keys(v) for v in d.values())


@SETTINGS
@given(tree=_dict_tree())
def test_r_todot_replaces_dashes_in_all_keys(tree):
    out = r(tree, todot="-")
    assert out == r(tree, todot="-", skip=0)
    found = re.findall(r"`([^`]*)`=", out)
    assert len(found) == _count_dict_keys(tree)
    assert all("-" not in key for key in found)
    assert all("." in key or key.isalnum() for key in found)


@SETTINGS
@given(
    k0=st.text(alphabet="ab-", min_size=1, max_size=4).filter(lambda s: "-" in s),
    k1=st.text(alphabet="ab-", min_size=1, max_size=4).filter(lambda s: "-" in s),
    k2=st.text(alphabet="ab-", min_size=1, max_size=4).filter(lambda s: "-" in s),
    skip=st.integers(0, 3),
)
def test_r_skip_preserves_outer_key_levels(k0, k1, k2, skip):
    keys = [k0, k1, k2]
    obj = {keys[2]: 1}
    obj = {keys[1]: obj}
    obj = {keys[0]: obj}
    out = r(obj, todot="-", skip=skip)
    found = re.findall(r"`([^`]*)`=", out)
    expected = [
        key.replace("-", ".") if level >= skip else key
        for level, key in enumerate(keys)
    ]
    assert found == expected


@SETTINGS
@given(
    items=st.lists(
        st.tuples(
            st.text(alphabet="abcXYZ01_-", min_size=1, max_size=4),
            st.one_of(
                st.none(),
                st.booleans(),
                st.integers(-3, 3),
                st.text(alphabet="ab- ", max_size=3),
                st.lists(st.integers(-2, 2), max_size=2),
            ),
        ),
        min_size=2,
        max_size=5,
        unique_by=lambda kv: kv[0],
    )
)
def test_r_sortkeys_default_false_preserves_insertion_order(items):
    dic = dict(items)
    assume(list(dic.keys()) != sorted(dic.keys()))
    default = r(dic)
    explicit_false = r(dic, sortkeys=False)
    assert default == explicit_false
    assert re.findall(r"`([^`]*)`=", default) == list(dic)
    sorted_out = r(dic, sortkeys=True)
    assert re.findall(r"`([^`]*)`=", sorted_out) == sorted(dic)
    assert sorted_out != default
