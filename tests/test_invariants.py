import pytest
import shlex
from hypothesis import given, settings, strategies as st

from biopipen.utils.vcf import HeaderGeneral, HeaderContig
from biopipen.core.filters import dict_to_cli_args


@given(st.text(alphabet="abc=_", max_size=8))
@settings(max_examples=100, deadline=None)
def test_header_general_roundtrip(value):
    line = f"##key={value}"
    obj = HeaderGeneral.from_str(line)
    assert str(obj) == line


def test_header_filter_roundtrip():
    line = '##FILTER=<ID=q10,Description="Quality below 10">'
    from biopipen.utils.vcf import HeaderFilter
    assert str(HeaderFilter.from_str(line)) == line


def test_dict_to_cli_args_rejects_bad_sep_dup_key():
    with pytest.raises(ValueError):
        dict_to_cli_args({"a": [1, 2]}, sep=None, dup_key=False)
    with pytest.raises(ValueError):
        dict_to_cli_args({"a": [1, 2]}, sep="=", dup_key=False)


@given(st.dictionaries(st.text(alphabet="abc", min_size=1, max_size=2),
                       st.one_of(st.integers(-50, 50), st.text(alphabet="abc", max_size=4), st.lists(st.text(alphabet="abc", max_size=4), max_size=3)),
                       max_size=4))
@settings(max_examples=100, deadline=None)
def test_dict_to_cli_args_join_roundtrip(dic):
    toks = dict_to_cli_args(dic, join=False)
    joined = dict_to_cli_args(dic, join=True)
    assert shlex.split(joined) == toks


@pytest.mark.xfail(strict=True, reason=(
    "HeaderContig.__str__ emits only ID and length (biopipen/utils/vcf.py:"
    "90-91), so extra contig attributes parsed by from_str are silently "
    "dropped on round-trip."
))
def test_header_contig_roundtrip_preserves_extra_attrs():
    line = "##contig=<ID=chr1,length=100,assembly=hg19>"
    assert str(HeaderContig.from_str(line)) == line
