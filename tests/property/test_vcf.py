"""Property tests for biopipen VCF model and VcfFix utilities."""
import gzip

from hypothesis import HealthCheck, given, settings, strategies as st

from biopipen.utils.vcf import (
    Fields,
    Format,
    HeaderContig,
    Info,
    Samples,
    Variant,
)
from biopipen.scripts.vcf.VcfFix_utils import (
    fix_vcffile,
    line_to_obj,
)

SETTINGS = settings(max_examples=50, deadline=None, database=None)

_INFO_KEY = st.text(alphabet="ABCDEFG_012", min_size=1, max_size=5)
_INFO_VAL = st.text(alphabet="abcXYZ012.:,", min_size=1, max_size=6)


@st.composite
def _info_items(draw):
    keys = draw(st.lists(_INFO_KEY, min_size=1, max_size=5, unique=True))
    items = []
    for key in keys:
        if draw(st.booleans()):
            items.append((key, True))
        else:
            items.append((key, draw(_INFO_VAL)))
    return items


@SETTINGS
@given(items=_info_items())
def test_vcf_info_flags_roundtrip(items):
    dic = dict(items)
    info_str = ";".join(k if v is True else f"{k}={v}" for k, v in items)

    info = Info.from_str(info_str)
    assert dict(info) == dic
    parts = str(info).split(";")
    for key, val in items:
        if val is True:
            assert info[key] is True
            assert key in parts
            assert all(
                part.split("=", 1)[0] != key for part in parts if "=" in part
            )
    assert str(info) == info_str
    assert Info.from_str(str(info)) == info

    # Flags survive inside a row-level variant round trip.
    line = f"chr1\t10\trs1\tA\tC\t50\tPASS\t{info_str}\tGT\t0/1"
    variant = Variant.from_str(line)
    assert variant.info == info
    assert str(variant) == line

    # Explicit False values are omitted rather than rendered as "KEY=None".
    info3 = Info(dic)
    info3["__OFF__"] = False
    assert "__OFF__" not in str(info3)
    assert Info.from_str(str(info3)) == info


@SETTINGS
@given(
    fmt_keys=st.lists(
        st.text(alphabet="ABCxyz_012", min_size=1, max_size=5),
        min_size=1,
        max_size=4,
        unique=True,
    ),
    rows=st.lists(
        st.lists(
            st.text(alphabet="abc012/._", min_size=0, max_size=4),
            min_size=1,
            max_size=5,
        ),
        min_size=1,
        max_size=3,
    ),
)
def test_vcf_sample_format_keys_alignment(fmt_keys, rows):
    values = [
        (row + [""] * len(fmt_keys))[: len(fmt_keys)]
        for row in rows
    ]
    fmt = Format.from_str(":".join(fmt_keys))
    sample_strs = [":".join(row) for row in values]

    samples = Samples.from_strs(sample_strs, fmt)
    assert samples.format is fmt
    assert str(samples) == "\t".join(sample_strs)
    for sample, row in zip(samples, values):
        assert sample.format is fmt
        for key, val in zip(fmt_keys, row):
            assert sample[key] == val
        assert str(sample) == ":".join(row)

    parsed = Samples.from_str("\t".join(sample_strs), fmt)
    assert [dict(s) for s in parsed] == [
        dict(zip(fmt_keys, row)) for row in values
    ]
    assert str(parsed) == str(samples)


VCF_TEXT = (
    "##fileformat=VCFv4.2\n"
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    "chr1\t10\trs1\tA\tC\t50\tPASS\tDP=10\tGT\t0/1\n"
    "chr1\t20\trs2\tG\tT\t60\tPASS\tDP=20\tGT\t1/1\n"
)


@settings(
    max_examples=20,
    deadline=None,
    database=None,
    suppress_health_check=[HealthCheck.function_scoped_fixture],
)
@given(
    target_id=st.sampled_from(["rs1", "rs2"]),
    new_dp=st.integers(0, 999),
)
def test_vcf_fix_vcffile_gzip_equivalence_and_idempotence(
    tmp_path, target_id, new_dp
):
    plain = tmp_path / "input.vcf"
    zipped = tmp_path / "input.vcf.gz"
    plain.write_text(VCF_TEXT)
    with gzip.open(zipped, "wt") as fout:
        fout.write(VCF_TEXT)

    def set_dp(variant):
        variant.info["DP"] = str(new_dp)
        return variant

    fixes = [{"kind": "variant", "id": target_id, "fix": set_dp}]
    out_plain = tmp_path / "out_plain.vcf"
    out_gz = tmp_path / "out_gz.vcf"
    fix_vcffile(plain, out_plain, fixes)
    fix_vcffile(zipped, out_gz, fixes)

    assert out_plain.read_text() == out_gz.read_text()
    assert plain.read_text() == VCF_TEXT

    result = out_plain.read_text()
    rows = [line for line in result.splitlines() if not line.startswith("#")]
    assert len(rows) == 2
    for row in rows:
        v = Variant.from_str(row)
        expected_dp = str(new_dp) if v.id == target_id else (
            "10" if v.id == "rs1" else "20"
        )
        assert v.info["DP"] == expected_dp
        assert v.info["DP"] != "None"

    # Re-applying the same fix is idempotent.
    again = tmp_path / "out_again.vcf"
    fix_vcffile(out_plain, again, fixes)
    assert again.read_text() == result


@settings(
    max_examples=50,
    deadline=None,
    database=None,
    suppress_health_check=[HealthCheck.function_scoped_fixture],
)
@given(
    contigs=st.lists(
        st.tuples(
            st.text(alphabet="chrXYZ012_", min_size=1, max_size=5),
            st.integers(1, 10**6),
        ),
        min_size=2,
        max_size=5,
        unique_by=lambda pair: pair[0],
    )
)
def test_vcf_fix_header_appends_all_contigs_and_roundtrips(tmp_path, contigs):
    vcf_text = (
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr1\t1\t.\tA\tT\t.\tPASS\tDP=5\tGT\t0/1\n"
    )
    infile = tmp_path / "in.vcf"
    outfile = tmp_path / "out.vcf"
    infile.write_text(vcf_text)

    fixes = [
        {
            "append": True,
            "kind": "contig",
            "fix": (
                lambda _, cid=cid, length=length: (
                    f"##contig=<ID={cid},length={length}>"
                )
            ),
        }
        for cid, length in contigs
    ]
    fix_vcffile(infile, outfile, fixes)
    lines = outfile.read_text().splitlines()

    contig_lines = [
        f"##contig=<ID={cid},length={length}>"
        for cid, length in contigs
    ]
    for contig_line in contig_lines:
        assert lines.count(contig_line) == 1
    positions = [lines.index(line) for line in contig_lines]
    assert positions == sorted(positions)
    assert positions == contiguous(positions)

    fields_idx = next(i for i, l in enumerate(lines) if l.startswith("#CHROM"))
    assert max(positions) < fields_idx

    # Canonical line classification and serialization round trip.
    for line in lines:
        obj = line_to_obj(line)
        assert str(obj) == line
        if line.startswith("##contig"):
            assert isinstance(obj, HeaderContig)
    fields = line_to_obj(next(l for l in lines if l.startswith("#CHROM")))
    assert isinstance(fields, Fields)
    assert str(fields) == next(
        l for l in lines if l.startswith("#CHROM")
    )


def contiguous(positions):
    return list(range(positions[0], positions[0] + len(positions)))
