from unittest import TestCase, expectedFailure, main

from hypothesis import given, settings, strategies as st

from biopipen.utils.vcf import HeaderContig, HeaderFilter, HeaderGeneral


class TestUtilsVcf(TestCase):

    @given(st.text(alphabet="abc=_", max_size=8))
    @settings(max_examples=100, deadline=None)
    def test_header_general_roundtrip(self, value):
        line = f"##key={value}"
        self.assertEqual(str(HeaderGeneral.from_str(line)), line)

    def test_header_filter_roundtrip(self):
        line = '##FILTER=<ID=q10,Description="Quality below 10">'
        self.assertEqual(str(HeaderFilter.from_str(line)), line)

    @expectedFailure
    def test_header_contig_roundtrip_preserves_extra_attrs(self):
        # HeaderContig.__str__ emits only ID and length (biopipen/utils/vcf.py:
        # 90-91), so extra contig attributes parsed by from_str are silently
        # dropped on round-trip.
        line = "##contig=<ID=chr1,length=100,assembly=hg19>"
        self.assertEqual(str(HeaderContig.from_str(line)), line)


if __name__ == "__main__":
    main(verbosity=2)
