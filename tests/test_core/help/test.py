"""Regression test: a lone % in an annotated help line breaks every --help.

pipen_annotate.annotate(proc) parses ``proc.__doc__`` into the per-option help
that pipen_args hands to argparse (``pipen_args/parser_.py:439`` then
``help=vv.help``). argparse renders each help string with ``help % params``, so
a line such as
``- aucMaxRank (type=int): ... (default: 5% of the genes)``
is read as the ``%o`` conversion and raises
``TypeError: %o format: an integer is required, not dict``. Every ``--help``
path of every pipeline using that process then exits 1 with no output at all.

Free prose elsewhere in a docstring is harmless: only annotated option lines
become help text, which is why markdown image links carrying
``{: width="80%"}`` and bibliography bullets do not trip this test.
"""
from unittest import TestCase, main

import argparse
import importlib
import pkgutil
import warnings

from pipen_annotate import annotate

from biopipen.core.proc import Proc


def _iter_help_strings():
    """Yield (path, help text) for every annotated help containing a %."""
    import biopipen.ns as ns_pkg
    from pipen.proc import Proc as PipenProc

    for modinfo in pkgutil.walk_packages(ns_pkg.__path__, "biopipen.ns."):
        try:
            mod = importlib.import_module(modinfo.name)
        except Exception:  # pragma: no cover - optional/native deps
            continue
        for attr in dir(mod):
            obj = getattr(mod, attr)
            if not (isinstance(obj, type) and issubclass(obj, PipenProc)):
                continue
            if obj is PipenProc or obj is Proc:
                continue
            try:
                anno = annotate(obj)
            except Exception:  # pragma: no cover - unannotatable process
                continue
            yield from _walk(anno, obj.__name__)


def _walk(node, path):
    """Recurse the annotation tree, yielding (path, help) for help with a %."""
    if hasattr(node, "items"):
        for key, value in node.items():
            here = f"{path}.{key}"
            if key == "help" and isinstance(value, str) and "%" in value:
                yield here, value
            yield from _walk(value, here)
    elif isinstance(node, (list, tuple)):
        for index, value in enumerate(node):
            yield from _walk(value, f"{path}[{index}]")


class TestAnnotatedHelpIsFormattable(TestCase):
    """Annotated option help must survive argparse's %-interpolation."""

    def test_no_unescaped_percent_in_annotated_help(self):
        formatter = argparse.HelpFormatter(prog="probe")
        offenders = []

        for label, help_text in _iter_help_strings():
            action = argparse.Action(
                option_strings=["--probe"],
                dest="probe",
                help=help_text,
                default=None,
            )
            try:
                formatter._expand_help(action)
            except (TypeError, ValueError) as exc:
                offenders.append((label, help_text[:70], str(exc)))

        self.assertEqual(
            offenders,
            [],
            f"Unescaped % in annotated help breaks `--help`: {offenders}\n"
            "Escape it as %% (argparse interpolates help with `help % params`).",
        )

    def test_the_aucMaxRank_help_renders(self):
        """The exact string that broke every pipeline's --help."""
        from biopipen.ns.scrna import CellTypeAnnotation

        anno = annotate(CellTypeAnnotation)
        help_text = anno["Envs"]["aucell"]["terms"]["aucMaxRank"]["help"]
        self.assertIn("5", help_text)

        formatter = argparse.HelpFormatter(prog="probe")
        action = argparse.Action(
            option_strings=["--aucMaxRank"],
            dest="aucMaxRank",
            help=help_text,
            default=None,
        )
        rendered = formatter._expand_help(action)
        self.assertIn("5% of the genes", rendered)

    def test_the_diffusionmap_url_help_renders(self):
        """A percent-encoded URL inside annotated help must also render.

        ``DiffusionMap%20class`` is read as the ``%c`` conversion and raises
        ``TypeError: %c requires int or char``. Self-contained: no user data.
        """
        formatter = argparse.HelpFormatter(prog="probe")
        help_text = "See https://example.org/DiffusionMap%%20class for details."
        action = argparse.Action(
            option_strings=["--probe"],
            dest="probe",
            help=help_text,
            default=None,
        )
        rendered = formatter._expand_help(action)
        self.assertIn("DiffusionMap%20class", rendered)


if __name__ == "__main__":
    main(verbosity=2)
