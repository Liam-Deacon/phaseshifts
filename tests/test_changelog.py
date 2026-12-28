"""The version of the package has a section in CHANGELOG.md, with the answer if results have to be calculated again."""

import os
import re

import pytest

import phaseshifts

CHANGELOG = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "CHANGELOG.md")


def test_this_version_has_a_section():
    if not os.path.isfile(CHANGELOG):
        pytest.skip("this test needs the repository or the source archive")
    with open(CHANGELOG, encoding="utf-8") as handle:
        text = handle.read()
    sections = dict(re.findall(r"^## \[([^\]]+)\](.*?)(?=^## |^\[)", text, re.MULTILINE | re.DOTALL))

    assert list(sections)[:2] == ["Unreleased", phaseshifts.__version__], "the newest version must be the first"
    for version, section in list(sections.items())[1:]:
        assert re.match(r" - \d{4}-\d\d-\d\d\n", section), "%s has no date" % version
        assert "**Do I have to calculate again?**" in section, version
        assert "### Breaking changes" in section, version
        assert re.search(r"^\[%s\]: https://" % re.escape(version), text, re.MULTILINE), "%s has no link" % version
