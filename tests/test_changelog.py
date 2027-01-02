"""CHANGELOG.md has all versions with real dates, says if results have to be calculated again, and has no dead links."""

import datetime
import os
import re

import pytest

import phaseshifts
from phaseshifts.bvh.run import CHARGED_ATOMS

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CHANGELOG = os.path.join(ROOT, "CHANGELOG.md")
REPOSITORY = "https://github.com/Liam-Deacon/phaseshifts"
PAGES = "https://liam-deacon.github.io/phaseshifts/"
GUIDE = os.path.join(ROOT, "core", "docs")  # the pages below library/. The source archive does not have them
OLD_VERSIONS = ["0.1.9", "0.1.8", "0.1.7"] + ["0.1.%i-dev" % number for number in range(5, -1, -1)]


@pytest.fixture(scope="module")
def text():
    if not os.path.isfile(CHANGELOG):
        pytest.skip("this test needs the repository or the source archive")
    with open(CHANGELOG, encoding="utf-8") as handle:
        return handle.read()


def check_versions(text):
    """Only the newest two versions may have no date. The link of each version starts at the one before it."""
    sections = re.findall(r"^## \[([^\]]+)\](.*?)(?=^## |^\[)", text, re.MULTILINE | re.DOTALL)
    links = dict(re.findall(r"^\[([^\]]+)\]: (\S+)$", text, re.MULTILINE))
    versions = [version for version, _ in sections if version != "Unreleased"]
    assert versions[0] == phaseshifts.__version__.split(".dev")[0], "the newest version must be the first"
    assert versions[-1] == "1.0.0", "an old version is missing"

    released = True
    # only a released version has a tag
    tagged = next(v for v, s in sections if v != "Unreleased" and s.split("\n")[0] != " - not released yet")
    for version, section in sections:
        if version == "Unreleased":
            assert version == sections[0][0] and links[version] == "%s/compare/v%s...HEAD" % (REPOSITORY, tagged)
            continue
        heading = section.split("\n")[0]
        if heading == " - not released yet":
            assert version in versions[:2], "only the newest two versions can be without a date"
            assert version == versions[0] or not released, "a newer version has a date"
            released = False
        else:
            released = True
            assert re.match(r" - \d{4}-\d\d-\d\d$", heading), "%s has no date" % version
            day = datetime.datetime.strptime(heading, " - %Y-%m-%d").date()
            assert datetime.date(2026, 12, 27) <= day <= datetime.date.today() + datetime.timedelta(days=1), version
        assert "**Do I have to calculate again?**" in section, version
        assert "### Breaking changes" in section, version
        before = dict(zip(versions, versions[1:])).get(version)
        link = "compare/v%s...%s" % (before, "v" + version if released else "HEAD") if before else "releases/tag/v1.0.0"
        assert links[version] == "%s/%s" % (REPOSITORY, link), "a version is missing, or this link is wrong"


def check_old_versions(text):
    rows = re.findall(r"^\| (0\.1\.\S+) +\| (\d+)(st|nd|rd|th) (\w+ \d{4}) +\|", text, re.MULTILINE)
    assert [row[0] for row in rows] == OLD_VERSIONS
    days = [datetime.datetime.strptime("%s %s" % (row[1], row[3]), "%d %B %Y") for row in rows]
    assert days == sorted(days, reverse=True)


def check_links(text):
    """No link inside of the repository or to a page of its documentation is dead. This needs no network."""
    definitions = dict(re.findall(r"^\[([^\]]+)\]: (\S+)$", text, re.MULTILINE))
    assert set(re.findall(r"\]\[([^\]]+)\]", text)) <= set(definitions), "a link has no address"
    titles = re.findall(r"^#+ (.*)$", text, re.MULTILINE)
    anchors = {re.sub(r"[^\w -]", "", title.lower()).replace(" ", "-") for title in titles}
    for link in re.findall(r"\]\(([^)]+)\)", text) + list(definitions.values()):
        address, _, anchor = link.partition("#")
        if not address:
            assert anchor in anchors, link
        elif address.startswith(PAGES + "library/"):
            page = os.path.join(GUIDE, re.sub(r"\.html$", ".rst", address[len(PAGES + "library/") :]) or "index.rst")
            assert not os.path.isdir(GUIDE) or os.path.isfile(page), link
        elif address.startswith(PAGES):
            page = os.path.join(ROOT, "docs", re.sub(r"\.html$", ".rst", address[len(PAGES) :]))
            assert os.path.isfile(page), link
            assert not anchor or anchor in anchors_of_page(page), link
        elif not address.startswith("https://"):
            assert os.path.exists(os.path.join(ROOT, address)), link


def anchors_of_page(page):
    """Return the names which Sphinx gives to the sections and labels of a page."""
    with open(page, encoding="utf-8") as handle:
        source = handle.read()
    names = re.findall(r"^\.\. _([^:]+):$", source, re.MULTILINE)
    names += re.findall(r"^(\S.*)\n(?:=+|-+|\*+)$", source, re.MULTILINE)
    return {re.sub("[^a-z0-9]+", "-", name.lower()).strip("-") for name in names}


def test_versions(text):
    check_versions(text)
    check_old_versions(text)


def test_links(text):
    if not os.path.isdir(os.path.join(ROOT, "docs")):
        pytest.skip("this test needs the documentation")
    check_links(text)
    assert CHARGED_ATOMS in text, "the warning about charges has another link"


@pytest.mark.parametrize(
    "pattern, new",
    [
        (r"(?s)^## \[1\.0\.0\].*?(?=^## )", ""),
        (r"(?s)^## \[1\.0\.1\].*?(?=^## )", ""),
        (r"(?<=^## \[1\.0\.1\] - ).*", "2026-02-30"),
        (r"(?<=^## \[1\.0\.1\] - ).*", "2015-01-01"),
        (r"(?<=^## \[1\.0\.1\] - ).*", "not released yet"),
        (r"^\| 0\.1\.4-dev .*\n", ""),
        (r"28th July 2025", "31st June 2025"),
        (r"\(#versions-before-1\)", "(#no-section)"),
        (r"changes_in_version_1\.html$", "no_page.html"),
        (r"#old-densities-and-potentials$", "#no-section"),
        (r"^\[faults\]: .*\n", ""),
        (r"library/try\.html$", "library/no_page.html"),
        # 2.0.0 is not released, so it has no tag to compare with
        (r"(?<=^\[Unreleased\]: )\S+$", REPOSITORY + "/compare/v2.0.0...HEAD"),
    ],
)
def test_the_checks_find_a_fault(text, pattern, new):
    if pattern.startswith("library/") and not os.path.isdir(GUIDE):
        pytest.skip("this test needs the guide of the library")
    changed, number = re.subn(pattern, new, text, count=1, flags=re.MULTILINE)
    assert number == 1
    with pytest.raises((AssertionError, KeyError, ValueError)):
        check_versions(changed)
        check_old_versions(changed)
        check_links(changed)
