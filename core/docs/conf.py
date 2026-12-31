"""Build against the installed extension, including its compiled docstrings."""

import os
import tomllib
from hashlib import sha256
from importlib.metadata import version as installed_version
from pathlib import Path

from packaging.version import Version

project = "phaseshifts-core"
copyright = "2026 Liam Deacon"
root = Path(__file__).resolve().parent.parent
release = tomllib.loads((root / "Cargo.toml").read_text())["package"]["version"]
if Version(installed_version(project)) != Version(release):
    raise RuntimeError("Rebuild the Python wheel from this checkout.")

extensions = ["sphinx.ext.autodoc", "sphinx.ext.doctest", "numpydoc", "myst_nb"]
exclude_patterns = ["release.md", "examples/channel_audit/README.md"]  # not pages of the guide
html_theme = "furo"
html_title = f"{project} {release}"
html_static_path = ["_static"]
html_css_files = ["guide.css"]
html_extra_path = ["../target/doc"]
html_theme_options = {
    "light_css_variables": {"color-brand-primary": "#086153", "color-brand-content": "#00665d"},
    "dark_css_variables": {"color-brand-primary": "#83e4cc", "color-brand-content": "#83e4cc"},
}
autodoc_member_order = "bysource"
numpydoc_show_class_members = False  # autodoc :members: already renders each signature
numpydoc_validation_checks = {
    "all",
    "GL01", "GL02",  # PyO3 generates strings from Rust comments without Python quotes.
    "ES01", "SA01",  # Short accessors need neither an extended summary nor a See Also list.
    "EX01",  # Result fields share the examples of their producing function.
}
nb_execution_mode = "force"
nb_execution_raise_on_error = True
nb_execution_timeout = 60
linkcheck_workers = 1
html_math_renderer = "mathml"


def setup(app):
    from numpydoc.docscrape import NumpyDocString
    from sphinx.errors import ExtensionError
    import phaseshifts_core as ps

    for name in ps.__all__:
        obj = getattr(ps, name)
        if isinstance(obj, type):
            continue
        doc = NumpyDocString(obj.__doc__)
        for part in ("Parameters", "Returns", "Raises", "Notes", "References", "Examples"):
            if not doc[part]:
                raise ExtensionError(f"{name} needs a {part} section")

    wasm = root / "docs/_static/solver/core.wasm"
    if wasm.is_file():
        app.tags.add("solver")

    def calculator(app, pagename, templatename, context, doctree):
        if pagename == "try" and app.tags.has("solver"):
            identity = {"data-version": release, "data-wasm": sha256(wasm.read_bytes()).hexdigest(),
                        "data-commit": os.environ.get("GITHUB_SHA", "")}
            app.add_js_file("calculator.js", type="module", **identity)

    app.connect("html-page-context", calculator)

    # The HTML build executes notebooks. Other builders only read their text.
    def select_builder(app):
        if app.builder.format != "html":
            app.config.nb_execution_mode = "off"

    app.connect("builder-inited", select_builder, priority=100)

    # Markdown files outside docs/ are downloads. Keep ordinary links on GitHub.
    def reference_links(app, docname, source):
        if docname.startswith("notebooks/"):
            source[0] = source[0].replace("](../docs/", "](../")
        if docname == "details":
            source[0] = source[0].replace("](../", "](path:../")

    app.connect("source-read", reference_links)

    # Render accessible, offline equations with the converter bundled in Docutils.
    from docutils import nodes
    from docutils.utils.math.latex2mathml import tex2mathml

    def equation(translator, node):
        block = isinstance(node, nodes.math_block)
        if block:
            translator.body.append('<div class="formula">')
            if node.get("number"):
                translator.body.append(f'<span class="eqno">({node["number"]})</span>')
        translator.body.append(tex2mathml(node.astext(), as_block=block))
        if block:
            translator.body.append("</div>")
        raise nodes.SkipNode

    app.add_html_math_renderer("mathml", (equation, None), (equation, None))

    # Linkcheck resolves relative links from docs/, before html_extra_path is copied.
    def check_target(app, uri):
        # These publishers return 403 to automated readers. Check the registered
        # DOI with Crossref instead. Readers still follow the original DOI.
        if uri.startswith(("https://doi.org/10.1103/", "https://doi.org/10.1139/", "https://doi.org/10.1002/")):
            return uri.replace("https://doi.org/", "https://api.crossref.org/works/")
        if uri == "phaseshifts_core/index.html":
            return f"../target/doc/{uri}"

    app.connect("linkcheck-process-uri", check_target)

# Run the menu calculations at build time. No kernel or widget service on the site.
os.environ["PHASESHIFTS_STATIC"] = "1"
html_js_files = [("lessons.js", {"defer": "defer"})]
nb_output_stderr = "error"
myst_heading_anchors = 3
