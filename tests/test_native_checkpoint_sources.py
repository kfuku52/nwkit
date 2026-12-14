"""Only presentation-only sources may be omitted from native fit identities."""

import ast
from pathlib import Path

import pytest

import nwkit.shift_native_provenance as provenance
from nwkit.cli import main
from tests.test_wgd_count import command, inputs


@pytest.mark.parametrize("newline", [b"\n", b"\r\n"])
def test_drawing_release_preserves_only_compatible_source_identity(
    tmp_path, monkeypatch, newline
):
    monkeypatch.setattr(
        provenance, "__file__", str(tmp_path / "shift_native_provenance.py")
    )
    init = tmp_path / "__init__.py"
    init.write_bytes(b'__version__ = "1.0.0"' + newline)
    model = tmp_path / "wgd_count_fit.py"
    model.write_text("rate = 1\n")
    original = provenance.native_implementation_sha256()
    (tmp_path / "draw.py").write_text("line_width = 2\n")
    init.write_bytes(b'__version__ = "1.0.1"' + newline)
    assert provenance.native_implementation_sha256() == original
    model.write_text("rate = 2\n")
    assert provenance.native_implementation_sha256() != original
    model.write_text("rate = 1\n")
    init.write_text('__version__ = "1.0.1"\nfrom . import wgd_count_fit\n')
    assert provenance.native_implementation_sha256() != original


def test_fitting_dependencies_are_fingerprinted():
    package = Path(provenance.__file__).parent
    local = {p.stem for p in package.glob("*.py")}
    pending = {"shift_cli", "shift_native_output", "wgd_count"}
    visited = set()
    while pending:
        name = pending.pop()
        visited.add(name)
        path = package / (name + ".py")
        assert path.name not in provenance._DRAWING_SOURCES, name
        for node in ast.walk(ast.parse(path.read_bytes())):
            if isinstance(node, ast.Import):
                imports = [alias.name for alias in node.names]
            elif isinstance(node, ast.ImportFrom):
                module = node.module or ""
                if node.level:
                    module = "nwkit." + module
                imports = (
                    ["nwkit." + alias.name for alias in node.names]
                    if module in {"nwkit", "nwkit."}
                    else [module]
                )
            else:
                continue
            for imported in imports:
                if imported.startswith("nwkit."):
                    dependency = imported.split(".")[1]
                    if dependency in local and dependency not in visited:
                        pending.add(dependency)


def test_wgd_resume_keeps_parallel_fits_and_rejects_incompatible_sources(
    tmp_path, monkeypatch
):
    monkeypatch.setattr(provenance, "__file__", str(tmp_path / "source.py"))
    drawing = tmp_path / "draw.py"
    fitting = tmp_path / "wgd_count_fit.py"
    drawing.write_text("line_width = 1\n")
    fitting.write_text("iterations = 10\n")
    checkpoint = tmp_path / "fit.json"
    out = tmp_path / "events.tsv"
    args = command(*inputs(tmp_path)) + [
        "--candidate-branches",
        "1,2",
        "--scan-workers",
        "2",
        "-o",
        str(out),
        "--fit-checkpoint",
        str(checkpoint),
    ]
    # The old fingerprint included every Python file in this source snapshot.
    with monkeypatch.context() as patch:
        patch.setattr(provenance, "_DRAWING_SOURCES", frozenset())
        main(args)
    legacy = checkpoint.read_bytes()
    with pytest.raises(ValueError, match="does not match"):
        main(args)
    assert checkpoint.read_bytes() == legacy
    checkpoint.unlink()

    main(args)
    saved, events = checkpoint.read_bytes(), out.read_bytes()
    drawing.write_text("line_width = 2\n")
    monkeypatch.setattr(
        "nwkit.wgd_count.scan_counts", lambda *a, **kw: pytest.fail("refit")
    )
    main(args)
    assert checkpoint.read_bytes() == saved and out.read_bytes() == events
    fitting.write_text("iterations = 20\n")
    with pytest.raises(ValueError, match="does not match"):
        main(args)
    assert checkpoint.read_bytes() == saved and out.read_bytes() == events
