import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest


def load_tool(name, directory="tools"):
    spec = importlib.util.spec_from_file_location(
        f"nwkit_check_{name}",
        Path(__file__).resolve().parents[1] / directory / f"{name}.py",
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


check = load_tool("check")
maintainability = load_tool("check_maintainability")
ci_matrix = load_tool("ci_matrix")
ete_build = load_tool("build_ete_windows")
ci_diagnostics = load_tool("ci_diagnostics")
ci_test_configuration = load_tool("conftest", "tests")


@pytest.fixture(autouse=True)
def default_check_environment(monkeypatch):
    monkeypatch.delenv("NWKIT_CI_DIAGNOSTICS", raising=False)
    monkeypatch.delenv("NWKIT_TEST_WORKERS", raising=False)


def test_distribution_comparison_checks_content_and_length(tmp_path):
    compare = load_tool("check_dist")._same_contents
    left, right = tmp_path / "left", tmp_path / "right"
    prefix = b"a" * (1024 * 1024)
    left.write_bytes(prefix + b"b")
    right.write_bytes(prefix + b"b")
    assert compare(left, right)
    right.write_bytes(prefix + b"c")
    assert not compare(left, right)
    right.write_bytes(prefix)
    assert not compare(left, right)
    assert not compare(right, left)


@pytest.mark.parametrize("workers", ["0", "-1", "auto", "1.5", "33", ""])
def test_parallel_validation_rejects_invalid_worker_counts(monkeypatch, workers):
    monkeypatch.setenv("NWKIT_TEST_WORKERS", workers)
    with pytest.raises(ValueError, match="NWKIT_TEST_WORKERS"):
        check.pytest_parallel_args()


def test_parallel_full_validation_combines_worker_branch_coverage(monkeypatch):
    monkeypatch.setenv("NWKIT_TEST_WORKERS", "4")
    commands = []
    monkeypatch.setattr(check, "run", lambda *args, **kwargs: commands.append(args))
    check.main(["full"])
    command = next(c for c in commands if "--cov=nwkit" in c)
    assert command[:5] == (check.PYTHON, "-m", "pytest", "--cov=nwkit", "--cov-branch")
    assert command[5:] == ("tests/", "-q", "-n", "4", "--dist", "worksteal")
    assert (check.PYTHON, "-m", "coverage", "report") in commands
    commands.clear()
    check.main(["test", "--", "tests/test_cli.py"])
    assert commands[-1][-5:] == ("-n", "4", "--dist", "worksteal", "tests/test_cli.py")


@pytest.mark.parametrize("failure", [None, "assertion", "coverage"])
def test_parallel_coverage_collects_all_workers_and_propagates_failure(
    tmp_path, monkeypatch, failure
):
    monkeypatch.setenv("NWKIT_TEST_WORKERS", "2")
    commands = []
    monkeypatch.setattr(check, "run", lambda *args, **kwargs: commands.append(args))
    check.main(["full"])
    command = list(next(c for c in commands if "--cov=nwkit" in c))
    command[command.index("--cov=nwkit")] = "--cov=probe"
    (tmp_path / "pyproject.toml").write_text(
        "[tool.coverage.run]\nbranch = true\n[tool.coverage.report]\nfail_under = 100\n",
        encoding="utf-8",
    )
    source = "def sign(x):\n    if x > 0:\n        return 1\n    return -1\n"
    if failure == "coverage":
        source += "def unused():\n    return 0\n"
    (tmp_path / "probe.py").write_text(source, encoding="utf-8")
    tests = tmp_path / "tests"
    tests.mkdir()
    tests.joinpath("test_probe.py").write_text(
        "import pytest\nfrom pathlib import Path\nfrom probe import sign\n"
        "@pytest.mark.parametrize('x', [-1, 1] * 8)\n"
        "def test_sign(x, worker_id):\n    Path(worker_id).touch()\n    assert sign(x) == "
        + ("0\n" if failure == "assertion" else "(1 if x > 0 else -1)\n"),
        encoding="utf-8",
    )
    result = subprocess.run(command, cwd=tmp_path, capture_output=True, text=True)
    assert (result.returncode == 0) == (failure is None), result.stdout + result.stderr
    assert {p.name for p in tmp_path.glob("gw*")} == {"gw0", "gw1"}
    if failure is None:
        assert "16 passed" in result.stdout
        report = subprocess.run(
            [sys.executable, "-m", "coverage", "json", "-o", "coverage.json"],
            cwd=tmp_path,
            capture_output=True,
            text=True,
            check=True,
        )
        assert report.returncode == 0
        totals = json.loads((tmp_path / "coverage.json").read_text())["totals"]
        assert totals["missing_lines"] == 0 and totals["missing_branches"] == 0


def test_ci_diagnostics_are_opt_in_and_preserve_complete_coverage(monkeypatch):
    assert check.pytest_diagnostics_args() == ()
    monkeypatch.setenv("NWKIT_CI_DIAGNOSTICS", "1")
    commands = []
    monkeypatch.setattr(check, "run", lambda *args, **kwargs: commands.append(args))
    check.main(["full"])
    pytest_command = next(
        command for command in commands if "coverage" in command and "run" in command
    )
    assert pytest_command[3:7] == ("run", "-m", "pytest", "tests/")
    assert pytest_command[-3:] == ("-vv", "-o", "faulthandler_timeout=600")
    assert "--timeout" not in pytest_command and "-m slow" not in pytest_command
    commands.clear()
    check.main(["test", "--", "tests/test_wgd_count.py"])
    assert commands[-1][-1] == "tests/test_wgd_count.py"
    assert "-vv" in commands[-1]


@pytest.mark.parametrize("options", [[], ["-m", "study"], ["--run-studies"]])
def test_scientific_studies_require_explicit_opt_in(tmp_path, options):
    # Use a real pytest subprocess: the collection hook must also apply when
    # users select a study directly rather than going through tools/check.py.
    (tmp_path / "conftest.py").write_text(
        Path(ci_test_configuration.__file__).read_text(), encoding="utf-8"
    )
    (tmp_path / "pytest.ini").write_text(
        "[pytest]\nmarkers =\n    study: scientific experiment\n", encoding="utf-8"
    )
    (tmp_path / "test_probe.py").write_text(
        "from pathlib import Path\nimport pytest\n"
        "def test_regression():\n    assert True\n"
        "@pytest.mark.study\n"
        "def test_study():\n    Path('study-ran').write_text('ran')\n",
        encoding="utf-8",
    )
    result = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-rs", *options],
        cwd=tmp_path,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    enabled = "--run-studies" in options
    assert (tmp_path / "study-ran").exists() == enabled
    if enabled:
        assert "2 passed" in result.stdout
    else:
        assert "1 skipped" in result.stdout and "--run-studies" in result.stdout


def test_ci_runtime_metadata_does_not_dump_environment_or_host_identity(monkeypatch):
    monkeypatch.setenv("NWKIT_SECRET_TEST", "DO_NOT_PRINT")
    monkeypatch.setenv("OPENBLAS_NUM_THREADS", "4")
    monkeypatch.setenv("OMP_NUM_THREADS", "DO_NOT_PRINT")
    result = ci_diagnostics.runtime_metadata()
    assert result["thread_settings"]["OPENBLAS_NUM_THREADS"] == "4"
    assert "OMP_NUM_THREADS" not in result["thread_settings"]
    serialized = json.dumps(result)
    assert "DO_NOT_PRINT" not in serialized and "filepath" not in serialized
    assert "node" not in result and "hostname" not in result


def test_ci_start_marker_is_opt_in(monkeypatch, capsys):
    hook = getattr(ci_test_configuration, "pytest_runtest_logstart", None)
    assert callable(hook)
    hook("tests/test_probe.py::test_probe", ("tests/test_probe.py", 1, "test_probe"))
    assert capsys.readouterr().out == ""


def test_ci_start_marker_is_line_terminated_bounded_and_escaped(monkeypatch, capsys):
    hook = getattr(ci_test_configuration, "pytest_runtest_logstart", None)
    assert callable(hook)
    monkeypatch.setenv("NWKIT_CI_DIAGNOSTICS", "1")
    nodeid = "tests/test_probe.py::test_probe[\n\x1b\u2028]" + "x" * 1000
    hook(nodeid, ("tests/test_probe.py", 1, "test_probe"))
    out = capsys.readouterr().out
    assert out.endswith("\n") and len(out.splitlines()) == 2
    assert "\x1b" not in out and "\u2028" not in out
    assert len(out) < 2500
    assert json.loads(out.split("NWKIT_CI_TEST_START ", 1)[1]) == nodeid[:400]


def test_check_runner_bootstraps_from_source_without_installed_dependencies(tmp_path):
    result = subprocess.run(
        [sys.executable, "-S", str(Path(check.__file__)), "--help"],
        cwd=tmp_path,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    assert "release" in result.stdout


def test_quick_runner_passes_targets_and_uses_incremental_types(monkeypatch):
    commands = []
    monkeypatch.setattr(
        check, "run", lambda *command, **kwargs: commands.append(command)
    )
    check.main(["quick", "--", "tests/test_asr.py", "-k", "time_units"])
    assert (check.PYTHON, "-m", "mypy") in commands
    assert commands[-1][-5:] == (
        "-m",
        "not slow",
        "tests/test_asr.py",
        "-k",
        "time_units",
    )


def test_quick_runner_allows_explicit_slow_selection(monkeypatch):
    commands = []
    monkeypatch.setattr(
        check, "run", lambda *command, **kwargs: commands.append(command)
    )
    check.main(["quick", "--", "-m", "slow", "tests/test_asr.py"])
    assert "not slow" not in commands[-1]
    assert commands[-1][-3:] == ("-m", "slow", "tests/test_asr.py")


@pytest.mark.parametrize("mode", ["full", "release", "dist"])
def test_full_validation_cannot_be_mistaken_for_a_selected_suite(monkeypatch, mode):
    monkeypatch.setattr(
        check,
        "run",
        lambda *args, **kwargs: pytest.fail(
            "validation started before rejecting selection"
        ),
    )
    with pytest.raises(SystemExit) as exc:
        check.main([mode, "--", "-k", "one_test"])
    assert exc.value.code == 2


def test_full_checks_keep_the_complete_suite_and_uncached_type_checks(monkeypatch):
    commands = []
    monkeypatch.setattr(
        check, "run", lambda *command, **kwargs: commands.append(command)
    )
    check.main(["full"])
    assert (check.PYTHON, "-m", "mypy", "--no-incremental") in commands
    assert (
        check.PYTHON,
        "-m",
        "bandit",
        "-r",
        "nwkit",
        "tools",
        "-ll",
        "-ii",
        "-q",
    ) in commands
    assert (
        check.PYTHON,
        "-m",
        "coverage",
        "run",
        "-m",
        "pytest",
        "tests/",
        "-q",
    ) in commands


def test_complexity_cleanup_is_not_penalized_for_raising_the_average():
    baseline = {"module:large": 20, "module:small": 1}
    assert maintainability.complexity_increases({"module:large": 19}, baseline) == []
    assert (
        maintainability.complexity_increases(
            {"module:large": 20, "module:new": 2}, baseline
        )
        == []
    )


def test_complexity_growth_warns_but_common_limit_still_rejects():
    assert maintainability.complexity_increases(
        {"module:existing": 4}, {"module:existing": 3}
    )
    assert maintainability.complexity_violations({"module:existing": 4}) == []
    assert maintainability.complexity_violations({"module:existing": 41})
    assert maintainability.complexity_violations({"module:new": 40}) == []
    assert maintainability.complexity_violations({"module:new": 41}, {})


def test_documented_exception_has_a_hard_ceiling():
    exception = {
        "module:legacy": {
            "limit": 50,
            "reason": "Legacy orchestration awaiting responsibility separation.",
            "tests": ["tests/test_draw.py"],
        }
    }
    maintainability.validate_exceptions(exception, {"module:legacy": 50})
    assert maintainability.complexity_violations({"module:legacy": 50}, exception) == []
    assert maintainability.complexity_violations({"module:legacy": 51}, exception)


@pytest.mark.parametrize(
    "record",
    [
        {"limit": 50, "reason": "", "tests": ["tests/test_draw.py"]},
        {"limit": 40, "reason": "Reason", "tests": ["tests/test_draw.py"]},
        {"limit": 50, "reason": "Reason", "tests": []},
        {"limit": 50, "reason": "Reason", "tests": ["tests/missing_test.py"]},
        {"limit": 50, "reason": "Reason", "tests": ["tests/../setup.py"]},
    ],
)
def test_complexity_exception_requires_a_rationale_and_real_tests(record):
    with pytest.raises(ValueError):
        maintainability.validate_exceptions(
            {"module:legacy": record}, {"module:legacy": 50}
        )


def test_complexity_baseline_update_cannot_bypass_hard_limits(
    tmp_path, monkeypatch, capsys
):
    baseline = tmp_path / "baseline.json"
    exceptions = tmp_path / "exceptions.json"
    baseline.write_text('{"module:existing": 16}')
    exceptions.write_text("{}")
    monkeypatch.setattr(maintainability, "BASELINE_PATH", baseline)
    monkeypatch.setattr(maintainability, "EXCEPTIONS_PATH", exceptions)
    current = {"module:existing": 20}
    monkeypatch.setattr(maintainability, "collect_complexities", lambda: current)
    assert maintainability.main([]) == 0
    assert "increased from 16 to 20" in capsys.readouterr().err
    assert json.loads(baseline.read_text())["module:existing"] == 16
    assert maintainability.main(["--update-baseline"]) == 0
    assert json.loads(baseline.read_text())["module:existing"] == 20
    current["module:existing"] = 41
    with pytest.raises(RuntimeError, match="exceeds limit 40"):
        maintainability.main(["--update-baseline"])
    assert json.loads(baseline.read_text())["module:existing"] == 20
    assert exceptions.read_text() == "{}"


def test_complexity_keys_distinguish_methods_and_nested_functions():
    results = {
        "nwkit/example.py": [
            {
                "type": "class",
                "name": "Model",
                "complexity": 3,
                "methods": [
                    {
                        "type": "method",
                        "name": "fit",
                        "complexity": 2,
                        "closures": [
                            {"type": "function", "name": "objective", "complexity": 1}
                        ],
                    }
                ],
            },
            {"type": "function", "name": "fit", "complexity": 3},
            {"type": "method", "classname": "Model", "name": "fit", "complexity": 2},
        ]
    }
    assert maintainability.function_complexities(results) == {
        "nwkit/example.py:Model.fit": 2,
        "nwkit/example.py:Model.fit.<locals>.objective": 1,
        "nwkit/example.py:fit": 3,
    }


def test_ci_keeps_minimum_and_latest_python_for_numerical_changes():
    selected = ci_matrix.select_coverage(
        ["nwkit/gaussian.py", "tests/test_numerical_invariance.py"]
    )
    assert selected["source_checks"]  # quality job runs all tests on Python 3.14
    assert selected["matrix"]["include"] == [
        {"os": "ubuntu-latest", "python-version": "3.10", "extras": "test,image"}
    ]
    assert not selected["macos_clean"]


def test_ci_docs_only_skips_numerical_suites_but_dependencies_restore_all_versions():
    docs = ci_matrix.select_coverage(
        ["README.md", "docs/guides/PHYLOGENETIC_REGRESSION.md"]
    )
    assert not docs["source_checks"] and docs["matrix"]["include"] == []
    dependencies = ci_matrix.select_coverage(["pyproject.toml"])
    assert len(dependencies["matrix"]["include"]) == 6
    assert dependencies["macos_clean"]
    assert ci_matrix.select_coverage([], full=True) == dependencies


def test_ci_filesystem_changes_keep_native_os_coverage():
    selected = ci_matrix.select_coverage(["nwkit/output_transaction.py"])
    assert {row["os"] for row in selected["matrix"]["include"]} == {
        "ubuntu-latest",
        "macos-latest",
        "windows-latest",
    }
    assert selected["macos_clean"]


def test_ci_ignores_only_a_plain_version_change():
    assert ci_matrix.version_only_change(
        '__version__ = "0.40.5"', '__version__ = "0.40.6"'
    ) == (True, "0.40.6")
    assert not ci_matrix.version_only_change(
        '__version__ = "0.40.5"', '__version__ = "0.40.6"\nimport numpy'
    )[0]
    assert not ci_matrix.version_only_change('__version__ = "0.40.5"', "")[0]


@pytest.mark.parametrize("path", ["ete4/core/tree.pyx", r"ete4\core\tree.pyx"])
def test_verified_ete_patch_produces_importable_module_names(path):
    namespace = {"path": path}
    exec(
        ete_build.patch_setup("name = path.replace('/', '.')[:-len('.pyx')]"), namespace
    )
    assert namespace["name"] == "ete4.core.tree"


def test_ete_patch_refuses_an_unreviewed_source_change():
    with pytest.raises(ValueError, match="revalidate or remove"):
        ete_build.patch_setup("new upstream implementation")


def test_distribution_checker_requires_one_platform_wheel(tmp_path):
    checker = load_tool("check_dist")
    prefix = f"nwkit-{checker.__version__}-"
    pure = tmp_path / (prefix + "py3-none-any.whl")
    pure.touch()
    with pytest.raises(RuntimeError, match="platform wheel"):
        checker._wheel(tmp_path)
    native = tmp_path / (prefix + "cp314-cp314-linux_x86_64.whl")
    native.touch()
    with pytest.raises(RuntimeError, match="platform wheel"):
        checker._wheel(tmp_path)
    pure.unlink()
    assert checker._wheel(tmp_path) == native


def test_bioconda_recipe_tracks_native_sdist_and_dependencies(tmp_path):
    import hashlib

    checker = load_tool("check_dist")
    source = tmp_path / f"nwkit-{checker.__version__}.tar.gz"
    source.write_bytes(b"release bytes")
    text = checker._bioconda_recipe(source)
    assert f'set version = "{checker.__version__}"' in text
    assert hashlib.sha256(source.read_bytes()).hexdigest() in text
    assert "additional-platforms:\n    - linux-aarch64\n    - osx-arm64" in text
    core, full = text.split("  - name: nwkit-core\n")[1].split("  - name: nwkit\n")
    build, host_run = core.split("      host:")
    host, run = host_run.split("      run:")
    assert "noarch:" not in core
    assert "skip: true  # [linux and aarch64 and py==310]" in build
    assert "compiler('c')" in build and "stdlib('c')" in build
    assert "cython >=3.1" in host and "cython" not in run
    assert "compiler('cxx')" in build and "scipy" in host
    assert "nwkit._kernels" in core and "nwkit._sequence" in core
    assert "noarch: generic" in full and "nwkit-core =={{ version }}" in full
    for package in ("matplotlib-base", "pillow"):
        assert package not in core and package in full
    assert "nwkit draw" in full


def test_graphics_extras_keep_the_base_install_lightweight():
    if sys.version_info >= (3, 11):
        import tomllib
    else:
        import tomli as tomllib

    config = Path(__file__).resolve().parents[1] / "pyproject.toml"
    project = tomllib.loads(config.read_text(encoding="utf-8"))["project"]
    extras = project["optional-dependencies"]
    base = " ".join(project["dependencies"]).lower()
    for package in ("matplotlib", "Pillow", "CairoSVG"):
        assert package.lower() not in base
    for extra in ("plot", "image", "test", "dev"):
        assert {"matplotlib", "Pillow"} <= set(extras[extra])
    assert "CairoSVG" in extras["image"] and "CairoSVG" not in extras["plot"]
