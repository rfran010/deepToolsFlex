# Repository guidance

This is a Python/Rust deepTools fork. Preserve compatibility with upstream
deepTools 4.x unless the task explicitly authorizes a breaking change.

## Environment

Use Pixi for development commands and do not install dependencies globally.
The primary environment is Python 3.12:

- `pixi run -e py312 build`
- `pixi run -e py312 test`
- `pixi run -e py312 ruff`

Before completing cross-version or packaging changes, also validate the
`py313` and `py314` environments.

## Architecture

- Python package and CLI adapters: `pydeeptools/deeptools/`
- PyO3 extension module: `deeptools.hp`
- Rust implementation: `src/`
- Console entry points: `[project.scripts]` in `pyproject.toml`
- Galaxy wrappers: `galaxy/wrapper/`
- Shared Galaxy parameters: `galaxy/wrapper/deepTools_macros.xml`

The Rust-backed CLIs are `bamCoverage`, `bamCompare`, `computeMatrix`,
`alignmentSieve`, and `multiBamSummary`. When changing their arguments, update
and test both the Python adapter and Rust function signature.

## Required validation

For ordinary Python changes, run:

- `pixi run -e py312 ruff`
- the relevant pytest module
- `pixi run -e py312 test`

For Rust changes, run:

- `cargo fmt --check`
- `RUSTFLAGS="-D warnings" cargo test --locked --no-default-features`
- `RUSTFLAGS="-D warnings" cargo test --locked`
- rebuild the Python extension and run relevant pytest tests

For CLI, version, packaging, or Galaxy changes, run:

- `python scripts/check_version_sync.py`
- `python scripts/check_galaxy_wrapper_args.py`
- the relevant Planemo wrapper test
- a wheel build and clean-environment install when packaging is affected

## Compatibility rules

- Preserve public CLI flags, defaults, accepted inputs, exit behavior, and
  output formats unless explicitly authorized otherwise.
- Add regression tests for bug fixes and new behavior.
- Check numerical output with appropriate tolerances.
- Update Galaxy wrappers and tests whenever exposed CLI behavior changes.
- Keep Python, Cargo, and Cargo.lock versions synchronized.
- Use X.Y.Z+flex.N for deepToolsFlex releases.
- Keep the Galaxy compatibility version at X.Y.Z.
- Manage releases manually; update `CHANGELOG.md` when preparing a release.
- Use Conventional Commit-style PR titles.
- Do not modify unrelated files or regenerate lock files without cause.
- Treat dependency upgrades as separate changes and document compatibility
  implications.
