# Working on diffpy.structure

The distribution is `diffpy.structure`, imported as
`diffpy.structure`. The source is in `src/diffpy/structure/` and the
tests are in `tests/`.

Follow the
[Billinge group standards](https://scikit-package.github.io/scikit-package/programming-guides/billinge-group-standards.html),
summarized below, for code, tests, documentation, commits and pull requests.
Where the existing code in this project does something different, follow the
existing code and say so.

This file comes from the scikit-package template and `package update`
replaces it. Instructions that apply only to this project are in `CLAUDE.md`,
which imports this file. Read `CLAUDE.md` if it is not already in your
context.

## Ground rules

- Work on a branch, never on `main`. The pre-commit hooks reject commits to
  `main`. Do not bypass hooks with `--no-verify`.
- Do not push, open a pull request or post a comment unless asked to.
- Do not force push. Undo a published commit with `git revert`. Move files
  with `git mv` and delete tracked files with `git rm`.
- Do not edit `CHANGELOG.rst`. It is generated from the files in `news/` at
  release. Do not set the version by hand. It comes from the git tag.
- `.github/workflows/`, `.pre-commit-config.yaml` and the other configuration
  files come from the scikit-package template. If one looks wrong, report it
  and suggest an issue at `scikit-package/scikit-package` instead of patching
  it here.
- Keep unrelated refactoring out of the diff. Leave uncommitted changes that
  you did not make as they are.

## Commands

Run everything from the repository root. Reuse an existing environment that
meets `requires-python` in `pyproject.toml`. To set up a new one, run

```sh
conda create -n diffpy.structure_env -c conda-forge python=3.14 pip setuptools setuptools-git-versioning pre-commit --file requirements/conda.txt --file requirements/tests.txt
conda activate diffpy.structure_env
python -m pip install -e . --no-deps --no-build-isolation
```

- Run all tests with `python -m pytest`, and one case with
  `python -m pytest tests/test_<module>.py -k <case-id>`.
- Run `pre-commit run --all-files` before every commit. It applies Black
  (79 characters), isort, Flake8, docformatter, codespell and prettier.
  Inspect what it changed and rerun it until it passes.
- For a documentation change, install `requirements/docs.txt` and run
  `make -C docs html`.

## Making a change

1. Find the behavior the user expects. Check callers, tests and
   documentation for existing guarantees, especially for public APIs,
   command-line options and file formats.
2. Find a similar implementation and follow the architecture, names and
   test patterns used nearby.
3. Write the test first for a new feature or a bug fix. Run it and confirm
   that it fails because the behavior is missing or wrong. A failure during
   import or setup does not show that.
4. Make the smallest change that passes the test, then run the whole suite.
5. Keep existing behavior working unless a breaking change was asked for. To
   rename or remove a public function, deprecate it first, following the
   [deprecation guide](https://scikit-package.github.io/scikit-package/programming-guides/billinge-group-standards.html#deprecating-functions).
6. Update `docs/source/` when user-facing behavior changes. Tutorials give
   each step a command and the output to expect.

## Python conventions

- Start function and method names with a verb, such as `compute_mean` or
  `get_overlap_score`.
- Use descriptive names. Keep single letters for short numerical expressions.
  Assign a result to a named variable before returning it.
- Use `pathlib.Path` for paths, as in `output_dir / "profile.csv"`.
- Start comments with a capital letter, unless the first word is a code name.
- Use hyphens in the names of repositories, branches, folders, CLI options
  and static files (`getting-started.rst`, `run-tests.yml`). Use underscores
  in Python file, module and package names (`test_file_reader.py`).
- Install dependencies from conda-forge and keep the list short. Keep
  `requirements/conda.txt` and `requirements/pip.txt` in sync. Test and
  documentation dependencies go in `requirements/tests.txt` and
  `requirements/docs.txt`.
- Prefer code that is easy to maintain over code that is fast, unless run
  time is the problem being solved.

Error messages are for users who may not program. Write two parts: what went
wrong, then what the user should do, as in "Both release and pre-release
were selected. Please select only one of these options and try again."

## Tests

Tests document intended behavior. When a test fails, decide what should
happen before changing anything. Fix the code if it is wrong. Change the
expected value only if you can say why it was wrong.

- Use `@pytest.mark.parametrize` for cases that share a test body. If the
  test needs an `if` to decide what to assert, write separate tests.
- Inside the case list, put a comment that says what is tested, then one
  comment per case in the form `# C1: <conditions>, expect <result>`. For a
  case that spans several lines, put it on the opening line, as in
  `pytest.param(  # C1: ...`.
- Give every case a short hyphenated id with `pytest.param(..., id="...")`.
- Order cases from the general to the edge cases.
- Name values precisely, such as `expected_mean` instead of `expected`.
- Put objects that several tests share in `tests/conftest.py`.

```python
import pytest


@pytest.mark.parametrize(
    "samples, expected_mean",
    [
        # Test the arithmetic mean of samples that are not empty
        # C1: Two measurements, expect the mean keeps its fractional part
        pytest.param([1, 2], 1.5, id="fractional-mean"),
        # C2: Opposite measurements of equal size, expect a mean of zero
        pytest.param([-3, 3], 0.0, id="zero-mean"),
        # C3: A single measurement, expect that measurement
        pytest.param([3], 3.0, id="single-measurement"),
    ],
)
def test_compute_mean(samples, expected_mean):
    actual_mean = compute_mean(samples)
    assert actual_mean == expected_mean


def test_compute_mean_empty_sample():
    # No measurements, expect a ValueError that says what to provide
    with pytest.raises(ValueError, match="Please provide at least one"):
        compute_mean([])
```

## Docstrings

Public functions, methods and classes get NumPy-style docstrings. Private
helpers do not need full ones. The summary is one imperative line ("Return a
dictionary", not "Returns") that names neither the function nor its
parameters. Parameter, attribute and return descriptions start with "The".

```python
def compute_mean(samples):
    """Compute the arithmetic mean.

    Parameters
    ----------
    samples : list of float
        The measurements to average, each with equal weight.

    Returns
    -------
    float
        The arithmetic mean of the measurements.

    Raises
    ------
    ValueError
        If the sample is empty.
    """
    if not samples:
        raise ValueError(
            "No measurements were given. "
            "Please provide at least one measurement."
        )
    mean = sum(samples) / len(samples)
    return mean
```

## Commits, news and pull requests

- Start commit messages and issue titles with one of these prefixes: `feat`,
  `fix`, `docs`, `style`, `refactor`, `perf`, `test`, `chore`, `build`, `ci`,
  `revert`, `release`, `skpkg`. Say in one line which files changed, why and
  how, as in "fix: reject empty samples in compute_mean so the user gets a
  clear error".
- Every pull request needs a news file, `news/<branch-name>.rst`. Create it
  with `package add news -a -m "<news item>"`. The flag picks the section:
  `-a` added, `-c` changed, `-d` deprecated, `-r` removed, `-f` fixed, `-s`
  security. Leave the other sections as they are in `news/TEMPLATE.rst`.
- A news item starts with a capitalized verb, ends with a period and uses
  reStructuredText double backquotes for code. For a change that users will
  not notice, run `package add news -n -m "<reason>."`.
- Keep a pull request small, with one theme, closing one issue. Write
  `Closes #<number>` in the description. If there is no issue, say so and
  suggest creating one.
- Fill in `.github/PULL_REQUEST_TEMPLATE/pull_request_template.md`. Show
  inputs and outputs of the change, and list the checks that passed, failed
  or were not run.
- Put unrelated work that comes up in a new issue, not in the same pull
  request.
