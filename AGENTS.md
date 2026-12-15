# Instructions for AI agents

These rules apply to AI coding agents and to the people who run them. For the
general contributor guide, see [CONTRIBUTING.md](CONTRIBUTING.md).

## Pull requests need an accepted issue

- Every pull request, including a draft, must resolve an issue that a
  maintainer has labelled `accepted`. Only maintainers can add the label. If no
  such issue exists, open one and wait.
- This includes typo and one-line documentation fixes, since every change is
  reviewed by a human.
- Anyone may take an accepted issue that is not assigned to someone else.
  Before writing code, comment on the issue with your planned approach and
  wait for a maintainer to agree in a comment. cogent3 has design constraints
  that are not evident from the code.
- Link the issue in the pull request description with `Closes #N`.
- Pull requests without an accepted issue and an agreed approach are closed
  without review.

## Issues

- Keep the text short: only what a maintainer needs to read and triage it. Do
  not paste generated analysis.
- For bug reports and feature requests, include a minimal working example: the
  smallest code, plus data if needed, that shows the problem or the behaviour
  you want.
- Base the issue body on the matching template in `.github/ISSUE_TEMPLATE/`.

## Pull request content

- One issue per pull request. Make the smallest change that resolves it.
- For code changes, add or update tests.
- Before opening, run `uv run nox -s fmt`, `uv run pytest tests -m "not slow"`,
  `uv run pytest --doctest-modules src/cogent3/app` and
  `uv run nox -s type_check`. If you changed `doc/`, also run
  `uv run nox -s testdocs`.
- Do not reformat, rename or refactor code unrelated to the issue. `fmt` runs
  over the whole repository, so commit its changes only in files you touched.
- Keep the description short: what changed, why, and the linked issue.
- State in the description whether AI tools were used for any part of the pull
  request, including tests and the description, and name them.
