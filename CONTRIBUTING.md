# Contributing to seqtoolkit

Thanks for helping! This is a beginner-friendly project, and first-time
contributors are very welcome. Small, focused contributions are ideal —
you do not need bioinformatics experience to get started.

## Good first issues

Look for the [**good first issue**](https://github.com/MuhammadArsalanSiddique/seqtoolkit/issues?q=is%3Aissue+is%3Aopen+label%3A%22good+first+issue%22)
label. These issues are deliberately small and self-contained: each one
says what to build, where it should go, and how to check that it works.
Good starter contributions include:

- Add a new sequence utility with tests (e.g. Hamming distance)
- Improve docstrings or README examples
- Add edge-case tests
- Fix a bug from the issue tracker

## Claim an issue

Found one you would like to try? Comment on the issue to say you are
working on it (for example, "I'd like to take this one"). That helps avoid
two people solving the same issue at once. If you get stuck, comment on
the issue and ask — questions are welcome. If you change your mind, just
say so on the issue so someone else can pick it up.

## How to contribute

1. Fork the repo (the **Fork** button at the top of the repository page),
   then clone your fork:

   ```bash
   git clone https://github.com/<your-username>/seqtoolkit.git
   cd seqtoolkit
   ```

2. Create a branch for your change: `git checkout -b my-change`
3. Make your change. Keep it dependency-free (standard library only).
4. Add or update tests in `tests/`.
5. Run the tests — all of them must pass:

   ```bash
   python -m unittest discover -s tests -v
   ```

6. Push your branch to your fork and open a pull request against `main`.

## Pull request guidelines

- Keep each pull request to one issue or one small change.
- Describe what you changed and why, and link the issue it addresses
  (for example, "Closes #12").
- Include tests for new behavior, and make sure the full test suite passes.
- Update the README or docstrings if you add or change a public function.
- It is fine to open a pull request early and ask for feedback.

## Style

- Plain, readable Python; docstrings with a small example for new functions.
- No external dependencies without discussion in an issue first.
