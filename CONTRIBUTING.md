# Contributing

- Large changes go on a branch; commits are small, one per topic.
- Every number in the code carries its source (a constant, a paper, or the word "Placeholder"); names are camelCase without unit suffixes.
- Run `python -m pytest` before committing, and rebuild `docs/API.md` after changing the code.
- An AI is never a co-author and never signs off. Credit assistance with a trailer such as `Assisted-by: claude-code:claude-opus-5-6`. The hook checks it: `git config core.hooksPath .githooks`.
