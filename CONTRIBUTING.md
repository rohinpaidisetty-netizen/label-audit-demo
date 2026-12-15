# Contributing to label-audit

label-audit is a Python tool that flags likely-wrong antimicrobial susceptibility lab labels in public bacterial genome datasets such as NCBI Pathogen Detection. It compares the reported S/I/R letter for each isolate and drug with the recorded MIC and the applicable breakpoint table, and reports records where the two disagree.

## Rules

- No check may use genome data to judge a lab label.
- Never commit real data, except small public extracts in `tests/fixtures/`.
- Ship EUCAST breakpoints only. Never commit CLSI breakpoint values.
- Python 3.11+, src layout, pytest.
- Tests must pass before any pull request.
- Small commits with plain messages.
