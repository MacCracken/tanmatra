# Security Policy

## Scope

tanmatra is a pure physics computation library in Cyrius. It reads and writes no files, opens no network connections
and runs no other program. It keeps no state between calls, so a result depends only on the arguments.

The optional `optics` profile calls prakash, which writes a trace line through sakshi, the AGNOS logging library, when a
program sets sakshi's level to trace. It goes to stderr unless the program chose another target.

## Attack Surface

| Area | Risk | Mitigation |
|------|------|------------|
| Caller arrays and structs | Cyrius doesn't check pointers, so an array that is too small is overrun | A function that writes a list of unknown length takes a `cap` and never writes past it. The other out-arrays have the size stated in the function's comment. An input array is read up to the count passed with it. Two structs are trusted in the same way when a program builds one or changes its fields: a `TmNuclearReaction` for its arrays and their counts, and a `TmNucleosynthesisPathway` for `first_step` and `step_count` |
| Table indices | A read outside the table | Every public function that takes an index or an enum value checks it. Outside the range the answer is fixed: 0, −1 or NaN, or a struct of zeros and empty names (−1 for a decay mode). An unknown error code gets a fixed text |
| Nucleus construction | Z = 0, A < Z, or a value outside Rust's `u32` | `nucleus_new` returns an error. A nucleus is a plain word, so one built by hand skips the check |
| Decay calculations | Division by zero for a zero half-life | Half-lives are checked, and a non-positive one is an error or a documented sentinel |
| Quantum numbers | Invalid combinations | Checked where they are used: an invalid set is an error or a documented sentinel |
| Large requests | Memory or time | `decay_chain` stops at `max_steps`, and `lines_to_spd` refuses more than 10⁷ samples. For untrusted input, bound the arguments of `bateman_chain`, `spectral_series_lines`, `legendre_polynomial`, `partial_wave_differential` and `lines_to_spd` that the threat model lists: nothing else limits their time |

The [threat model](docs/development/threat-model.md) has the details.

## Reporting Vulnerabilities

Report security issues to the repository maintainer via GitHub Security Advisories. Do not file public issues for security vulnerabilities.

## Dependencies

| Dependency | Purpose | Pinned by |
|---|---|---|
| Cyrius standard library | Strings, formatting, math (ganita) and allocation | The toolchain version in `cyrius.cyml`; every vendored file's hash is in `cyrius.lock` |
| prakash (optional, `optics`) | Spectral power distributions and colours | A tag in `cyrius.cyml`; its commit and hash are in `cyrius.lock` |

The Rust crate in `rust-old/` is the parity oracle. It is not part of the library, and nothing in `dist/` uses it.
