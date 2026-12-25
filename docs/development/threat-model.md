# Threat Model

## Trust Boundaries

tanmatra is a pure computation library. It does not perform I/O, network access, or file operations. All inputs are numeric values and arrays passed by the caller. The one exception to "no I/O" is the optional `optics` profile: prakash writes a trace line through sakshi (to stderr unless the program chose another target) when a program sets sakshi's level to trace.

```
Untrusted ──> [Input validation] ──> [Pure computation] ──> [Result]
              (Z, A, n, l, energy)    (no I/O)               (f64 or Error)
```

## Attack Surface

| Area | Risk | Mitigation |
|------|------|------------|
| Out-of-range Z, A, n | Incorrect physics results | Checked at the API boundary. A Cyrius integer is an i64, so a value outside Rust's `u32` is an error, a NaN or a documented sentinel |
| Out-of-range index or enum value | A read outside a table | Every public function that takes one checks it. Outside the range the answer is fixed: 0, −1 or NaN, or a struct of zeros and empty names (−1 for a decay mode). An unknown error code gets a fixed text |
| Floating-point edge cases | NaN/Inf propagation | The guards are Rust's, and the golden corpus holds them at NaN, ±∞ and ±0 inputs |
| Large requests | Memory or time exhaustion | The isotope table is static (114 entries); `decay_chain` has a `max_steps` limit; `lines_to_spd` refuses more than 10⁷ samples. The caller bounds the rest (*Large requests* below) |
| Invalid state construction | Incorrect physics results | `nucleus_new` and the `new` constructors validate. A nucleus is a plain word, so code can build an invalid one by hand; Rust's private fields have no Cyrius counterpart. tanmatra has no JSON decoder |
| Supply chain (dependencies) | Malicious code | The Cyrius stdlib and, for `optics`, prakash: both vendored in `lib/` with hashes in `cyrius.lock`, which CI checks (`cyrius deps --locked`) |
| Caller arrays and structs | Memory safety | Cyrius doesn't check pointers. A function that writes a list of unknown length takes a `cap` and never writes past it; the other out-arrays have the size its comment states. An input array is read up to the count passed with it. Two structs are trusted in the same way when a program builds one or changes its fields. `TmNuclearReaction`'s methods read its arrays up to their counts, and `TmNucleosynthesisPathway.step(k)` checks `k` against `step_count` and then reads the step table at `first_step + k`, which it doesn't check |

## Large Requests

These take an argument that nothing but its integer type limits, and their time grows with it. A program that passes
untrusted input to one bounds the argument first. The times are CPU time on x86_64 (2026-12-25).

| Function | Argument | Cost |
|---|---|---|
| `bateman_chain` | `n` | O(`n`²) scratch and O(`n`³ log(λt)) time |
| `spectral_series_lines` (optics) | `n_upper_max`, `n_lower` | O(`n_lower` · `n_upper_max`²) time. `cap` limits what is written, not what is computed. 1.9 s for `n_lower` = 2 and `n_upper_max` = 8,000 |
| `legendre_polynomial` | `l` | O(`l`) time. 36 s for `l` = 2³² − 1, the largest it takes |
| `partial_wave_differential` | `count` | O(`count`²) time, one Legendre recurrence per wave. 6.6 s for 40,000 waves |
| `lines_to_spd` (optics) | `count` | O(samples · `count`) time, with at most 10⁷ samples (80 MB) |

Every other public function takes a fixed time, or one that `max_steps`, `cap` or the length of the caller's own arrays
limits.

## Abort Sites

`src/` has none of its own: it uses no `+?`, `-?` or `*?` (they exit the process on overflow), no `assert_fatal` and
no `result_unwrap`. Errors come back as a value-form `Result` or a documented sentinel.

**Running out of memory can still end the process**, in the functions that allocate from the stdlib's heap:

- **Text.** `format_configuration`, `format_configuration_short` and `TmShellLevel.label()` build a `Str` with the
  stdlib's string builder and don't check its allocations. If the builder itself is refused, they go on with a null
  pointer and crash. If the text outgrows the builder's 64 bytes and the larger buffer is refused, the stdlib prints
  `str_builder: alloc failed` and exits with code 1; a label never gets that long. If the finished text is refused,
  they return 0 in place of the `Str`.
- **The first allocation of the process.** On Linux, macOS and Windows, the stdlib's `alloc` exits with code 1 when it
  can't map the heap at all. `lines_to_spd` and `line_to_rgb` (optics) use it too. When a later allocation is refused,
  they return 0.

`bateman_chain` takes its scratch from the free list, not from that heap, and returns −1 when it is refused.

## Supply Chain

| Dependency | Version | Purpose | Risk |
|------------|---------|---------|------|
| Cyrius stdlib, with ganita | the toolchain pin in `cyrius.cyml` | Math, strings, allocation | Low: AGNOS ecosystem, same author |
| `prakash` | the tag in `cyrius.cyml` | Optics (optional) | Low: AGNOS ecosystem, same author |

The Rust crate in `rust-old/`, with its crates.io dependencies, is only the parity oracle.

## Numeric Precision

All computations use `f64` (IEEE 754 double precision, ~15-16 significant digits).
Accuracies below were measured against reference data (see
`docs/audit/2026-09-16-math-audit.md`).

| Computation | Accuracy | Limitation |
|-------------|----------|------------|
| Binding energy (Bethe-Weizsacker, AME2020 fit) | RMS 3.31 MeV over 2484 nuclides (A ≥ 16) | Liquid-drop model; no deformation |
| Binding energy (+ Myers–Swiatecki shell term) | RMS 2.76 MeV | Spherical shell term only |
| Spectral lines, `spectral_line_nm` | Exact Rydberg formula for infinite nuclear mass | Real lines are longer by 1 + m_e/M (5.4e-4 for H); use `spectral_line_vacuum_nm` |
| Fine-structure energy (first order) | Agrees with the Dirac energy to O((Zα)⁴) | No QED, no reduced mass |
| Einstein A (hydrogen-like) | Exact non-relativistic dipole rates; with μ/m_e matches NIST to < 2e-4 | No relativistic corrections |
| Lamb shift (one loop, Zα expansion) | ≈0.2% for H, ≈3% for He⁺ | Not valid for high Z; n ≤ 4 |
| Rutherford / Mott scattering | Exact for point charges (first Born for Mott) | No screening, recoil or finite size unless requested |
| Pair production (Bethe–Heitler, Maximon) | Analytic unscreened Born result | No screening (≈30% high for Pb at 1 GeV), no Coulomb correction |
| Bateman chains | Relative accuracy ~1e-12 for arbitrary (including equal) decay constants | Matrix-exponential cost O(n³ log(λt)) |
| `AtomicInstant` arithmetic | Exact to 1 ns | Conversions to/from f64 seconds are limited by f64 resolution |
| Julian dates (f64) | ≈40 µs resolution | Use `AtomicInstant` for sub-millisecond work |
