# Benchmarks — Rust 1.3.0 vs the Cyrius port

Each row times one benchmark body: the same work in Rust (`rust-old/`, release build) and in
Cyrius (`tests/tanmatra.bcyr`, `cyrius bench`). Port milestones append rows as they land.
Numbers are host-specific, so compare within a column set, never across hosts.

## Method

- **Rust, criterion:** `cargo bench --manifest-path rust-old/Cargo.toml --bench benchmarks --
  <name>`, median of criterion's estimate. Where the Rust suite has no bench for a body, the
  same body is timed with `std::time::Instant` in a throwaway crate that uses `rust-old/` by path
  (median of 21 batches, `black_box` on every input and result). That harness gave
  `lorentz_gamma_1000` 4.63 µs against criterion's 4.78 µs, so the two methods agree to about
  3%.
- **Cyrius:** `cyrius bench`, average of 20 batches. lib/bench.cyr measures its clock-read floor
  and subtracts it from every sample (1.23 µs per read on this host).
- **Host:** x86_64 Linux, HPET clocksource. Toolchains, unless a section says otherwise: rustc 1.99.1 (release);
  Cyrius 6.7.18 (ganita 1.2.15).

## M1 Foundation (2026-11-08)

| Bench | Body | Rust | Cyrius | Cyrius / Rust |
|---|---|---|---|---|
| `relativity/lorentz_gamma_1000` | γ(i/1001), i = 1..1000 | 4.78 µs (criterion) | 11.52 µs | 2.4× |
| `relativity/invariant_mass_1000` | an electron at p = 1..1000 MeV/c along (3, 4, 12)/13: build the four-momentum, `invariant_mass()` | 21.2 µs (Instant) | 143.7 µs | 6.8× |
| `particle/properties_all` | 5 table-backed or computed properties for each of 6 variants | 15.1 ns (Instant) | 289 ns | 19× |

**Reading the gap.** Rust inlines these bodies into straight-line code: constant tables,
bounds checks gone, the hypot kernel inlined. Cyrius compiles each call as a call:
- every particle property makes a range check and a table read through a function call;
- `invariant_mass` makes two `_tm_hypot` calls, each with two `_tm_sq_lo` calls, plus the
  four-momentum by value.

The ratios grow with the share of call overhead in the body: lowest for `lorentz_gamma` (mostly
arithmetic), highest for the table lookups. Parity, not speed, is M1's bar, and every row above is
bit-identical to Rust. Candidates if a consumer needs the speed, each to be re-measured before
claiming it:
- `#inline` on `_tm_in_range` and `_tm_sq_lo`;
- the particle accessors reading the table directly after one range check.

## M2a Nuclear structure (2026-11-08)

All four are criterion benches in the Rust suite. The Cyrius bodies build the same nucleus lists outside the timed
loop.

| Bench | Body | Rust | Cyrius | Cyrius / Rust |
|---|---|---|---|---|
| `nucleus/binding_energy_1000` | SEMF over Z = 1..100, A = Z..min(3Z, Z + 9) (984 nuclei) | 17.7 µs | 135.0 µs | 7.6× |
| `nucleus/binding_energy_shell_corrected_1000` | the same plus the Myers–Swiatecki term, A = Z..Z + 9 (1000) | 133.5 µs | 1.083 ms | 8.1× |
| `nucleus/ground_state_spin_parity_100` | odd Z = 1..99 at A = 2Z + 1 and 2Z | 0.955 µs | 13.6 µs | 14× |
| `nucleus/shell_occupation_126` | occupations for 1..126 nucleons | 13.5 µs (allocates a `Vec` per call) | 31.3 µs (caller buffers) | 2.3× |

**One optimization, measured.** `ground_state_spin_parity` first took 29.2 µs (30×): its level walk built a packed
level word through two calls for every level passed. It now reads only the 2j column and builds the word once, for
the level found, giving 13.6 µs. All 14,160 J^π golden rows are still exact.

**After M3, with `ShellLevel` a struct.** The J^π walk returns the level's index into the order tables and builds no
level value at all: 11.5 µs (12×). `shell_occupation` writes each level's three fields straight from the table instead
of packing a word through calls: 11.6 µs, against Rust's 13.5 µs (0.86×). The golden rows are unchanged.

## M2b Decay (2026-11-08)

| Bench | Body | Rust | Cyrius | Cyrius / Rust |
|---|---|---|---|---|
| `decay/decay_chain_10` | the U-238 chain, at most 10 steps | 3.09 µs | 5.17 µs | 1.7× |
| `decay/bateman_chain_3` | λ = (0.1, 0.05, 0), N₀ = 10⁶, t = 100 s | 1.01 µs | 5.42 µs | 5.4× |
| `decay/bateman_u238_series_15` | the 15-member U-238 series at 1 y | 38.2 µs | 270.2 µs | 7.1× |
| `decay/known_isotopes_all` (Rust: `known_isotopes_alloc`) | all 114 isotope records | 2.36 µs (builds a `Vec` with a `String` each) | 1.93 µs (reads the baked table by value) | 0.82× |

The Cyrius U-238 series λ come from `decay_chain` and the isotope table, set up outside the timed loop; the Rust bench
types the same 14 half-lives inline.

**One optimization, measured.** Bateman's inner product first fetched both operands through a helper call per element:
574 µs (15×) for the U-238 series, 6.80 µs for `bateman_chain_3`. It now walks the two pointers directly, giving the same
products in the same order: 270 µs and 5.42 µs. All 28 Bateman golden rows give the same ulp histogram as before.

## M5 Timekeeping (2026-11-08)

| Bench | Body | Rust | Cyrius | Cyrius / Rust |
|---|---|---|---|---|
| `timekeeping/atomic_instant_add_seconds_1000` | 1000 chained `add_seconds(1.000000001)` from (2.1e9 s, 123 456 789 ns) | 12.91 µs | 33.1 µs | 2.6× |

Each call does a trunc, a half-away round, two saturating integer adds and the Euclidean nanosecond carry, and
returns the 16-byte instant by value.


## M3 Atomic (2026-11-08)

| Bench | Body | Rust | Cyrius | Cyrius / Rust |
|---|---|---|---|---|
| `atomic/spectral_line_1000` | every line n1 < n2 ≤ 10 for Z = 1..10 (450 calls) | 0.279 µs | 11.9 µs | 43× |
| `atomic/electron_config_36` | the configurations of Z = 1..36 | 1.77 µs (a new `Vec` each) | 3.32 µs (a caller array) | 1.9× |
| `atomic/ionization_energy_118` | every first ionization energy | 69.5 ns | 748 ns | 11× |
| `atomic/radial_wavefunction_100` | R₃₂(0.1·i a₀), i = 0..99 | 4.53 µs | 10.6 µs | 2.3× |
| `atomic/einstein_a_to_n2_upto_n10` | A for np → 2s and nd → 2p, n = 3..10 | 8.25 µs | 25.4 µs | 3.1× |
| `atomic/radial_wavefunction_n10_100` | R₁₀,₃(0.5·i a₀), i = 0..99 | 8.57 µs | 28.3 µs | 3.3× |
| `atomic/lamb_shift_nlj_all_n4` | the j = l + 1/2 shift of every (n, l) with n ≤ 4 | 103 ns | 640 ns | 6.2× |

**Reading the gap.** The bodies that compute (radial functions, Einstein A, configurations) are 2–3× Rust. The
call-bound ones are further off: `spectral_line_1000` is 450 calls of three divisions, which LLVM hoists and
pipelines across the loop (0.6 ns a call), while Cyrius makes each a call returning a `Result` pair (26 ns). The
ionization-energy lookup is the same story at 6 ns a call.

**Two optimizations, measured.**
- **`#inline` on the u32 / i32 range checks.** `_tm_u32_ok` and `_tm_i32_ok` are now branch-free single
  expressions, so `#inline` replays them at each call. `spectral_line_1000` went from 14.8 µs (53×) to 11.9 µs and
  `lamb_shift_nlj_all_n4` from 704 ns to 640 ns. Writing the checks out by hand reached 10.4 µs, which isn't worth
  the clutter.
- **The radial dipole integral, hoisted.** Rust recomputes pow(2/n, i), pow(2/n′, j) and the factorial product
  p!/c^(p+1) for every term of the double sum. The port computes the pows once per i and per j, and the products
  as one running product, so the calls and multiplications are the same and so are the bits. A Rust-shaped
  version timed 36.1 µs (4.4×) for `einstein_a_to_n2_upto_n10`; the hoisted one is 25.4 µs. All 2,886 Einstein
  golden rows stay 0 ulp.

## M4 Reactions & scattering (2026-11-08)

| Bench | Body | Rust | Cyrius | Cyrius / Rust |
|---|---|---|---|---|
| `scattering/rutherford_1000` | 5 MeV α on Au at θ = iπ/1001, i = 1..1000 | 6.55 µs | 62.2 µs | 9.5× |
| `scattering/pair_production_1000` | Pb at E_γ = 1.1 + i MeV, i = 0..999 (both Maximon branches) | 16.6 µs | 101.5 µs | 6.1× |

**Reading the gap.** Each Rutherford call is one sin plus a few operations, and sin dominates: Cyrius's `_tm_sin` takes
48 ns, while Rust's whole call, sin included, takes 6.5 ns. Pair production is mostly one log. The port uses its own
`_tm_sin` / `_tm_cos` / `_tm_log` because the port-parity rule requires bit-identical primitives for these formulas
(port-parity.md, M4). Measured on 1000 calls each, that exactness costs about 30%:

| Primitive | Cyrius builtin | The port's exact transcription |
|---|---|---|
| sin | `f64_sin`: 37.0 ns | `_tm_sin`: 48.1 ns |
| ln | `f64_ln` (x87): 37.8 ns; `_f64_ln_polyfill`: 56.4 ns | `_tm_log`: 53.8 ns |

## M6 Optics (2026-11-08)

Rust's suite has no optics bench, so the Rust column is the `Instant` method (median of 21 batches of 200 calls,
`black_box` on every input and result), against the Rust prakash 1.2.0.

| Bench | Body | Rust | Cyrius | Cyrius / Rust |
|---|---|---|---|---|
| `optics/balmer_spd_401` | the six Balmer lines as a 401-sample SPD, 380–780 nm at 1 nm, FWHM 2 nm | 12.4 µs (Instant) | 68.1 µs | 5.5× |
| `optics/spectral_series_lyman_10` | the Lyman series n = 2..=10 with A-value intensities | 7.32 µs (Instant) | 14.1 µs | 1.9× |

The SPD is 2,406 exp calls (401 samples × 6 lines), so the gap is mostly `f64_exp`. The Lyman series is mostly
Einstein A, whose hoisted dipole integral (M3) keeps it within 2× of Rust.

Re-measured on prakash 2.15.2 (2026-11-09), two runs each: `balmer_spd_401` 68.2 and 68.6 µs, and
`spectral_series_lyman_10` 14.1 and 14.2 µs. Both are unchanged, as expected: the prakash code they call is
byte-identical.

## Chrono bridge (2026-11-09, 2.0.1)

Rust's suite has no bridge bench, so the Rust column is the `Instant` method, as for M6 (median of 21 batches of 200
calls, `black_box` on every input and result).

| Bench | Body | Rust | Cyrius | Cyrius / Rust |
|---|---|---|---|---|
| `bridge/utc_to_tai_seconds_1000` | 1000 UTC → TAI conversions, year 1955 + k mod 81 and month 1 + k mod 12 | 4.34 µs (Instant) | 51.8 µs | 12× |

The bridge is one add on top of `leap_seconds_at`, so the time is the lookup. Both sides do the same forward scan of
the 28-entry table with an early exit (M5 ported it as written). Rust compiles that scan, and the body's two
constant modulos, to tight code. Cyrius pays a typed-array load per field per entry and two integer divisions per
call. That puts it with the call-bound benches of M3 (6–43×).

## Clock bridge (2026-12-08, 2.1.0)

Rust's suite has no clock bench, so the Rust column is the `Instant` method, as for the chrono bridge (median of 21
batches of 200 calls, `black_box` on every input and result; three runs agreed to 0.3%). Toolchains: rustc 1.100.0
(release); Cyrius 6.7.18.

| Bench | Body | Rust | Cyrius | Cyrius / Rust |
|---|---|---|---|---|
| `bridge/simulation_clock_1000` | a clock re-rated 1000 times, at TAI k to the rate (k mod 4) × 0.5, read 0.5 s after each | 3.42 µs (Instant) | 22.3 µs | 6.5× |
| `bridge/time_context_from_clock_1000` | 1000 contexts of a 10× clock at TAI k, each read for its elapsed time, rate and paused flag | 2.23 µs (Instant) | 38.3 µs | 17× |

Both bodies are a few flops per step, so the time is calls. Rust inlines each step, the 32-byte context included,
into straight-line code. Cyrius makes about four calls per clock step and eight per context. Each call copies a
24- or 32-byte struct by value, and `from_simulation_clock` alone makes four calls (`is_paused`, `simulation_time`,
`multiplier` and a variant constructor). That puts both with the call-bound benches of M1 and M3
(6–43×). A bhava tick reads one context, about 38 ns.

The same run re-measured the existing benches. `decay/*` doesn't call `activity_bq`, so the private
`_tm_decay_constant` doesn't reach a timed body; those benches are unchanged within noise (`decay_chain_10` 5.21 µs,
`bateman_chain_3` 5.43 µs).

## Science bridges and Cyrius 6.7.24 (2026-12-24, 2.2.0)

The host was busy for this section (load average 60–75 on 16 threads), so it gives the **fastest batch** over many
runs instead of an average, and its times don't compare with the sections above. Within the section, both columns of a
table were measured in alternation on the same busy host. For scale, Rust's `lorentz_gamma_1000` took 5.68 µs in the
same runs, against 4.63 µs when the host was quiet.

**The two new benches.** Rust's suite has none for these bodies, so the Rust column is the `Instant` method (fastest of
the batches). Toolchains: rustc 1.100.1 (release); Cyrius 6.7.24.

| Bench | Body | Rust | Cyrius | Cyrius / Rust |
|---|---|---|---|---|
| `bridge/valence_118` | the valence electrons of every element, Z = 1..118 | 19.8 µs (Instant) | 35.3 µs | 1.8× |
| `bridge/transitions_to_wavelengths_1000` | 1000 energies to wavelengths, 110 of them not positive and skipped | 2.42 µs (Instant) | 4.82 µs | 2.0× |

`atomic_number_to_valence` builds the element's whole configuration, in a caller array here and a `Vec` in Rust, so its
time is `electron_configuration`'s.

**The toolchain.** 2.1.0 built with Cyrius 6.7.18 and prakash 2.15.2, against this release built with 6.7.24 and
2.16.0: 20 runs of each core bench program and 14 of each optics one, interleaved. No bench got slower, and the fastest
batch of each is 16–50% shorter:

| Bench | 6.7.18 | 6.7.24 | Change |
|---|---|---|---|
| `relativity/lorentz_gamma_1000` | 20.7 µs | 10.4 µs | −50% |
| `relativity/invariant_mass_1000` | 252 µs | 163 µs | −35% |
| `particle/properties_all` | 563 ns | 356 ns | −37% |
| `nucleus/binding_energy_1000` | 260 µs | 185 µs | −29% |
| `nucleus/binding_energy_shell_corrected_1000` | 1.95 ms | 1.23 ms | −37% |
| `nucleus/ground_state_spin_parity_100` | 18.4 µs | 12.3 µs | −33% |
| `nucleus/shell_occupation_126` | 20.4 µs | 14 µs | −31% |
| `decay/decay_chain_10` | 9.08 µs | 5.26 µs | −42% |
| `decay/bateman_chain_3` | 9.59 µs | 7.33 µs | −24% |
| `decay/bateman_u238_series_15` | 518 µs | 369 µs | −29% |
| `decay/known_isotopes_all` | 3.35 µs | 2.80 µs | −16% |
| `atomic/spectral_line_1000` | 19.5 µs | 11.9 µs | −39% |
| `atomic/electron_config_36` | 6.75 µs | 4.58 µs | −32% |
| `atomic/ionization_energy_118` | 1.13 µs | 784 ns | −30% |
| `atomic/radial_wavefunction_100` | 15.9 µs | 13.2 µs | −17% |
| `atomic/einstein_a_to_n2_upto_n10` | 38.3 µs | 22.6 µs | −41% |
| `atomic/radial_wavefunction_n10_100` | 51.3 µs | 33.8 µs | −34% |
| `atomic/lamb_shift_nlj_all_n4` | 968 ns | 638 ns | −34% |
| `scattering/rutherford_1000` | 111 µs | 64.2 µs | −42% |
| `scattering/pair_production_1000` | 185 µs | 91.8 µs | −50% |
| `timekeeping/atomic_instant_add_seconds_1000` | 64.8 µs | 46.1 µs | −29% |
| `bridge/utc_to_tai_seconds_1000` | 106 µs | 81.5 µs | −23% |
| `bridge/simulation_clock_1000` | 36.4 µs | 29.2 µs | −20% |
| `bridge/time_context_from_clock_1000` | 75.2 µs | 57.8 µs | −23% |
| `optics/balmer_spd_401` | 135 µs | 88.2 µs | −34% |
| `optics/spectral_series_lyman_10` | 22.1 µs | 12.7 µs | −43% |

A whole run of the core bench program takes 1.3 s of CPU time instead of 1.8–1.95 s, though it has two more benches.

One function timed here changed in tanmatra: `known_isotope` now checks its index. Its row was measured again with the
check (20 more interleaved runs, 2026-12-25). Without and with it on 6.7.24, 40 alternating runs of that bench alone gave
the same fastest batch within 0.5% and medians of 3.78 and 3.84 µs. Everything else is the compiler and the libraries.
