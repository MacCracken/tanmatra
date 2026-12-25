# Development Roadmap

**Forward-facing only.** This lists what is not done yet. Shipped work is in [`CHANGELOG.md`](../../CHANGELOG.md),
the port's milestones (M0–M7 and the 2.0.0–2.2.0 releases) are in the [port plan](tanmatra-port-plan.md)'s tracking
table, and live status is in [`state.md`](state.md). A finished item is deleted from here, not checked off.

## How releases are picked

- **Patches (2.x.y):** fixes, upstream follow-ups, new tests of existing functions, and work that just missed a
  release.
- **Minors (2.x.0):** new public functions. Each keeps the whole 2.0 API, so a consumer upgrades without changes.
- **3.0.0:** the only release that may break the 2.x API. One breaking change is planned: prefixed names for the bare
  public functions (*Names* below). The backlog below holds the research-scale items, which have no design yet.

Work that ports Rust code has its parity reference in `rust-old/` and gets golden rows from `scripts/oracle/`, as the
port did. New physics has no Rust counterpart, so there are no golden rows to match. Instead, each new function is
pinned by reference-value tests against a cited primary source (CODATA, NIST, PDG, NNDC). Their bounds follow the rule
in [`reference-validation.md`](reference-validation.md), and are set before the first comparison. A fix that changes
what Rust 1.3.0 returned needs an ADR first.

## 2.2.x — patches

Nothing is open here: both upstream follow-ups, ganita's `pow(−1, y)` and chrono's dates before 1970, landed with the
Cyrius 6.7.24 pin in 2.2.0.

A cyrius or prakash pin bump ships as a patch once the full cleanliness check passes on x86_64 ELF, x86_64 PE and
aarch64.

## 2.3.0 — atomic structure

The Rust roadmap's v1.1 remainder. Nothing blocks any of it. It moved up a minor twice, for bridges whose consumers had
reached Cyrius: 2.1.0 went to bhava's clock types (ADR 0008) and 2.2.0 to the rest of Rust's `bridge.rs`.

- **Spherical harmonics Y_lm**, the angular part of the hydrogenic wavefunction. The radial part R_nl is already
  ported, to n = 60.
- **Oscillator strengths from first principles:** absorption f-values from the exact hydrogenic radial dipole
  integrals that the Einstein A and B coefficients already use. Reference values come from the NIST ASD.
- **Hartree screening:** effective nuclear charge for multi-electron atoms. Its reference data is chosen and cited
  before the code is written.

## 2.4.0 — simulation support

The Rust roadmap's v1.6. All of it is new physics, tested against reference values.

- **Monte Carlo decay simulation:** stochastic chains over `decay_chain`, tested against Bateman's expectation.
- **Particle transport:** energy loss, range and straggling, against the NIST stopping-power and range tables (PSTAR,
  ASTAR, ESTAR).
- **Detector response functions:** Gaussian smearing.
- **Phase-space generators** for multi-body decays, on `TmFourMomentum`.

Monte Carlo needs a seeded, reproducible generator, and tanmatra has none. The stdlib's `lib/random.cyr` is the
kernel CSPRNG, which can't be seeded, and hisab 3.6.0 exports no generator either. tyche, AGNOS's seeded
non-cryptographic PRNG library, is a candidate, but it would be a new dependency. The release's first decision is which
generator to use, recorded in an ADR, without adding a dependency just for it.

## Later 2.x — the soorat integration and JSON

**The soorat integration**, as `src/soorat.cyr` behind a feature, as optics is: orbital density grids, nucleon
positions, spectral lines and decay-chain graphs, with their 7 Rust tests. It is the last part of the Rust crate that is
neither ported nor recorded as not applicable, apart from the JSON below. soorat reached Cyrius in 2.0.0, so its
consumer no longer blocks it. What is left is work here:
- **The form needs an ADR.** Rust's four structs own nested `Vec`s and `String`s, so the port must decide who owns the
  arrays and strings.
- **The parity class of the nucleon positions.** They are f32 values from std's `cbrt`, `acos`, `sin` and `cos`,
  and Rust's std gives those no fixed result across platforms.
- **The golden grid.** The oracle has no soorat module yet.

**JSON for the exchange types** waits on a Cyrius consumer that exchanges them. The types are `Nucleus`, `Isotope`,
`FourMomentum`, `AtomicInstant` and `NuclearReaction`, with 7 Rust serde tests.
- `#derive(Serialize)` is usable since Cyrius 6.7.19, which fixed the key scan that read past a document's end.
- A bridge type's serde tests port only if that type becomes an exchange type. `SimulationClock` and `TimeContext`
  are not: bhava, their one Cyrius consumer, compares values after its round trips and embeds neither in a document.
  ADR 0008 documents their serde form for a consumer's own codec, and their 3 serde tests are n/a.

## Retiring `rust-old/`

This changes no API, so it ships in whichever release meets the three conditions (port plan §6):
- the soorat integration is ported or explicitly dropped (every bridge is ported);
- the golden corpus and its generators are archived;
- the [Rust-test ledger](rust-test-ledger.md) is closed. Today 14 tests are deferred: the 7 soorat tests and the 7 serde
  tests above.

Dropping an integration or the JSON diverges from Rust, so it takes an ADR.

## Names — the bare public functions, prefixed at 3.0.0

Every public global, struct and enum member carries `Tm`/`TM_`, but 198 public functions in the core bundle keep
Rust's bare names (`decay_constant`, `q_value`, `tai_to_tt`, `leap_seconds_at`, `lorentz_gamma`, …). Cyrius has one
namespace per program, and when two bundles define a name the last definition wins, with only a warning. kimiya (2.0.3)
exports `decay_constant` and `q_value` with other meanings. A scan of the sibling libraries' bundles and the Cyrius
6.7.24 stdlib on 2026-12-24 found no other collision with the core bundle. falak, jyotish, bijli and hisab-mimamsa, the
likely colliders for `tai_to_tt` and `leap_seconds_at`, are in Cyrius now and don't define them.

- **Now (since 2.1.0):** tanmatra's own code calls a private `_tm_` name wherever a sibling exports the same bare
  name, so a collision can't change tanmatra's results: `activity_bq` calls `_tm_decay_constant`. `q_value` has no
  internal caller.
- **A 2.x minor:** add a `tm_`-prefixed alias for each bare public function, keeping the bare name. Agree with kimiya
  which side yields `decay_constant` and `q_value` in the meantime. `scripts/surface_parity.py` checks the aliases.
- **3.0.0:** remove the bare names. Consumers have moved to the aliases by then.

## 3.0.0 backlog

These items are research-scale and unscheduled. None has a design or a primary source yet, and each needs a scope
decision before it is pinned to a release. An item that fits the 2.x API moves up to a 2.x minor.

- Nuclear density functional theory interface
- Feynman diagram computation helpers
- Lattice QCD observable interfaces
- Real-time physics rendering with kiran, beyond the `SimulationClock` bridge
