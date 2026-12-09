# 0008 — Port SimulationClock and TimeContext as structs, without JSON, in 2.1.0

**Status**: Accepted. The release number (§4) is the maintainer's to confirm when tagging
**Date**: 2026-12-08

## Context

bhava, the AGNOS personality engine, is porting to Cyrius. Its port pins tanmatra 2.0.2 under the feature
`atomic_time`, and its `atomic_time` bridge lands at its M10. In bhava 2.1.0's Rust, which is frozen as bhava's
oracle, all 11 public functions of `src/atomic_time.rs` take a `&TimeContext`. They call its `effective_elapsed_s`,
`multiplier`, `is_paused` and `is_real_time`. Its tests, doc examples and benches build contexts with
`TimeContext::real_time`, `TimeContext::from_simulation_clock` and `tai_seconds`. They build clocks with
`SimulationClock::new`, `set_multiplier`, `pause`, `resume` and `simulation_time`.

tanmatra 2.0.2 has neither type. The port plan deferred both "until bhava ports" (and `SimulationClock` until kiran
and joshua port). That condition is now met. The maintainer's rule, as of 2026-12-08: a problem a sibling finds in
tanmatra is fixed here and shipped as a release, never worked around in the sibling. Without these types, bhava would
carry a stand-in, `BhvTimeContext`, which splits a tanmatra type across two libraries.

The Rust that bhava links is tanmatra 1.2.1's `src/bridge.rs`: `SimulationClock` at line 240 and `TimeContext` at
line 321. It is textually identical, tests included, to the 1.3.0 oracle's `rust-old/src/bridge.rs:276` and `:357`
(diffed 2026-12-08). The port transcribes it from that text.

Four questions needed answers before any code:
1. **The form.** `TimeContext` is a `#[non_exhaustive]` enum whose variants carry fields:
   `RealTime { tai_seconds }`, `Simulated { tai_seconds, sim_elapsed_s, multiplier }` and
   `Paused { tai_seconds, sim_elapsed_s }`. tanmatra's naming rule maps an enum's methods to `snake(enum)_method`.
   Applied literally, that gives bare, collision-prone names such as `time_context_multiplier`. Collisions are a real
   risk: kimiya 2.0.1's public `decay_constant` and `q_value` already collide with tanmatra's. A Cyrius enum can't
   hold fields, and a `: stack` payload enum carries one word and can't nest in a value-form `Result` (port plan §5,
   `ElectronAffinity`).
2. **The transcription.** bhava's parity rows depend on Rust's exact behavior at the edges: NaN, ±∞, −0.0 and
   negative rates.
3. **JSON.** Rust derives `Serialize` and `Deserialize` on both types, and has 3 serde tests for them. bhava has 2
   serde round-trip tests (`atomic_time.rs:364-378`). tanmatra carries JSON only for exchange types, and only once a
   Cyrius consumer exchanges them (roadmap).
4. **The release.** New public API is a minor. The roadmap had reserved 2.1.0 for atomic structure, which has not
   started.

## Decision

### 1. The form: a struct with a kind enum

A Rust enum whose variants carry fields becomes `struct Tm<Name>` with an impl block. Its kind is a separate
append-only enum named for the Rust variants, and its fields are the union of the variants' fields:

```cyrius
enum TmTimeContextKind {
    TM_TIME_CONTEXT_REAL_TIME = 0;
    TM_TIME_CONTEXT_SIMULATED = 1;
    TM_TIME_CONTEXT_PAUSED = 2;
}
const TM_TIME_CONTEXT_COUNT = 3;

struct TmTimeContext { kind: i64; tai_seconds: f64; sim_elapsed_s: f64; multiplier: f64; }
struct TmSimulationClock { origin_tai_s: f64; accumulated_s: f64; multiplier: f64; }
```

The member names follow the generated-enum rule, `TM_` + snake(Rust enum) + `_` + snake(variant). So the golden
token `e:TimeContext.RealTime` is `TM_TIME_CONTEXT_REAL_TIME`.

The methods keep Rust's names under the struct's prefix:

| Rust | Cyrius |
|---|---|
| `SimulationClock::new(origin_tai_s)` | `TmSimulationClock_new(origin_tai_s: f64): TmSimulationClock` |
| `clock.simulation_time(t)` | `TmSimulationClock_simulation_time(self, t: f64): f64` |
| `clock.multiplier()` | `TmSimulationClock_multiplier(self): f64` |
| `clock.is_paused()` | `TmSimulationClock_is_paused(self): i64` (0/1) |
| `clock.set_multiplier(t, m)` | `TmSimulationClock_set_multiplier(self, t: f64, m: f64): TmSimulationClock` |
| `clock.pause(t)`, `clock.resume(t)` | `TmSimulationClock_pause(self, t: f64)`, `TmSimulationClock_resume(self, t: f64)` |
| `TimeContext::real_time(tai)` | `TmTimeContext_real_time(tai: f64): TmTimeContext` |
| `TimeContext::from_simulation_clock(&clock, t)` | `TmTimeContext_from_simulation_clock(clock: *TmSimulationClock, t: f64): TmTimeContext` |
| `ctx.tai_seconds()`, `ctx.effective_elapsed_s()`, `ctx.multiplier()` | `TmTimeContext_tai_seconds(self): f64`, `TmTimeContext_effective_elapsed_s(self): f64`, `TmTimeContext_multiplier(self): f64` |
| `ctx.is_paused()`, `ctx.is_real_time()` | `TmTimeContext_is_paused(self): i64`, `TmTimeContext_is_real_time(self): i64` |
| `TimeContext::Simulated { tai_seconds, sim_elapsed_s, multiplier }` (variant literal) | `TmTimeContext_simulated(tai_seconds: f64, sim_elapsed_s: f64, multiplier: f64)` |
| `TimeContext::Paused { tai_seconds, sim_elapsed_s }` (variant literal) | `TmTimeContext_paused(tai_seconds: f64, sim_elapsed_s: f64)` |

Some details of the form:
- **`self` is untyped**, so a caller passes a value (`ctx.multiplier()`) or a pointer
  (`TmTimeContext_multiplier(&ctx)`). `from_simulation_clock` takes `*TmSimulationClock`, as Rust takes
  `&SimulationClock`.
- **Results are returned by value.** Nothing allocates, and the module has no global beyond the kind enum.
- **The layout is canonical.** A field its variant lacks is +0.0: `real_time` zeroes `sim_elapsed_s` and
  `multiplier`, and `paused` zeroes `multiplier`. So two contexts of one variant hold the same bytes exactly when
  Rust's derived `PartialEq` says they are equal (NaN and ±0 aside), and a serializer never reads garbage.
- **The accessors answer by kind**, as Rust's `match` does. `multiplier()` is 1.0 for RealTime and 0.0 for Paused,
  whatever the stored field. A hand-built context whose kind is outside the enum, which Rust can't hold, gets NaN from
  an f64 accessor and 0 from a predicate (port plan §5, *Names*).
- **Every field is public**, including the clock's three, which Rust keeps private. Together with the per-variant
  constructors, this lets a consumer build any value serde can (§3).

Both types live in a new module, `src/clock.cyr`. It reads no table and needs only `numerics.cyr` (`_tm_nan`). It
comes last in `[lib]` and `[lib.optics]`. A clock-only profile, `[lib.clock]` = numerics → clock, is therefore a
one-line change if a consumer wants one. None does yet: bhava's gated builds fit, and the cyrius issue behind the
size concern (DCE keeps dead globals) would make the profile moot.

### 2. An exact transcription

As in Rust:
- **The constructors are infallible and validate nothing.** NaN, ±∞ and negative values pass through, and a
  consumer sanitizes on its own side (bhava's rate scales do).
- **`simulation_time` is `accumulated + multiplier × (current − origin)`**, in that order.
- **`is_paused` is an IEEE `multiplier == 0.0` on a typed f64.** −0.0 is paused, and NaN is not.
- **`set_multiplier`, `pause` and `resume` return a new clock** and leave the receiver as it was.
- **`from_simulation_clock` tests `is_paused` first.** It gives Paused with the clock's simulation time, or
  Simulated with that time and the clock's rate.

The golden corpus gains 23,719 `bridge.tsv` rows (the grid is in `scripts/oracle/src/m_bridge.rs`).
- A clock is three f64 tokens. Rust's fields are private, so the oracle reads them from the clock's `Debug`
  rendering (shortest round-trip floats). It proves them against `multiplier()` and `simulation_time` at 37 instants
  before writing a row.
- A context is four tokens: `e:TimeContext.<Variant>`, then the three fields, with a field the variant lacks as +0.0.
- The accessors, `new` and `real_time` are class A. `simulation_time`, `set_multiplier`, `pause`, `resume` and
  `from_simulation_clock` are class B.
- **Every row is 0 ulp on x86_64 ELF, x86_64 PE and aarch64.** `validate.py` recomputes all of them in Python from
  the Rust text.

### 3. Not exchange types: the serde form is documented, and no codec ships

Under the roadmap's rule, JSON waits on a Cyrius consumer that exchanges a type. bhava does not exchange these. Its
two serde tests compare values after a round trip (`tai_seconds`, `simulation_time(200)`), not bytes, and no bhava
2.1.0 document embeds a `TimeContext`. So tanmatra ships no codec, and Rust's 3 serde tests are recorded n/a in the
Rust-test ledger. bhava writes its own codec on its bayan, which its core carries anyway, from the public fields and
constructors.

The wire form is serde's default derive. It was checked on 2026-12-08 with serde_json 1.0.154 (bhava 2.1.0's lock)
against `rust-old/`:

```text
SimulationClock  {"origin_tai_s":100.0,"accumulated_s":0.0,"multiplier":5.0}
TimeContext      {"RealTime":{"tai_seconds":12345.0}}
                 {"Simulated":{"tai_seconds":1000.0,"sim_elapsed_s":5000.0,"multiplier":2.5}}
                 {"Paused":{"tai_seconds":500.0,"sim_elapsed_s":-0.0}}
```

- **Writing.** Fields come in declaration order. A float is written in its shortest round-trip form, with `.0` when
  integral, −0.0 as `-0.0` and large exponents as `1e+16`. A non-finite field is written `null`.
- **Reading.** Fields may come in any order, integer literals are accepted (`100` is 100.0), and an unknown field is
  ignored (checked on the clock). A missing field, an unknown variant, a bare `"RealTime"` and a `null` field are
  each an error. So a context or clock holding NaN or ±∞ does not round-trip in Rust either.

The kind names (`RealTime`, `Simulated`, `Paused`), the field names and the field order are part of tanmatra's 2.x
contract for these types.

If a Cyrius consumer ever exchanges them, they become exchange types. Then the codec goes in a profile of its own,
so bayan stays out of the core bundle, the 3 Rust serde tests are ported, and this section is superseded.

### 4. The release: 2.1.0

The types add public API and change none, so this is a minor. By the roadmap, a bridge "takes the next free minor"
once its consumer is in Cyrius, and bhava is blocked now. Atomic structure had the 2.1.0 slot, but it has not started
and no consumer waits on it, so it moves to 2.2.0, and simulation support to 2.3.0. The maintainer confirms the
number when tagging.

## Consequences

- **Positive:**
  - bhava drops `BhvTimeContext`. Its `atomic_time` bridge calls tanmatra's own types, and it re-pins tanmatra
    2.1.0. kiran and joshua get the same `SimulationClock` when they port.
  - The form is a rule for later data-carrying enums: struct plus kind, Rust's method names under `Tm`, and a
    canonical zero.
  - The surface-parity check covers the 14 items (bridge 18/18). The Rust-test ledger moves 11 tests out of
    *deferred*: 8 ported, 3 n/a.
- **Negative:**
  - tanmatra now owns API that Rust doesn't have: two variant constructors, and clock fields that Rust kept
    private. Both are 2.x API from now on, append-only.
  - tanmatra ships no codec. Each consumer that needs JSON reproduces the form above, and tanmatra must keep that
    form stable.
- **Neutral:**
  - Atomic structure and simulation support each move one minor later.
  - In the same release, tanmatra's own `activity_bq` calls a private `_tm_decay_constant`, so a program that
    also links kimiya no longer silently swaps kimiya's into it. The roadmap records the 3.0 plan for the bare
    public names.

## Alternatives considered

- **The literal enum rule:** `time_context_multiplier(ctx)` and the like as free functions over a packed value.
  Rejected. The names are bare and collision-prone, and no packed word holds three f64s anyway.
- **A `: stack` payload enum.** Rejected. It carries one payload word, so it can't hold Simulated's three fields, and
  it can't nest in a value-form `Result` (the M3 `ElectronAffinity` precedent).
- **One struct per variant** (`TmRealTime`, `TmSimulated`, `TmPaused`). Rejected. bhava's bridge takes a context of
  any variant, which needs a tagged form anyway.
- **Leaving a variant's unused fields as the caller left them.** Rejected. Byte equality and any serializer would
  then depend on leftover values.
- **Exchange types with codecs** on bayan in a `[lib.json]` profile. Rejected for now. No consumer exchanges these
  types, and it would add tanmatra's first bayan dependency. bayan's printer is also shortest-or-near-shortest
  (Grisu2), so a byte match with serde_json isn't guaranteed.
- **A later minor, after atomic structure.** Rejected. Atomic structure has no waiting consumer, and bhava is blocked
  now.
- **The types in `src/bridge.cyr`.** Rejected. The chrono bridge there sits on the leap-second table, and a
  table-free module keeps a clock-only profile possible.
- **A clock-only profile now.** Deferred until a consumer asks (§1).
