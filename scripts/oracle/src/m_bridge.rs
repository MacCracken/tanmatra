//! `bridge.tsv` — the grid for `tanmatra::bridge`'s chrono bridge (port plan §6, the first
//! bridge release, 2.0.1) and its `SimulationClock` and `TimeContext` (2.1.0, ADR 0008). The
//! rest of `bridge.rs` waits on its consumers and has no rows yet.
//!
//! - **`utc_date_to_tai_offset`** (class A): years 1955–2035 × months 0–13, as M5's leap
//!   lookups, plus the i32 and u8 edges (`i32::MIN`, `i32::MAX`, year 0, month 255).
//! - **`tai_to_utc_seconds` and `utc_to_tai_seconds`** (class B: one add or subtract): every
//!   month where ΔAT changes and the month before it, found through the public
//!   `leap_seconds_at` and so covering every ΔAT value 0 and 10–37, plus the edge dates. Each is
//!   crossed with the float specials, the 2⁵³ neighbourhood (where ±ΔAT rounds), the Rust
//!   tests' 1e6 s, realistic TAI seconds since 1958 and a signed log-uniform sweep.
//! - **`SimulationClock`** (2.1.0): `new` (class A) over the instants below; `multiplier` and
//!   `is_paused` (A) and `simulation_time`, `pause`, `resume` and `set_multiplier` (B: one
//!   multiply-add) on a set of clocks. The clocks are built through the public API: fresh ones,
//!   the Rust tests' and bhava's, every special rate, and seeded chains of re-ratings. A clock's
//!   fields are private in Rust, so a receiver or result is read from its `Debug` rendering and
//!   proven against `multiplier()` and `simulation_time` before a row is written.
//! - **`TimeContext`** (2.1.0): `real_time` (A) and `from_simulation_clock` (B) on the same
//!   clocks and instants, and the five accessors (A) on every variant, built as Rust's variant
//!   literals over special and ordinary fields. A context is four tokens: its variant
//!   (`e:TimeContext.RealTime`) and the union of the variants' fields in first-declaration order
//!   (`tai_seconds`, `sim_elapsed_s`, `multiplier`), a field its variant lacks as +0.0. That is
//!   the Cyrius `TmTimeContext`'s canonical layout.

use crate::grids::{Rng, specials};
use crate::tsv::{Class, Module, Tok, b, f, i};
use tanmatra::bridge::{self as br, SimulationClock, TimeContext};
use tanmatra::timekeeping as tk;

/// (year, month) pairs: each month where ΔAT changes, the month before it, and the edges.
fn dates() -> Vec<(i32, u8)> {
    let mut v = Vec::new();
    let mut prev = tk::leap_seconds_at(1955, 12);
    for year in 1956..=2035 {
        for month in 1..=12u8 {
            let now = tk::leap_seconds_at(year, month);
            if now != prev {
                v.push(if month == 1 {
                    (year - 1, 12)
                } else {
                    (year, month - 1)
                });
                v.push((year, month));
            }
            prev = now;
        }
    }
    v.extend([
        (1960, 1),
        (2020, 1),
        (2020, 6),
        (2035, 12),
        (0, 0),
        (i32::MIN, 0),
        (i32::MAX, 255),
    ]);
    v
}

fn seconds() -> Vec<f64> {
    let mut v = specials();
    let two53 = 9_007_199_254_740_992.0;
    v.extend([
        0.5,
        0.1,
        37.0,
        -37.0,
        1e6,
        -1e6,
        1.9e9,
        2.1e9,
        1e-300,
        1e18,
        -1e18,
        two53,
        two53 - 1.0,
        two53 + 2.0,
        two53 / 2.0 + 0.5,
        -two53,
        f64::MIN,
    ]);
    let mut rng = Rng::new(0x6272_6964_6765);
    for _ in 0..8 {
        v.push(rng.uniform(0.0, 2.5e9));
    }
    for _ in 0..8 {
        v.push(rng.signed_log_uniform(-3.0, 20.0));
    }
    v
}

pub fn emit() -> Module {
    let mut m = Module::new("bridge");

    let mut ym: Vec<(i32, u8)> = Vec::new();
    for year in 1955..=2035 {
        for month in 0..=13u8 {
            ym.push((year, month));
        }
    }
    for year in [i32::MIN, -1, 0, 1, 9999, i32::MAX] {
        for month in [0, 1, 6, 12, 13, 255u8] {
            ym.push((year, month));
        }
    }
    for (year, month) in ym {
        m.row(
            "utc_date_to_tai_offset",
            Class::A,
            &[i(year), i(month)],
            &[i(br::utc_date_to_tai_offset(year, month))],
        );
    }

    let secs = seconds();
    for (year, month) in dates() {
        for &s in &secs {
            let ins = [f(s), i(year), i(month)];
            m.row(
                "tai_to_utc_seconds",
                Class::B,
                &ins,
                &[f(br::tai_to_utc_seconds(s, year, month))],
            );
            m.row(
                "utc_to_tai_seconds",
                Class::B,
                &ins,
                &[f(br::utc_to_tai_seconds(s, year, month))],
            );
        }
    }
    clock_rows(&mut m);
    m
}

// ── SimulationClock and TimeContext (the kiran/joshua and bhava bridges, 2.1.0) ────────

/// Bit-identical, or both NaN.
fn same(x: f64, y: f64) -> bool {
    #[allow(clippy::eq_op)]
    let both_nan = x != x && y != y;
    x.to_bits() == y.to_bits() || both_nan
}

/// The TAI instants the clocks and contexts are read at: the float specials, the Rust tests'
/// and bhava's instants, TAI seconds since 1958 today, the 2⁵³ edge, and seeded sweeps.
fn instants() -> Vec<f64> {
    let mut v = specials();
    v.extend([
        5.0,
        10.0,
        25.0,
        100.0,
        150.0,
        200.0,
        210.0,
        3600.0,
        86400.0,
        -3600.0,
        -1e-13,
        1.9e9,
        2.1e9,
        9_007_199_254_740_992.0,
        1e18,
    ]);
    let mut rng = Rng::new(0x0074_6169);
    for _ in 0..6 {
        v.push(rng.uniform(0.0, 2.5e9));
    }
    for _ in 0..6 {
        v.push(rng.signed_log_uniform(-3.0, 20.0));
    }
    v
}

/// Clock rates: the float specials (0.0 and -0.0 pause; NaN does not), the Rust tests' and
/// bhava's rates, the extremes and a seeded sweep.
fn rates() -> Vec<f64> {
    let mut v = specials();
    v.extend([
        0.5, 2.0, 2.5, 3.0, 5.0, 10.0, -2.0, 0.1, 60.0, 1e300, 1e-300,
    ]);
    let mut rng = Rng::new(0x7261_7465);
    for _ in 0..4 {
        v.push(rng.log_uniform(-3.0, 4.0));
    }
    v
}

/// Clocks built through the public API: fresh ones, the Rust tests' and bhava's, one at every
/// special rate, and seeded chains of 1–4 pauses, resumes and re-ratings at increasing TAI.
fn clocks() -> Vec<SimulationClock> {
    let mut v: Vec<SimulationClock> = [
        0.0,
        -0.0,
        100.0,
        1000.0,
        -1e6,
        2.1e9,
        1e-300,
        f64::MAX,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NAN,
    ]
    .into_iter()
    .map(SimulationClock::new)
    .collect();
    let z = SimulationClock::new(0.0);
    v.extend([
        z.set_multiplier(0.0, 10.0),
        z.pause(10.0),
        z.pause(10.0).resume(20.0),
        z.set_multiplier(0.0, 0.5),
        SimulationClock::new(1000.0).set_multiplier(1000.0, 2.0),
        z.set_multiplier(0.0, 3.0),
        z.pause(5.0),
        SimulationClock::new(100.0).set_multiplier(100.0, 5.0),
        z.set_multiplier(0.0, 5.0),
        z.set_multiplier(0.0, 2.0),
        z.pause(0.0),
        z.pause(50.0),
        z.pause(150.0),
        z.pause(150.0).resume(200.0),
    ]);
    for m in [
        -0.0,
        -2.0,
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::MAX,
        1e-300,
    ] {
        v.push(z.set_multiplier(0.0, m));
    }
    let mut rng = Rng::new(0x0063_6c6f_636b);
    for _ in 0..40 {
        let mut t = rng.uniform(0.0, 2.5e9);
        let mut c = SimulationClock::new(t);
        for _ in 0..rng.int(1, 4) {
            t += rng.log_uniform(-2.0, 6.0);
            c = match rng.int(0, 2) {
                0 => c.pause(t),
                1 => c.resume(t),
                _ => c.set_multiplier(t, rng.signed_log_uniform(-3.0, 3.0)),
            };
        }
        v.push(c);
    }
    v
}

/// A clock's three private fields, `origin_tai_s`, `accumulated_s` and `multiplier`, as tokens.
/// They are read from the clock's `Debug` rendering, whose floats are the shortest that
/// round-trip, and proven before use: `multiplier()` and `simulation_time(x)` at every instant
/// must be bit-identical to what the fields give.
fn clock(c: &SimulationClock) -> [Tok; 3] {
    let dbg = format!("{c:?}");
    let field = |name: &str| -> f64 {
        let key = format!("{name}: ");
        let at = dbg
            .find(&key)
            .unwrap_or_else(|| panic!("no {name} in {dbg}"))
            + key.len();
        let rest = &dbg[at..];
        let end = rest.find([',', ' ', '}']).unwrap_or(rest.len());
        rest[..end]
            .parse::<f64>()
            .unwrap_or_else(|e| panic!("{name} in {dbg}: {e}"))
    };
    let (o, a, m) = (
        field("origin_tai_s"),
        field("accumulated_s"),
        field("multiplier"),
    );
    assert!(
        same(c.multiplier(), m),
        "clock field proof failed: multiplier of {dbg}"
    );
    for x in instants() {
        assert!(
            same(c.simulation_time(x), a + m * (x - o)),
            "clock field proof failed: {dbg} at {x:?}"
        );
    }
    [f(o), f(a), f(m)]
}

/// A context as its four tokens: the variant, then `tai_seconds`, `sim_elapsed_s` and
/// `multiplier`, a field its variant lacks as +0.0.
fn context(c: &TimeContext) -> [Tok; 4] {
    let (variant, tai, sim, m) = match *c {
        TimeContext::RealTime { tai_seconds } => ("RealTime", tai_seconds, 0.0, 0.0),
        TimeContext::Simulated {
            tai_seconds,
            sim_elapsed_s,
            multiplier,
        } => ("Simulated", tai_seconds, sim_elapsed_s, multiplier),
        TimeContext::Paused {
            tai_seconds,
            sim_elapsed_s,
        } => ("Paused", tai_seconds, sim_elapsed_s, 0.0),
        _ => panic!("a TimeContext variant the oracle does not know: {c:?}"),
    };
    [
        Tok::E("TimeContext", variant.to_string()),
        f(tai),
        f(sim),
        f(m),
    ]
}

/// Inputs: a clock's tokens followed by `more`.
fn with_clock(c: &SimulationClock, more: &[Tok]) -> Vec<Tok> {
    let mut v = clock(c).to_vec();
    v.extend_from_slice(more);
    v
}

fn clock_rows(m: &mut Module) {
    let ts = instants();
    let cs = clocks();
    for &t in &ts {
        m.row(
            "SimulationClock::new",
            Class::A,
            &[f(t)],
            &clock(&SimulationClock::new(t)),
        );
    }
    for c in &cs {
        m.row(
            "SimulationClock::multiplier",
            Class::A,
            &clock(c),
            &[f(c.multiplier())],
        );
        m.row(
            "SimulationClock::is_paused",
            Class::A,
            &clock(c),
            &[b(c.is_paused())],
        );
        for &t in &ts {
            let ins = with_clock(c, &[f(t)]);
            m.row(
                "SimulationClock::simulation_time",
                Class::B,
                &ins,
                &[f(c.simulation_time(t))],
            );
            m.row(
                "SimulationClock::pause",
                Class::B,
                &ins,
                &clock(&c.pause(t)),
            );
            m.row(
                "SimulationClock::resume",
                Class::B,
                &ins,
                &clock(&c.resume(t)),
            );
            m.row(
                "TimeContext::from_simulation_clock",
                Class::B,
                &ins,
                &context(&TimeContext::from_simulation_clock(c, t)),
            );
        }
        for t in [0.0, 150.0, 2.1e9, f64::NAN] {
            for r in rates() {
                m.row(
                    "SimulationClock::set_multiplier",
                    Class::B,
                    &with_clock(c, &[f(t), f(r)]),
                    &clock(&c.set_multiplier(t, r)),
                );
            }
        }
    }

    // Contexts: every variant, as Rust's variant literals, over special and ordinary fields.
    let mut ctxs: Vec<TimeContext> = Vec::new();
    for &t in &ts {
        m.row(
            "TimeContext::real_time",
            Class::A,
            &[f(t)],
            &context(&TimeContext::real_time(t)),
        );
        ctxs.push(TimeContext::real_time(t));
    }
    let tais = [0.0, 42.0, 1000.0, 2.1e9, f64::NEG_INFINITY, f64::NAN];
    let sims = [0.0, -0.0, 50.0, 5000.0, -1e-13, f64::INFINITY, f64::NAN];
    for tai_seconds in tais {
        for sim_elapsed_s in sims {
            ctxs.push(TimeContext::Paused {
                tai_seconds,
                sim_elapsed_s,
            });
            for multiplier in rates() {
                ctxs.push(TimeContext::Simulated {
                    tai_seconds,
                    sim_elapsed_s,
                    multiplier,
                });
            }
        }
    }
    for c in &ctxs {
        let ins = context(c);
        m.row(
            "TimeContext::tai_seconds",
            Class::A,
            &ins,
            &[f(c.tai_seconds())],
        );
        m.row(
            "TimeContext::effective_elapsed_s",
            Class::A,
            &ins,
            &[f(c.effective_elapsed_s())],
        );
        m.row(
            "TimeContext::multiplier",
            Class::A,
            &ins,
            &[f(c.multiplier())],
        );
        m.row(
            "TimeContext::is_paused",
            Class::A,
            &ins,
            &[b(c.is_paused())],
        );
        m.row(
            "TimeContext::is_real_time",
            Class::A,
            &ins,
            &[b(c.is_real_time())],
        );
    }
}
