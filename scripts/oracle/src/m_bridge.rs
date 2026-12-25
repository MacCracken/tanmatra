//! `bridge.tsv` — the grid for `tanmatra::bridge`: the chrono bridge (port plan §6, the first
//! bridge release, 2.0.1), `SimulationClock` and `TimeContext` (2.1.0, ADR 0008), and the
//! bijli, kimiya, prakash, hisab-mimamsa and falak bridges (2.2.0). That is all of `bridge.rs`
//! except its `tai_to_tt`, which only calls timekeeping's, whose rows are in timekeeping.tsv.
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
//! - **The science bridges** (2.2.0): class B (a few flops) except the two integer functions,
//!   `atomic_number_to_valence` over every u8 and `neutron_count` over the u32 edges and a
//!   seeded sweep (A). The float grids hold the specials, each branch point on both sides, the
//!   Rust tests' inputs, physical values (every isotope's half-life, the orbits of real
//!   satellites, the 2000.0 epoch) and seeded sweeps wide enough to overflow and underflow.
//!   `transitions_to_wavelengths` is `v:<len>` and its energies in, `v:<len>` and its
//!   wavelengths out.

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
    science_rows(&mut m);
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

// ── the bijli, kimiya, prakash, hisab-mimamsa and falak bridges (2.2.0) ─────────────────

/// Energies, eV: the specials, the Rust tests' lines, 13.6 eV, 1 keV, 511 keV, and sweeps.
fn energies() -> Vec<f64> {
    let mut v = specials();
    v.extend([
        10.2,
        12.09,
        1.89,
        13.598_434_599_702,
        1_000.0,
        510_998.950_69,
        -10.2,
        -f64::MIN_POSITIVE,
        1e-306,
        1e306,
        tanmatra::constants::HC_EV_NM,
    ]);
    let mut rng = Rng::new(0x6269_6a6c_6931);
    for _ in 0..64 {
        v.push(rng.log_uniform(-3.0, 7.0));
    }
    for _ in 0..64 {
        v.push(rng.signed_log_uniform(-307.0, 307.0));
    }
    v
}

fn wavelengths_row(m: &mut Module, energies: &[f64]) {
    let mut ins = vec![Tok::V(energies.len())];
    ins.extend(energies.iter().map(|&x| f(x)));
    let nm = br::transitions_to_wavelengths(energies);
    let mut out = vec![Tok::V(nm.len())];
    out.extend(nm.iter().map(|&x| f(x)));
    m.row("transitions_to_wavelengths", Class::B, &ins, &out);
}

/// (Z, A) pairs: the u32 edges against each other, Z > A, and a seeded sweep.
fn charge_mass_pairs() -> Vec<(u32, u32)> {
    let edges = [0, 1, 2, 5, 118, 300, 0x7fff_ffff, 0x8000_0000, u32::MAX - 1, u32::MAX];
    let mut v = vec![(6, 12), (10, 5), (2, 4), (92, 238)];
    for z in edges {
        for a in edges {
            v.push((z, a));
        }
    }
    let mut rng = Rng::new(0x6b69_6d69_7961);
    for _ in 0..32 {
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let pair = (rng.int(0, 130) as u32, rng.int(0, 300) as u32);
        v.push(pair);
    }
    v
}

/// (orbital radius m, orbital speed m/s): the ground, LEO, GPS, Galileo and GEO orbits at their
/// circular speeds, the Rust tests' values, the specials, and a sweep.
fn orbits() -> Vec<(f64, f64)> {
    let gm = tanmatra::constants::GM_EARTH;
    let mut v = vec![(26_560_000.0, 3_874.0), (6_371_000.0, 0.0), (6_378_136.6, 465.1)];
    for a in [6_778_137.0, 26_561_750.0, 29_600_318.0, 42_164_169.0, 384_399_000.0] {
        v.push((a, libm::sqrt(gm / a)));
    }
    for x in specials() {
        v.push((x, 3_874.0));
        v.push((26_560_000.0, x));
    }
    let mut rng = Rng::new(0x6869_7361_6231);
    for _ in 0..64 {
        let a = rng.log_uniform(6.0, 9.0);
        v.push((a, libm::sqrt(gm / a)));
    }
    for _ in 0..32 {
        v.push((rng.signed_log_uniform(-3.0, 30.0), rng.signed_log_uniform(-3.0, 9.0)));
    }
    v
}

/// Julian Dates: the TAI epoch, 2000.0, MJD 0, the Unix epoch, today's era, and the specials.
fn julian_dates() -> Vec<f64> {
    let mut v = specials();
    v.extend([
        2_436_204.5,
        2_436_204.500_372_5,
        2_451_545.0,
        2_400_000.5,
        2_440_587.5,
        2_443_144.500_372_5,
        2_461_399.25,
    ]);
    let mut rng = Rng::new(0x6661_6c61_6b31);
    for _ in 0..64 {
        v.push(rng.uniform(2_400_000.5, 2_500_000.5));
    }
    for _ in 0..32 {
        v.push(rng.signed_log_uniform(-3.0, 300.0));
    }
    v
}

fn science_rows(m: &mut Module) {
    // bijli
    let es = energies();
    for &x in &es {
        m.row(
            "energy_to_wavelength_nm",
            Class::B,
            &[f(x)],
            &[f(br::energy_to_wavelength_nm(x))],
        );
    }
    let mut rs = specials();
    rs.extend([5.29e-11, 5.291_772_105_44e-11, 1.2e-15, 1e-10, -1e-10, 1e-170, 1e160, 1.0e-3]);
    for z in [0, 1, 2, 6, 26, 79, 92, 118, 65_535, u32::MAX] {
        for &r in &rs {
            m.row(
                "nuclear_charge_field",
                Class::B,
                &[i(z), f(r)],
                &[f(br::nuclear_charge_field(z, r))],
            );
        }
    }
    let mut rng = Rng::new(0x6269_6a6c_6932);
    for _ in 0..128 {
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let z = rng.int(1, 118) as u32;
        let r = rng.log_uniform(-16.0, -6.0);
        m.row(
            "nuclear_charge_field",
            Class::B,
            &[i(z), f(r)],
            &[f(br::nuclear_charge_field(z, r))],
        );
    }

    // kimiya
    for z in 0..=u8::MAX {
        m.row(
            "atomic_number_to_valence",
            Class::A,
            &[i(z)],
            &[i(br::atomic_number_to_valence(z))],
        );
    }
    let pairs = charge_mass_pairs();
    for &(z, a) in &pairs {
        m.row("neutron_count", Class::A, &[i(z), i(a)], &[i(br::neutron_count(z, a))]);
    }
    let mut masses: Vec<(u32, u32, f64)> = vec![(2, 4, 4.002_602), (2, 4, 4.002_603_254_130)];
    for &(z, a) in &pairs {
        masses.push((z, a, f64::from(a)));
    }
    for x in specials() {
        masses.push((26, 56, x));
    }
    for iso in tanmatra::decay::known_isotopes() {
        let n = iso.nucleus;
        masses.push((n.z(), n.a(), n.atomic_mass_amu()));
    }
    for (z, a, u) in masses {
        m.row(
            "mass_to_binding_deficit_mev",
            Class::B,
            &[i(z), i(a), f(u)],
            &[f(br::mass_to_binding_deficit_mev(z, a, u))],
        );
    }
    let mut half_lives = energies();
    for iso in tanmatra::decay::known_isotopes() {
        half_lives.push(iso.half_life_seconds);
    }
    for t in half_lives {
        m.row(
            "half_life_to_decay_constant",
            Class::B,
            &[f(t)],
            &[f(br::half_life_to_decay_constant(t))],
        );
    }

    // prakash
    wavelengths_row(m, &[]);
    wavelengths_row(m, &[10.2, 12.09, 1.89]);
    wavelengths_row(m, &[-1.0, 0.0, 10.2]);
    wavelengths_row(m, &[-1.0, -0.0, f64::NAN, f64::NEG_INFINITY]);
    wavelengths_row(m, &specials());
    wavelengths_row(m, &es);
    let mut rng = Rng::new(0x7072_616b_6173);
    for len in 1..=24 {
        let list: Vec<f64> = (0..len).map(|_| rng.uniform(-5.0, 15.0)).collect();
        wavelengths_row(m, &list);
    }
    let mut spins = specials();
    spins.extend((0..=20).map(|k| f64::from(k) / 2.0));
    spins.extend([-0.5, 0.1, 9_007_199_254_740_992.0, 4_503_599_627_370_497.0]);
    let mut rng = Rng::new(0x7072_616b_6174);
    for _ in 0..32 {
        spins.push(rng.signed_log_uniform(-3.0, 20.0));
    }
    for x in spins {
        m.row(
            "nuclear_spin_to_hyperfine_scale",
            Class::B,
            &[f(x)],
            &[f(br::nuclear_spin_to_hyperfine_scale(x))],
        );
    }

    // hisab-mimamsa
    for (r, v) in orbits() {
        m.row(
            "gravitational_time_dilation",
            Class::B,
            &[f(r), f(v)],
            &[f(br::gravitational_time_dilation(r, v))],
        );
        for d in [0.0, 1.0, 86_400.0, -86_400.0, 3.155_76e7, f64::INFINITY, f64::NAN] {
            m.row(
                "gravitational_time_offset_s",
                Class::B,
                &[f(r), f(v), f(d)],
                &[f(br::gravitational_time_offset_s(r, v, d))],
            );
        }
    }

    // falak
    let mut tai = seconds();
    tai.extend([500_000_000.0, 1_325_419_167.816, -3.128_112e9, 86_400.0, -32.184]);
    for t in tai {
        m.row(
            "tai_seconds_to_jd_tt",
            Class::B,
            &[f(t)],
            &[f(br::tai_seconds_to_jd_tt(t))],
        );
        m.row(
            "tai_seconds_to_mjd_tt",
            Class::B,
            &[f(t)],
            &[f(br::tai_seconds_to_mjd_tt(t))],
        );
    }
    for jd in julian_dates() {
        m.row(
            "jd_tt_to_tai_seconds",
            Class::B,
            &[f(jd)],
            &[f(br::jd_tt_to_tai_seconds(jd))],
        );
    }
}
