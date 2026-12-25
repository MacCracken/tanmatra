"""Independent check of tests/golden/*.tsv (format 1). Usage, from the repo root: python3 -I scripts/oracle/validate.py .

1. Every row parses: 5 tab fields, a known class, well-formed tokens.
2. constants.tsv matches the decimal literals in rust-old/src/constants.rs.
3. Class-B relativity rows recomputed in Python with Rust's operation order are bit-identical.
4. libm.tsv: sqrt vs math.sqrt (correctly rounded); cbrt of perfect cubes is exact.
5. atomic.tsv: the class-B Rydberg lines and fine-structure levels recomputed in Python with
   Rust's operation order are bit-identical; every configuration holds Z electrons, never
   overfills a subshell, and is the Madelung filling except at the 20 NIST exceptions.
6. bridge.tsv: utc_date_to_tai_offset is timekeeping.tsv's leap_seconds_at wherever both have the
   date, and has the IERS shape: 0 before 1972, 10 from 1972-01, every later step +1 s, 37 from
   2017-01. tai_to_utc_seconds and utc_to_tai_seconds recomputed in Python (s ∓ ΔAT) are
   bit-identical.
7. bridge.tsv, SimulationClock and TimeContext (2.1.0): every row recomputed in Python from the
   Rust 1.2.1 definitions, read as text: simulation_time = acc + m × (t − origin) with Rust's
   operation order, set_multiplier / pause / resume, from_simulation_clock, and the accessors by
   variant. All bit-identical (any NaN matches any NaN), with a field its variant lacks +0.0.
   Every function and both kinds of row are present.
8. bridge.tsv, the bijli, kimiya, prakash, hisab-mimamsa and falak bridges (2.2.0): the float rows
   recomputed in Python with Rust's operation order are bit-identical. The valence electrons are
   counted a second way, from the subshells of atomic.tsv's configurations that the preceding noble
   gas doesn't have, and the neutron counts as max(A - Z, 0). Every function has rows.
"""
import math, re, struct, sys
from pathlib import Path

root = Path(sys.argv[1])
gold = root / "tests/golden"

def bits_to_f(h): return struct.unpack("<d", struct.pack("<Q", int(h, 16)))[0]
def f_to_bits(x): return struct.unpack("<Q", struct.pack("<d", x))[0]

def parse_tok(t):
    kind, _, val = t.partition(":")
    if kind == "f":
        assert re.fullmatch(r"[0-9a-f]{16}", val), t
        return ("f", bits_to_f(val), int(val, 16))
    if kind == "i":
        return ("i", int(val), None)
    if kind in ("e", "s", "E", "v", "n"):
        return (kind, val, None)
    raise AssertionError(f"bad token {t!r}")

def rows(name):
    out = []
    for n, line in enumerate((gold / f"{name}.tsv").read_text().splitlines(), 1):
        if line.startswith("#"):
            continue
        cols = line.split("\t")
        assert len(cols) == 5, (name, n, line)
        fn, cls, ins, outs, _note = cols
        assert cls in "ABCD", (name, n)
        pi = [] if ins == "-" else [parse_tok(t) for t in ins.split(" ")]
        po = [] if outs == "-" else [parse_tok(t) for t in outs.split(" ")]
        out.append((fn, cls, pi, po))
    return out

def same(x, want_bits):
    if math.isnan(x):
        return math.isnan(bits_to_f(f"{want_bits:016x}"))
    return f_to_bits(x) == want_bits

fails = 0
def check(ok, msg):
    global fails
    if not ok:
        fails += 1
        if fails <= 20:
            print("FAIL", msg)

counts = {}
for p in sorted(gold.glob("*.tsv")):
    counts[p.stem] = len(rows(p.stem))
print("parsed:", counts)

# 2. constants vs the Rust source literals
src = (root / "rust-old/src/constants.rs").read_text()
lits = {}
for m in re.finditer(r"pub const ([A-Z0-9_]+): f64 = ([^;]+);", src):
    expr = m.group(2).replace("_", "")
    lits[m.group(1)] = eval(expr, {"__builtins__": {}})  # literals and 1.0 / x only
for fn, cls, ins, outs in rows("constants"):
    name = ins[0][1]
    check(name in lits, f"constant {name} not in source")
    check(same(lits[name], outs[0][2]), f"constant {name}: {lits[name]!r} vs {outs[0][1]!r}")
print("constants checked:", len(lits))

# 3. relativity class-B rows
HBAR_C = lits["HBAR_C_MEV_FM"]; C = lits["C"]
def sqrt(x): return math.nan if x < 0 else math.sqrt(x)
def lorentz_gamma(b):
    b = abs(b)
    return math.inf if b >= 1.0 else 1.0 / sqrt((1.0 - b) * (1.0 + b))
def gamma_to_beta(g):
    if g <= 1.0: return 0.0
    if math.isinf(g): return 1.0
    return sqrt((g - 1.0) * (g + 1.0)) / g
def velocity_addition(b1, b2):
    d = 1.0 + b1 * b2
    if abs(b1) > 1.0 or abs(b2) > 1.0 or d == 0.0: return math.nan
    return (b1 + b2) / d
def rel_e(m, p): return sqrt(m * m + p * p)
def rel_p(m, t): return sqrt(t * t + 2.0 * t * m)
def debroglie(p): return math.inf if p <= 0.0 else 2.0 * math.pi * HBAR_C / p
impls = {
    "lorentz_gamma": lambda a: [lorentz_gamma(*a)],
    "gamma_to_beta": lambda a: [gamma_to_beta(*a)],
    "velocity_addition": lambda a: [velocity_addition(*a)],
    "relativistic_energy": lambda a: [rel_e(*a)],
    "relativistic_momentum": lambda a: [rel_p(*a)],
    "de_broglie_wavelength_fm": lambda a: [debroglie(*a)],
    "velocity_to_beta": lambda a: [a[0] / C],
    "beta_to_velocity": lambda a: [a[0] * C],
    "FourMomentum::from_mass_and_momentum": lambda a: [rel_e(*a), 0.0, 0.0, a[1]],
    "FourMomentum::at_rest": lambda a: [a[0], 0.0, 0.0, 0.0],
    "FourMomentum::new": lambda a: list(a),
    "FourMomentum::add": lambda a: [a[0] + a[4], a[1] + a[5], a[2] + a[6], a[3] + a[7]],
}
n = 0
for fn, cls, ins, outs in rows("relativity"):
    if fn in impls:
        got = impls[fn]([t[1] for t in ins])
        ok = len(got) == len(outs) and all(same(g, o[2]) for g, o in zip(got, outs))
        check(ok, f"{fn}{tuple(t[1] for t in ins)} -> {got} vs {[o[1] for o in outs]}")
        n += 1
print("relativity rows recomputed:", n)

# 4. libm spot checks
n = 0
for fn, cls, ins, outs in rows("libm"):
    x = ins[0][1]
    if fn == "libm::sqrt":
        check(same(sqrt(x) if not math.isnan(x) else math.nan, outs[0][2]), f"sqrt({x!r})")
        n += 1
    if fn == "libm::cbrt" and math.isfinite(x) and x == int(x) and abs(x) < 2**53:
        r = round(abs(x) ** (1 / 3))
        for k in (r - 1, r, r + 1):
            if k ** 3 == abs(x):
                check(outs[0][1] == math.copysign(k, x), f"cbrt({x!r}) = {outs[0][1]!r}, want {k}")
                n += 1
print("libm rows checked:", n)

# 5. atomic
RY = lits["RYDBERG"]; RY_EV = lits["RYDBERG_EV"]; FS = lits["FINE_STRUCTURE"]
def line_nm(z, n1, n2):
    if z == 0: return "E:InvalidAtomicNumber"
    if n1 == 0 or n2 == 0 or n1 == n2: return "E:InvalidQuantumNumbers"
    lo, up = min(n1, n2), max(n1, n2)
    zf, lf, uf = float(z), float(lo), float(up)
    return 1e9 / (((RY * zf) * zf) * ((1.0 / (lf * lf)) - (1.0 / (uf * uf))))
def level_ev(z, n, tj):
    if n == 0 or tj % 2 == 0 or tj > 2 * n - 1: return "E:InvalidQuantumNumbers"
    zf, nf, jph = float(z), float(n), (float(tj) + 1.0) / 2.0
    e0 = ((-RY_EV * zf) * zf) / (nf * nf)
    az = FS * zf
    return e0 * (1.0 + (((az * az) / (nf * nf)) * ((nf / jph) - 0.75)))
n = 0
for fn, cls, ins, outs in rows("atomic"):
    a = [t[1] for t in ins]
    impl = {"spectral_line_nm": line_nm, "hydrogen_level_energy_ev": level_ev}.get(fn)
    if impl is None:
        continue
    got = impl(*a)
    if isinstance(got, str):
        check(outs[0][0] == "E" and got == "E:" + outs[0][1], f"{fn}{tuple(a)} -> {got}")
    else:
        check(outs[0][0] == "f" and same(got, outs[0][2]), f"{fn}{tuple(a)} -> {got!r} vs {outs[0][1]!r}")
    n += 1
print("atomic line/level rows recomputed:", n)

MAX = {"S": 2, "P": 6, "D": 10, "F": 14}
L = {"S": 0, "P": 1, "D": 2, "F": 3}
# Madelung: by n + l, then n.
order = sorted(((n_, o) for n_ in range(1, 9) for o in "SPDF" if L[o] < n_), key=lambda x: (x[0] + L[x[1]], x[0]))
def madelung(z):
    out, left = [], z
    for n_, o in order:
        if left == 0: break
        k = min(left, MAX[o]); out.append((n_, o, k)); left -= k
    return out
NIST = {24, 29, 41, 42, 44, 45, 46, 47, 57, 58, 64, 78, 79, 89, 90, 91, 92, 93, 96, 103}
n = 0
for fn, cls, ins, outs in rows("atomic"):
    if fn != "electron_configuration":
        continue
    z = ins[0][1]
    if not 1 <= z <= 118:
        check(outs[0][0] == "E", f"electron_configuration({z}) should be an Err")
        continue
    k = outs[0][1]
    cfg = [(outs[1 + 3 * j][1], outs[2 + 3 * j][1].split(".")[1], outs[3 + 3 * j][1]) for j in range(int(k))]
    check(sum(e for _, _, e in cfg) == z, f"Z={z}: {sum(e for _, _, e in cfg)} electrons")
    check(all(0 < e <= MAX[o] for _, o, e in cfg), f"Z={z}: a subshell is empty or overfilled")
    check((cfg == madelung(z)) == (z not in NIST), f"Z={z}: Madelung filling iff not a NIST exception")
    n += 1
print("atomic configurations checked:", n)

# 6. bridge.tsv: the chrono bridge
leap = {(ins[0][1], ins[1][1]): outs[0][1] for fn, cls, ins, outs in rows("timekeeping") if fn == "leap_seconds_at"}
off = {(ins[0][1], ins[1][1]): outs[0][1] for fn, cls, ins, outs in rows("bridge") if fn == "utc_date_to_tai_offset"}
both = [k for k in off if k in leap]
check(len(both) == 81 * 14, f"bridge: {len(both)} dates shared with timekeeping.tsv")
for k in both:
    check(off[k] == leap[k], f"utc_date_to_tai_offset{k} = {off[k]}, leap_seconds_at = {leap[k]}")
seq = [off[(y, m)] for y in range(1955, 2036) for m in range(1, 13)]
first = (1972 - 1955) * 12
check(all(v == 0 for v in seq[:first]), "ΔAT is 0 before 1972")
check(seq[first] == 10, "ΔAT is 10 at 1972-01")
check(all(b - a in (0, 1) for a, b in zip(seq[first:], seq[first + 1:])), "every later ΔAT step is +1 s")
check(seq[(2017 - 1955) * 12:] == [37] * len(seq[(2017 - 1955) * 12:]), "ΔAT is 37 from 2017-01")
n = 0
for fn, cls, ins, outs in rows("bridge"):
    if fn not in ("tai_to_utc_seconds", "utc_to_tai_seconds"):
        continue
    s, d = ins[0][2], float(off[(ins[1][1], ins[2][1])])
    x = bits_to_f(f"{s:016x}")
    got = x - d if fn == "tai_to_utc_seconds" else x + d
    check(same(got, outs[0][2]), f"{fn}({x!r}, {ins[1][1]}, {ins[2][1]})")
    n += 1
print("bridge rows checked:", len(off), "offsets,", n, "conversions")

# 7. bridge.tsv: SimulationClock and TimeContext
def sim_time(o, a, m, t): return a + m * (t - o)
def is_paused(m): return m == 0.0   # IEEE: -0.0 is paused, NaN is not
def fl(tok): return bits_to_f(f"{tok[2]:016x}")
def same_clock(got, outs): return all(same(g, w[2]) for g, w in zip(got, outs)) and len(outs) == 3
def same_ctx(variant, tai, sim, m, outs):
    return (len(outs) == 4 and outs[0][0] == "e" and outs[0][1] == "TimeContext." + variant
            and same(tai, outs[1][2]) and same(sim, outs[2][2]) and same(m, outs[3][2]))
def ctx_of(c):
    o, a, m = c
    return lambda t: (("Paused", t, sim_time(o, a, m, t), 0.0) if is_paused(m)
                      else ("Simulated", t, sim_time(o, a, m, t), m))
seen = {}
for fn, cls, ins, outs in rows("bridge"):
    if not fn.startswith(("SimulationClock::", "TimeContext::")):
        continue
    seen[fn] = seen.get(fn, 0) + 1
    want_cls = "B" if fn in ("SimulationClock::simulation_time", "SimulationClock::set_multiplier",
                             "SimulationClock::pause", "SimulationClock::resume",
                             "TimeContext::from_simulation_clock") else "A"
    check(cls == want_cls, f"{fn}: class {cls}, expected {want_cls}")
    if fn == "SimulationClock::new":
        t = fl(ins[0])
        check(same_clock((t, 0.0, 1.0), outs), f"{fn}({t!r})")
        continue
    if fn == "TimeContext::real_time":
        t = fl(ins[0])
        check(same_ctx("RealTime", t, 0.0, 0.0, outs), f"{fn}({t!r})")
        continue
    if fn.startswith("TimeContext::") and ins[0][0] == "e":
        variant = ins[0][1].split(".")[1]
        tai, sim, m = fl(ins[1]), fl(ins[2]), fl(ins[3])
        check(variant in ("RealTime", "Simulated", "Paused"), f"{fn}: variant {variant}")
        check(variant == "Simulated" or f_to_bits(m) == 0, f"{fn}: {variant}'s multiplier slot is +0.0")
        check(variant != "RealTime" or f_to_bits(sim) == 0, f"{fn}: RealTime's sim slot is +0.0")
        want = {"TimeContext::tai_seconds": tai,
                "TimeContext::effective_elapsed_s": tai if variant == "RealTime" else sim,
                "TimeContext::multiplier": {"RealTime": 1.0, "Paused": 0.0}.get(variant, m),
                "TimeContext::is_paused": int(variant == "Paused"),
                "TimeContext::is_real_time": int(variant == "RealTime")}[fn]
        if fn.startswith("TimeContext::is_"):
            check(outs[0][1] == want, f"{fn}({variant}) = {outs[0][1]}")
        else:
            check(same(want, outs[0][2]), f"{fn}({variant}, {tai!r}, {sim!r}, {m!r})")
        continue
    c = (fl(ins[0]), fl(ins[1]), fl(ins[2]))
    if fn == "SimulationClock::multiplier":
        check(same(c[2], outs[0][2]), f"{fn}{c}")
    elif fn == "SimulationClock::is_paused":
        check(outs[0][1] == int(is_paused(c[2])), f"{fn}{c}")
    elif fn == "SimulationClock::simulation_time":
        check(same(sim_time(*c, fl(ins[3])), outs[0][2]), f"{fn}{c} at {fl(ins[3])!r}")
    elif fn in ("SimulationClock::pause", "SimulationClock::resume", "SimulationClock::set_multiplier"):
        t = fl(ins[3])
        m = {"SimulationClock::pause": 0.0, "SimulationClock::resume": 1.0}.get(fn)
        m = fl(ins[4]) if m is None else m
        check(same_clock((t, sim_time(*c, t), m), outs), f"{fn}{c} at {t!r}")
    elif fn == "TimeContext::from_simulation_clock":
        check(same_ctx(*ctx_of(c)(fl(ins[3])), outs), f"{fn}{c} at {fl(ins[3])!r}")
    else:
        check(False, f"unknown clock function {fn}")
names = ["SimulationClock::" + m for m in ("new", "simulation_time", "multiplier", "is_paused", "set_multiplier",
                                           "pause", "resume")]
names += ["TimeContext::" + m for m in ("real_time", "from_simulation_clock", "tai_seconds", "effective_elapsed_s",
                                        "is_paused", "is_real_time", "multiplier")]
for name in names:
    check(seen.get(name, 0) > 0, f"bridge.tsv has no {name} rows")
print("clock rows checked:", sum(seen.values()), "over", len(seen), "functions")

# 8. bridge.tsv: the science bridges
HC = lits["HC_EV_NM"]; KE = lits["COULOMB_K_SI"]; QE = lits["ELEMENTARY_CHARGE"]
MH = lits["HYDROGEN_ATOM_MASS_U"]; MN = lits["NEUTRON_MASS_U"]; AMU = lits["AMU_MEV"]
GM = lits["GM_EARTH"]
LG = float(re.search(r"pub const LG_RATE: f64 = ([^;]+);",
                     (root / "rust-old/src/timekeeping.rs").read_text()).group(1).replace("_", ""))
JD0 = 2436204.5003725
def div(a, b):
    """IEEE a / b: Python raises where IEEE gives an infinity or NaN."""
    if b != 0.0: return a / b
    if a == 0.0 or math.isnan(a): return math.nan
    return math.copysign(math.inf, a) * math.copysign(1.0, b)
def dilation(r, v):
    c2 = C * C
    grav = LG - div(GM, c2 * r)
    vel = v * v / (2.0 * c2)
    return (grav - vel) * 86400.0 * 1e6 / (86400.0 * 1e6)
def deficit(z, a, u):
    return (float(z) * MH + float(max(a - z, 0)) * MN - u) * AMU
CONFIG = {}
for fn, cls, ins, outs in rows("atomic"):
    if fn == "electron_configuration" and outs[0][0] == "v":
        CONFIG[ins[0][1]] = [(outs[1 + 3 * j][1], outs[2 + 3 * j][1].split(".")[1], outs[3 + 3 * j][1])
                             for j in range(int(outs[0][1]))]
NOBLE = (2, 10, 18, 36, 54, 86)
def valence(z):
    if z not in CONFIG: return 0
    below = [g for g in NOBLE if g < z]
    core = {(n_, o) for n_, o, _ in CONFIG[below[-1]]} if below else set()
    return sum(e for n_, o, e in CONFIG[z] if (n_, o) not in core and not (o in "DF" and e == MAX[o]))
def wavelengths(a):
    es = a[1:]
    check(a[0] == len(es), f"transitions_to_wavelengths: {a[0]} energies, {len(es)} given")
    out = [HC / e for e in es if e > 0.0]
    return [len(out)] + out
science = {
    "energy_to_wavelength_nm": lambda a: [0.0 if a[0] <= 0.0 else HC / a[0]],
    "nuclear_charge_field": lambda a: [0.0 if a[1] <= 0.0 else div(KE * float(a[0]) * QE, a[1] * a[1])],
    "atomic_number_to_valence": lambda a: [valence(a[0])],
    "neutron_count": lambda a: [max(a[1] - a[0], 0)],
    "mass_to_binding_deficit_mev": lambda a: [deficit(*a)],
    "half_life_to_decay_constant": lambda a: [0.0 if a[0] <= 0.0 else math.log(2.0) / a[0]],
    "transitions_to_wavelengths": wavelengths,
    "nuclear_spin_to_hyperfine_scale": lambda a: [0.0 if a[0] <= 0.0 else a[0] + 0.5],
    "gravitational_time_dilation": lambda a: [dilation(*a)],
    "gravitational_time_offset_s": lambda a: [dilation(a[0], a[1]) * a[2]],
    "tai_seconds_to_jd_tt": lambda a: [JD0 + a[0] / 86400.0],
    "jd_tt_to_tai_seconds": lambda a: [(a[0] - JD0) * 86400.0],
    "tai_seconds_to_mjd_tt": lambda a: [(JD0 + a[0] / 86400.0) - 2400000.5],
}
INTEGER = {"atomic_number_to_valence", "neutron_count"}
seen = {}
for fn, cls, ins, outs in rows("bridge"):
    if fn not in science:
        continue
    seen[fn] = seen.get(fn, 0) + 1
    check(cls == ("A" if fn in INTEGER else "B"), f"{fn}: class {cls}")
    args = [int(t[1]) if t[0] in "iv" else t[1] for t in ins]
    got = science[fn](args)
    ok = len(got) == len(outs) and all(
        (int(o[1]) == g) if o[0] in "iv" else same(g, o[2]) for g, o in zip(got, outs))
    check(ok, f"{fn}{tuple(args)} -> {got} vs {[o[1] for o in outs]}")
for name in science:
    check(seen.get(name, 0) > 0, f"bridge.tsv has no {name} rows")
known = set(science) | set(names) | {"utc_date_to_tai_offset", "tai_to_utc_seconds", "utc_to_tai_seconds"}
others = {fn for fn, _, _, _ in rows("bridge")} - known
check(not others, f"bridge.tsv has rows no section checks: {sorted(others)}")
print("science bridge rows recomputed:", sum(seen.values()), "over", len(seen), "functions")
print("FAILURES:", fails)
sys.exit(1 if fails else 0)
