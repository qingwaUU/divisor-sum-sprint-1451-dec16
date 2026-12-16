# Primorial Strip, Brent Finish

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/qingwaUU/divisor-sum-sprint-1451-dec16/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/qingwaUU/divisor-sum-sprint-1451-dec16/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Exact divisor-sum sigma(X) for up to 128 integers X with
2 <= X <= 2^62 - 1, in pure Python 3.13 (standard library only).

## Approach

- **Parse once, cache duplicates.** Input bytes are split and converted in
  one pass; repeated values reuse a cached sigma; output is a single join
  and a single write.
- **Primorial gcd strip.** Factor 2 comes off with a trailing-zero bit
  trick. One gcd against the primorial of all odd primes up to 1000
  reveals every such prime dividing the number; trial-dividing that gcd
  (which shrinks fast) recovers them, and exponents are divided out of
  the number itself. Smooth numbers and repeated small factors never
  reach the heavier machinery, and a remainder below 1009^2 is
  immediately prime. The 1000 bound was benchmarked against smaller and
  larger bounds on a synthetic mix.
- **Deterministic Miller-Rabin.** The proven 7-base set
  [2, 325, 9375, 28178, 450775, 9780504, 1795265022] decides primality for
  every n < 2^64, so strong pseudoprimes to small bases and Carmichael
  numbers are still caught; below 2^32 the cheaper [2, 7, 61] set is used.
- **Square and cube shortcuts.** An exact `math.isqrt` check (never float
  sqrt) turns perfect squares into factoring the root with doubled
  exponents, so prime squares above 2^28 skip Pollard entirely; a
  float-seeded, exactly verified cube-root check does the same for cubes.
- **Pollard p-1 pre-step.** For large composites (>= 2^50) a stage-1
  Pollard p-1 attempt runs first: `gcd(2^lcm(1..3000) - 1, m)` with the
  modular exponentiation in C. When a factor p has 3000-smooth p - 1 —
  a substantial fraction of hard semiprime factors — this splits the
  number far cheaper than rho iterations. B = 3000 and the 2^50 gate
  were benchmarked against neighbouring values on synthetic mixes.
- **Pollard-Brent finish.** Remaining composites go through Brent's
  cycle-finding rho with batched gcd (batch 256), an inner loop unrolled
  by 8 that reduces the batch product mod n only every 8 steps
  (benchmarked ~19% faster than reducing every step), and tight
  local-variable binding. A deterministic sequence of (constant, start)
  retries covers the inputs where x^2 + 1 from 2 fails; split parts are
  always re-checked for primality before being accepted, and exponents
  are merged.
- **Sigma from exponents.** e = 1 uses p + 1, e = 2 uses p^2 + p + 1, and
  larger exponents use the geometric-series closed form, all in exact
  big integers (sigma can exceed 2^64).

## Run

Grading is file-based: the program reads the only `/input/<id>.in` file and
writes `/output/<id>.out`.

```sh
python3 -P -s main.py
```

For local testing, when `/input` is absent it falls back to stdin/stdout:

```sh
printf '3\n6\n28\n97\n' | python3 -P -s main.py
# 12
# 56
# 98
```

Input format: first line N (1..128), then N integers, one sigma per line in
input order.

## License

MIT — see [LICENSE](LICENSE).
