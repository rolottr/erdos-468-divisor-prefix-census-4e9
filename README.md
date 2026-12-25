# Erdős Problem #468 — dual-verified exact census of divisor-prefix debut counts through $4 \times 10^9$

> **Scope, up front.** This is a **partial computational result**. Erdős Problem
> [#468](https://www.erdosproblems.com/468) is **open** and asks about the size of the
> debut set $D_n \setminus \bigcup_{m < n} D_m$ (where $D_n$ is the set of prefix sums of the
> divisors $> 1$ of $n$ in increasing order) and whether the least witness $f(N) = \min\{n : N \in D_n\}$
> satisfies $f(N) = o(N)$ (or for almost all $N$). Nothing asymptotic is proved here. What is
> established is a dual-verified exact census of $a(n) = |D_n \setminus \bigcup_{m < n} D_m|$
> (OEIS [A387502](https://oeis.org/A387502)) for every $1 \le n \le 4 \times 10^9$ (4× beyond the
> December 23, 2026 $10^9$ frontier of `jartox11`), matching the $10^9$ byte-stream SHA-256 digest
> identically and discovering two new global record debut counts ($73$ and $81$).

## Main results

For $1 \le n \le \text{<!-- const:N_LIMIT -->4000000000<!-- /const -->}$, two architecturally independent
C engines produce the exact same 4-billion-byte sequence $a(1), \dots, a(4 \times 10^9)$ with
SHA-256 digest `<!-- const:SHA_4E9 -->c8a99bfc9ad4afa104e830426fc366655b5e87f87c69778c84495db6d42ca337<!-- /const -->`:

| $x$ | $U(x) = \sum_{n \le x} a(n)$ | $Z(x) = \#\{n \le x : a(n)=0\}$ | $\max_{n \le x} a(n)$ | Record $n$ | Byte-stream SHA-256 prefix |
|---:|---:|---:|---:|---:|---|
| $10^9$ (baseline) | `776,649,757` | `555,640,762` | `68` | `563,603,040` | `ccd40bd439d7cb47...` (exact match) |
| $2 \times 10^9$ | `<!-- const:U_2E9 -->1548719312<!-- /const -->` | `<!-- const:Z_2E9 -->1114288962<!-- /const -->` | `73` | `1,396,755,360` | `<!-- const:SHA_2E9 -->d70b721c221196d77ccf9edc8a40710903129a310926f3c440cac5ce12845e57<!-- /const -->` |
| $3 \times 10^9$ | `<!-- const:U_3E9 -->2319289166<!-- /const -->` | `<!-- const:Z_3E9 -->1673901727<!-- /const -->` | `81` | `2,327,925,600` | `<!-- const:SHA_3E9 -->607bcd09e1271914684c6f522dda9d50d918239ddec04b06fad9212270e2dc53<!-- /const -->` |
| **$4 \times 10^9$** | **`<!-- const:U_4E9 -->3088889078<!-- /const -->`** | **`<!-- const:Z_4E9 -->2234146092<!-- /const -->`** | **`<!-- const:MAX_A_4E9 -->81<!-- /const -->`** | **`<!-- const:MAX_N_4E9 -->2327925600<!-- /const -->`** | **`<!-- const:SHA_4E9 -->c8a99bfc9ad4afa104e830426fc366655b5e87f87c69778c84495db6d42ca337<!-- /const -->`** |

* **New global records above $10^9$:**
  * **$a(1{,}396{,}755{,}360) = 73$** ($1{,}396{,}755{,}360 = 2^5 \cdot 3^3 \cdot 5 \cdot 7 \cdot 11 \cdot 13 \cdot 17 \cdot 19$).
  * **$a(2{,}327{,}925{,}600) = \text{<!-- const:MAX_A_4E9 -->81<!-- /const -->}$** ($2{,}327{,}925{,}600 = 2^5 \cdot 3^2 \cdot 5^2 \cdot 7 \cdot 11 \cdot 13 \cdot 17 \cdot 19 = 10 \cdot \mathrm{lcm}(1, \dots, 22)$).
* **Prime zero-debuts at $4 \times 10^9$:** $Z_p(4 \times 10^9) = \text{<!-- const:ZP_4E9 -->104049805<!-- /const -->}$
  out of $\pi(4 \times 10^9) = \text{<!-- const:PI_4E9 -->189961812<!-- /const -->}$ primes ($54.7741\%$).
* **Largest prefix sum encountered:** $\max_{n \le 4 \times 10^9} (\sigma(n) - 1) = \text{<!-- const:MAX_SUM_4E9 -->20473689599<!-- /const -->}$.
* **Complete histogram** for $a(n) \in \{0, 1, \dots, 81\}$ and all 29 global record locations through
  $4 \times 10^9$ are archived in `results/run4e9_a_summary.txt` and `results/run4e9_b_summary.txt`.

## Dual independent verification & baseline reproduction

1. **Implementation A (`census_468_a.c`):** Lemma 2 two-sweep divisor-sum sieve (no divisor lists
   stored, no sorting), $2^{17}$ windows, $2 \times 10^6$ parallel blocks, 1 MiB slabs.
2. **Implementation B (`census_468_b.c`):** independent segmented prime-power factorization, explicit
   divisor construction and Shell/insertion sorting of all divisors $> 1$, literal prefix sums
   (checking *all* cuts without Lemma 1 pruning for $n \le 10^6$), $2^{16}$ windows, $1.5 \times 10^6$
   parallel blocks, 512 KiB slabs.
3. **Bit-for-bit agreement:** Implementations A and B produce identical 64-hex-digit SHA-256 digests
   of the entire byte stream $a(1 \dots x)$ at all 9 checkpoints ($10^4, 10^5, 10^6, 10^7, 10^8, 10^9,
   2 \times 10^9, 3 \times 10^9, 4 \times 10^9$), identical `U`, `Z`, `Z_p`, `pi`, `RECORDS`, and `HIST`.
4. **Exact baseline match:**
   * At $N = 10^9$: byte-stream SHA-256 `<!-- const:SHA_1E9 -->ccd40bd439d7cb474907f6b5524534d12fd6b814f55c8bea36c25997a144f0c6<!-- /const -->`, $U = 776{,}649{,}757$,
     $Z = 555{,}640{,}762$, $\max = 68$ at $563{,}603{,}040$, $\max\text{-sum} = 5{,}079{,}674{,}879$
     — matching `jartox11` (Dec 23, 2026) byte for byte.
   * At $N = 10{,}000$: verified directly from the literal definition of $D_n$ in pure Python (`verify.py`)
     against OEIS A387502 (`1..10000`).

### Artifact SHA-256 digests

* `results/run4e9_a_summary.txt`: `<!-- const:SUMMARY_A_SHA256 -->93a7b0bbbc7132b8468cdcf582f18591d297342b0fa1c61ed20a9a9ddc59536c<!-- /const -->`
* `results/run4e9_b_summary.txt`: `<!-- const:SUMMARY_B_SHA256 -->96ef1c9158e093c678c0b9743de2f6dea1e62c8f4e77c67f431f63f6b97835d1<!-- /const -->`

## Verify

Python 3.9+ standard library only (< 1 s):

```sh
./verify.sh                     # full verification + 6-case planted-fault self-test
python3 verify.py               # digests, A/B exact agreement, 10^9 baseline, scratch a(1..10000)
python3 verify.py --self-test   # 6 planted faults rejected (exit 10 + VIOLATION:), control CONTROL_OK
```

## Prior work and credits

* `jartox11` (erdosproblemaday.com submission `ty4w37`, 2026-12-23, `jartox11/erdos-mining`):
  exact census of $a(n)$ for $n \le 10^9$ (reproduced byte-for-byte here) and Lemmas 1–3.
* Vjekoslav Kovač: OEIS [A387502](https://oeis.org/A387502) and [A387503](https://oeis.org/A387503)
  b-files ($1 \dots 10{,}000$).
* erdosproblemaday.com working report (`report/468`, 2026-07-28): certified census through $10^6$
  and mean upper bound $(2\pi/\sqrt{3})x$.
* Palomar entry `PALOMAR-2026-12-14-000067` (unboundedness of $a(n)$) and `Javilop/erdos-468-divisor-prefixes`.

## Licence

MIT (see `LICENCE`).
