# Semiprime search: current state

For each n this search finds the smallest delta >= 0 such that
n - delta^2 is a semiprime. This file is written by the search itself;
every number in it comes from a finished, checksummed segment.

Updated:               2026-12-12T02:05:25Z
Code version:          893789cae9ad0138

## Findings so far

![Record delta against n](CURRENT-records.svg)

1. **Squares hold every record from n = 817216 on**: the last 17 of 41 records up to n = 8.59e9 are perfect squares. The last record that is not a square is n = 426364 (delta 91). Why squares: n - k^2 = (m-k)(m+k) is already factored, so it is a semiprime only when m-k and m+k are both prime, which is far rarer than an arbitrary number being a semiprime.
2. **No new numbers without a delta.** Only 12 n are not a square plus a semiprime, the largest being 657; nothing from there to n = 8.59e9 joins them (A100570, checked exhaustively).
3. **Square records avoid m divisible by 3**: 61 of 61 have 3 not dividing m. Why: if 3 divides neither m nor k, it divides m^2 - k^2, so one factor must be 3 itself. For such m only every third delta can work, so they wait longest for a hit, which is also why every record delta past the first few is a multiple of 3.
4. **Record deltas grow like about (ln n)^3.4** (delta = 0.0192 * (ln n)^3.38, least squares on log delta against log ln n over the 62 records from n = 1000 up). A Cramer-style heuristic for squares gives about (ln n)^3: each delta succeeds with probability near 1/(ln n)^2, and the longest losing run among about sqrt(n) tries adds one more ln n. This is a description of the data, not a proof.

## Exhaustive search over every n

Searched from:         5
Searched up to:        8589934592
Segments finished:     8
Delta buckets:         361
Semiprimes in range:   1289149626
Band digest:           e861f3136058dcff336eaefa2e214ade0443292ee66889d29ee29087c283b844
Largest delta:         720
  occurring at n:      4720651849
  delta^2:             518400

### Record progression

Each line is an n whose delta is larger than every delta before it,
as `n delta delta^2`. A new record adds one line.

```
5 1 1
8 2 4
20 4 16
45 6 36
68 8 64
153 12 144
468 13 169
556 17 289
1152 19 361
1615 21 441
1620 25 625
2409 30 900
3784 31 961
7561 32 1024
12601 38 1444
24696 41 1681
36940 45 2025
46309 46 2116
50296 51 2601
50821 66 4356
57925 72 5184
118336 75 5625
276676 87 7569
426364 91 8281
817216 93 8649
1240996 117 13689
2859481 120 14400
3013696 135 18225
3066001 138 19044
3171961 168 28224
6130576 183 33489
9591409 210 44100
12609601 228 51984
26327161 300 90000
72318016 333 110889
106956964 369 136161
343212676 393 154449
509134096 453 205209
613850176 525 275625
1605765184 621 385641
4720651849 720 518400
```

### Not the sum of a square and a semiprime

Every n in the searched range with no delta at all, with the three
terms below the start of the range. This is A100570.

```
1
2
3
12
17
28
32
72
108
117
297
657
```

## Squares only, scanned much further

For n = m^2 the answer reduces to a Goldbach partition of 2m with the
largest spread, so m can be scanned directly and n reaches m^2.

Scanned m from:        2
Scanned m up to:       3992977408
Equivalent n up to:    15943868580798398464
Windows finished:      238
64-bit limit on n:     m = 4294967295; above that n = m^2 needs more than 64 bits
Largest delta:         7107
  occurring at m:      2117398594
  that is n:           4483376805873176836
  delta^2:             50509449

### Square record progression

As `m n delta delta^2`, where n = m^2.

```
2 4 0 0
4 16 1 1
8 64 3 9
22 484 9 81
46 2116 15 225
121 14641 18 324
128 16384 21 441
136 18496 27 729
146 21316 33 1089
238 56644 39 1521
265 70225 42 1764
286 81796 45 2025
341 116281 48 2304
344 118336 75 5625
526 276676 87 7569
904 817216 93 8649
1114 1240996 117 13689
1691 2859481 120 14400
1736 3013696 135 18225
1751 3066001 138 19044
1781 3171961 168 28224
2476 6130576 183 33489
3097 9591409 210 44100
3551 12609601 228 51984
5131 26327161 300 90000
8504 72318016 333 110889
10342 106956964 369 136161
18526 343212676 393 154449
22564 509134096 453 205209
24776 613850176 525 275625
40072 1605765184 621 385641
68707 4720651849 720 518400
125903 15851565409 810 656100
174913 30594557569 846 715716
181267 32857725289 1086 1179396
371428 137958759184 1281 1640961
827576 684882035776 1305 1703025
936118 876316909924 1515 2295225
1054141 1111213247881 1590 2528100
1159864 1345284498496 1617 2614689
1353559 1832121966481 1722 2965284
2591107 6713835485449 1794 3218436
3759164 14131313978896 1833 3359889
5454062 29746792299844 1851 3426201
5969581 35635897315561 2010 4040100
6363983 40500279624289 2064 4260096
6639736 44086094149696 2085 4347225
6791669 46126767805561 2112 4460544
7183186 51598161110596 2217 4915089
9122719 83224001952961 2352 5531904
10786495 116348474385025 2754 7584516
23848807 568765595323249 2784 7750656
27072352 732912242811904 3339 11148921
46330868 2146549329633424 3429 11758041
57989356 3362765409294736 4395 19316025
183234439 33574859635644721 4488 20142144
297456022 88480085024064484 5391 29062881
1010526289 1021163380760111521 5430 29484900
1085549026 1178416687849548676 5877 34539129
1387050394 1923908795495555236 6195 38378025
2117398594 4483376805873176836 7107 50509449
```

## The two scans against each other

A record of the exhaustive scan that happens to be a square must also
be a record of the m scan, with the same delta, since beating every n
below it means beating every square below it. The two scans share no
code and work in different directions, so this is a real check.

Square records checked: 19
In agreement:          19
Disagreeing:           0

## What is exhaustive and what is sampled

Read this before quoting any number above.

- **Exhaustive.** Every n from the start of the range to the frontier was
  tested against every delta from 0 upwards, so the delta buckets, the
  record progression, the largest delta and the list of numbers that are
  not a square plus a semiprime are complete over that range. Each
  segment checks two invariants before it is accepted: its bucket counts
  plus its exceptions account for every n in the segment, and its zero
  bucket equals the number of semiprimes in the segment.
- **Exhaustive, but squares only.** The m scan covers every m in its
  range, so the square record progression is complete for square n up to
  the frontier squared. It says nothing about non-square n in that range,
  which this search has not reached.
- **Sampled.** The independent verifier re-derives answers by factoring.
  It checks every exception, every stored bucket member and every record
  in full, and a random sample of ordinary n. A clean verifier run is
  evidence, not a proof of the whole range.

## How to check any of this

    python3 -m semiprime status --dir <run directory>
    python3 -m semiprime recheck --dir <run directory>      # recompute and compare digests
    python3 tools/independent_verify.py --dir <run directory> --certify

The verifier shares no code with the search: it factors the numbers
itself and re-derives each answer.
