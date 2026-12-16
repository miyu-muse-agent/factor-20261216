#!/usr/bin/env python3
"""Fast prime factorization of up to 128 integers below 2^62.

Reads the single /input/<id>.in file and writes /output/<id>.out.
If /input is missing or empty, reads stdin and writes stdout instead
(local testing convenience; the grader path is unaffected).

Method, in order:
  1. Strip prime factors <= 97 with one gcd against their primorial.
  2. Perfect-square split (math.isqrt), then deterministic Miller-Rabin
     (bases {2,7,61} below 2^32; the 7-base set of Jim Sinclair that is
     deterministic below 2^64 otherwise), so strong pseudoprimes and
     Carmichael numbers are judged correctly.
  3. Remaining composites get a capped Brent Pollard-rho run
     (blocks r = 1, 2, ..., 512, batched gcd).  This finishes every
     number whose smallest prime factor is not large.
  4. Survivors get Pollard's p-1 method with exponent lcm(1..10000),
     applied in doubling chunks (100, 200, ..., 10000) with a gcd after
     each chunk, so a factor is caught as soon as p-1 is smooth enough
     and the expensive later chunks are skipped.  The modular
     exponentiations run in C via built-in pow().
  5. Still-unsolved survivors are finished together: their rho
     sequences (same polynomial y -> y^2 + c, state kept from step 3)
     are combined through the CRT into one sequence modulo the product
     of their moduli, in groups of at most 6.  One combined step
     advances every number in the group at once; when a factor is
     found that number drops out and the modulus shrinks.
  6. Every factor found splits the residual into two sub-residuals
     that re-enter the same pipeline (a rho/p-1 factor need not itself
     be prime).  Repeated inputs and repeated residuals are factored
     once.  Everything is deterministic: fixed polynomial, fixed
     starting value, no randomness.
"""

import math
import os

gcd = math.gcd
isqrt = math.isqrt

SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
         59, 61, 67, 71, 73, 79, 83, 89, 97)
SMALL_SET = frozenset(SMALL)
PRIMORIAL = 1
for _p in SMALL:
    PRIMORIAL *= _p

# Pollard p-1 chunk exponents: chunk i is lcm(1..B_i) / lcm(1..B_{i-1})
# for B = 100, 200, 400, 800, 1600, 3200, 6400, 10000 (first chunk is
# lcm(1..100)).  Embedded as literals so no sieve/product is built at
# startup; their product is lcm(1..10000).
PM1_CHUNKS = (
    0xcce3c7d6c0f418730ed656fd0b0ed388c0,
    0x34f66af48b934cc3dccfc3e5c55d356ebb31c549a,
    0x174fcc350d3212e873e882af7740f1964c6809aefd76569480b7834b8f5a45a97a2f06,
    0x349fb4017fac278df819470f4e78f41da85b9cda42c2d01aea296ef22c185d31c77c6b6fa4fc65d3c2138238d1cd785f4ad229127e0c1bc1e642aa29d5f4231ebbfb81ac61da4be,
    0x1ffbc420eef80f188379f185cd0549a8ebdec6f307c3c5921af8076a1cbba1c274639f34a1822185c70453174b84d348054c27a573159e025ce8286506a8fd318420ebd5dbbfa9b8258736b003a6654092495a530cb8b8300ef8da80748bde944ce30bac137434679424d9b88e64c8925879822c6c2ffd7c28944941f73cd74e2bdac80fc26805d6109f1ca76ce1e5cefa2,
    0x560d8e367fb3911a83ee4a5c62bf6ae1c2a7634132443239406b8cc9c19746040cdc1f73c6176bcbcb5139a4fc3957b94c8c28e89710c3d6b4520f3f39957d54d8a3e98de423ce8fef8f423c775cbd5e1ef86d55feb87dffe21d25d4fbb6bcf5f63b5cab1bea889a4c721e27581fc5ded2f3d6ece467899d5c0986e9e436fb4a71091a375531490f2b9af4b329f7a9ffb7816437455310d377b804454927788b2c0feff4c38297b7ea321f8a5479a1a49cfb77294e3ed5e0220de9b9ae92606a456d584821d23a2dd9a496372fde115581544fddff04cbc50595b3201f1da4d34df4d8eaa08e79d00365ad2a4e1e7d4e4c178772bf738c3f34c545a27a8701dedbbfd546cb1c4b7b2f4eb20362fb80775af53d966aa19ca4d286edb606a,
    0x1cce381c80b20d71ad83cf4e823391c42b71a653d0ee6d09e8b3d5442b01b1f67b0945f9902994976a30eb345b3b48c2369b973d0e54422c286bcef56a08db1fca5e28119540b80e85b1182a1392c56a62ed5b84161a3db3aa8aa6f05f1602fbd56351296da2952035fc58379ac331487ade651194319588c4743957871f2ca23049e63a02254e890c1d615c0cf08a8d0f780513a4a92c97202c3743c4c838954d7a4931707458b7c29ac90e8c8bcf90e02eebfe193fc318d49dc5e3737606250a4c3330e2f20f23cca26db9024c7dd041dcb3d4251fd90e7b5255baeca2cd4c62fb430998c2bd80a1ca991624ab2d06f87a58f7bbd412cb56c561164892727218563e5fbc9b56b14f2ab82f27bc85b715a051ff2a575f38954bbd6929acaa32ef691c996045ac20a28387b3e4428939b09ae17045c7c16580a1f7b2ed1ce11cfaabadaa6288760c2aee1d153cecc7ab7d4ac0f2b7502d46a9c66edeac371dc9373a69723fa92674f58399156e3859ca528f63b6a78c1e632034d751ec383be558e4a2e2d470d369436e4a9d937ae6c54cd7ee4cea64a7b830172dc67b1bb86a33b1b7de72534cb796f06639f1df447eb112b7b1d7f83c49943dd7d1baf90e670917c56970d2f2eb50a3261f0ab40459824790490b8433126f8839572801ceadf5bb5e899bddc6f29311383d1ae88861bee1cc0d3565230db3a45d2a04a9e8f4eec4c72f11f8666b1466eb9b33262fe3348f0e6ffafc0f834b4e8f1fb318fb2978a0ca3e7f0f0b38403ae1871460543e9bcef74ef9678ec01116c70a2e9cbd9d46fd190619dfa8664718281e,
    0x50d4beb01726314382cb2e1ef19ec4182e34784db83509326130c4a323bdffbb7a1d931f4f32a929a6685f5fdf9b42d4f95f61fb83517f41af1c120477aac31d137faa716c3a0d1ef62feec60899d1b6eddbff7dea3f0c18d8f4896c304c79e5623aa6a9b6158ac873d47b1cbfa55146d5a0db283cdd59287eeaa7a08e2702f570d93e0b624c49d8444d079b755449e7e28d9841eec60a5bfb2cd0566a90b2a8e58ce1ffc3fc207bd5f40bc8efd084001c06663c54d438f657d22a5eca4f9dfca1bc6a4b696b0f6e3c03cc86c8634e0c82b0c182d24b02a95c99d305dd5f340ea7f3f13efdb5a971981ca77d4f15e195357ae1ef2f4fb453cf1f256ef52cd232fa29aee7973a73efafff0875a4b818ef9fdfb4f8c0d8070b4f2dff24d2115077ba7c5a3bfac5e00ea1332ab07f3a497aff91381f742153f082609fcc466282223f3b9be0fae39c65b7567beffa8caf6085cb1434f9d6bf5c52637305dca78530ebdd5f51b8802693b662cbcf5fca330a315df04f469b41dd20a4a79159dc896dbe6c4d36889f41cee9df7c244d82a87adab90d09618700b6446a0ba2d16636a2bffb48188a7085707cf8b96ae6b58a3d538c9d95ab79ddb72b71511fd23b9ca5489827f7fd5c13dbb360552d058ab956e59b02e7e270e69c5c7b890d7382e2cc6f4e915f3597fc0d9af288c6a66cca40f64f32baba1039304f21d5c2193826803e5a8463c59e3133aeb6992779849fbd0add82857cc28e38dd4e87d8262a4274542bfc7e646b9be84ad307d79ec6dcbb06005575bb25dfa050740b86ffb4c53249fc5bf65360d826d5cbed10f291cde5c32071060d2a170681f85c0668f90895cbcb05591ee9dcc06886156785261579076db96ad2853330e5b98d9aa82c073c6b2484f522,
)

CAP_R = 512        # last Brent block size in the individual phase
GROUP = 6          # max numbers combined into one rho sequence
BATCH = 128        # differences accumulated between gcd checks


def is_prime(n):
    """Deterministic primality test for n < 2^64."""
    if n < 100:
        return n in SMALL_SET
    if n & 1 == 0:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4294967296:
        bases = (2, 7, 61)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


class Item:
    """A composite residual still to factor.

    targets: list of factor lists (one per original input) that this
    residual's prime factors must be appended to.
    y: current rho sequence value modulo n (kept across phases).
    c: rho polynomial constant (y -> y^2 + c); bumped on the rare
       restart after an exact cycle modulo n.
    """

    __slots__ = ("n", "targets", "y", "c")

    def __init__(self, n, targets, c):
        self.n = n
        self.targets = targets
        self.y = 2
        self.c = c


def rho_capped(item):
    """Brent Pollard rho on one item, blocks r = 1..CAP_R.

    Returns a nontrivial factor, n itself if the sequence cycled
    exactly modulo n (caller restarts with a different c), or None if
    the cap was reached (item.y then holds the sequence state).
    """
    n = item.n
    c = item.c
    y = item.y
    r = 1
    while r <= CAP_R:
        x = y
        # Advance phase: r plain iterations (unrolled by 4).
        for _ in range(r >> 2):
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
        for _ in range(r & 3):
            y = (y * y + c) % n
        k = 0
        while k < r:
            ys = y
            batch = BATCH if r - k > BATCH else r - k
            q = 1
            # Scan phase: accumulate the product of differences.
            # Reducing q only every 4 factors is measurably faster
            # than a modular multiplication per factor at this size.
            for _ in range(batch >> 2):
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                q %= n
            for _ in range(batch & 3):
                y = (y * y + c) % n
                q = q * (x - y) % n
            if gcd(q, n) > 1:
                yy = ys
                for _ in range(batch):
                    yy = (yy * yy + c) % n
                    g = gcd(x - yy, n)
                    if g > 1:
                        item.y = y
                        return g
            k += batch
        r <<= 1
    item.y = y
    return None


def rho_combined(items):
    """Finish a group of survivors with one combined rho sequence.

    All items share the polynomial constant c and have pairwise
    coprime moduli (the caller splits shared factors first), so CRT
    merges their sequence states into one value modulo the product.
    Returns (found, failed): found is a list of (item, factor) with
    1 < factor < item.n; failed items cycled exactly or ran absurdly
    long and should be restarted with a different c.
    """
    found = []
    failed = []
    remaining = list(items)
    if len(remaining) == 1:
        modulus = remaining[0].n
        y = remaining[0].y
    else:
        y = 0
        modulus = 1
        for it in remaining:
            t = ((it.y - y) * pow(modulus, -1, it.n)) % it.n
            y += modulus * t
            modulus *= it.n
    c = remaining[0].c
    r = CAP_R << 1
    while remaining:
        if r > 1 << 20:  # safety net; unreachable for n < 2^62 in practice
            failed.extend(remaining)
            break
        x = y
        for _ in range(r):
            y = (y * y + c) % modulus
        k = 0
        while k < r and remaining:
            ys = y
            batch = BATCH if r - k > BATCH else r - k
            q = 1
            for _ in range(batch):
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
            if gcd(q, modulus) > 1:
                # Backtrack through this batch to isolate each factor.
                yy = ys
                for _ in range(batch):
                    if not remaining:
                        break
                    yy = (yy * yy + c) % modulus
                    gg = gcd(x - yy, modulus)
                    if gg > 1:
                        for it in list(remaining):
                            gi = gcd(gg, it.n)
                            if gi > 1:
                                remaining.remove(it)
                                if gi < it.n:
                                    found.append((it, gi))
                                else:
                                    failed.append(it)
                        if remaining:
                            modulus = 1
                            for it in remaining:
                                modulus *= it.n
                            y %= modulus
                            x %= modulus
                            yy %= modulus
            k += batch
        r <<= 1
    return found, failed


def pollard_pm1(item):
    """Pollard p-1 with exponent lcm(1..10000) in doubling chunks.

    Returns a nontrivial factor, or None (including the case where
    both prime factors turn smooth in the same chunk and the gcd
    comes out as n itself; rho then handles the item).
    """
    n = item.n
    a = 2
    for e in PM1_CHUNKS:
        a = pow(a, e, n)
        g = gcd(a - 1, n)
        if g > 1:
            return g if g < n else None
    return None


def factor_all(xs):
    """Return {x: sorted list of prime factors} for each distinct x."""
    results = {}
    pending = []  # [residual, targets, need_strip, c]
    for x in xs:
        if x not in results:
            fac = []
            results[x] = fac
            pending.append([x, [fac], True, 1])

    pool = []  # Items ready for the rho phases

    def classify(n, targets, need_strip, c):
        if need_strip:
            g = gcd(n, PRIMORIAL)
            if g > 1:
                for p in SMALL:
                    if g % p == 0:
                        if p == 2:
                            e = (n & -n).bit_length() - 1
                            for fac in targets:
                                fac.extend([2] * e)
                            n >>= e
                        else:
                            while n % p == 0:
                                for fac in targets:
                                    fac.append(p)
                                n //= p
                        if n == 1:
                            return
        if n == 1:
            return
        root = isqrt(n)
        if root * root == n:
            pending.append([root, targets, False, c])
            pending.append([root, targets, False, c])
            return
        if is_prime(n):
            for fac in targets:
                fac.append(n)
            return
        pool.append(Item(n, targets, c))

    def split(item, g):
        pending.append([g, item.targets, False, item.c])
        pending.append([item.n // g, item.targets, False, item.c])

    while pending or pool:
        while pending:
            n, targets, need_strip, c = pending.pop()
            classify(n, targets, need_strip, c)
        if not pool:
            break

        # Merge identical residuals so each is factored once.
        by_n = {}
        for it in pool:
            other = by_n.get(it.n)
            if other is None:
                by_n[it.n] = it
            else:
                other.targets.extend(it.targets)
        pool = list(by_n.values())

        # Phase 1: capped individual rho.
        survivors = []
        for it in pool:
            g = rho_capped(it)
            if g is None:
                survivors.append(it)
            elif g < it.n:
                split(it, g)
            else:
                pending.append([it.n, it.targets, False, it.c + 2])
        pool = []

        # Split any shared factor between survivors (also makes their
        # moduli pairwise coprime, as the CRT step requires).
        i = 0
        while i < len(survivors):
            removed_i = False
            j = i + 1
            while j < len(survivors):
                a = survivors[i]
                b = survivors[j]
                g = gcd(a.n, b.n)
                if g == 1:
                    j += 1
                elif g == a.n == b.n:
                    a.targets.extend(b.targets)
                    del survivors[j]
                elif g == a.n:
                    split(b, g)
                    del survivors[j]
                elif g == b.n:
                    split(a, g)
                    del survivors[i]
                    removed_i = True
                    break
                else:
                    split(a, g)
                    split(b, g)
                    del survivors[j]
                    del survivors[i]
                    removed_i = True
                    break
            if not removed_i:
                i += 1

        # Phase 2: Pollard p-1 on the survivors.
        rest = []
        for it in survivors:
            g = pollard_pm1(it)
            if g is None:
                rest.append(it)
            else:
                split(it, g)
        survivors = rest

        # Phase 3: combined rho, grouped by polynomial constant
        # (restarted items may carry a different c).
        groups = {}
        for it in survivors:
            groups.setdefault(it.c, []).append(it)
        for items in groups.values():
            for s in range(0, len(items), GROUP):
                found, failed = rho_combined(items[s:s + GROUP])
                for it, g in found:
                    split(it, g)
                for it in failed:
                    pending.append([it.n, it.targets, False, it.c + 2])

    for fac in results.values():
        fac.sort()
    return results


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    xs = nums[1:1 + nums[0]]
    results = factor_all(xs)
    # Cache the rendered line per distinct X: repeats cost one join.
    rendered = {x: " ".join(map(str, fac)) for x, fac in results.items()}
    lines = [rendered[x] for x in xs]
    return ("\n".join(lines) + "\n").encode()


def main():
    in_name = None
    try:
        # /input holds exactly one .in file; no need to sort the listing.
        for name in os.listdir("/input"):
            if name.endswith(".in"):
                in_name = name
                break
    except OSError:
        in_name = None
    if in_name is not None:
        with open("/input/" + in_name, "rb") as f:
            data = f.read()
        out = solve(data)
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + in_name[:-3] + ".out", "wb") as f:
            f.write(out)
    else:
        chunks = []
        while True:
            chunk = os.read(0, 65536)
            if not chunk:
                break
            chunks.append(chunk)
        out = solve(b"".join(chunks))
        while out:
            written = os.write(1, out)
            out = out[written:]


if __name__ == "__main__":
    main()
