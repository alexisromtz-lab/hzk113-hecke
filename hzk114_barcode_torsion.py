def logp(n, p):
    if n <= 0:
        raise ValueError("n must be positive")
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    if n != 1:
        raise AssertionError((n, p, "not a power of p"))
    return k


def moore_h1_size(p, r, exponents, free=0):
    """Exact size of H_1(D tensor Z/p^r) for a direct sum of Moore complexes.
    A torsion summand with exponent a has C2=Z --p^a--> C1=Z.
    free is the number of free summands C2=0 -> C1=Z.
    Computed by explicit image enumeration on Z/p^r.
    """
    mod = p ** r
    total_c1 = mod ** (len(exponents) + free)
    im_size = 1
    for a in exponents:
        pa = p ** a
        img = {(pa * x) % mod for x in range(mod)}
        im_size *= len(img)
    assert total_c1 % im_size == 0
    return total_c1 // im_size


def profile(p, exponents, free, max_r):
    ks = [0]
    for r in range(1, max_r + 1):
        s = moore_h1_size(p, r, exponents, free)
        ks.append(logp(s, p))
    deltas = [ks[r] - ks[r - 1] for r in range(1, max_r + 1)]
    return ks, deltas


def show_case(name, p, exponents, free, max_r, expect_ks=None, expect_delta=None):
    ks, deltas = profile(p, exponents, free, max_r)
    print(f"--- {name} ---")
    print(f"p={p}, exponentes={exponents}, libres b={free}")
    print("r=0..%d : k(r)=" % max_r, ks)
    print("Delta k(r)=k(r)-k(r-1) (r=1..%d):" % max_r, deltas)
    if free:
        tors = [d - free for d in deltas]
        print("Delta k - b (aisla torsion):", tors)
        mult = [tors[r] - (tors[r + 1] if r + 1 < len(tors) else 0) for r in range(len(tors) - 1)]
        print("multiplicidades #{a_i=r} = Delta(r)-Delta(r+1):", mult)
    else:
        mult = [deltas[r] - (deltas[r + 1] if r + 1 < len(deltas) else 0) for r in range(len(deltas) - 1)]
        print("multiplicidades #{a_i=r} = Delta(r)-Delta(r+1):", mult)
    if expect_ks is not None:
        assert ks == expect_ks, (ks, expect_ks)
    if expect_delta is not None:
        assert deltas[:len(expect_delta)] == expect_delta, (deltas, expect_delta)
    print()
    return ks, deltas


def h0_contamination_fixture(p, c, max_r):
    """Complex C1=Z --p^c--> C0=Z: H1=0, H0=Z/p^c.
    Tensor Z/p^r: H1 = ker(p^c : R -> R), computed by explicit enumeration.
    """
    print("--- Fixture H1=0, H0=Z/p^c (contaminacion Tor_1) ---")
    ks = [0]
    for r in range(1, max_r + 1):
        mod = p ** r
        kern = [x for x in range(mod) if (p ** c * x) % mod == 0]
        k = logp(len(kern), p)
        ks.append(k)
        print(f"r={r}: |ker(p^{c}: Z/{p}^{r} -> Z/{p}^{r})| = {len(kern)} ; log_p = {k} ; min(c,r) = {min(c, r)}")
    deltas = [ks[r] - ks[r - 1] for r in range(1, max_r + 1)]
    print("k(r) =", ks, "; Delta k =", deltas)
    print("=> k(r)=min(c,r) aunque H_1(Z)=0: el perfil fabrica una torsion falsa en H_1")
    print("   si no se controla Tor_1(H_0(C), Z/p^r) = Z/p^{min(c,r)}.")
    print()
    assert ks == [0] + [min(c, r) for r in range(1, max_r + 1)]
    return ks, deltas


def main():
    print("=== H_ZK_114: barcode de torsion exacto ===\n")

    # Fixtures de exponentes: p=2, {Z/4+Z/4} vs {Z/2+Z/8}
    ks1, d1 = show_case(
        "A1: M(Z/4,1) v M(Z/4,1)  [Z/4 + Z/4]",
        2, [2, 2], 0, 5,
        expect_ks=[0, 2, 4, 4, 4, 4],
        expect_delta=[2, 2, 0],
    )
    ks2, d2 = show_case(
        "A2: M(Z/2,1) v M(Z/8,1)  [Z/2 + Z/8]",
        2, [1, 3], 0, 5,
        expect_ks=[0, 2, 3, 4, 4, 4],
        expect_delta=[2, 1, 1],
    )
    assert d1[:3] == [2, 2, 0] and d2[:3] == [2, 1, 1]
    print("Contraste falsador: Delta k [2,2,0] (paginas {2,2}) vs [2,1,1] (paginas {1,3}).")
    print()

    # Fixture con parte libre: M(Z,1) v M(Z/4,1)
    ksf, df = show_case(
        "A3: M(Z,1) v M(Z/4,1)  [Z libre + Z/4]",
        2, [2], 1, 6,
        expect_ks=[0, 2, 4, 5, 6, 7, 8],
        expect_delta=[2, 2, 1, 1, 1, 1],
    )
    tors = [d - 1 for d in df]
    assert tors[:3] == [1, 1, 0]
    multf = [tors[r] - tors[r + 1] for r in range(len(tors) - 1)]
    assert multf[0] == 0 and multf[1] == 1
    print("=> b=1 anade +1 a cada Delta k(r); al restar b se recupera {a_i}={2}.")
    print()

    # Fixture de contaminacion Tor_1(H_0)
    h0_contamination_fixture(2, 2, 5)

    # Verificacion simbolica de la ley exacta en los fixtures:
    # k(r) = b*r + sum min(a_i,r) + sum min(e_j,r)
    print("--- Verificacion de la ley exacta k(r)=b*r+sum min(a_i,r)+sum min(e_j,r) ---")
    cases = [
        (2, [2, 2], 0, [], 5),
        (2, [1, 3], 0, [], 5),
        (2, [2], 1, [], 6),
        (2, [], 0, [2], 5),
    ]
    for p, a_list, b, e_list, max_r in cases:
        for r in range(1, max_r + 1):
            pred = b * r + sum(min(a, r) for a in a_list) + sum(min(e, r) for e in e_list)
            # exact value: torsion Moore part + free part; H0 fixture uses kernel
            if e_list:
                actual = logp(sum(1 for x in range(p ** r) if (p ** e_list[0] * x) % (p ** r) == 0), p)
            else:
                actual = logp(moore_h1_size(p, r, a_list, b), p)
            assert actual == pred, (p, a_list, b, e_list, r, actual, pred)
    print("OK: ley exacta confirmada en todos los fixtures.")
    print("Nota: si H_0(C) es libre de torsion p, sum min(e_j,r)=0 y queda")
    print("      k(r)=b*r+sum min(a_i,r),  Delta k(r)=b+#{i:a_i>=r}.")
    print("      Con H_0 con torsion p hay que restar la contribucion Tor_1(H_0,Z/p^r).")
    print("      Se elimina la frase antigua '(1,1,1,1) vs (1,2,1,0)': los vectores correctos son")
    print("      Delta k = [2,2,0] para {4,4} y [2,1,1] para {2,8};")
    print("      multiplicidades exactas n_r = Delta k(r) - Delta k(r+1).")


if __name__ == "__main__":
    main()
