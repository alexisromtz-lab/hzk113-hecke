"""Tercer lector sympy del Paso 11.

Verifica:
  - las tres sexticas del corpus tienen Gal = W(C_3) (orden 48);
  - los dos polinomios plegados g de las octicas tienen Gal = S4 (orden 24);
  - los casos C4 con clases 5, 29 y 41 son realmente ciclicos de orden 4.
"""

import sympy as sp
from sympy.polys.numberfields.galoisgroups import galois_group

T = sp.symbols("T")


def group_order(coeffs):
    P = sum(c * T ** i for i, c in enumerate(coeffs))
    G, _ = galois_group(P, T)
    return int(G.order()), G


def main():
    print("verificador sympy Paso 11")
    sextics = {
        "C": [1, -2, 1, -2, 5, -50, 125],
        "a_encadenadas": [1, 0, -1, -8, -5, 0, 125],
        "c_ciclo": [1, 1, 3, 6, 15, 25, 125],
    }
    print("\nSexticas (esperado W(C_3) = 48):")
    for name, f in sextics.items():
        o, G = group_order(f)
        print(f"  {name:14s} orden={o:3d} {'OK' if o == 48 else 'FALLA'}")

    print("\nPlegados g de las octicas (esperado S4 = 24):")
    gs = {
        "A": [28, 36, -11, -4, 1],
        "base": [28, 24, -12, -3, 1],
    }
    for name, g in gs.items():
        o, G = group_order(g)
        print(f"  {name:14s} orden={o:3d} {'OK' if o == 24 else 'FALLA'}")

    print("\nCasos C4 con clases 5, 29 y 41 (esperado C4 = 4):")
    c4 = [(-5, 5), (20, 80), (-15, 49), (-30, 184)]
    for a, c in c4:
        f = [25, 5 * a, c + 10, a, 1]  # monico: T^4+aT^3+(c+10)T^2+5aT+25
        o, G = group_order(f)
        print(f"  a={a:4d} c={c:4d} orden={o} {'OK' if o == 4 else 'FALLA'} "
              f"ciclico={G.is_cyclic}")

    print("\nVEREDICTO: OK si todas las lineas dicen OK.")


if __name__ == "__main__":
    main()
