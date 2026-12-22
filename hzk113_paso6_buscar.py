import random
import time

import hzk112b_falsador_b as base
import hzk113_paso5_lib2 as L2
import hzk113_paso6_tools as T

P = 5

# ranuras de terminos cruzados en el formato de 34 parametros de Paso 5
EDGE_SLOT_Q2 = {
    (0, 1): "e01",
    (0, 2): "e02",
    (0, 3): "d03",
    (0, 4): "d04",
    (1, 2): "e12",
    (1, 3): "e13",
    (1, 4): "e14",
    (2, 3): "e23",
    (2, 4): "e24",
    (3, 4): "d34",
}

FAMILIES = {
    "disjuntas_2": [(0, 1), (2, 3)],
    "encadenadas_2": [(0, 1), (1, 2)],
    "arbol_parcial_3": [(0, 1), (1, 2), (2, 3)],
    "ciclo_triangulo_34_4": [(0, 1), (1, 2), (0, 2), (3, 4)],
}


def build_params(edges, rng):
    # 34-tuple en orden unpack34:
    # q(6), d+e (13: d6 + e01,e13,e14,e02,e23,e24,e12), c(15: c00..c44,cross)
    q = [rng.choice([1, 2, 3, 4]) for _ in range(3)]  # q00,q33,q44
    q03 = q04 = q34 = 0
    d = [rng.choice([1, 2, 3, 4]) for _ in range(3)]  # d00,d33,d44
    d03 = d04 = d34 = 0
    e = {k: 0 for k in ["e01", "e13", "e14", "e02", "e23", "e24", "e12"]}
    for (a, b) in edges:
        slot = EDGE_SLOT_Q2[(a, b)]
        if slot in e:
            e[slot] = rng.choice([1, 2, 3, 4])
        elif slot == "d03":
            d03 = rng.choice([1, 2, 3, 4])
        elif slot == "d04":
            d04 = rng.choice([1, 2, 3, 4])
        elif slot == "d34":
            d34 = rng.choice([1, 2, 3, 4])
        else:
            raise KeyError(slot)
    cdiag = [rng.choice([1, 2, 3, 4]) for _ in range(5)]  # c00,c11,c22,c33,c44
    ccross = [0] * 10
    params = tuple(
        q + [q03, q04, q34]
        + d + [d03, d04, d34]
        + [e["e01"], e["e13"], e["e14"], e["e02"], e["e23"], e["e24"], e["e12"]]
        + cdiag + ccross
    )
    assert len(params) == 34
    return params


def find_smooth(name, edges, seed=1, tries=400):
    rng = random.Random(seed)
    F25 = base.F5q(2)
    for it in range(tries):
        params = build_params(edges, rng)
        try:
            n, sing = L2.check_smooth(F25, params)
        except Exception:
            continue
        if sing == 0:
            return params, it, n
    return None, tries, None


if __name__ == "__main__":
    for i, (name, edges) in enumerate(FAMILIES.items()):
        t = time.time()
        params, it, n25 = find_smooth(name, edges, seed=100 + i)
        print(name, "edges=", edges)
        print("  params=", params)
        print("  hallado en intento", it, "|C(F25)|=", n25, "tiempo=", round(time.time() - t, 2))
        if params:
            # test rapido de conteo F5 y F25 contra enumeracion
            F1 = base.F5q(1)
            F2 = base.F5q(2)
            tab1 = T.L.bsqrt(F1)
            tab2 = T.L.bsqrt(F2)
            n1 = T.count_N_fast(F1, params, tab1)
            n2 = T.count_N_fast(F2, params, tab2)
            pts = L2.enumerate_points(F2, params)
            print("  N1=", n1, "N2=", n2, "enum F25=", len(pts))
            assert n2 == len(pts)
            print()
