"""Paso 14 HZK_113: busqueda determinista de C4 liso.

Requiere compilar el accelerador:
    cc -O3 -shared -fPIC -o libf5count.dylib f5count.c
(se hace solo si falta).

1. Radio 2 alrededor del miembro c_ciclo (soporte triangulo+arista):
   produce H1 y H2 (distancia Hamming 2).
2. Muestreo determinista (semillas 0..1499) sobre las 15 posiciones activas
   de c_ciclo: produce R3..R8 (6 testigos mas).
La verificacion completa de certificados esta en hzk113_paso14_c4.py.
"""

import itertools
import multiprocessing as mp
import os
import subprocess
import sys
import random

import p14_scan as S


def ensure_lib():
    if not os.path.exists("libf5count.dylib"):
        subprocess.check_call(["cc", "-O3", "-shared", "-fPIC",
                               "-o", "libf5count.dylib", "f5count.c"])


def work_seed(args):
    base, nz, seed_list = args
    out = []
    for seed in seed_list:
        rng = random.Random(seed)
        q = list(base)
        for i in nz:
            q[i] = rng.randint(1, 4)
        res = S.eval_candidate(tuple(q))
        if res and res[3]:
            out.append((seed, res))
    return out


def main():
    ensure_lib()
    mp.set_start_method("fork", force=True)
    import hzk113_paso6_final as P6
    base = P6.CASES[3]["params"]
    S.counts_c(base)
    print("=== 1. Radio 2 alrededor de c_ciclo ===")
    hits = S.run_search(base, 2, tag="c_ciclo_r2")
    for name, h in zip(["H1", "H2"], sorted(hits, key=lambda x: x[1])):
        print(f"{name}: params={list(h[0])} Ns={h[1]} R={h[2]} hits={h[3]}")
    print("\n=== 2. Muestreo determinista 1500 semillas (c_ciclo) ===")
    nz = [i for i, v in enumerate(base) if v % 5]
    seeds = list(range(1500))
    chunks = [seeds[i:i + 10] for i in range(0, len(seeds), 10)]
    jobs = [(base, nz, ch) for ch in chunks]
    rhits = []
    with mp.Pool(6) as pool:
        for out in pool.imap_unordered(work_seed, jobs):
            rhits.extend(out)
    rhits.sort()
    for k, (seed, h) in enumerate(rhits, 3):
        print(f"R{k}: seed={seed} params={list(h[0])} Ns={h[1]} R={h[2]} hits={h[3]}")


if __name__ == "__main__":
    main()
