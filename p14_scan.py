"""Paso 14 HZK_113: busqueda rapida de un factor C4 [1,+-5,15,+-25,25] en P1
usando el contador C accelerado. Comprueba si Y^2 +- 5Y + 5 divide R(Y)."""

import ctypes
import itertools
import multiprocessing as mp
import sys
import time

LIB = None

def get_lib():
    global LIB
    if LIB is None:
        LIB = ctypes.CDLL("./libf5count.dylib")
        LIB.f5_counts.argtypes = [ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_long)]
    return LIB

def counts_c(params):
    lib = get_lib()
    arr = (ctypes.c_int * 34)(*[int(x) for x in params])
    out = (ctypes.c_long * 5)()
    lib.f5_counts(arr, out)
    return [int(out[i]) for i in range(5)]

def p1_first_from_Ns(Ns):
    P = 5
    S = [P ** (i + 1) + 1 - Ns[i] for i in range(5)]
    e = [1]
    for k in range(1, 6):
        val = sum(((-1) ** (i - 1)) * e[k - i] * S[i - 1] for i in range(1, k + 1))
        if val % k:
            return None
        e.append(val // k)
    c = [((-1) ** k) * e[k] for k in range(6)]
    return c, e, S

def R_from_c(c):
    return [50 * c[1] - 10 * c[3] + c[5],
            c[4] - 15 * c[2] + 125 * c[0],
            c[3] - 20 * c[1],
            c[2] - 25 * c[0],
            c[1], c[0]]

def eval_candidate(params):
    Ns = counts_c(params)
    r = p1_first_from_Ns(Ns)
    if r is None:
        return None
    c, e, S = r
    R = R_from_c(c)
    hits = []
    for a in (5, -5):
        cc = 5
        coeff = list(R)
        for k in range(5, 1, -1):
            rk = coeff[k]
            if rk:
                coeff[k - 1] -= rk * a
                coeff[k - 2] -= rk * cc
        if coeff[0] == 0 and coeff[1] == 0:
            hits.append((a, cc))
    return (params, Ns, R, hits, S, e)

def _worker(params_list):
    out = []
    for p in params_list:
        try:
            res = eval_candidate(p)
        except Exception as exc:
            res = ("ERROR", str(exc), p)
        if res and len(res) == 6 and res[3]:
            out.append(res)
    return out

def perturb(rep, positions, values, radius_exact=None, radius_max=None):
    nz = positions
    cands = []
    maxr = radius_max if radius_max is not None else radius_exact
    for r in range(1, maxr + 1):
        if radius_exact is not None and r != radius_exact:
            continue
        for poss in itertools.combinations(range(len(nz)), r):
            choices = []
            for ii in poss:
                pos = nz[ii]
                opts = [v for v in values if v != rep[pos] % 5]
                choices.append((pos, opts))
            for combo in itertools.product(*[o for (_, o) in choices]):
                q = list(rep)
                for (pos, _), val in zip(choices, combo):
                    q[pos] = val
                cands.append(tuple(q))
    return cands

def run_search(rep, radius, include_zero=False, chunk=40, nproc=6, tag=""):
    nz = [i for i, v in enumerate(rep) if v % 5]
    values = [1, 2, 3, 4] if not include_zero else [0, 1, 2, 3, 4]
    if include_zero:
        # allow zero also at currently-zero allowed positions? here only active positions get changed
        pass
    cands = perturb(rep, nz, values, radius_max=None, radius_exact=radius)
    print(f"[{tag}] repuestas activas {len(nz)}, radio {radius}, zero={include_zero}: {len(cands)} candidatos", flush=True)
    chunks = [cands[i:i + chunk] for i in range(0, len(cands), chunk)]
    t0 = time.time()
    hits = []
    with mp.Pool(nproc) as pool:
        for idx, out in enumerate(pool.imap_unordered(_worker, chunks), 1):
            hits.extend(out)
            if idx % 20 == 0 or idx == len(chunks):
                print(f"  [{tag}] chunk {idx}/{len(chunks)} hits={len(hits)} t={time.time()-t0:.1f}s", flush=True)
    print(f"[{tag}] DONE {len(cands)} cands, hits={len(hits)}, t={time.time()-t0:.1f}s")
    return hits

if __name__ == "__main__":
    import hzk113_paso9_final as P9
    mp.set_start_method("fork", force=True)
    reps = {
        "A": P9.make_params((1, 2, 2)),
        "C": P9.make_params((1, 3, 2)),
        "base": P9.make_params((2, 2, 2)),
        "U": P9.make_params((3, 2, 2)),
    }
    # init tables in parent
    get_lib().f5_counts((ctypes.c_int * 34)(*reps["base"]), (ctypes.c_long * 5)())
    mode = sys.argv[1] if len(sys.argv) > 1 else "r1"
    if mode == "r1":
        for name, rep in reps.items():
            hits = run_search(rep, 1, tag=name)
            for h in hits: print("HIT", name, h)
    elif mode == "r2U":
        hits = run_search(reps["U"], 2, tag="U")
        for h in hits: print("HIT", h)
    elif mode == "r3U":
        hits = run_search(reps["U"], 3, tag="U")
        for h in hits: print("HIT", h)
