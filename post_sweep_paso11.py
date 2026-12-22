"""Filtra el barrido del Paso 11 por lisitud exacta (Buchberger jacobiano).

Escribe sweep_paso11_smooth.jsonl con el campo smooth=True/False para cada
registro valido. Los casos [10] y el [2,8] que fallan lisitud quedan marcados
y se excluyen de la extension del complejo de incidencia.
"""

import glob
import json
from collections import Counter

import hzk113_paso5_final as PF
import hzk113_paso6_final as P6

BASE = list(P6.CASES[2]["params"])


def main():
    recs = []
    for path in sorted(glob.glob("sweep_paso11_chunk_*.jsonl")):
        with open(path, encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if line:
                    recs.append(json.loads(line))
    out = []
    for r in recs:
        if not r.get("ok"):
            r["smooth"] = False
            out.append(r)
            continue
        q = list(BASE)
        q[r["pos"]] = r["new"]
        try:
            glen, steps, powers = PF.verify_smooth_closure(tuple(q))
            r["smooth"] = len(powers) == 5
            r["buchberger"] = {"glen": glen, "steps": steps, "powers": len(powers)}
        except Exception as e:
            r["smooth"] = False
            r["buchberger"] = {"error": f"{type(e).__name__}: {e}"}
        out.append(r)
    with open("sweep_paso11_smooth.jsonl", "w", encoding="utf-8") as fh:
        for r in out:
            fh.write(json.dumps(r, ensure_ascii=False) + "\n")
    smooth = [r for r in out if r.get("smooth")]
    print("registros:", len(out), "| lisos:", len(smooth),
          "| no lisos:", len(out) - len(smooth))
    print("patrones lisos:", dict(Counter(tuple(r["degrees"]) for r in smooth)))
    print("patrones no lisos:", dict(Counter(tuple(r.get("degrees", [])) for r in out if not r.get("smooth"))))
    print("escrito sweep_paso11_smooth.jsonl")


if __name__ == "__main__":
    main()
