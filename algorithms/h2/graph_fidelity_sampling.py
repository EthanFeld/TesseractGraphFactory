"""Uniform stabilizer sampling: E[measured signed parity] = graph fidelity."""

from functools import lru_cache

from algorithms.h2.tesseract_graph_factory import specification


def descriptor(seed):
    spec = specification()
    z = 0
    for q in range(16):
        if seed >> q & 1:
            z ^= sum(1 << n for n in spec["neighbors"][q])
    y = seed & z
    edges = sum(((seed >> a) & 1) * ((seed >> b) & 1) for a, b in spec["edges"])
    return dict(
        dfe_x=seed & ~z, dfe_y=y, dfe_mask=seed | z, dfe_sign=(edges + y.bit_count() // 2) & 1
    )


@lru_cache(None)
def wasm_functions():
    spec = specification()
    statements = []
    for q in range(16):
        mask = sum(1 << n for n in spec["neighbors"][q])
        statements.append(f"""(if (i32.and (local.get $seed) (i32.const {1 << q}))
          (then (local.set $z (i32.xor (local.get $z) (i32.const {mask})))))""")
    zcode = "".join(statements)
    edges = "(i32.const 0)"
    for a, b in spec["edges"]:
        edge = f"(i32.and (i32.and (i32.shr_u (local.get $seed) (i32.const {a})) (i32.shr_u (local.get $seed) (i32.const {b}))) (i32.const 1))"
        edges = f"(i32.add {edges} {edge})"
    expressions = dict(
        dfe_x="(i32.and (local.get $seed) (i32.xor (local.get $z) (i32.const 65535)))",
        dfe_y="(i32.and (local.get $seed) (local.get $z))",
        dfe_mask="(i32.or (local.get $seed) (local.get $z))",
        dfe_sign=f"(i32.and (i32.add {edges} (i32.shr_u (i32.popcnt (i32.and (local.get $seed) (local.get $z))) (i32.const 1))) (i32.const 1))",
    )
    return "".join(
        f'(func (export "{name}") (param $seed i32) (result i32) (local $z i32) {zcode} {expression})'
        for name, expression in expressions.items()
    )
