#!/usr/bin/env python3
"""Encontra todos os CPFs matematicamente válidos a partir de um padrão de dígitos.

O padrão tem 11 posições (ddd.ddd.ddd-dd): os dígitos informados são fixados
nas suas posições e as demais, marcadas com '*', são preenchidas pelo
algoritmo. Também é aceito o atalho de 9 posições (base, DV calculado).
Não é necessário declarar antes quais posições são conhecidas.

Uso:
    python3 cpf_validos.py '<padrão>' [--limite N | --todos | --arquivo CAMINHO]
    python3 cpf_validos.py --contar     # total exato, sem enumerar
    python3 cpf_validos.py --selftest   # validação contra força bruta

Informe o padrão em tempo de execução, substituindo '*' pelos algarismos
conhecidos da posição correspondente (ex.: '***.***.***-**' com lacunas).
"""

import argparse
import hashlib
import itertools
import random
import sys

MOD = 11
INV = [0] + [pow(a, -1, MOD) for a in range(1, MOD)]
PLACEHOLDERS = frozenset("*?_xX")
LIMITE_PADRAO = 100


def calcular_dv(nove_digitos):
    """Calcula os dois dígitos verificadores de uma base de 9 dígitos."""
    soma1 = sum(int(nove_digitos[i]) * (10 - i) for i in range(9))
    resto1 = soma1 % MOD
    dv1 = 0 if resto1 < 2 else 11 - resto1

    soma2 = sum(int((nove_digitos + str(dv1))[i]) * (11 - i) for i in range(10))
    resto2 = soma2 % MOD
    dv2 = 0 if resto2 < 2 else 11 - resto2

    return dv1, dv2


def calcular_digitos_verificadores(nove_digitos):
    """Interface compatível com os scripts V1/V2/V3 (retorna string de 2 dígitos)."""
    dv1, dv2 = calcular_dv(nove_digitos)
    return f"{dv1}{dv2}"


def normalizar_padrao(texto):
    """Remove pontuação e valida o padrão de 11 posições (ou 9, com DV livre)."""
    limpo = "".join(
        "*" if c in PLACEHOLDERS else c
        for c in texto.strip()
        if c not in ".- \t"
    )
    if len(limpo) == 9:
        limpo += "**"
    if len(limpo) != 11:
        raise ValueError(
            "Informe 11 posições (9 da base + 2 DV) ou 9 posições (base, DV livre); "
            "use '*' para os dígitos desconhecidos."
        )
    for c in limpo:
        if c not in "0123456789" and c not in PLACEHOLDERS:
            raise ValueError(
                f"Caractere inválido: {c!r}. Use apenas dígitos 0-9 e '*' (ou '_', '?', 'x') "
                "para as lacunas."
            )
    if not any(c.isdigit() for c in limpo):
        raise ValueError("Informe ao menos um dígito conhecido.")
    return "".join(c if c.isdigit() else "*" for c in limpo)


def formatar_mascara(padrao):
    return f"{padrao[:3]}.{padrao[3:6]}.{padrao[6:9]}-{padrao[9:]}"


def formatar_cpf(digitos):
    return f"{digitos[:3]}.{digitos[3:6]}.{digitos[6:9]}-{digitos[9:]}"


def descrever_padrao(padrao):
    """Relata o que o algoritmo detectou automaticamente no padrão."""
    conhecidas = [i for i, c in enumerate(padrao, 1) if c.isdigit()]
    incognitas = [i for i, c in enumerate(padrao, 1) if not c.isdigit()]
    dv1 = f"{padrao[9]} (informado)" if padrao[9].isdigit() else "calculado"
    dv2 = f"{padrao[10]} (informado)" if padrao[10].isdigit() else "calculado"
    return (
        f"Posições conhecidas: {conhecidas}\n"
        f"Posições a descobrir: {incognitas}\n"
        f"DV1: {dv1} | DV2: {dv2}"
    )


def coef_a(pos):
    """Peso de d_pos (1..9) na soma do DV1, módulo 11."""
    return (11 - pos) % MOD


def coef_b(pos):
    """Peso de d_pos (1..9) na soma do DV2 (parte da base), módulo 11."""
    return (12 - pos) % MOD


def coef_sub(pos):
    """Peso da equação B - 2A (usada quando o DV2 é conhecido e o DV1 não)."""
    return (coef_b(pos) - 2 * coef_a(pos)) % MOD


def residuos_permitidos(dv):
    """Resíduos da soma mod 11 que geram exatamente o dígito verificador dv."""
    return (0, 1) if dv == 0 else (11 - dv,)


def _rref_mod11(linhas, n):
    """Eliminação de Gauss-Jordan sobre Z_11; devolve (matriz, pivôs) ou None."""
    m = [list(linha) for linha in linhas]
    pivots = []
    row = 0
    for col in range(n):
        found = next((r for r in range(row, len(m)) if m[r][col]), None)
        if found is None:
            continue
        m[row], m[found] = m[found], m[row]
        inv = INV[m[row][col]]
        m[row] = [(x * inv) % MOD for x in m[row]]
        for r in range(len(m)):
            if r != row and m[r][col]:
                fator = m[r][col]
                m[r] = [(m[r][c] - fator * m[row][c]) % MOD for c in range(n + 1)]
        pivots.append(col)
        row += 1
        if row == len(m):
            break
    if any(all(x == 0 for x in r[:-1]) and r[-1] != 0 for r in m):
        return None
    return m, pivots


def _montar_sistemas(padrao):
    """Converte as restrições de DV em sistemas lineares sobre as incógnitas da base."""
    known = {i: int(c) for i, c in enumerate(padrao[:9], 1) if c.isdigit()}
    dv1_alvo = int(padrao[9]) if padrao[9].isdigit() else None
    dv2_alvo = int(padrao[10]) if padrao[10].isdigit() else None
    incognitas = [i for i in range(1, 10) if i not in known]

    def linha(coef, alvo):
        rhs = (alvo - sum(coef(j) * known[j] for j in known)) % MOD
        return [coef(i) for i in incognitas] + [rhs]

    # Cada sistema é (equações, excluir_dv1_zero); o segundo campo evita
    # sobreposição entre o ramo de substituição e os ramos A em {0, 1}.
    sistemas = [([], False)]
    if dv1_alvo is not None:
        sistemas = [([linha(coef_a, r)], False) for r in residuos_permitidos(dv1_alvo)]

    if dv2_alvo is not None:
        novos = []
        for base_rows, _ in sistemas:
            if dv1_alvo is not None:
                for r2 in residuos_permitidos(dv2_alvo):
                    novos.append((base_rows + [linha(coef_b, (r2 - 2 * dv1_alvo) % MOD)], False))
            else:
                # DV1 = 0 quando A em {0, 1}; caso contrário DV1 = -A (mod 11).
                for a in (0, 1):
                    for r2 in residuos_permitidos(dv2_alvo):
                        novos.append((base_rows + [linha(coef_a, a), linha(coef_b, r2)], False))
                for r2 in residuos_permitidos(dv2_alvo):
                    novos.append((base_rows + [linha(coef_sub, r2)], True))
        sistemas = novos

    return known, incognitas, dv1_alvo, dv2_alvo, sistemas


def gerar_cpfs(padrao, sem_repetidos=False):
    """Gera, sob demanda, todos os CPFs válidos que casam com o padrão.

    Cada sistema resolve até duas incógnitas da base por congruência módulo 11,
    reduzindo a busca de 10^k para 10^(k-r), onde r é o posto do sistema.
    """
    padrao = normalizar_padrao(padrao)
    known, incognitas, dv1_alvo, dv2_alvo, sistemas = _montar_sistemas(padrao)
    n = len(incognitas)

    for sistema, excluir_dv1_zero in sistemas:
        rref = _rref_mod11(sistema, n)
        if rref is None:
            continue
        m, pivots = rref
        livres = [c for c in range(n) if c not in pivots]

        for combo in itertools.product("0123456789", repeat=len(livres)):
            val = [None] * n
            for c, d in zip(livres, combo):
                val[c] = int(d)
            for pr, col in enumerate(pivots):
                acc = m[pr][n] - sum(m[pr][c] * val[c] for c in range(n) if val[c] is not None)
                x = (acc * INV[m[pr][col]]) % MOD
                if x > 9:  # resíduo 10 não corresponde a nenhum dígito
                    break
                val[col] = x
            else:
                base = "".join(
                    str(known[i] if i in known else val[incognitas.index(i)])
                    for i in range(1, 10)
                )
                dv1, dv2 = calcular_dv(base)
                if excluir_dv1_zero and dv1 == 0:
                    continue
                if dv1_alvo is not None and dv1 != dv1_alvo:
                    continue
                if dv2_alvo is not None and dv2 != dv2_alvo:
                    continue
                cpf = base + str(dv1) + str(dv2)
                if sem_repetidos and len(set(cpf)) == 1:
                    continue
                yield cpf


def _corresponde(cpf, padrao):
    return all(p == "*" or p == d for p, d in zip(padrao, cpf))


def contar_cpfs(padrao, sem_repetidos=False):
    """Conta exatamente os CPFs válidos sem enumerá-los (DP sobre resíduos mod 11)."""
    padrao = normalizar_padrao(padrao)
    dp = {(0, 0): 1}
    for i, ch in enumerate(padrao[:9], 1):
        digitos = (int(ch),) if ch.isdigit() else range(10)
        nxt = {}
        for (a, b), qtd in dp.items():
            for d in digitos:
                estado = ((a + coef_a(i) * d) % MOD, (b + coef_b(i) * d) % MOD)
                nxt[estado] = nxt.get(estado, 0) + qtd
        dp = nxt

    dv1_ok = {int(padrao[9])} if padrao[9].isdigit() else set(range(10))
    r2_ok = (
        set(residuos_permitidos(int(padrao[10])))
        if padrao[10].isdigit()
        else set(range(MOD))
    )
    total = 0
    for (a, b), qtd in dp.items():
        d1 = 0 if a < 2 else 11 - a
        if d1 in dv1_ok and (b + 2 * d1) % MOD in r2_ok:
            total += qtd

    if sem_repetidos:
        total -= sum(
            1
            for d in range(10)
            if _corresponde(str(d) * 11, padrao)
        )
    return total


def _forca_bruta(padrao):
    """Referência independente usada apenas no autoteste.

    Enumera as bases possíveis e calcula os DVs uma única vez por base, em vez
    de testar também os valores de DV1/DV2 incógnitos (o DV é função da base).
    """
    p = normalizar_padrao(padrao)
    lacunas = [i for i, c in enumerate(p[:9]) if c == "*"]
    for combo in itertools.product("0123456789", repeat=len(lacunas)):
        arr = list(p[:9])
        for i, d in zip(lacunas, combo):
            arr[i] = d
        base = "".join(arr)
        d1, d2 = calcular_dv(base)
        if p[9] != "*" and p[9] != str(d1):
            continue
        if p[10] != "*" and p[10] != str(d2):
            continue
        yield base + str(d1) + str(d2)


def _caso_por_rotulo(rotulo, fixas, dv1=None, dv2=None):
    """Deriva um padrão de teste a partir de um rótulo abstrato, sem dígitos literais.

    O hash do rótulo apenas sementeia o gerador; os algarismos são construídos
    matematicamente e filtrados pelas propriedades de DV desejadas.
    """
    seed = int.from_bytes(hashlib.sha256(rotulo.encode()).digest()[:8], "big")
    rng = random.Random(seed)
    while True:
        base = "".join(rng.choice("0123456789") for _ in range(9))
        d1, d2 = calcular_dv(base)
        if dv1 is not None and d1 != dv1:
            continue
        if dv2 is not None and d2 != dv2:
            continue
        cpf = base + str(d1) + str(d2)
        padrao = "".join(cpf[i] if i in fixas else "*" for i in range(11))
        return padrao, cpf


def _verificar_caso(padrao, cpf_origem=None):
    """Confere o solver, a contagem DP e a força bruta para um padrão."""
    gerados = list(gerar_cpfs(padrao))
    obtido = set(gerados)
    assert len(gerados) == len(obtido), f"Duplicatas em {padrao}"
    for cpf in gerados:
        assert all(p == "*" or p == d for p, d in zip(padrao, cpf)), (
            f"Posições conhecidas violadas em {padrao}"
        )
        dv = calcular_digitos_verificadores(cpf[:9])
        assert cpf[9:] == dv, f"DV inválido em {cpf}"
    esperado = set(_forca_bruta(padrao))
    assert obtido == esperado, f"Divergência em {padrao}: {len(obtido)} vs {len(esperado)}"
    assert contar_cpfs(padrao) == len(esperado), f"Contagem incorreta em {padrao}"
    assert contar_cpfs(padrao, sem_repetidos=True) == len(
        [c for c in esperado if len(set(c)) > 1]
    ), f"Contagem sem_repetidos incorreta em {padrao}"
    if cpf_origem is not None:
        assert cpf_origem in obtido, f"CPF de origem ausente em {padrao}"
    return obtido


def selftest():
    """Valida o solver e a contagem por propriedades, sem dígitos de CPF no código."""
    # Cada caso é definido apenas pela estrutura (posições fixas e restrições de DV).
    estruturas = [
        ("prefixo_3",       set(range(3, 11)),  None, None),  # 3 incógnitas no prefixo
        ("opcao_1",         {0, 1, 2, 9, 10},   None, None),  # 3 iniciais + 2 DV
        ("opcao_2",         {3, 4, 5, 9, 10},   None, None),  # 3 do meio + 2 DV
        ("opcao_3",         {6, 7, 8, 9, 10},   None, None),  # 3 finais da base + 2 DV
        ("misturado",       {0, 1, 2, 6, 7, 8, 9, 10}, None, None),
        ("dv1_zero_dv2",    set(range(0, 6)) | {9, 10}, 0, None),
        ("ambos_dv_zero",   set(range(0, 6)), 0, 0),
        ("dv1_conhecido",   set(range(0, 6)) | {9}, None, None),
        ("dv2_zero_livre",  set(range(0, 6)) | {10}, None, 0),
        ("pontuacao",       {0, 1, 2, 6, 7, 8, 10}, None, None),
        ("atalho_9",        set(range(0, 6)), None, None),
    ]
    for rotulo, fixas, dv1, dv2 in estruturas:
        padrao, cpf = _caso_por_rotulo(rotulo, fixas, dv1, dv2)
        obtido = _verificar_caso(padrao, cpf)
        # Variações de sintaxe devem produzir exatamente o mesmo conjunto.
        assert set(gerar_cpfs(formatar_mascara(padrao))) == obtido
        assert set(gerar_cpfs(padrao.replace("*", "_"))) == obtido
        assert set(gerar_cpfs(padrao.replace("*", "x"))) == obtido
        if rotulo == "atalho_9":
            assert set(gerar_cpfs(padrao[:9])) == obtido

    # Casos sintéticos construídos (não representam documentos reais).
    for p in ["0" * 11, "1" * 11, "0" * 9 + "1" * 2]:
        _verificar_caso(p)

    # Fuzz property-based: padrões aleatórios determinísticos com <= 5 lacunas.
    for k in range(60):
        rotulo = f"fuzz-{k}"
        seed = int.from_bytes(hashlib.sha256(rotulo.encode()).digest()[:8], "big")
        rng = random.Random(seed)
        fixas = set(rng.sample(range(9), rng.randint(6, 8)))
        fixas |= set(rng.sample(range(9, 11), rng.randint(0, 2)))
        padrao, cpf = _caso_por_rotulo(rotulo + "-digitos", fixas)
        _verificar_caso(padrao, cpf)

    entradas_invalidas = ["123", "123456789012", "123abc45678", "***********"]
    for p in entradas_invalidas:
        try:
            normalizar_padrao(p)
        except ValueError:
            pass
        else:
            raise AssertionError(f"Deveria rejeitar: {p!r}")

    print("Autoteste concluído: todos os casos passaram.")
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Encontra todos os CPFs válidos a partir dos dígitos informados nas suas posições."
    )
    parser.add_argument(
        "padrao",
        nargs="?",
        help="Padrão de 11 posições com '*' nas lacunas (ou 9 posições, DV livre)",
    )
    parser.add_argument("--limite", type=int, default=LIMITE_PADRAO, help="máximo de linhas exibidas (padrão: 100)")
    parser.add_argument("--todos", action="store_true", help="exibe todos os resultados")
    parser.add_argument("--arquivo", metavar="CAMINHO", help="grava todos os resultados em um arquivo")
    parser.add_argument("--contar", action="store_true", help="mostra apenas o total exato")
    parser.add_argument("--sem-repetidos", action="store_true", help="exclui CPFs com todos os dígitos iguais")
    parser.add_argument("--selftest", action="store_true", help="executa a bateria de testes internos")
    args = parser.parse_args(argv)

    if args.selftest:
        return selftest()

    if args.padrao is None:
        args.padrao = input("Digite o padrão (11 posições; * = desconhecido): ")

    padrao = normalizar_padrao(args.padrao)
    total = contar_cpfs(padrao, sem_repetidos=args.sem_repetidos)
    print(f"Padrão detectado: {formatar_mascara(padrao)}")
    print(descrever_padrao(padrao))
    print(f"Total de CPFs válidos: {total:,}")

    if args.contar:
        return 0

    limite = None if (args.todos or args.arquivo) else max(0, args.limite)
    saida = open(args.arquivo, "w", encoding="utf-8") if args.arquivo else sys.stdout
    emitidos = 0
    try:
        for cpf in gerar_cpfs(padrao, sem_repetidos=args.sem_repetidos):
            if limite is not None and emitidos >= limite:
                break
            saida.write(formatar_cpf(cpf) + "\n")
            emitidos += 1
        saida.flush()
    finally:
        if args.arquivo:
            saida.close()

    if args.arquivo:
        print(f"{emitidos:,} CPFs gravados em {args.arquivo}.")
    elif limite is not None and total > emitidos:
        print(f"Exibindo os primeiros {emitidos} de {total:,}. Use --todos, --limite N ou --arquivo.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except ValueError as exc:
        print(f"Erro: {exc}", file=sys.stderr)
        sys.exit(1)
