# Valid-CPF

Gerador e resolvedor **matematicamente exato** de CPFs válidos a partir de dígitos parcialmente informados em suas posições reais.

A ideia central: você não precisa dizer *antes* quais posições conhece nem escolher um menu de opções. Informa um padrão de 11 posições — os algarismos que sabe no lugar correspondente e `*` onde não sabe — e o algoritmo **detecta automaticamente** as posições conhecidas, os dígitos ausentes e se os verificadores foram ou não informados, devolvendo **todos** os CPFs que satisfazem o padrão e o algoritmo oficial de validação.

- Um único arquivo executável: `cpf_validos.py`
- Sem dependências externas (somente biblioteca padrão do Python)
- Álgebra exata sobre o corpo finito $\mathbb{Z}_{11}$ — **sem força bruta**
- Contagem exata do total de soluções **sem enumerar** os resultados
- Geração sob demanda (*streaming*), com memória constante $O(1)$
- Autoteste embutido que valida o solver contra um oráculo independente

---

## Sumário

1. [Visão geral](#1-visão-geral)
2. [Privacidade, escopo e ética](#2-privacidade-escopo-e-ética)
3. [Formato de entrada](#3-formato-de-entrada)
4. [Instalação e primeiros passos](#4-instalação-e-primeiros-passos)
5. [Uso completo da CLI](#5-uso-completo-da-cli)
6. [Fundamentação matemática](#6-fundamentação-matemática)
   - [6.1 O algoritmo dos dígitos verificadores](#61-o-algoritmo-dos-dígitos-verificadores)
   - [6.2 Conjunto de resíduos permitidos e a regra `resto < 2`](#62-conjunto-de-resíduos-permitidos-e-a-regra-resto--2)
   - [6.3 Formulação linear sobre Z₁₁](#63-formulação-linear-sobre-z₁₁)
   - [6.4 Relação algébrica entre DV1 e DV2](#64-relação-algébrica-entre-dv1-e-dv2)
   - [6.5 Por que 11 é especial: inversos multiplicativos](#65-por-que-11-é-especial-inversos-multiplicativos)
   - [6.6 Sistemas de equações por configuração de DV](#66-sistemas-de-equações-por-configuração-de-dv)
   - [6.7 Resolução por Gauss–Jordan e reconstrução](#67-resolução-por-gaussjordan-e-reconstrução)
   - [6.8 Verificação final e disjunção dos ramos](#68-verificação-final-e-disjunção-dos-ramos)
   - [6.9 Prova de correção e completude](#69-prova-de-correção-e-completude)
   - [6.10 Complexidade e comparação com força bruta](#610-complexidade-e-comparação-com-força-bruta)
7. [Contagem exata por programação dinâmica](#7-contagem-exata-por-programação-dinâmica)
8. [Arquitetura do código](#8-arquitetura-do-código)
9. [Testes e validação](#9-testes-e-validação)
10. [Exemplos estruturais de padrões](#10-exemplos-estruturais-de-padrões)
11. [Limitações e cuidados](#11-limitações-e-cuidados)
12. [Estrutura do repositório, contribuição e licença](#12-estrutura-do-repositório-contribuição-e-licença)

---

## 1. Visão geral

Um CPF é uma sequência de 11 algarismos $d_1 d_2 \ldots d_{11}$, dividida em:

| Posições | Nome | Descrição |
|---|---|---|
| $d_1 \ldots d_9$ | Base | 9 algarismos informados ou a descobrir |
| $d_{10}$ | DV1 | Primeiro dígito verificador, função de $d_1 \ldots d_9$ |
| $d_{11}$ | DV2 | Segundo dígito verificador, função de $d_1 \ldots d_9$ e $d_{10}$ |

Os scripts originais deste projeto resolviam apenas formatos fixos: um caso com dados gravados no código, ou um menu com três posições pré-definidas (`primeiros`, `meio`, `finais`) e exigência de informar os dois verificadores (ou nenhum). O `cpf_validos.py` unifica todos esses casos em **um único mecanismo algébrico**, aceitando qualquer combinação arbitrária de posições conhecidas:

- apenas os 3 primeiros;
- apenas os 3 do meio;
- apenas os 3 últimos da base;
- apenas os 2 verificadores;
- 3 primeiros + 3 últimos da base + 2 verificadores;
- posições alternadas, DV parcial (só DV1 ou só DV2), etc.

Em todos os casos o programa informa **o que detectou** (posições fixas, posições a descobrir, DV informado ou calculado), **o total exato** de CPFs válidos e os resultados (limitados por padrão para não inundar o terminal).

---

## 2. Privacidade, escopo e ética

Esta seção é importante antes de usar o projeto.

1. **Validade matemática não é registro civil.** O algoritmo de verificação por módulo 11 apenas confirma que a sequência obedece à fórmula dos dígitos verificadores. Ele **não** consulta a Receita Federal e **não** prova que o número foi emitido, está regular ou pertence a alguém. A grande maioria das combinações geradas são números inexistentes.
2. **Nenhum dígito parcial de CPF aparece neste repositório.** Nem no código, nem nos testes, nem neste README. Os exemplos usam notação simbólica ($d_i$, `ddd`) ou máscaras sintéticas compostas apenas de zeros e `*`. O padrão real deve ser informado **em tempo de execução**, pelo próprio usuário, e não versionado.
3. **Por que `SHA-256` aparece no autoteste e não no cálculo?** O hash é usado apenas para **sementear** a geração determinística de casos de teste a partir de rótulos abstratos (como `"opcao_1"`, `"dv1_zero"`). Isso preserva cobertura de todos os ramos sem gravar dígitos de documentos no fonte. O hash **não participa** do cálculo dos CPFs: uma função de hash destrói a estrutura linear módulo 11 e tornaria impossível resolver as congruências com precisão.
4. **Ofuscação ≠ anonimização.** Um seed derivado de rótulo + PRNG é reversível por quem possui o código: ele evita a exposição visual de números específicos, mas não é proteção criptográfica de dados confidenciais. Se você precisar trabalhar com dígitos sigilosos, leia-os de uma fonte externa em execução (stdin, variável de ambiente ou arquivo cifrado) e não os persista no repositório; para *reconhecer* um padrão sem armazená-lo, use `HMAC-SHA256` com chave mantida fora do repositório. O cálculo, porém, sempre requer os dígitos em memória no momento da execução.
5. **Uso responsável:** trate qualquer número gerado como dado potencialmente sensível e não o associe a pessoas reais.

---

## 3. Formato de entrada

### 3.1 Padrão de 11 posições

A entrada é uma string com 11 posições, na ordem $d_1 d_2 \ldots d_{11}$:

```text
posição:   1 2 3 4 5 6 7 8 9 10 11
           d d d d d d d d d  d  d
máscara:   * * * * * * * * *  *  *
           └─ base (9) ───┘  DV1 DV2
```

- **Dígito `0`–`9`**: posição conhecida, fixada nesse valor.
- **Lacuna `*`, `_`, `?`, `x` ou `X`**: posição desconhecida, a ser descoberta.
- **Pontuação ignorada**: `.`, `-`, espaço e tabulação. Assim, `ddd.ddd.ddd-dd`, `ddd.ddd.ddd-dd` e `ddddddddddd` são equivalentes.
- **Normalização**: qualquer lacuna é convertida internamente em `*`, para que a comparação de posições seja uniforme.

### 3.2 Atalho de 9 posições

Se forem informadas **9 posições**, o programa interpreta que são apenas os 9 algarismos da base e acrescenta `**` automaticamente (DV1 e DV2 calculados). Ou seja, `ddd******` ≡ `ddd********`.

### 3.3 Validações de entrada

| Situação | Comportamento |
|---|---|
| Comprimento diferente de 9 ou 11 após remover pontuação | `ValueError` com mensagem explicativa |
| Caractere que não é dígito nem lacuna | `ValueError` indicando o caractere |
| Todas as posições são lacunas (nenhum dígito conhecido) | `ValueError` (o espaço de busca seria $10^9$ ou $10^{11}$) |
| DV1 ou DV2 parcial (um conhecido, outro não) | **Aceito** — o solver trata cada verificador de forma independente |
| Todos os 11 dígitos informados | Aceito; retorna 1 ou 0 resultados (confere se o CPF é válido) |

### 3.4 Índices internos

O código usa **índices 1-based** para as posições $1 \ldots 11$. A saída de detecção lista explicitamente `Posições conhecidas` e `Posições a descobrir`, além de mostrar se cada DV foi informado ou calculado.

---

## 4. Instalação e primeiros passos

Requisitos: **Python 3.8+** (usa `pow(a, -1, m)`, introduzido na 3.8). Nenhuma dependência externa.

```bash
# clone ou baixe este repositório
cd Valid-CPF

# executa a bateria de testes internos (recomendado na primeira execução)
python3 cpf_validos.py --selftest

# mostra o total exato para uma máscara sintética sem enumerar
python3 cpf_validos.py '0**********' --contar

# ajuda completa
python3 cpf_validos.py --help
```

Modo interativo (sem argumentos):

```bash
python3 cpf_validos.py
# Digite o padrão (11 posições; * = desconhecido):
```

---

## 5. Uso completo da CLI

```text
python3 cpf_validos.py '<padrão>' [opções]
```

| Opção | Efeito |
|---|---|
| `padrao` | Padrão de 11 posições (ou 9, com DV livre). Opcional: se ausente, é lido via `input()`. |
| `--limite N` | Máximo de CPFs exibidos. Padrão: `100`. |
| `--todos` | Exibe todos os resultados (sem limite). **Cuidado:** pode gerar milhões de linhas. |
| `--arquivo CAMINHO` | Grava **todos** os resultados no arquivo indicado (sem limite de tela). |
| `--contar` | Mostra apenas o total exato, sem enumerar nenhum CPF. |
| `--sem-repetidos` | Exclui os CPFs com todos os 11 algarismos iguais (`00000000000`, `11111111111`, …), que passam no algoritmo mas são inválidos pela regra administrativa da Receita Federal. |
| `--selftest` | Executa os testes internos e encerra. |

### Saída padrão

```text
Padrão detectado: ***.*.*.*-**
Posições conhecidas: [...]
Posições a descobrir: [...]
DV1: calculado | DV2: calculado
Total de CPFs válidos: ...
xxx.xxx.xxx-xx
...
Exibindo os primeiros 100 de .... Use --todos, --limite N ou --arquivo.
```

- Formato de cada CPF: `ddd.ddd.ddd-dd`.
- Se a saída for redirectada para um arquivo via `--arquivo`, o total e a confirmação são impressos no terminal e todos os CPFs vão para o arquivo.
- Códigos de saída: `0` em sucesso; `1` em erro de validação da entrada (`ValueError`).

### Exemplos executáveis (sintéticos, sem dígitos de documentos)

```bash
# total de CPFs cujo primeiro algarismo é 0 (100 milhões), instantâneo
python3 cpf_validos.py '0**********' --contar

# primeiros 20 CPFs com os dois verificadores iguais a 00
python3 cpf_validos.py '*********00' --limite 20

# gravar todos os CPFs com os três últimos algarismos iguais a 000
python3 cpf_validos.py '********000' --arquivo /tmp/opencode/saida.txt

# verificar se um CPF sintético é matematicamente válido
python3 cpf_validos.py '00000000000'
python3 cpf_validos.py '00000000000' --sem-repetidos
```

> **Nota sobre exemplos:** os padrões acima usam apenas `0` e `*` para não exibir dígitos de CPFs reais. Substitua os `*` e os `0` sintéticos pelas posições/algarismos que você conhece. A seção [10](#10-exemplos-estruturais-de-padrões) descreve cada formato em notação simbólica `ddd`.

---

## 6. Fundamentação matemática

Toda a precisão do programa vem do fato de que o algoritmo oficial de DV é **linear módulo 11** (com uma pequena ramificação piecewise no resto `< 2`). Isso permite transformar "adivinhar dígitos" em "resolver um sistema de equações lineares sobre um corpo finito".

### 6.1 O algoritmo dos dígitos verificadores

Dada a base $b = d_1 d_2 \ldots d_9$:

**Primeiro verificador:**

$$
S_1 = \sum_{i=1}^{9} (11 - i)\, d_i = 10d_1 + 9d_2 + 8d_3 + \cdots + 2d_9
$$

$$
r_1 = S_1 \bmod 11
$$

$$
d_{10} = \begin{cases} 0, & \text{se } r_1 < 2 \\ 11 - r_1, & \text{se } r_1 \ge 2 \end{cases}
$$

**Segundo verificador:**

$$
S_2 = \sum_{i=1}^{9} (12 - i)\, d_i + 2\,d_{10}
    = 11d_1 + 10d_2 + 9d_3 + \cdots + 3d_9 + 2d_{10}
$$

$$
r_2 = S_2 \bmod 11
$$

$$
d_{11} = \begin{cases} 0, & \text{se } r_2 < 2 \\ 11 - r_2, & \text{se } r_2 \ge 2 \end{cases}
$$

Essas são exatamente as fórmulas dos scripts `V1`, `V2` e `V3`, mantidas em `calcular_dv()` e `calcular_digitos_verificadores()` como referência canônica e rede de segurança.

### 6.2 Conjunto de resíduos permitidos e a regra `resto < 2`

Para um DV alvo $v \in \{0,\ldots,9\}$, qual resíduo $r = S \bmod 11$ produz $v$?

- Se $v = 0$: tanto $r = 0$ quanto $r = 1$ geram $d = 0$ (por causa da cláusula `r < 2`). Logo $R(0) = \{0, 1\}$.
- Se $v \in \{1,\ldots,9\}$: é necessário $11 - r = v$, isto é, $r = 11 - v$. Logo $R(v) = \{11 - v\}$ (um único resíduo, sempre entre $2$ e $10$).

Consequência estatística importante: se os resíduos forem aproximadamente uniformes, $P(d = 0) = 2/11$ e $P(d = v) = 1/11$ para $v \ge 1$. Por isso, fixar um DV igual a `0` gera **aproximadamente o dobro** de CPFs válidos em relação a qualquer outro valor — e por isso o solver precisa de **dois ramos** quando o DV informado é zero.

### 6.3 Formulação linear sobre Z₁₁

Defina, para $i = 1 \ldots 9$, os vetores de pesos módulo 11:

$$
a_i = (11 - i) \bmod 11 \quad\Rightarrow\quad [10, 9, 8, 7, 6, 5, 4, 3, 2]
$$

$$
b_i = (12 - i) \bmod 11 \quad\Rightarrow\quad [0, 10, 9, 8, 7, 6, 5, 4, 3]
$$

e as duas somas (já reduzidas módulo 11):

$$
A = \sum_{i=1}^{9} a_i d_i \bmod 11, \qquad
B = \sum_{i=1}^{9} b_i d_i \bmod 11
$$

Repare que $a_i \ne 0$ para todo $i = 1\ldots 9$, enquanto $b_1 = 11 \bmod 11 = 0$ (o primeiro algarismo não influencia a parte da base de $S_2$, apenas indiretamente via $d_{10}$).

O DV1 depende somente de $A$, e o DV2 depende de $B$ e de $d_{10}$:

$$
d_{10} = g(A) = \begin{cases} 0, & A \in \{0, 1\} \\ 11 - A, & A \in \{2,\ldots,10\} \end{cases}
$$

$$
r_2 = (B + 2\,g(A)) \bmod 11, \qquad
d_{11} = \begin{cases} 0, & r_2 < 2 \\ 11 - r_2, & r_2 \ge 2 \end{cases}
$$

A parte **linear** do problema é: cada DV conhecido impõe uma ou duas restrições da forma

$$
\sum_{i \in \text{incógnitas}} c_i d_i \equiv t \pmod{11}
$$

onde $t$ é o resíduo alvo **menos a contribuição fixa dos dígitos já conhecidos**:

$$
t = \left(r_{\text{alvo}} - \sum_{j \in \text{conhecidos}} c_j d_j\right) \bmod 11
$$

(Esse subtração da parcela fixa é essencial e é feita em `_montar_sistemas()` via `linha()`.)

### 6.4 Relação algébrica entre DV1 e DV2

Quando $d_{10}$ **não** é conhecido, mas $d_{11}$ é, precisamos eliminar $g(A)$, que é piecewise. Analisando os dois regimes:

- **Regime $A \in \{0, 1\}$:** $g(A) = 0$, logo $r_2 = B$. Impoem $A \equiv a$ (com $a \in \{0,1\}$) e $B \equiv r_2$. São 2 ou 4 sistemas pequenos (pois $r_2 \in R(d_{11})$ pode ter 1 ou 2 valores).
- **Regime $A \notin \{0, 1\}$:** $g(A) = 11 - A \equiv -A \pmod{11}$. Então
  $$
  r_2 \equiv B + 2(-A) = B - 2A \pmod{11}
  $$
  que é **uma única equação linear** sobre os algarismos da base, com pesos
  $$
  c_i = (b_i - 2a_i) \bmod 11
  $$
  A condição $A \notin \{0,1\}$ é verificada depois (equivalentemente: rejeitamos o caso se o DV1 calculado for `0`, sinalizador `excluir_dv1_zero` no código). Isso garante que os ramos sejam **disjuntos** e não haja duplicatas.

Quando $d_{10}$ **é** conhecido, $g(A)$ é constante e a equação do DV2 é simplesmente $B \equiv r_2 - 2\,d_{10} \pmod{11}$.

### 6.5 Por que 11 é especial: inversos multiplicativos

$11$ é primo, portanto $\mathbb{Z}_{11} = \{0, 1, \ldots, 10\}$ com adição e multiplicação módulo 11 é um **corpo**: todo elemento não nulo possui inverso multiplicativo único. O código calcula a tabela uma vez:

```python
INV = [0] + [pow(a, -1, 11) for a in range(1, 11)]
```

Assim, uma equação $c \cdot x \equiv t \pmod{11}$ com $c \ne 0$ tem solução **única** $x \equiv t \cdot c^{-1} \pmod{11}$. O único valor de resíduo que **não** é um algarismo válido é $10$, e é exatamente por isso que o solver descarta pivôs com valor `10`.

### 6.6 Sistemas de equações por configuração de DV

Seja $k$ o número de posições incógnitas entre $d_1 \ldots d_9$. O solver monta uma lista de sistemas lineares `(equações, excluir_dv1_zero)` sobre essas $k$ variáveis:

| Configuração | Restrições geradas | Nº máx. de sistemas | Posto $r$ |
|---|---|---|---|
| DV1 e DV2 livres | nenhuma | 1 | 0 |
| DV1 = $v$ conhecido, DV2 livre | $A \equiv r$, $r \in R(v)$ | 2 (se $v=0$), 1 (senão) | 1 |
| DV1 = $v$, DV2 = $w$ ambos conhecidos | $A \equiv r_1$, $B \equiv r_2 - 2v$ | até 4 | 2 |
| DV1 livre, DV2 = $w$ conhecido | $(A=a,\, B=r_2)$ para $a \in \{0,1\}$, ou $B - 2A \equiv r_2$ com $A \notin \{0,1\}$ | até 6 | 2 |

Cada sistema é independente e cobre uma região disjunta do espaço de soluções; a união de todos é exatamente o conjunto de CPFs válidos que casam com o padrão.

### 6.7 Resolução por Gauss–Jordan e reconstrução

Para cada sistema com $n = k$ variáveis e $m \le 2$ equações, `_rref_mod11()` executa eliminação de Gauss–Jordan sobre $\mathbb{Z}_{11}$:

1. Para cada coluna, encontra uma linha com coeficiente não nulo, troca para a posição do pivô e normaliza a linha multiplicando pelo inverso do pivô.
2. Zera essa coluna em todas as outras linhas.
3. Se surgir linha `0 0 ... 0 | rhs ≠ 0`, o sistema é inconsistente e é descartado.
4. As colunas sem pivô são **variáveis livres**; as colunas com pivô são **variáveis dependentes**.

A geração percorre apenas as variáveis livres com `itertools.product("0123456789", repeat=len(livres))` e calcula cada pivô diretamente da forma reduzida:

$$
x_{\text{pivô}} = \left(\text{rhs} - \sum_{j} c_j x_j\right) \cdot c_{\text{pivô}}^{-1} \bmod 11
$$

Se $x_{\text{pivô}} = 10$, a atribuição é descartada (não existe algarismo 10). Caso contrário, todos os valores são algarismos válidos e a base $d_1 \ldots d_9$ está completa. A matriz reduzida garante que **cada atribuição das variáveis livres produz no máximo uma solução**, sem repetições dentro do sistema.

### 6.8 Verificação final e disjunção dos ramos

Com a base reconstruída, `calcular_dv(base)` recalcula $d_{10}$ e $d_{11}$ pela fórmula canônica (incluindo a cláusula `resto < 2`) e aplica três filtros finais:

1. se `excluir_dv1_zero` e $d_{10} = 0$ → descarta (ramo de substituição, evita sobreposição com os ramos $A \in \{0,1\}$);
2. se DV1 foi informado e $d_{10} \ne \text{DV1}$ → descarta;
3. se DV2 foi informado e $d_{11} \ne \text{DV2}$ → descarta.

Em seguida o CPF completo é entregue pelo gerador. Essa verificação final é uma **rede de segurança** que elimina qualquer inconsistência de arredondamento/clamping entre o modelo linear e a definição literal do algoritmo.

### 6.9 Prova de correção e completude

- **Correção (soundness):** todo CPF emitido passa por `calcular_dv(base)`, portanto seus dígitos verificadores são exatamente os oficiais; além disso, as equações e os filtros garantem que todos os dígitos informados no padrão foram preservados. O teste `_verificar_caso()` confere essas duas propriedades para cada item gerado.
- **Completude (no false negatives):** todo CPF válido que casa com o padrão possui uma base que satisfaz as equações de DV1 e/ou DV2. Se DV1 é conhecido, seu resíduo $A$ pertence a $R(\text{DV1})$, coberto por algum ramo; se DV2 é conhecido, seu resíduo $r_2$ cai em $A \in \{0,1\}$ ou em $A \notin \{0,1\}$, ambos cobertos. Como $\mathbb{Z}_{11}$ é corpo, a RREF recupera os valores exatos das variáveis pivô a partir das livres. Logo nenhuma solução é perdida.
- **Sem duplicatas:** dentro de um sistema, a RREF dá uma solução única por atribuição livre; entre sistemas, os ramos são disjuntos por construção (resíduos distintos de $A$ e/ou $r_2$, com `excluir_dv1_zero` separando o regime $A \notin \{0,1\}$). O autoteste também afirma `len(gerados) == len(set(gerados))`.

### 6.10 Complexidade e comparação com força bruta

Seja $k$ o número de incógnitas na base e $r \in \{0,1,2\}$ o posto do sistema:

| Abordagem | Iterações para $k$ incógnitas na base |
|---|---|
| Força bruta sobre a base (V3) | $10^k$ |
| Força bruta sobre base + DVs incógnitos (V2/V3 generalizados) | até $10^{k + 2}$ |
| **Este solver** | $\le S \cdot 10^{k-r}$, com $S \le 6$ sistemas |

Para $k = 6$ com DV1 e DV2 conhecidos ($r = 2$, $S \le 4$): no máximo $4 \times 10^4 = 40\,000$ iterações contra $10^6$ da força bruta — **25× menos trabalho**, sem descartar nenhuma solução. Para $k = 3$ (prefixo com DV conhecido): ~20 iterações contra $1\,000$.

Além disso, a memória é $O(1)$ porque `gerar_cpfs()` é um gerador: mesmo quando o conjunto de resultados tem 1.000.000 ou 100.000.000 de elementos, nada é acumulado em lista.

**Medições reais nesta máquina:**

| Padrão (sintético) | Total de soluções | Tempo de contagem DP | Tempo de geração completa |
|---|---|---|---|
| `000***000**` | 1.000 | < 1 ms | < 1 ms |
| `000***00005` | 16 | < 1 ms | < 1 ms |
| `0**********` | 100.000.000 | < 1 ms | inviável (use `--limite` / `--contar`) |

---

## 7. Contagem exata por programação dinâmica

Antes de enumerar qualquer CPF, `contar_cpfs()` calcula o **número exato** de soluções em tempo constante em relação ao tamanho da saída.

O estado é o par de resíduos $(A, B) \in \mathbb{Z}_{11} \times \mathbb{Z}_{11}$ acumulado após processar as posições $1 \ldots 9$. Inicialmente `dp[(0, 0)] = 1`. Para cada posição $i$, com algarismo fixo $d_i$ (se conhecido) ou $d_i \in \{0,\ldots,9\}$ (se lacuna):

$$
dp_{\text{novo}}[(A + a_i d_i) \bmod 11,\; (B + b_i d_i) \bmod 11] \mathrel{+}= dp[A, B]
$$

Ao final (apenas $11 \times 11 = 121$ estados), para cada estado calcula-se $d_{10} = g(A)$ e $r_2 = (B + 2 d_{10}) \bmod 11$, e somam-se as contagens cujo $d_{10}$ e $r_2$ satisfazem os DVs informados (usando $R(v)$).

Custo: $9 \times 121 \times 10 \approx 10\,890$ operações, independentemente de o total ser 16 ou 100 milhões. Se `--sem-repetidos` estiver ativo, subtrai-se a quantidade de CPFs de algarismos todos iguais que casam com o padrão (no máximo 10 candidatos testados).

**Totais validados para máscaras sintéticas:**

| Máscara | Total de CPFs válidos |
|---|---:|
| `0**********` | 100.000.000 |
| `***0*******` | 100.000.000 |
| `******0****` | 100.000.000 |
| `000***000**` | 1.000 |
| `000***00005` | 16 |
| `*********00` | 33.057.849 |
| `********000` | 3.305.785 |
| `00000000000` | 1 (ou 0 com `--sem-repetidos`) |

---

## 8. Arquitetura do código

| Função | Responsabilidade |
|---|---|
| `calcular_dv(nove_digitos)` | Fórmula canônica dos dois DVs (retorna tupla `(dv1, dv2)`) |
| `calcular_digitos_verificadores(nove_digitos)` | Compatibilidade com V1/V2/V3 (retorna string `"dv1dv2"`) |
| `normalizar_padrao(texto)` | Remove pontuação, normaliza lacunas, aceita 9 ou 11 posições, validaentrada |
| `formatar_mascara(padrao)` / `formatar_cpf(digitos)` | Formatação `ddd.ddd.ddd-dd` |
| `descrever_padrao(padrao)` | Relata posições detectadas e origem de cada DV |
| `coef_a(pos)`, `coef_b(pos)`, `coef_sub(pos)` | Pesos $a_i$, $b_i$ e $b_i - 2a_i$ módulo 11 |
| `residuos_permitidos(dv)` | Conjunto $R(dv)$ (`{0,1}` se `dv == 0`, senão `{11-dv}`) |
| `_rref_mod11(linhas, n)` | Eliminação de Gauss–Jordan sobre $\mathbb{Z}_{11}$ |
| `_montar_sistemas(padrao)` | Converte as restrições conhecidas na lista de sistemas lineares |
| `gerar_cpfs(padrao, sem_repetidos=False)` | Gerador `Iterator[str]` dos CPFs válidos, memória $O(1)$ |
| `contar_cpfs(padrao, sem_repetidos=False)` | Contagem exata via DP 11×11, sem enumerar |
| `_forca_bruta(padrao)` | Oráculo independente usado somente no autoteste |
| `_caso_por_rotulo(rotulo, fixas, dv1, dv2)` | Deriva casos de teste de rótulos abstratos via `SHA-256` + `Random` |
| `_verificar_caso(padrao, cpf_origem)` | Confronta solver, DP e oráculo, além de invariantes |
| `selftest()` | Bateria completa de validação |
| `main(argv)` | CLI (argumentos, modo interativo, limites, arquivo, saída) |

Fluxo de execução:

```text
entrada → normalizar_padrao → descrever_padrao
                            → contar_cpfs (total exato, exibido antes)
                            → gerar_cpfs (streaming até --limite / --arquivo)
                            → formatar_cpf → saída
```

---

## 9. Testes e validação

Execute:

```bash
python3 cpf_validos.py --selftest
```

O autoteste **não contém dígitos de CPF no código**. Cada caso é construído por `_caso_por_rotulo()`: o hash `SHA-256` de um rótulo abstrato sementeia `random.Random`, uma base é sorteada e filtrada pela propriedade matemática desejada (`dv1 = 0`, `dv1 = dv2 = 0`, etc.), e a máscara é montada por índices de posição.

Cobertura:

1. **11 casos estruturais** equivalentes aos formatos dos scripts originais e às combinações mistas: prefixo de 3, meio de 3, finais de 3, 3+3+DV, DV1=0 com DV2 conhecido, ambos os DV = 0, DV1 conhecido com DV2 livre, DV2=0 com DV1 livre, pontuação, atalho de 9 posições.
2. **Variações de sintaxe** para cada caso: máscara pontuada, `_` e `x` como lacunas, e atalho de 9 posições — todas devem produzir exatamente o mesmo conjunto.
3. **Casos sintéticos construídos** (`"0" * 11`, `"1" * 11`, DV inconsistente), inclusive com `--sem-repetidos`.
4. **60 padrões de fuzz** determinísticos (≤ 5 lacunas), com posições fixas e DVs sorteados por rótulo.
5. **Entradas inválidas** (comprimento, caractere inválido, só lacunas).
6. **Oráculo independente:** para cada caso, `set(gerar_cpfs(p))` é comparado com `set(_forca_bruta(p))`, `contar_cpfs(p)` com o tamanho do conjunto, `contar_cpfs(p, sem_repetidos=True)` com a contagem filtrada, e ainda se verifica ausência de duplicatas, preservação das posições fixas e validade do DV de cada item. O CPF de origem usado para construir o padrão deve sempre aparecer entre os gerados.

Resultado medido: **todos os casos passaram** em ~10 s (o tempo é dominado pelo oráculo de força bruta nos três casos com 6 lacunas na base, ~3 milhões de avaliações).

---

## 10. Exemplos estruturais de padrões

Nesta tabela, `ddd` representa os **três algarismos que você conhece** e `dd` os **dois verificadores que você conhece** — nenhum valor concreto é impresso, para não expor dígitos de documentos reais.

| O que você sabe | Padrão (notação simbólica) | DV | Comportamento do detector |
|---|---|---|---|
| 3 primeiros | `ddd********` (ou `ddd******`) | calculado | 3 fixas na base; DV1 e DV2 derivados da base |
| 3 do meio | `***ddd*****` (ou `***ddd***`) | calculado | 3 fixas no meio da base |
| 3 últimos da base | `******ddd**` (ou `******ddd`) | calculado | 3 fixas no fim da base |
| 3 primeiros + 2 DV | `ddd******dd` | informado | 2 congruências lineares, posto 2 |
| 3 do meio + 2 DV | `***ddd***dd` | informado | idem |
| 3 últimos da base + 2 DV | `******ddd` + `dd` = `******ddddd` | informado | idem |
| 3 primeiros + 3 últimos da base + 2 DV | `ddd***ddddd` | informado | 3 incógnitas, 2 equações → poucas dezenas de soluções |
| apenas DV1 | `*********d*` | informado | 1 congruência, DV2 calculado |
| apenas DV2 | `**********d` | informado | ramos $A \in \{0,1\}$ ou $B - 2A$ |
| ambos os DV | `*********dd` | informado | ~milhões de soluções (use `--contar` / `--limite`) |
| CPF completo | `ddddddddddd` | informado | 1 se válido, 0 se inválido |

Regra prática: **cada algarismo adicional informado reduz o espaço de busca em ~10×; cada verificador informado reduz em ~11× (ou ~5,5× quando é `0`)**.

---

## 11. Limitações e cuidados

1. **Saída pode ser enorme.** Com poucos dígitos conhecidos, o total chega a $10^8$ (`0**********`) ou mais. O programa sempre informa o total antes e limita a exibição a 100 linhas; use `--contar`, `--limite N` ou `--arquivo` para controlar. Nunca execute `--todos` em padrões com muitos `*` sem redirecionar a saída.
2. **Validação é apenas aritmética.** Não há consulta a bases de dados da Receita Federal nem verificação de situação cadastral.
3. **CPFs com todos os dígitos iguais.** `00000000000` e `11111111111` (e os demais `ddddddddddd`) satisfazem a aritmética módulo 11 em alguns casos, mas são rejeitados administrativamente. Use `--sem-repetidos` para excluí-los; o padrão do programa é não filtrar, mantendo equivalência com os scripts originais.
4. **Sem persistência de padrões reais.** O repositório não armazena padrões parciais de CPF; informe sempre em execução. Se precisar de sigilo, não passe o padrão como argumento de CLI (o comando fica no histórico do shell / lista de processos) — prefira o modo interativo ou entrada via stdin.
5. **Determinismo.** Para um mesmo padrão, a sequência de resultados é determinística (embora a ordem siga a ordem dos ramos algébricos, não necessariamente crescente).

---

## 12. Estrutura do repositório, contribuição e licença

```text
Valid-CPF/
├── cpf_validos.py    # implementação completa (solver, contagem DP, CLI, selftest)
├── README.md         # documentação funcional e matemática
├── .gitignore        # artefatos Python, IDEs, sistema operacional, saídas geradas
└── LICENSE           # MIT
```

**Contribuindo**

- Abra uma issue descrevendo o caso ou melhoria, **sem anexar CPFs reais ou parciais**.
- Antes de enviar um pull request, execute `python3 cpf_validos.py --selftest` e inclua o resultado.
- Novos casos de teste devem seguir a mesma estratégia baseada em rótulos abstratos (`_caso_por_rotulo`), sem literais de dígitos de documentos.

**Licença:** MIT — veja [LICENSE](LICENSE).

**Autor:** Rodrigo-Kelven · https://github.com/Rodrigo-Kelven/Valid-CPF
