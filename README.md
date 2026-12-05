# Equação de Kepler — Estudo comparativo de métodos numéricos

Trabalho da disciplina **Cálculo Numérico** (UNIFESP — São José dos Campos).

Compara cinco métodos de busca de raízes na resolução da Equação de Kepler,
`M = E - e·sen(E)`, e aplica o resultado à determinação da posição de um
satélite em órbita Molniya.

| Método | Ordem de convergência |
|---|---|
| Bissecção | linear (taxa 1/2) |
| Ponto fixo (iteração de Kepler) | linear (taxa e·\|cos E\*\|) |
| Newton-Raphson | quadrática |
| Secante | ≈ 1,618 |
| Halley | cúbica |

## Estrutura

```
codigo/
  kepler.py          # métodos numéricos e cálculo da posição orbital
  experimentos.py    # executa os 6 experimentos e gera figuras e tabelas
  resultados.json    # números obtidos (usados no relatório)
figuras/             # gráficos gerados por experimentos.py
relatorio/
  main.tex           # relatório em LaTeX (Overleaf, pdfLaTeX)
  referencias.bib
```

## Como executar

Requer Python 3.10 ou superior.

```bash
pip install -r requirements.txt
cd codigo
python3 experimentos.py
```

As figuras são salvas em `figuras/` e os números em `codigo/resultados.json`.
Iterações e erros são reproduzidos exatamente; os tempos de execução variam
conforme a máquina.

## Experimentos

1. Varredura: 999 valores de M para e ∈ {0,0167; 0,1; 0,5; 0,74; 0,9; 0,99}
2. Histórico de convergência para M = 1 rad (e = 0,5 e e = 0,9)
3. Iterações médias em função da excentricidade
4. Influência do chute inicial no método de Newton (e = 0,99)
5. Tempo de execução
6. Aplicação: órbita Molniya (a = 26 600 km, e = 0,74), validada por integração numérica (DOP853)

Parâmetros: tolerância 1e-12 rad, máximo de 1000 iterações, precisão dupla.
