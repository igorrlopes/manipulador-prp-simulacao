# Simulação de um manipulador PRP em MATLAB

Single-file MATLAB simulation of PRP manipulator kinematics, trajectory planning, and Newton-Euler dynamics.

DOI do capítulo [10.51859/amplla.cte6378-2](https://doi.org/10.51859/amplla.cte6378-2)

## O que o projeto faz

O script `simulacao_manipulador_prp.m` reproduz o estudo de Igor Lourenço Lopes e Flávio Luiz Rossini, da UTFPR Campo Mourão, sobre um manipulador com juntas prismática, rotativa e prismática (PRP).

1. Valida a cinemática direta e inversa com um teste de ida e volta.
2. Gera o modelo geométrico e o espaço de trabalho.
3. Planeja a trajetória articular por polinômio cúbico.
4. Calcula a dinâmica inversa pelo algoritmo recursivo de Newton-Euler, decompõe os esforços, obtém a matriz de massa e confere as equações em forma fechada.
5. Valida a trajetória pela dinâmica direta com o método de Euler explícito.
6. Estuda a convergência do método de Euler para diferentes passos de integração.
7. Avalia o efeito da duração da trajetória nos esforços máximos.
8. Calcula a potência mecânica e a energia por junta.
9. Gera as figuras de `fig1` a `fig10` em PDF e PNG na pasta `figures/` e as tabelas do capítulo em CSV na pasta `tables/`.

As pastas `figures/` e `tables/` incluem uma amostra dos resultados. A execução também grava gráficos e CSVs intermediários de conferência em `scripts/saida_prp/`.

## Requisitos

MATLAB R2021b ou mais recente, sem toolboxes adicionais. O script foi desenvolvido e executado no MATLAB R2024b. O arquivo `.m` usa UTF-8 para preservar os rótulos acentuados das figuras.

## Como executar

Abra a raiz do repositório como pasta atual no MATLAB. Na janela de comandos, execute:

```matlab
cd scripts
simulacao_manipulador_prp
```

O tempo esperado de execução é da ordem de minutos.

## O que conferir após executar

- O console deve indicar erro máximo da decomposição dinâmica da ordem de `1e-14`.
- A diferença máxima entre as equações em forma fechada e o algoritmo de Newton-Euler deve ser da ordem de `1e-14`.
- O console imprime o erro máximo absoluto da dinâmica direta para cada junta, em metros ou radianos. Com passo de Euler de `0,001 s`, esse erro deve ser inferior a `0,05%` em cada junta quando dividido pelo deslocamento total da junta na trajetória de referência.
- Confira se os arquivos PDF e PNG das dez figuras foram regenerados em `figures/`.

## Estrutura do repositório

```text
scripts/
  simulacao_manipulador_prp.m
  saida_prp/                   Saídas de conferência geradas localmente
figures/                      Figuras do capítulo em PDF e PNG
tables/                       Tabelas do capítulo em CSV
README.md
LICENSE
.gitignore
```

## Parâmetros do modelo

| Parâmetro | Valor |
| --- | --- |
| Massas dos elos 1, 2 e 3 | 2,0 kg / 1,0 kg / 2,5 kg |
| Limites de `d1` e `d3` | `[0,10; 0,40] m` para cada junta |
| Limites de `θ2` | `[-π, π] rad` |
| Duração nominal da trajetória `T` | 5 s |
| Atrito viscoso de `d1`, `θ2` e `d3` | 1,0 N·s/m / 0,05 N·m·s/rad / 0,8 N·s/m |

O envelope geométrico se baseia no robô comercial PlateCrane EX, da Hudson Robotics. Os parâmetros dinâmicos são estimativas declaradas no capítulo.

## Como citar

LOPES, I. L.; ROSSINI, F. L. Modelagem e simulação da cinemática, planejamento de trajetória e dinâmica de um manipulador PRP baseado no robô comercial PlateCrane EX (Hudson Robotics). In: BRITO, H. C. de (org.). *Ciência, tecnologia e engenharia: avanços, aplicações e perspectivas*. Campina Grande: Amplla, 2026. cap. 2, p. 27-59. DOI: [10.51859/amplla.cte6378-2](https://doi.org/10.51859/amplla.cte6378-2).
