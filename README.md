# Modelo SIR — Gripe Sazonal (Cenário Hipotético)

Modelo compartimental **SIR** (Suscetível → Infectado → Recuperado), sem
dinâmica vital, para um cenário hipotético de gripe sazonal em uma
população fechada de N = 10.000 indivíduos. Trabalho da disciplina
*Mathematical-Computational Modeling Applied to Epidemiology* (UFRPE).

## O que o script faz

1. Integra o sistema de EDOs do modelo SIR pelo método RK45
   (`scipy.integrate.solve_ivp`).
2. Calcula e imprime as métricas-chave do cenário-base (R0 = 1,3): R0
   efetivo, dia do pico de infectados, fração da população infectada no
   pico e tamanho final da epidemia (attack rate).
3. Gera o gráfico da curva epidêmica: S(t), I(t) e R(t) sobrepostos.
4. **Valida a simulação numérica contra fórmulas teóricas fechadas do SIR**
   (Kermack & McKendrick, 1927): o pico de infectados via invariante do
   plano de fase, e o tamanho final da epidemia via a equação
   transcendental clássica. Compara os valores teóricos com os simulados
   e explica eventuais diferenças.
5. Roda uma análise de sensibilidade, repetindo a simulação para R0 = 0,9
   / 1,3 / 2,1 (extremos e valor central da literatura) e imprime as
   métricas comparativas no console.

## Como instalar e rodar

```bash
python3 -m venv venv
source venv/bin/activate      # Windows: venv\Scripts\activate
pip install -r requirements.txt
python sir_model.py
```

## Estrutura de arquivos

```
.
├── sir_model.py          # Script principal
├── requirements.txt       # numpy, scipy, matplotlib
├── README.md
└── figures/
    └── curva_epidemica.png   # S(t), I(t), R(t) — cenário-base (R0=1,3)
```

## O que cada saída significa

- **R0 efetivo**: número básico de reprodução (β/γ) usado na simulação.
- **Dia do pico**: instante em que I(t) atinge o máximo. **Só é reportado
  quando existe epidemia de fato** (R0 > 1). Quando R0 ≤ 1, o script
  imprime explicitamente "não se aplica — sem epidemia", em vez de um
  valor artificial: abaixo do limiar epidêmico, I(t) decresce
  monotonicamente a partir do caso-índice, e o máximo trivial de I(t)
  ocorre em t=0 — não corresponde a um pico epidemiológico real.
- **Fração infectada no pico**: I(t_pico)/N — proxy da sobrecarga
  simultânea do sistema de saúde (quando há epidemia).
- **Attack rate final**: R(t_final)/N — fração total da população
  infectada ao longo de toda a epidemia.
- **curva_epidemica.png**: evolução temporal de S, I e R no cenário-base,
  mostrando a curva epidêmica clássica.

## Validação teórica

Para conferir que a integração numérica (RK45) está correta, o script
compara os resultados simulados do cenário-base com duas fórmulas
fechadas clássicas do modelo SIR (Kermack & McKendrick, 1927):

- **Pico de infectados**, obtido do invariante do plano de fase
  `I(S) = I0 + S0 − S − (N/R0)·ln(S0/S)`, avaliado em `S_pico = N/R0`.
  No cenário-base, o valor teórico (290,27 pessoas) coincide com o
  simulado (290,27 pessoas) — erro relativo de 0,000%.
- **Tamanho final da epidemia** (attack rate quando t → ∞), obtido
  resolvendo a equação transcendental `x = (S0/N)·exp(−R0·(1−x))`, onde
  `x = S(∞)/N`. Aos 160 dias do horizonte de simulação, o valor simulado
  (41,60%) ainda difere do teórico (42,32%) por cerca de 0,7 pontos
  percentuais — porque a epidemia ainda não terminou nesse horizonte
  (restam ~17,7 infectados em t=160). Estendendo a simulação até 3.000
  dias, o valor converge para 42,320%, idêntico à fórmula teórica (erro
  de 0,0000%), confirmando que a implementação numérica está correta.

Essa fórmula teórica de pico só é válida quando R0·S0/N > 1 (limiar
epidêmico ultrapassado); é exatamente essa condição que o script usa para
decidir se reporta um "dia do pico" ou se declara ausência de epidemia.

## Parâmetros e fontes

Todos os parâmetros estão centralizados no topo de `sir_model.py`.

- R0 ≈ 1,3 (mediano 1,28; IQR 1,19–1,37; faixa histórica 0,9–2,1):
  Biggerstaff et al. (2014), *BMC Infectious Diseases*, 14:480.
- Período infeccioso médio D = 4 dias: Keeling & Rohani (2008),
  *Modeling Infectious Diseases in Humans and Animals*, Princeton
  University Press.
- Fórmulas de validação (pico e tamanho final): Kermack, W. O. &
  McKendrick, A. G. (1927). A contribution to the mathematical theory of
  epidemics. *Proc. R. Soc. Lond. A*.

## Licença / Uso

Projeto acadêmico. Cenário hipotético — não deve ser usado para decisões
reais de saúde pública sem validação e calibração com dados reais.
