# Wire g-factor: literatura, valores e setups reproduzíveis

Pesquisa realizada em 2026-08-18. A regra adotada foi não tratar números dos testes locais como referência física externa.

## Conclusão

Não existe um único “g-factor correto do fio”. O observável é, em geral, um tensor ou seus valores principais, dependente de material, parametrização, seção transversal, eixo cristalográfico, subbanda/par de Kramers, potencial de confinamento e direção do campo. A literatura separa explicitamente o modo fundamental, normalmente com pouco momento orbital, das subbandas superiores com `|l| > 0`, nas quais a contribuição orbital pode dominar.

O trabalho de referência mais próximo da implementação atual é Winkler et al., *Physical Review Letters* 119, 037701 (2017): usa um modelo `8-band k.p` para zincblende, diferenças finitas, fio cilíndrico infinito e `k_z = 0`; depois verifica a robustez em seções hexagonais 2-D. DOI: <https://doi.org/10.1103/PhysRevLett.119.037701>.

## Resultado físico que deve guiar a implementação

Para o fio cilíndrico ideal, com campo paralelo ao eixo e simetria axial, os estados podem ser classificados por momento angular total. O artigo dá, como aproximação para uma subbanda com momento orbital `|l|`,

```text
g_(|l| +/- 1/2) ~= g_bulk +/- 2 (m0/m*) |l|
```

Essa expressão é uma escala/sanity check, não um golden value: confinamento forte, mistura de bandas, barreira, superfície e quebra de simetria reduzem ou alteram o resultado. O artigo mostra que o intervalo útil para observar o efeito é aproximadamente 10–100 nm de diâmetro; os g-factors das subbandas superiores podem exceder o valor de bulk em uma ordem de grandeza.

O benchmark de 40 nm de diâmetro em InSb ordena as cinco primeiras subbandas de condução como:

1. `l = 0`, `|f| = 1/2`;
2. `|l| = 1`, `|f| = 1/2`;
3. `|l| = 1`, `|f| = 3/2`;
4. `|l| = 2`, `|f| = 3/2`;
5. `|l| = 2`, `|f| = 5/2`.

O mesmo artigo reporta, para uma simulação InAs com diâmetro de 40 nm, campo elétrico de `1.2 meV/nm`, `Delta = 0.2 meV` e `mu = 39.6`/`68.5 meV`, g extraído da inclinação de estados de Majorana/Andreev de aproximadamente 23 e 43. Esses números são de subbandas `|l|=1` e `|l|=2` em um fio proximitizado; não são o g do estado fundamental nem um alvo genérico para qualquer seção transversal.

Para a seção hexagonal de InSb de 20.1 nm ao longo de `[111]`, o artigo mostra valores tight-binding de aproximadamente `-59` e `+40`, com `Bcrit ~= 0.2 T`, como verificação qualitativa dos resultados `k.p`. Também mostra que para `|l| > 0` o g quase desaparece quando o campo fica perpendicular ao fio, enquanto o modo `l=0` é muito menos anisotrópico.

## Outras fontes primárias úteis

- Cakmak et al., *Physica E* 18, 365–371 (2003), DOI <https://doi.org/10.1016/S1386-9477(02)00697-5>: fio cilíndrico Kane, barreira hard-wall, campo axial e dependência com raio para GaAs, InAs e InSb. É um benchmark de modelo Kane de três bandas, não substitui o 8-band `k.p`.
- Roth, Lax e Zwerdling, *Physical Review* 114, 90 (1959), DOI <https://doi.org/10.1103/PhysRev.114.90>: origem do limite bulk tipo Roth. Para o modelo simplificado sem bandas remotas,

  ```text
  g_bulk ~= 2 - 2 Ep Delta / [3 Eg (Eg + Delta)]
  ```

- Vurgaftman, Meyer e Ram-Mohan, *Journal of Applied Physics* 89, 5815 (2001), DOI <https://doi.org/10.1063/1.1368156>: conjunto recomendado de parâmetros de bandas III–V. A parametrização deve ser fixada antes de comparar números; trocar `Eg`, `Delta`, `Ep`, `F` ou massas muda o g.
- d'Hollosy et al., <https://arxiv.org/abs/1309.0726>: medição em quantum dots de InAs formados em nanofios, com `|g|` entre aproximadamente 5 e 15. É referência experimental de dispositivo finito/confinamento eletrostático, não benchmark direto do fio infinito.
- Mu et al., <https://doi.org/10.1088/1361-6528/abbc24>: tensor g anisotrópico e dependente do nível em quantum dots de InSb; reforça que uma única componente escalar não é suficiente quando o confinamento é assimétrico.
- <https://doi.org/10.1038/s41467-017-00315-y>: medida de `g = 38 +/- 1` em um QPC de InSb `[111]`, com modelagem 1-D e potencial eletrostático obtido por Poisson/Thomas–Fermi. Serve como plausibilidade experimental, não como comparação direta com o Hamiltoniano 8-band do fio.

## Como reproduzir o benchmark no código atual

O alvo correto deve ser uma tabela por subbanda/par de Kramers, e não um único número. O protocolo recomendado é:

1. Fixar primeiro a convenção do artigo: zincblende, eixo `[001]`, fio circular de diâmetro 40 nm (`radius = 200 Å`), `k_z = 0`, sem campo elétrico para o benchmark axial inicial.
2. Resolver `H(B=0)` no domínio transversal e obter pelo menos as cinco primeiras subbandas de condução, mantendo vetores completos e seus pares de Kramers. Para um piloto, usar `shape = "circle"`, `dx = dy` e uma malha que cubra pelo menos `400 Å`; `dx = 5 Å` implica aproximadamente 81 pontos por direção. Isso é caro para o caminho dense/full atual, então a primeira execução deve ser uma prova de infraestrutura e depois uma convergência com FEAST ou uma redução axial dedicada.
3. Selecionar a subbanda por energia e caráter, não por `band_idx` isolado. Em simetria cilíndrica, calcular também `Lz`/`f` ou uma projeção equivalente para identificar `l=0`, `|l|=1` e `|l|=2`. Em uma seção retangular/hexagonal, reportar o caráter orbital e a mistura, sem inventar um `l` exato.
4. Implementar o campo por acoplamento mínimo em todos os termos dependentes de momento, além do Zeeman. Para cada eixo `i`, formar a derivada `dH/dB_i` ou diagonalizar `H(B_i)` em campos pequenos. O g tensor deve vir da divisão linear do splitting do par:

   ```text
   g_i = [E_+(B_i) - E_-(B_i)] / (mu_B B_i),  B_i -> 0
   ```

   Em uma implementação perturbativa, a mesma grandeza é obtida diagonalizando `P (dH/dB_i) P` no subespaço 2-D de Kramers. O teste deve confirmar a equivalência entre a derivada por comutador e a inclinação de campo finito.
5. Repetir em `B = +/- 1, +/- 2, +/- 5, +/- 10 mT` (ou uma escala equivalente), ajustar a inclinação passando pela origem e verificar estabilidade. Para as subbandas orbitais, também varrer até perto de `Bcrit`, sem misturar a inclinação de campo forte com o g de campo infinitesimal.
6. Repetir para campo axial e transversal. Para o círculo `[001]`, espera-se `g_x ~= g_y` por simetria, mas `g_z` pode ser muito diferente nas subbandas `|l| > 0`. Para hexágono/retângulo, diagonalizar o tensor e reportar eixos principais.
7. Comparar o modo `l=0` com Roth/bulk apenas como teste de limite. Não usar Roth como valor esperado para as subbandas `|l|=1,2`.

Um esqueleto de configuração compatível com o parser é:

```toml
confinement = "wire"
FDorder = 2

[wave_vector]
mode = "k0"
max = 0.0
nsteps = 1

[bands]
num_cb = 8
num_vb = 8

[wire]
nx = 81
ny = 81
dx = 5.0
dy = 5.0

[wire.geometry]
shape = "circle"
radius = 200.0

[[region]]
material = "InSbW"
inner = 0.0
outer = 200.0

[solver]
method = "FEAST"
mode = "ENERGY"
m0 = 128
```

Esse bloco é um ponto de partida de geometria, não um resultado validado. O material e a parametrização precisam ser escolhidos de acordo com a fonte; o artigo de Winkler não deve ser reproduzido misturando automaticamente os parâmetros locais `InSbW` com os valores publicados para outro conjunto de parâmetros. Para validar primeiro a lógica, reduzir a malha e usar `DENSE/FULL`; para validar física, fazer estudo de convergência em `dx`, raio, janela de energia e subbanda.

## O que os testes locais realmente demonstram

Os testes atuais são úteis como testes de rota e invariantes, mas não como validação física externa:

- GaAs retangular de `30 Å`, `7 x 7`, `dx = 5 Å`: a rota atual retorna aproximadamente `(1.615, 1.615, 5.462)` para o alvo escolhido.
- InAsW retangular de `55 Å`, `11 x 11`, `dx = 5 Å`, espectro completo: retorna aproximadamente `(1.382, 1.382, 5.255)`.
- Para os parâmetros locais de InAsW, a fórmula bulk tipo Roth dá aproximadamente `-14.8603`. Logo, o `-14.86` usado como referência em planos/testes é o baseline bulk calculado dos parâmetros, não o g de uma subbanda de fio.
- A fixture InAs com janela estreita `[-0.93, 2.30] eV` devolve apenas 12 estados do total `8*N`; ela não contém o complemento necessário para a soma de Lowdin completa. A rejeição da certificação nesse caso é esperada pelo contrato atual, e não evidência de que o valor de 12 estados seja uma referência correta.

Em particular, os tamanhos `30–55 Å` usados nas fixtures estão muito abaixo do benchmark de 40 nm. Eles sondam confinamento forte e, em geral, o modo de menor energia; não podem ser comparados diretamente com `g=23`, `43`, `40` ou `-59` da literatura.

## Riscos de implementação identificados

Antes de transformar qualquer valor em golden test, a rota precisa:

- distinguir ordinal físico da subbanda de condução de `band_idx` de configuração;
- certificar que o par usado na resposta contém dois autovetores distintos, e que ambos são excluídos da soma de estados intermediários;
- verificar o residual `||H psi - E psi||` e a projeção no subespaço correto, não apenas fechamento por reversão temporal;
- deixar explícito se o resultado é bulk/Roth, g de campo infinitesimal de uma subbanda, ou inclinação de um estado BdG/Andreev;
- certificar a derivada magnética completa, incluindo contribuição orbital transversal e Zeeman, com teste independente de splitting em campo finito.

Até esses pontos serem resolvidos, os números chumbados em `tests/` devem ser tratados como regressões de software, não como valores físicos publicados.
