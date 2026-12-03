# gmxflow

Ferramenta para preparar, executar e analisar pipelines de dinâmica molecular com GROMACS. Cada projeto declara a sequência de etapas em `pipeline.py`; o notebook Jupyter e a CLI carregam essa mesma definição.

O foco inicial é substituir scripts shell rígidos por uma ferramenta com configuração TOML, geração de projeto, validação, dry-run, execução real, logs e testes automatizados.

## Estado atual

Implementado:

- criação de projeto com `startproject`;
- presets iniciais no `startproject` para tipo de ligante, GPU e perfil de simulação;
- `.gitignore` gerado para evitar commit de `work/` e `outputs/`;
- configuração TOML validada com Pydantic;
- templates `.mdp` com Jinja2;
- setup de workspace com `setup-workspace`;
- `plan` resumido;
- `run --dry-run` detalhado;
- execução real da pipeline GROMACS;
- logs por etapa;
- retomada com `--from-step` e `--until`;
- estado persistente em `work/state.json`, com fingerprints de entradas para pular etapas já válidas;
- análises e figuras em `work/analysis/`;
- relatório consolidado em `outputs/summary.json`, `outputs/summary.txt` e `outputs/report.html`;
- publicação de figuras, séries `.xvg` e logs em `outputs/`;
- análises opcionais de energia de interação por rerun, SASA/BSA e distância/ocupação de resíduos catalíticos;
- comando `list-residues` para ajudar a configurar `analysis.catalytic_residues`;
- fluxo proteína + ligante pequeno com CGenFF externo, topologia do ligante, montagem do complexo, simulação e análises;
- validação opcional de arquivos de entrada com `--strict-inputs`;
- testes automatizados com `pytest`.

Ainda em evolução:

- API Python orientada a projetos, simulações e resultados, com experiência guiada em Jupyter;
- fluxo Conda/Micromamba como caminho principal de instalação e uso por cientistas;
- parametrização automática CGenFF/ParamChem/SilcsBio;
- validação das métricas opcionais em simulações reais completas;
- documentação detalhada do fluxo CGenFF/ParamChem/CHARMM-GUI;
- CI remoto, licença e política de compatibilidade com versões do GROMACS.

## Contribuições

Contribuições desenvolvidas com auxílio de ferramentas de inteligência artificial são bem-vindas. A pessoa que submete a contribuição é responsável por compreender integralmente o código enviado, saber explicar como ele funciona e verificar que atende ao objetivo proposto. Código gerado por IA não deve ser submetido sem revisão, compreensão e validação por quem o apresenta.

## Instalação para desenvolvimento

Este projeto usa `uv` para criar o ambiente local, instalar dependências e rodar comandos de desenvolvimento. O `uv` é um gerenciador moderno de pacotes e ambientes Python.

Site oficial:

- <https://docs.astral.sh/uv/>

Instalação rápida no Linux/macOS:

```sh
curl -LsSf https://astral.sh/uv/install.sh | sh
```

Depois feche e abra o terminal, ou recarregue o shell conforme indicado pelo instalador.

Na raiz deste projeto:

```sh
uv sync
```

Para rodar a CLI local:

```sh
uv run gmxflow --help
```

Para instalar como usuário final sem `uv`, veja:

- [Como instalar o gmxflow em Conda/Micromamba sem usar uv](docs/how-to/install-gmxflow-without-uv.md).

## Tutoriais

O primeiro fluxo recomendado para usuários novos é o tutorial de complexo proteína-ligante pequeno, inspirado no tutorial Protein-Ligand Complex de Justin A. Lemkul para GROMACS:

- [Tutorial: Protein-Ligand Complex](docs/tutorials/protein-ligand-complex.md);
- [Exemplo: `examples/protein_ligand_complex`](examples/protein_ligand_complex/README.md);
- [Referência do `project.toml`](docs/reference/config.md);
- [Como preparar ligante pequeno com CGenFF/ParamChem](docs/how-to/cgenff-paramchem.md);
- [Como instalar force fields externos no diretório central do usuário](docs/how-to/cgenff-paramchem.md#como-obter-o-charmm36cgenff-para-gromacs);
- [Como instalar o gmxflow em Conda/Micromamba sem usar uv](docs/how-to/install-gmxflow-without-uv.md);
- [Como instalar GROMACS com CUDA usando Micromamba](docs/how-to/install-gromacs-cuda.md).

## Comandos disponíveis

### Gerenciar force fields externos

Force fields externos podem ser instalados uma única vez no diretório do usuário:

```sh
gmxflow forcefield path
gmxflow forcefield validate /caminho/para/charmm36.ff
gmxflow forcefield install /caminho/para/charmm36.ff
gmxflow forcefield list
gmxflow forcefield locate charmm36
```

O diretório padrão segue `XDG_DATA_HOME` no Linux/macOS (por padrão `~/.local/share/gmxflow/forcefields`) e `%LOCALAPPDATA%/gmxflow/forcefields` no Windows. Defina `GMXFLOW_FORCEFIELD_DIR` para escolher outro local. A instalação não sobrescreve pastas existentes. Para compatibilidade, force fields na raiz do projeto continuam sendo usados quando não há cópia instalada com o GROMACS ou no diretório central.

### Ajuda geral

```sh
gmxflow --help
```

Os comandos estão agrupados em **Projeto e execução** e **Ferramentas avançadas**.
Para o fluxo normal, comece criando o projeto, confira a pipeline declarada em
`pipeline.py` e execute-a com `run`:

```sh
gmxflow startproject example
gmxflow validate --project example/project.toml
gmxflow plan --project example/project.toml
gmxflow run --project example/project.toml
```

Os comandos de ferramentas avançadas permitem executar operações isoladas ou
inspecionar arquivos intermediários. Eles continuam disponíveis para diagnóstico
e uso manual; a pipeline do projeto segue sendo a definição da execução completa.

### Criar projeto

```sh
gmxflow startproject example
```

Cria:

```text
example/
  project.toml
  project.ipynb
  README.md
  .gitignore
  inputs/
    .gitkeep
  outputs/
  work/
    prep/
    topo/
    box/
      ions.mdp
    em/
      em.mdp
    nvt/
      nvt.mdp
    npt/
      npt.mdp
    prod/
      md.mdp
    analysis/
    logs/
```

Também é possível informar arquivos iniciais:

```sh
gmxflow startproject example \
  --receptor inputs/receptor_ph82.pdb \
  --ligand inputs/ligante_ph82.pdb
```

Esses caminhos são gravados no `project.toml`: caminhos relativos são resolvidos
a partir da raiz do projeto, e caminhos absolutos continuam absolutos. Os arquivos
de entrada não são copiados automaticamente para o novo projeto.

Também é possível criar o projeto já com presets de fluxo:

```sh
gmxflow startproject example \
  --ligand-kind small_molecule \
  --gpu off \
  --profile smoke
```

Valores aceitos:

- `--ligand-kind`: `peptide`, `small_molecule` ou `none` (não combine `none`
  com `--ligand`);
- `--gpu`: `auto`, `off` ou `force`;
- `--profile`: `standard` ou `smoke`.

Essas opções gravam o `project.toml` inicial. Quando `--profile smoke` é usado, os `.mdp` iniciais também já são renderizados com 10 passos para NVT, NPT e produção.

Todo projeto criado também inclui `project.ipynb`, um ponto de entrada para validar, executar e consultar o relatório no Jupyter. O relatório é exibido no notebook com resumo, tabelas nativas e gráficos Matplotlib interativos, com toolbar; a versão distribuível fica em `outputs/report.html`. Selecione um kernel Conda/Micromamba com `gmxflow` e GROMACS instalados. A API usada pelo notebook ainda é experimental.

Para criar em outro diretório:

```sh
gmxflow startproject example --destination ~/projects/examples/
```

Por segurança, arquivos existentes não são sobrescritos. Para permitir sobrescrita:

```sh
gmxflow startproject example --force
```

### Validar configuração

```sh
gmxflow validate --project example/project.toml
```

Valida o TOML e mostra informações derivadas, como número de passos de produção.

### Ver plano resumido

```sh
gmxflow plan --project example/project.toml
```

Mostra uma tabela curta com as etapas principais da pipeline.

### Ver dry-run detalhado

```sh
gmxflow run --project example/project.toml --dry-run
```

Mostra:

- etapa;
- descrição;
- diretório de trabalho;
- comando que seria executado;
- entradas esperadas;
- saídas esperadas;
- `stdin` usado em comandos interativos do GROMACS.

O dry-run não executa `gmx`, não chama `mdrun` e não gera arquivos pesados.

### Preparar complexo

```sh
gmxflow prepare-complex --project example/project.toml
```

Gera em `work/prep/`:

- `receptor_fixed.pdb`;
- `ligante_fixed.pdb`;
- `complexo.pdb`.

Por padrão, não sobrescreve arquivos já existentes. Para permitir sobrescrita:

```sh
gmxflow prepare-complex --project example/project.toml --force
```

### Preparar ligante pequeno com CGenFF

O conversor oficial do [Lemkul-Lab](https://github.com/Lemkul-Lab/cgenff_charmm2gmx)
acompanha a distribuição do gmxflow. Não é necessário instalar Git nem configurar
essa ferramenta separadamente.

```sh
gmxflow prepare-ligand --project example/project.toml --force-field-dir /caminho/para/charmm36.ff
```

Esse comando usa o script oficial incluído no pacote para converter arquivos já
gerados externamente pelo CGenFF/ParamChem/SilcsBio.
Se os arquivos de saída já existirem, o comando preserva-os e falha com uma mensagem
indicando `--force` para regenerá-los.

Para obter o `.mol2` de uma molécula pequena a partir de um arquivo estrutural, instale o Open Babel no Ubuntu/Debian:

```sh
sudo apt update
sudo apt install openbabel
```

Verifique a instalação:

```sh
obabel -V
```

Se você já tem a pose 3D do ligante em PDB e quer preservá-la, converta sem gerar novas coordenadas:

```sh
obabel inputs/ligand.pdb -O inputs/ligand.mol2
```

Se a entrada for 2D ou precisar gerar coordenadas 3D, use `--gen3d`:

```sh
obabel inputs/ligand.sdf -O inputs/ligand.mol2 --gen3d
```

O `.mol2` e o `.str` devem representar o mesmo ligante e a mesma lista de átomos. O nome/resname usado no `.mol2` e o `RESI` do `.str` devem ser compatíveis com `input.ligand_resname`.

Antes de chamar o conversor CGenFF, o `prepare-ligand` valida:

- presença de `input.ligand_mol2` e `input.ligand_str`;
- compatibilidade entre `input.ligand_resname` e `RESI` do `.str`;
- lista de átomos do `.mol2` contra os comandos `ATOM` do `.str`;
- contagem de átomos do PDB gerado pelo conversor contra o `.mol2`;
- penalties CGenFF altos no `.str`, emitindo aviso quando encontrar valores a partir de `50`.

Entradas esperadas no `project.toml`:

```toml
[input]
ligand_kind = "small_molecule"
ligand_mol2 = "inputs/ligand.mol2"
ligand_str = "inputs/ligand.str"
ligand_topology_source = "cgenff"
ligand_resname = "LIG"
```

Saídas geradas em `work/ligand/`:

```text
<ligand_resname>.itp
<ligand_resname>.prm
<ligand_resname>.top
<ligand_resname>_ini.pdb
```

Observação: este comando não gera os parâmetros CGenFF. Ele consome o `.str` já produzido por ferramenta externa e apenas converte para arquivos utilizáveis pelo GROMACS. O `RESI` do `.str` deve corresponder ao `input.ligand_resname`.

### Usar arquivos GROMACS do CHARMM-GUI ou SilcsBio

Também é possível pular a conversão local. Coloque em `inputs/` o PDB da pose,
o ITP da molécula e, se houver parâmetros adicionais em arquivo separado, o PRM.
O PDB precisa ter os mesmos nomes e a mesma ordem de átomos da seção `[ atoms ]`
do ITP. Configure:

```toml
[input]
ligand_kind = "small_molecule"
ligand_topology_source = "external"
ligand_pdb = "inputs/ligand.pdb"
ligand_itp = "inputs/ligand.itp"
ligand_prm = "inputs/ligand.prm" # opcional
ligand_resname = "LIG"
```

O passo `ligand-topology` valida a correspondência dos átomos e copia a pose para
`work/ligand/`; a pipeline inclui o ITP e o PRM diretamente de `inputs/` e segue
com a topologia da proteína e a montagem do complexo. Nesse modo, `ligand_mol2` e
`ligand_str` não são usados. Mantenha junto dos arquivos todos os includes exigidos
pelo ITP e confira se pertencem ao mesmo CHARMM36/CGenFF usado no projeto.

Quando `ligand_kind = "small_molecule"`, o `gmxflow run` inclui `ligand-topology`,
`protein-topology` e `assemble-complex`. `ligand-topology` converte CGenFF ou importa
os arquivos externos conforme `input.ligand_topology_source`. O executor define
`GMXLIB` automaticamente quando o force field selecionado vem do diretório central
do usuário ou de uma pasta `.ff` legada no projeto.

Nas análises, ligantes peptídicos ainda são detectados por cadeia (`analysis.ligand_chain`). Para `small_molecule`, o grupo `Ligante` é criado pelo `input.ligand_resname`.

### Preparar workspace

```sh
gmxflow setup-workspace --project example/project.toml
```

Garante a estrutura de `work/` e renderiza somente os `.mdp` ausentes. Arquivos `.mdp` já existentes são preservados.

### Executar até a preparação

```sh
gmxflow run --project example/project.toml --until prepare
```

Esse comando:

- garante a estrutura de `work/`;
- renderiza somente os `.mdp` ausentes;
- executa a preparação do complexo;
- registra logs em `work/logs/`.

Logs esperados:

```text
work/logs/00_workspace.log
work/logs/01_prepare.log
```

### Limpar workspace

```sh
gmxflow clean --project mastoparan_dm/project.toml
```

Remove artefatos regeneráveis em `work/`, preservando os `.mdp` renderizados por padrão. Para remover também os `.mdp`:

```sh
gmxflow clean --project mastoparan_dm/project.toml --templates
```

Para remover todo o `work/` e recriar apenas os diretórios vazios:

```sh
gmxflow clean --project mastoparan_dm/project.toml --all-work
```

### Executar análises

```sh
gmxflow run --project example/project.toml
```

Esse comando executa, na ordem declarada em `pipeline.py`, as etapas de preparação, simulação e análise configuradas para o projeto. Consulte `gmxflow plan --project example/project.toml` para ver essa sequência e `gmxflow run --project example/project.toml --dry-run` para inspecionar comandos, entradas e saídas. Se uma etapa já tiver todas as saídas esperadas, ela é registrada como ignorada e o fluxo continua.

Análises geradas:

```text
work/analysis/rmsd_backbone.xvg
work/analysis/rmsd_ligante.xvg
work/analysis/rmsf_residuos.xvg
work/analysis/gyrate.xvg
work/analysis/mindist.xvg
work/analysis/numcont.xvg
work/analysis/hbond.xvg
work/analysis/sasa_complexo.xvg
work/analysis/sasa_ligante.xvg
work/analysis/bsa.xvg
work/analysis/catalytic_distance.xvg
work/analysis/catalytic_occupancy.xvg
```

Figuras geradas:

```text
work/analysis/painel_completo.png
work/analysis/rmsd_bb.png
work/analysis/rmsd_lig.png
work/analysis/rmsf.png
work/analysis/rg.png
work/analysis/ncont.png
work/analysis/hbond.png
work/analysis/sasa_complexo.png
work/analysis/sasa_ligante.png
work/analysis/bsa.png
work/analysis/catalytic_distance.png
work/analysis/catalytic_occupancy.png
```

Relatório consolidado:

O comando `gmxflow report` publica um resumo em `outputs/summary.json`, `outputs/summary.txt` e `outputs/report.html`. Esse relatório reúne métricas importantes de dinâmica molecular, sem tentar reproduzir diretamente um score de docking como HADDOCK. A primeira versão usa os dados já gerados em `work/analysis/*.xvg`:

- estabilidade da simulação: RMSD do backbone, RMSD do ligante, RMSF, raio de giro e tempo analisado;
- interação receptor-ligante: distância mínima, número de contatos, pontes de hidrogênio e fração da trajetória com interação;
- resumo executivo com média e desvio padrão das séries principais;
- gráficos já gerados em `work/analysis/*.png`.

Se `analysis.interaction_energy = true`, a pipeline também executa `gmxflow interaction-energy` por `gmx mdrun -rerun`, extrai termos Coulomb/Lennard-Jones receptor-ligante quando disponíveis e adiciona a energia total aproximada ao relatório. Essa métrica é uma análise aproximada do `gmxflow`, não um `HADDOCK score`. Mesmo quando a produção usa GPU, esse rerun é executado com `-nb cpu`, porque o GROMACS não suporta múltiplos energy groups em GPU.

Se `analysis.sasa = true`, a pipeline também executa `gmxflow sasa`, calcula SASA do receptor, SASA do ligante, SASA do complexo e BSA aproximado pela relação:

```text
BSA = SASA receptor + SASA ligante - SASA complexo
```

Evoluções posteriores podem adicionar clustering e um score próprio do `gmxflow`. Esse score deve ser documentado como métrica aproximada da aplicação, não como `HADDOCK score`.

Saídas do relatório:

```text
outputs/summary.json
outputs/summary.txt
outputs/report.html
outputs/figures/*.png
outputs/data/*.xvg
outputs/logs/*.log
```

As figuras, séries numéricas e logs usados pelo relatório são publicados dentro de `outputs/`, permitindo abrir ou compartilhar `outputs/report.html` junto com as pastas `figures/`, `data/` e `logs/` sem depender diretamente de caminhos em `work/`.

Logs esperados:

```text
work/logs/00_workspace.log
work/logs/01_prepare.log
work/logs/02_topology.log
work/logs/03_box.log
work/logs/04_solvate.log
work/logs/05_ions-grompp.log
work/logs/06_ions.log
work/logs/07_em-grompp.log
work/logs/08_em.log
work/logs/09_nvt-grompp.log
work/logs/10_nvt.log
work/logs/11_npt-grompp.log
work/logs/12_npt.log
work/logs/13_production-grompp.log
work/logs/14_production.log
work/logs/15_pbc-nojump.log
work/logs/16_pbc-center.log
work/logs/17_fit.log
work/logs/18_analysis.log
work/logs/19_plots.log
work/logs/20_report.log
```

Quando `analysis.interaction_energy = true`, há uma etapa extra antes dos gráficos; os logs posteriores são deslocados em uma posição e também é gerado `work/logs/19_interaction-energy.log`.

Quando `analysis.sasa = true`, há uma etapa extra antes dos gráficos; os logs posteriores são deslocados em uma posição e também é gerado um log `sasa`.

### Renderizar Templates

```sh
gmxflow render-templates --project example/project.toml
```

Renderiza os arquivos `.mdp` finais em `work/`:

```text
work/box/ions.mdp
work/em/em.mdp
work/nvt/nvt.mdp
work/npt/npt.mdp
work/prod/md.mdp
```

Por padrão, arquivos existentes não são sobrescritos. Para sobrescrever:

```sh
gmxflow render-templates --project example/project.toml --force
```

Observação: projetos criados com `startproject` já nascem com esses `.mdp` em `work/`. Nesse caso, use `--force` quando quiser recriá-los a partir do `project.toml`.

### Dry-run com validação dos PDBs

```sh
gmxflow run --project example/project.toml --dry-run --strict-inputs
```

Com `--strict-inputs`, a CLI falha se `receptor_pdb` ou `ligand_pdb` não existirem.

Sem `--strict-inputs`, o dry-run funciona mesmo que os PDBs ainda não tenham sido copiados para `inputs/`.

### Listar templates internos

```sh
gmxflow templates
```

Lista os templates Jinja2 distribuídos com o pacote.

## Raiz do projeto e diretórios

O `gmxflow` usa como raiz do projeto a pasta onde está o `project.toml`.

Exemplo:

```sh
gmxflow run --project /home/dev/simulacoes/example/project.toml --dry-run
```

Neste caso, a raiz do projeto é:

```text
/home/dev/simulacoes/example
```

Por padrão:

- entradas ficam em `inputs/`;
- templates internos ficam no pacote `gmxflow`, não no projeto criado;
- arquivos `.mdp` renderizados e intermediários ficam em `work/`;
- resultados finais devem ficar em `outputs/`.

A pipeline operacional usa subpastas dentro de `work/`:

```text
work/
  prep/
  topo/
  box/
  em/
  nvt/
  npt/
  prod/
  analysis/
```

Essa escolha evita um `base_dir` separado no TOML. Se você mover a pasta inteira do projeto, a configuração continua válida.

## Configuração TOML

O `project.toml` é a configuração principal de um projeto `gmxflow`. Ele define entradas, campo de força, caixa, solvente, duração da simulação, execução do `mdrun`, respostas do `pdb2gmx`, análises e estilo dos gráficos.

Para a explicação completa de cada bloco e campo, veja:

- [Referência do `project.toml`](docs/reference/config.md).

## Testes

Rodar suíte:

```sh
uv run pytest
```

Rodar lint:

```sh
uv run ruff check
```

## Exemplo smoke

O projeto inclui um exemplo mínimo para validar a CLI, o dry-run e futuramente o executor com logs:

```text
examples/smoke_peptide_complex/
```

Ele usa dois peptídeos curtos de glicina e `simulation.profile = "smoke"`, que reduz NVT, NPT e produção para 10 passos. Esse exemplo serve para testar a ferramenta rapidamente; os resultados não são cientificamente interpretáveis.

Comandos:

```sh
gmxflow validate --project examples/smoke_peptide_complex/project.toml
gmxflow run --project examples/smoke_peptide_complex/project.toml --dry-run --strict-inputs
gmxflow prepare-complex --project examples/smoke_peptide_complex/project.toml --force
gmxflow render-templates --project examples/smoke_peptide_complex/project.toml --force
```

Para criar um projeto novo já em modo smoke:

```sh
gmxflow startproject smoke_test --profile smoke
```

Para um fluxo de ligante pequeno com teste curto:

```sh
gmxflow startproject ben_test \
  --ligand-kind small_molecule \
  --profile smoke \
  --gpu off
```
