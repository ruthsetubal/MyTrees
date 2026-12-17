# MyTrees

Ferramenta web para análise filogenética avançada. O sistema permite carregar alinhamentos de sequências ou matrizes de distâncias, construir árvores evolutivas e utilizar modelos de Inteligência Artificial para interpretação topológica autônoma.

O cálculo central é executado em um backend Python (Flask), complementado por uma interface gráfica interativa em JavaScript.

## Funcionalidades Principais

- Detecção automática de formatos de entrada: FASTA, PHYLIP, CSV e Newick.
- Modelos de distância evolutiva: p-distância, JC69, K2P, F84 e LogDet.
- Reconstrução filogenética rápida: UPGMA, WPGMA, Neighbor-Joining, Fitch-Margoliash, Evolução Mínima, Máxima Parcimônia e Máxima Verossimilhança.
- Inferência Bayesiana por MCMC (Metropolis-Hastings, no estilo do MrBayes), com corridas independentes em paralelo, consenso de maioria com probabilidade posterior dos clados e diagnóstico de convergência no estilo do MrBayes e do Tracer (ASDSF, PSRF e ESS de cada parâmetro, intervalos de credibilidade de 95%, conjuntos de credibilidade de topologias e traço da lnL). Os passos dos movimentos se ajustam sozinhos (autotune, alvo de ~35% de aceitação); as priors são as mesmas do MrBayes 3.2.10 (ramos gama-Dirichlet por padrão, ou Exponencial(10); razões de taxa Dirichlet), e as estimativas foram conferidas contra o MrBayes nos mesmos dados; e há um modo "sem dados" que amostra só a prior e confere se a MCMC a reproduz (Nascimento, dos Reis & Yang 2017).
- Visualização e renderização vetorial (SVG) customizável: filograma, cladograma, layouts retangulares, circulares ou radial (árvore sem raiz), enraizamento (outgroup ou ponto médio), rotação e colapso de clados.
- Extração de métricas de otimização (Parsimônia, Log-Verossimilhança) e renderização de matrizes (Heatmaps).
- Interpretação Topológica por Inteligência Artificial (Assistente MyTrees, via Groq com o modelo openai/gpt-oss-120b).

## Estrutura da Interface

A aplicação é dividida em quatro painéis principais:

- Matriz: Processamento e edição da matriz de dados brutos ou matriz de distâncias.
- Árvore: Viewport principal para construção, customização de estilo e exportação visual do cladograma.
- Estatísticas: Apresentação de métricas matemáticas da árvore e frequências nucleotídicas da amostra.
- IA: Painel analítico. O modelo gera um laudo da topologia e responde perguntas sobre a árvore.

## Tecnologias Empregadas

- Backend: Python 3.10+, Flask, Flask-Login, Flask-SQLAlchemy (SQLite) e NumPy. Integração externa via Groq SDK. O motor filogenético é próprio e não usa Biopython; o NumPy só acelera a verossimilhança da inferência Bayesiana (sem ele, a Bayesiana usa o motor em Python puro, mais lento).
- Frontend: HTML5, CSS3 (Glassmorphism/Arquitetura Dark Mode) e Vanilla JavaScript, com as árvores desenhadas diretamente em SVG (sem bibliotecas gráficas).

## Instalação e Execução

Pré-requisito: Python 3.10 ou superior em ambiente local.

1. Clone o repositório e crie um ambiente virtual:
```bash
python -m venv venv
```

2. Ative o ambiente virtual:
No Windows:
```bash
venv\Scripts\activate
```
No Linux/Mac:
```bash
source venv/bin/activate
```

3. Instale as dependências listadas no pacote:
```bash
pip install -r backend/requirements.txt
```

4. Configuração das Variáveis de Ambiente:
Crie um arquivo chamado `.env` na raiz do projeto e configure as chaves requeridas para a sessão e para a inferência neural:
```text
SECRET_KEY=uma_chave_aleatoria_segura
GEMINI_API_KEY=sua_chave_gemini_aqui
GROQ_API_KEY=sua_chave_groq_aqui
```
A IA aceita dois modelos, escolhidos na aba IA: **Gemma 4** pela API do Google AI Studio (`GEMINI_API_KEY`, gratuita em aistudio.google.com; usa `gemma-4-31b-it` e, se ele estiver sobrecarregado, `gemma-4-26b-a4b-it`) e **GPT-OSS 120B** pelo Groq (`GROQ_API_KEY`, console.groq.com). Basta uma das chaves. Nenhum modelo roda no computador: o processamento é feito na nuvem.

5. Inicie a execução do servidor local:
```bash
python backend/app.py
```

Acesse `http://localhost:5000` no seu navegador de preferência. A interface central da aplicação encontra-se na rota `/app` (é necessário registrar um usuário administrador local no primeiro acesso).

## Download e Instalação (Executável Desktop)

Se você não deseja instalar Python ou qualquer dependência, pode utilizar o executável pré-compilado:

1. Baixe a pasta `MyTrees/` da seção de Releases (ou peça ao desenvolvedor).
2. Se desejar usar o módulo de Inteligência Artificial (Gemma ou Groq), crie um arquivo `.env` na mesma pasta do executável:
   ```text
   SECRET_KEY=uma_chave_aleatoria_segura
   GEMINI_API_KEY=sua_chave_gemini_aqui
   GROQ_API_KEY=sua_chave_groq_aqui
   ```
3. Execute `MyTrees.exe`. O servidor será iniciado automaticamente e o navegador abrirá em `http://localhost:5000`.
4. Pronto! Todas as funcionalidades do MyTrees estão disponíveis sem precisar instalar Python.

> **Nota**: O banco de dados SQLite (`mytrees.db`) será criado ao lado do executável e persistido entre sessões.

### Gerar o Executável (Para Desenvolvedores)

Se você deseja gerar um novo executável a partir do código-fonte:

1. Certifique-se de que o ambiente virtual está ativado e as dependências estão instaladas.
2. Execute o script de build:
   ```bash
   python build_exe.py
   ```
3. O executável será gerado na pasta `dist/MyTrees/`.

## Estrutura de Diretórios

```text
backend/
  app.py              # Servidor Flask, rotas da API e IA
  auth.py, models.py  # Login e banco de usuários (SQLAlchemy)
  mytrees/            # Motor filogenético próprio (Python; NumPy só na Bayesiana)
    tree.py           #   árvore, Newick e bipartições
    matrix.py         #   leitura de FASTA, PHYLIP, NEXUS, xread e tabelas
    distances.py      #   p, Hamming, JC69, K2P, F84, TN93, LogDet
    distance_trees.py #   UPGMA, WPGMA, NJ, BIONJ, Fitch-Margoliash, ME
    parsimony.py      #   Fitch/Hartigan, TBR, ratchet, consenso, Bremer
    likelihood.py     #   máxima verossimilhança e SH-aLRT
    bayesian.py       #   inferência Bayesiana (MCMC, MC³, ASDSF, PSRF)
    likelihood_np.py  #   verossimilhança vetorizada com NumPy (usada pela Bayesiana)
    support.py        #   bootstrap
    rooting.py        #   outgroup e enraizamento
    characters.py     #   mapeamento dos caracteres na árvore
    facts.py          #   fatos da topologia para a IA
frontend/
  index.html          # Página inicial
  app.html, app.js    # Aplicação (Matriz, Árvore, Estatísticas, IA)
  mytrees.js          # Motor simplificado do navegador (sem servidor)
  visualization.js    # Desenho e edição da árvore em SVG
  auth.js             # Login e cadastro
  styles.css          # Estilos
```
