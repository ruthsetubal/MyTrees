# MyTrees

Ferramenta web para análise filogenética avançada. O sistema permite carregar alinhamentos de sequências ou matrizes de distâncias, construir árvores evolutivas e utilizar modelos de Inteligência Artificial para interpretação topológica autônoma.

O cálculo central é executado em um backend Python (Flask), complementado por uma interface gráfica interativa em JavaScript.

## Funcionalidades Principais

- Detecção automática de formatos de entrada: FASTA, PHYLIP, CSV e Newick.
- Modelos de distância evolutiva: p-distância, JC69, K2P, F84 e LogDet.
- Reconstrução filogenética rápida: UPGMA, WPGMA, Neighbor-Joining, Fitch-Margoliash, Evolução Mínima, Máxima Parcimônia e Máxima Verossimilhança.
- Visualização e renderização vetorial (SVG) customizável: filograma, cladograma, layouts retangulares ou radiais, enraizamento (outgroup), rotação e colapso de clados.
- Extração de métricas de otimização (Parsimônia, Log-Verossimilhança) e renderização de matrizes (Heatmaps).
- Interpretação Topológica por Inteligência Artificial (Assistente MyTrees, via Groq com o modelo openai/gpt-oss-120b).
- Sistema RAG (Retrieval-Augmented Generation) Automatizado: busca no OpenAlex (índice aberto com artigos de todas as áreas da ciência, com o Europe PMC como reserva) para recuperar literatura científica sugerida, baseada nos táxons da árvore gerada.

## Estrutura da Interface

A aplicação é dividida em quatro painéis principais:

- Matriz: Processamento e edição da matriz de dados brutos ou matriz de distâncias.
- Árvore: Viewport principal para construção, customização de estilo e exportação visual do cladograma.
- Estatísticas: Apresentação de métricas matemáticas da árvore e frequências nucleotídicas da amostra.
- IA: Painel analítico. O modelo computacional gera um laudo estrutural e fornece literatura científica recomendada na barra lateral em fluxo contínuo.

## Tecnologias Empregadas

- Backend: Python 3.10+, Flask, Flask-Login, Flask-SQLAlchemy (SQLite) e Biopython. Integração externa via Groq SDK.
- Frontend: HTML5, CSS3 (Glassmorphism/Arquitetura Dark Mode) e Vanilla JavaScript, com implementação de rotinas D3.js para renderização gráfica.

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
GROQ_API_KEY=sua_chave_groq_aqui
```

5. Inicie a execução do servidor local:
```bash
python backend/app.py
```

Acesse `http://localhost:5000` no seu navegador de preferência. A interface central da aplicação encontra-se na rota `/app` (é necessário registrar um usuário administrador local no primeiro acesso).

## Download e Instalação (Executável Desktop)

Se você não deseja instalar Python ou qualquer dependência, pode utilizar o executável pré-compilado:

1. Baixe a pasta `MyTrees/` da seção de Releases (ou peça ao desenvolvedor).
2. Se desejar usar o módulo de Inteligência Artificial (Groq), crie um arquivo `.env` na mesma pasta do executável:
   ```text
   SECRET_KEY=uma_chave_aleatoria_segura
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
  app.py            # Servidor Flask, rotas HTTP e chamadas de API (LLM)
  mytrees.py        # Motor matemático filogenético e parser
  models.py         # Definições de banco de dados (SQLAlchemy)
  auth.py           # Gerenciamento de sessões
frontend/
  index.html        # Página de aterrissagem (Landing Page)
  app.html          # SPA (Single Page Application) Principal
  visualization.js  # Manipulação vetorial e escalonamento
  styles.css        # Sistema base de design CSS
```
