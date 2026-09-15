# MyTrees - Documentação Técnica

## 1. Visão Geral
O MyTrees é uma aplicação web focada em análise filogenética e bioinformática. A ferramenta permite a construção, visualização e interpretação de árvores filogenéticas a partir de matrizes de distância ou sequências em formato FASTA. O sistema combina algoritmos clássicos de inferência evolutiva com suporte de modelos de linguagem para análise topológica em linguagem natural.

## 2. Arquitetura do Sistema
O sistema utiliza uma arquitetura cliente-servidor, separando a interface gráfica de usuário (Frontend) do processamento computacional e integrações (Backend).

### 2.1. Frontend
Desenvolvido em HTML5, CSS3 e JavaScript nativo, projetado em interface de página única (SPA).
- Aba Matriz: Componente em formato de planilha bidimensional para inserção e edição de dados brutos (alinhamentos FASTA ou matrizes de distância precomputadas).
- Aba Árvore: Responsável pela renderização do cladograma em SVG via D3.js. Oferece manipulação estrutural, como alteração de layouts (radial ou retangular), rotação de clados e redefinição de raiz (outgroup).
- Aba Estatísticas: Painel focado em métricas do alinhamento e da árvore, apresentando escores de parcimônia, log-verossimilhança e frequências de bases nucleotídicas (A, C, G, T), juntamente com um Heatmap de distâncias.
- Aba IA e Literatura: Interface de análise. Enquanto o modelo de linguagem recebe os dados estritos da árvore para gerar um laudo topológico, o sistema executa um processo paralelo de recuperação (RAG) que consulta o EuropePMC com base nos táxons em análise, retornando literatura científica sugerida em uma barra lateral dedicada.

### 2.2. Backend
Implementado em Python com o microframework Flask, atuando como o núcleo de processamento.
- app.py: Arquivo de roteamento principal. Gerencia as requisições HTTP, a integração da API externa do Groq (modelos Llama) e as requisições bibliográficas.
- mytrees.py: Módulo de bioinformática. Utiliza a biblioteca Biopython para converter matrizes submetidas em estruturas de árvore e processar os algoritmos UPGMA, WPGMA e Neighbor-Joining.
- auth.py: Módulo para gestão de controle de acesso (login).

## 3. Funcionalidades Principais
1. Processamento de Sequências: Extração automática de táxons e cálculo matemático a partir de arquivos FASTA enviados pelo usuário.
2. Inferência Filogenética: Suporte a múltiplos métodos de distanciamento para a construção inicial do cladograma.
3. Isolamento de Contexto (Stateless IA): O módulo de análise textual opera sem memória residual entre as requisições. O prompt do sistema proíbe citações externas ou explicações conceituais genéricas, forçando o modelo a focar estritamente na análise dos dados fornecidos na requisição.
4. Recuperação Bibliográfica Autônoma: Identificação de espécies na árvore e busca automatizada em repositórios científicos para alimentar as referências da sessão em tempo real.

## 4. Instalação e Execução
Pré-requisito: Python 3.

1. Instale as dependências da aplicação através do gerenciador de pacotes:
   pip install -r backend/requirements.txt

2. Configure as credenciais no ambiente criando um arquivo .env na raiz do projeto com a chave da API:
   GROQ_API_KEY=sua_chave_de_acesso

3. Inicialize o servidor local:
   python backend/app.py

4. Acesse a aplicação através do navegador no endereço local:
   http://127.0.0.1:5000
