"""Gera o executável do MyTrees com o PyInstaller.

Uso: python build_exe.py   →   dist/MyTrees/MyTrees.exe
"""

import importlib.util
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
BACKEND_DIR = os.path.join(ROOT, 'backend')
FRONTEND_DIR = os.path.join(ROOT, 'frontend')
DIST_DIR = os.path.join(ROOT, 'dist', 'MyTrees')

# Módulos carregados dinamicamente, que a análise de imports não enxerga.
HIDDEN_IMPORTS = ['sqlalchemy.sql.default_comparator', 'groq']


def ensure_pyinstaller():
    if importlib.util.find_spec('PyInstaller') is None:
        print('Instalando o PyInstaller...')
        subprocess.check_call([sys.executable, '-m', 'pip', 'install', 'pyinstaller'])


def build():
    ensure_pyinstaller()
    cmd = [sys.executable, '-m', 'PyInstaller',
           '--name', 'MyTrees', '--noconfirm', '--clean', '--console',
           '--paths', BACKEND_DIR,
           '--add-data', f'{FRONTEND_DIR}{os.pathsep}frontend']
    for name in HIDDEN_IMPORTS:
        cmd += ['--hidden-import', name]
    cmd.append(os.path.join(BACKEND_DIR, 'app.py'))

    print(' '.join(cmd), end='\n\n')
    if subprocess.run(cmd, cwd=ROOT).returncode != 0:
        sys.exit('Build falhou; veja os erros acima.')

    print(f'\nExecutável: {os.path.join(DIST_DIR, "MyTrees.exe")}\n'
          'Ele abre o navegador em http://localhost:5000.\n'
          'Para a IA, crie um .env ao lado do executável com:\n'
          '  SECRET_KEY=uma_chave_aleatoria\n'
          '  GEMINI_API_KEY=sua_chave_google_ai_studio   (Gemma)\n'
          '  GROQ_API_KEY=sua_chave_groq                 (opcional)')


if __name__ == '__main__':
    build()
