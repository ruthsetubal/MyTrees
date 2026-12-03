"""
build_exe.py — Script de Build do MyTrees para Executável Desktop
=================================================================

Gera um executável standalone (.exe) do MyTrees usando PyInstaller.

Uso:
    python build_exe.py

O executável será criado na pasta dist/MyTrees/.
"""

import subprocess
import sys
import os

# Diretório raiz do projeto (onde este script vive)
ROOT = os.path.dirname(os.path.abspath(__file__))
BACKEND_DIR = os.path.join(ROOT, 'backend')
FRONTEND_DIR = os.path.join(ROOT, 'frontend')


def ensure_pyinstaller():
    """Instala PyInstaller se não estiver presente."""
    try:
        import PyInstaller  # noqa: F401
        print("[OK] PyInstaller ja esta instalado.")
    except ImportError:
        print("[..] Instalando PyInstaller...")
        subprocess.check_call([sys.executable, '-m', 'pip', 'install', 'pyinstaller'])
        print("[OK] PyInstaller instalado com sucesso.")


def build():
    """Executa o PyInstaller para gerar o executável."""
    ensure_pyinstaller()

    # Separator for --add-data (';' on Windows, ':' on Unix)
    sep = ';' if sys.platform == 'win32' else ':'

    # Entry point
    entry = os.path.join(BACKEND_DIR, 'app.py')

    # Data files to include in the bundle
    add_data = [
        # Frontend directory → packed as "frontend/" inside the bundle
        f'{FRONTEND_DIR}{sep}frontend',
        # Backend sibling modules → packed at the root (same level as app.py)
        f'{os.path.join(BACKEND_DIR, "mytrees.py")}{sep}.',
        f'{os.path.join(BACKEND_DIR, "ml_engine.py")}{sep}.',
        f'{os.path.join(BACKEND_DIR, "models.py")}{sep}.',
        f'{os.path.join(BACKEND_DIR, "auth.py")}{sep}.',
    ]

    # Also include append_facts.py if it exists (used by mytrees)
    append_facts = os.path.join(BACKEND_DIR, 'append_facts.py')
    if os.path.isfile(append_facts):
        add_data.append(f'{append_facts}{sep}.')

    # Hidden imports that PyInstaller might miss
    hidden_imports = [
        'flask',
        'flask_login',
        'flask_sqlalchemy',
        'sqlalchemy',
        'sqlalchemy.sql.default_comparator',
        'werkzeug',
        'werkzeug.security',
        'jinja2',
        'markupsafe',
        'dotenv',
        'requests',
        'groq',
        'groq._client',
        'email.mime.text',
        'email.mime.multipart',
        'http.cookiejar',
        'http.cookies',
        'json',
        'hashlib',
        'hmac',
        'ssl',
        'urllib',
        'urllib.parse',
        'urllib.request',
    ]

    cmd = [
        sys.executable, '-m', 'PyInstaller',
        '--name', 'MyTrees',
        '--noconfirm',          # Overwrite dist/ without asking
        '--clean',              # Clean cache before building
        '--console',            # Keep a console window (shows server logs)
    ]

    # Add data files
    for data in add_data:
        cmd.extend(['--add-data', data])

    # Add hidden imports
    for imp in hidden_imports:
        cmd.extend(['--hidden-import', imp])

    # Entry script
    cmd.append(entry)

    print()
    print("=" * 60)
    print("  MyTrees — Gerando executável desktop")
    print("=" * 60)
    print()
    print(f"  Entry point : {entry}")
    print(f"  Frontend    : {FRONTEND_DIR}")
    print(f"  Output      : {os.path.join(ROOT, 'dist', 'MyTrees')}")
    print()
    print("  Comando PyInstaller:")
    print(f"  {' '.join(cmd)}")
    print()
    print("-" * 60)

    # Run PyInstaller
    result = subprocess.run(cmd, cwd=ROOT)

    if result.returncode == 0:
        dist_path = os.path.join(ROOT, 'dist', 'MyTrees')
        print()
        print("=" * 60)
        print("  BUILD CONCLUIDO COM SUCESSO!")
        print("=" * 60)
        print()
        print(f"  O executável está em:")
        print(f"    {dist_path}")
        print()
        print("  Para rodar:")
        print(f"    {os.path.join(dist_path, 'MyTrees.exe')}")
        print()
        print("  O navegador abrirá automaticamente em http://localhost:5000")
        print()
        print("  NOTA: Para usar a IA (Groq), crie um arquivo .env ao lado do")
        print("  executável com o conteúdo:")
        print("    SECRET_KEY=uma_chave_aleatoria")
        print("    GROQ_API_KEY=sua_chave_groq")
        print()
    else:
        print()
        print("  BUILD FALHOU. Verifique os erros acima.")
        sys.exit(1)


if __name__ == '__main__':
    build()
