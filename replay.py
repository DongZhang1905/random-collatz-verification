"""Run paper checks serially. Python >= 3.9, NumPy. No network is used."""
from pathlib import Path
import sys, subprocess, hashlib
here = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Run without -O or PYTHONOPTIMIZE")
files = [
  'althofer-IX-check.py', 'althofer-VII-check.py', 'althofer-VIII-check.py',
  'althofer-checks.py', 'article-check.py',
  'althofer23.py', 'althofer-depth.py', 'althofer-reverse.py', 'althofer-finite.py']
if __name__ == '__main__':
    import numpy
    print(f'Python {sys.version.split()[0]}, NumPy {numpy.__version__}')
    if '--quick' in sys.argv: files = files[:5]
    for f in files:
        script = here/'checks'/f
        fingerprint = hashlib.sha256(script.read_bytes()).hexdigest()
        print('\n', f,'\nSHA256',fingerprint, flush=True)
        subprocess.run([sys.executable, '-E', '-B', str(script)], check=True, cwd=script.parent)
    print('\nAll selected checks passed.', flush=True)
