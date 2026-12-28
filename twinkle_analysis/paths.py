"""Resolve project paths so this tree works from any location.

Override with TWINKLE_ROOT (this package's parent) or TWINKLE_PKG (the supplied
twinkle_bioemu2 folder) if you move things apart.
"""
import os
from pathlib import Path

ROOT = Path(os.environ.get('TWINKLE_ROOT') or Path(__file__).resolve().parent.parent)


def _pkg() -> Path:
    env = os.environ.get('TWINKLE_PKG')
    if env:
        return Path(env).resolve()
    for cand in (ROOT / 'twinkle_bioemu2',
                 Path('/home/user/twinkle_upload/twinkle_bioemu2')):
        if (cand / 'build.py').is_file():
            return cand
    return ROOT / 'twinkle_bioemu2'


PKG = _pkg()
OUTPUTS = ROOT / 'outputs'
FIGURES = OUTPUTS / 'figures'
EXTRA = ROOT / 'generated_extra'
REFS = ROOT / 'refs'
