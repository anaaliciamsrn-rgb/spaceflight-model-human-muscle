"""transcomp_r: a Python re-implementation of TransComp-R for the
spaceflight-to-sarcopenia analysis of Ball et al. (npj Microgravity, 2026).

TransComp-R builds a principal-component space from a reference species
(mouse, spaceflight vs ground control) and projects a second species (human
sarcopenia cohorts) into that space, then asks which mouse components separate
human cases from controls.

Subpackages
-----------
data            dataset registry, downloads, preprocessing, ortholog mapping
analysis        PCA/projection, component selection, statistics, extensions
visualization   publication figures
utils           project paths and configuration loading
"""

from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("transcomp-r-sarcopenia")
except PackageNotFoundError:
    # Running from source without `pip install -e .`.
    __version__ = "0.0.0+unknown"

__all__ = ["__version__"]
