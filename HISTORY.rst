=======
History
=======

Unreleased
----------

* Require Python 3.11 or newer; tested on 3.11, 3.12 and 3.13.
* Packaging moved from setup.py to pyproject.toml, managed with uv
  (``uv sync``, ``uv run pytest``, ``uv build``); releases are published
  from GitHub Actions on version tags.
* The package now declares its real runtime dependencies (previously only
  Click), so installing it installs everything it needs.
* Optional signing of simulated mzML files with mzprov
  (``write_mzml(..., sign_with_mzprov=True)``, ``pip install "smiter[mzprov]"``).
* Updated dependencies: psims 1.x, pyqms 0.6.5, pymzml 2.5.11, scipy 1.15.
* ``write_mzml`` leaves open file objects open (psims 1.x closes them by default).
* Fixed ``example_scripts/plot_simulated_chromatogram.py``.

0.1.1 (2021-10-27)
------------------

* Fix installation from PyPI (#127).

0.1.0 (2021-03-12)
------------------

* First release on PyPI.
