.. highlight:: shell

============
Installation
============

SMITER requires Python 3.11 or higher.


Stable release
--------------

To install SMITER, run this command in your terminal:

.. code-block:: console

    $ pip install smiter

or, to also sign simulated mzML files with `mzprov`_:

.. code-block:: console

    $ pip install "smiter[mzprov]"

This is the preferred method to install SMITER, as it will always install the most recent stable release.

If you don't have `pip`_ installed, this `Python installation guide`_ can guide
you through the process.

.. _pip: https://pip.pypa.io
.. _mzprov: https://github.com/mzprov/mzprov
.. _Python installation guide: https://docs.python-guide.org/starting/installation/


From sources
------------

The sources for SMITER can be downloaded from the `GitHub repo`_.
SMITER uses `uv`_ to manage its environment and dependencies.

Clone the public repository:

.. code-block:: console

    $ git clone https://github.com/LeidelLab/SMITER.git
    $ cd SMITER

Then create a virtual environment with SMITER and the pinned dependencies from
``uv.lock``:

.. code-block:: console

    $ uv sync

Add ``--extra mzprov`` for mzML signing. Run SMITER inside that environment
with ``uv run``:

.. code-block:: console

    $ uv run smiter --help


.. _GitHub repo: https://github.com/LeidelLab/SMITER
.. _uv: https://docs.astral.sh/uv/
