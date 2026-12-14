.. highlight:: shell

============
Contributing
============

Contributions are welcome, and they are greatly appreciated! Every little bit
helps, and credit will always be given.

You can contribute in many ways:

Types of Contributions
----------------------

Report Bugs
~~~~~~~~~~~

Report bugs at https://github.com/LeidelLab/SMITER/issues.

If you are reporting a bug, please include:

* Your operating system name and version.
* Any details about your local setup that might be helpful in troubleshooting.
* Detailed steps to reproduce the bug.

Fix Bugs
~~~~~~~~

Look through the GitHub issues for bugs. Anything tagged with "bug" and "help
wanted" is open to whoever wants to implement it.

Implement Features
~~~~~~~~~~~~~~~~~~

Look through the GitHub issues for features. Anything tagged with "enhancement"
and "help wanted" is open to whoever wants to implement it.

Write Documentation
~~~~~~~~~~~~~~~~~~~

SMITER could always use more documentation, whether as part of the
official SMITER docs, in docstrings, or even on the web in blog posts,
articles, and such.

Submit Feedback
~~~~~~~~~~~~~~~

The best way to send feedback is to file an issue at https://github.com/LeidelLab/SMITER/issues.

If you are proposing a feature:

* Explain in detail how it would work.
* Keep the scope as narrow as possible, to make it easier to implement.
* Remember that this is a volunteer-driven project, and that contributions
  are welcome :)

Get Started!
------------

Ready to contribute? Here's how to set up `smiter` for local development.

1. Fork the `SMITER` repo on GitHub.
2. Clone your fork locally::

    $ git clone git@github.com:your_name_here/SMITER.git

3. Install `uv <https://docs.astral.sh/uv/>`_ and set up the development
   environment. ``uv sync`` creates ``.venv`` with SMITER (editable), its
   dependencies and the dev tools, at the versions pinned in ``uv.lock``::

    $ cd SMITER/
    $ uv sync

4. Create a branch for local development::

    $ git checkout -b name-of-your-bugfix-or-feature

   Now you can make your changes locally.

5. When you're done making changes, check that the tests pass and the code is
   formatted, as CI does::

    $ uv run pytest
    $ uv run black --check smiter

   To test another Python version, e.g. 3.13::

    $ uv run --python 3.13 pytest

   If you changed dependencies in ``pyproject.toml``, update the lockfile with
   ``uv lock`` and commit ``uv.lock``.

6. Commit your changes and push your branch to GitHub::

    $ git add .
    $ git commit -m "Your detailed description of your changes."
    $ git push origin name-of-your-bugfix-or-feature

7. Submit a pull request through the GitHub website.

Pull Request Guidelines
-----------------------

Before you submit a pull request, check that it meets these guidelines:

1. The pull request should include tests.
2. If the pull request adds functionality, the docs should be updated. Put
   your new functionality into a function with a docstring, and add the
   feature to the list in README.rst.
3. The pull request should work for Python 3.11, 3.12 and 3.13. Check the
   GitHub Actions results on the pull request and make sure that the tests
   pass for all supported Python versions.

Tips
----

To run a subset of tests::

$ uv run pytest tests/test_synthetic_mzml.py


Deploying
---------

A reminder for the maintainers on how to deploy.
Make sure all your changes are committed (including an entry in HISTORY.rst).
Then bump the version in ``pyproject.toml`` (needs uv 0.7 or newer), commit and tag it::

$ uv version --bump patch  # possible: major / minor / patch
$ git commit -am "Release $(uv version --short)"
$ git tag v$(uv version --short)
$ git push && git push --tags

Pushing a ``v*`` tag runs the ``release`` workflow, which builds the sdist and
wheel with ``uv build`` and publishes them to PyPI via trusted publishing.
