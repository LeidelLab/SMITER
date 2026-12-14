.PHONY: clean clean-test clean-pyc clean-build docs help sync lint format test test-all coverage dist release install
.DEFAULT_GOAL := help

define BROWSER_PYSCRIPT
import os, webbrowser, sys

from urllib.request import pathname2url

webbrowser.open("file://" + pathname2url(os.path.abspath(sys.argv[1])))
endef
export BROWSER_PYSCRIPT

define PRINT_HELP_PYSCRIPT
import re, sys

for line in sys.stdin:
	match = re.match(r'^([a-zA-Z_-]+):.*?## (.*)$$', line)
	if match:
		target, help = match.groups()
		print("%-20s %s" % (target, help))
endef
export PRINT_HELP_PYSCRIPT

BROWSER := python3 -c "$$BROWSER_PYSCRIPT"

help:
	@python3 -c "$$PRINT_HELP_PYSCRIPT" < $(MAKEFILE_LIST)

clean: clean-build clean-pyc clean-test ## remove all build, test, coverage and Python artifacts

clean-build: ## remove build artifacts
	rm -fr build/
	rm -fr dist/
	rm -fr .eggs/
	find . -name '*.egg-info' -exec rm -fr {} +
	find . -name '*.egg' -exec rm -f {} +

clean-pyc: ## remove Python file artifacts
	find . -name '*.pyc' -exec rm -f {} +
	find . -name '*.pyo' -exec rm -f {} +
	find . -name '*~' -exec rm -f {} +
	find . -name '__pycache__' -exec rm -fr {} +

clean-test: ## remove test and coverage artifacts
	rm -f .coverage
	rm -fr htmlcov/
	rm -fr .pytest_cache

sync: ## create/update .venv from uv.lock
	uv sync --all-extras

lint: ## check style with black and flake8
	uv run black --check smiter
	uv run flake8 smiter tests

format: ## format code with black and isort
	uv run isort smiter tests
	uv run black smiter tests

test: ## run tests quickly with the default Python
	uv run pytest

test-all: ## run tests on every supported Python version
	for py in 3.11 3.12 3.13; do uv run --python $$py --isolated pytest || exit 1; done

coverage: ## check code coverage quickly with the default Python
	uv run coverage run -m pytest
	uv run coverage report -m
	uv run coverage html
	$(BROWSER) htmlcov/index.html

docs: ## generate Sphinx HTML documentation, including API docs
	rm -f docs/smiter.rst
	rm -f docs/modules.rst
	uv run --group docs sphinx-apidoc -o docs/ smiter
	$(MAKE) -C docs clean
	$(MAKE) -C docs html SPHINXBUILD="uv run --group docs sphinx-build"
	$(BROWSER) docs/_build/html/index.html

dist: clean ## builds source and wheel package
	uv build
	ls -l dist

release: dist ## package and upload a release (normally done by the release workflow)
	uv publish

install: clean ## install the package into .venv
	uv sync
