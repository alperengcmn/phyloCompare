.PHONY: install test coverage lint types check crosscheck examples build clean

install:
	python -m pip install -e ".[dev]"

test:
	pytest

coverage:
	pytest --cov=phylocompare --cov-report=term-missing --cov-fail-under=90

lint:
	ruff check .
	ruff format --check .

types:
	mypy phylocompare

check: lint types coverage

crosscheck:
	python scripts/cross_validate.py 1000

examples:
	python scripts/generate_examples.py
	python scripts/generate_readme_art.py

build:
	python -m build

clean:
	rm -rf build dist .pytest_cache .mypy_cache .ruff_cache .coverage
