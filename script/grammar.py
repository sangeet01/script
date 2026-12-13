"""Loader and smoke-test helper for the production SCRIPT grammar."""

from pathlib import Path

GRAMMAR_LARK_PATH = Path(__file__).parent / "grammar.lark"


def get_grammar() -> str:
    """Return the production SCRIPT grammar from ``grammar.lark``."""
    return load_grammar_from_file(GRAMMAR_LARK_PATH)


def load_grammar_from_file(filepath=None) -> str:
    """Load a grammar file, raising if the requested file does not exist."""
    if filepath is None:
        filepath = GRAMMAR_LARK_PATH
    filepath = Path(filepath)
    if not filepath.exists():
        raise FileNotFoundError(
            f"SCRIPT grammar file not found: {filepath}. "
            "Check [tool.setuptools.package-data] in pyproject.toml."
        )
    with filepath.open('r', encoding='utf-8') as grammar_file:
        return grammar_file.read()


def save_grammar_file(filepath=None) -> str:
    """Save a copy of the production grammar; an explicit path is required."""
    if filepath is None:
        raise ValueError(
            "save_grammar_file() requires an explicit filepath; "
            "omitting it risks overwriting the production grammar."
        )
    grammar = get_grammar()
    with open(filepath, 'w', encoding='utf-8') as grammar_file:
        grammar_file.write(grammar)
    return str(filepath)


def test_grammar():
    """Parse representative inputs with the production LALR grammar."""
    try:
        from lark import Lark
    except ImportError:
        return {"error": "Lark not available for testing"}

    import re

    grammar = re.sub(
        r"(?m)^([a-z][a-z0-9_]*)\s*:", r"!\1:", get_grammar()
    )
    parser = Lark(grammar, start='start', parser='lalr')
    cases = [
        "C",
        "CCO",
        "C=O",
        "CCCCCC&6-",
        "C:C:C:C:C:C&6:",
        "{A}",
        "{A.G.S}",
    ]
    results = {}
    for case in cases:
        try:
            parser.parse(case)
            results[case] = "OK"
        except Exception as e:
            results[case] = f"FAIL: {e}"
    return results


if __name__ == "__main__":
    print("Testing SCRIPT grammar...")
    for case, result in test_grammar().items():
        print(f"  {case:12} -> {result}")
